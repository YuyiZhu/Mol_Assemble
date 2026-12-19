"""molassembly 配置对象（owner: Lead）。

所有配置都是纯 dataclass，可 JSON 序列化；CLI 通过 ``load_assembly_config`` 读取 JSON。
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field, asdict
from pathlib import Path
from typing import Any


# --------------------------------------------------------------------------- #
# 片段位点识别
# --------------------------------------------------------------------------- #
@dataclass
class SiteConfig:
    """自动位点识别规则。

    位点定义：非 H 原子 X，带有 >=1 个显式 H，删除一个 H 后仍能接受一个新键
    （价态不超限）。化学上对应 X–H 偶联手柄。
    """

    elements: tuple[str, ...] = ("C", "N", "O", "S")
    min_heavy_degree: int = 1
    include_aromatic: bool = True
    include_methyl: bool = True          # 端基 CH3 是否算位点
    allow_unsaturated_2h_as_1h: bool = True   # =CH2 作为 1H 单键位点（默认开启）
    max_sites_per_fragment: int = 64     # 安全阀，防止链状分子位点爆炸
    bond_order_for_site: int = 1         # 成新键的键级（用于价态可行性判断）


# --------------------------------------------------------------------------- #
# 拼接几何
# --------------------------------------------------------------------------- #
@dataclass
class SpliceConfig:
    """两分子 3D 向量对齐拼接参数。"""

    target_bond_length: float = 1.54     # 单键目标键长（Å）；双键默认自动 1.34
    bond_type: int = 0                   # 0=按位点 H 数自动（1H+1H 单键/2H+2H 双键）；非 0 仅兼容校验
    allow_unsaturated_2h_as_1h: bool = True   # 允许 =CH2 按 1H 位点形成单键（默认开启）
    sanitize: bool = True
    # 新键轴二面角采样数（0/1 = 不优化）；geometry=按位阻启发式选一个角度；
    # energy=每个角度先优化，再按 (能量, clash_count, -min_contact_ratio, 角度) 择优
    torsion_samples: int = 24
    sample_select: str = "geometry"


# --------------------------------------------------------------------------- #
# 结构评估
# --------------------------------------------------------------------------- #
@dataclass
class AssessConfig:
    """结构合理性 / 可合成性 / 位阻 / 平面性评估参数。

    阈值给的是"化学上合理"的默认值，可在 assembly JSON 中覆盖。
    """

    # -- 化学有效性 --------------------------------------------------------
    allowed_elements: tuple[str, ...] = (
        "H", "C", "N", "O", "S", "F", "Cl", "Br", "I", "P", "B", "Si",
    )
    allow_radicals: bool = False
    allow_charges: bool = False
    max_abs_charge: int = 0

    # -- 位阻 --------------------------------------------------------------
    vdw_scale_clash: float = 0.82        # d/(ri+rj) 低于该值算 clash
    vdw_scale_severe: float = 0.70       # 更严重
    vdw_scale_14: float = 0.78           # 1-4 原子对（拓扑距离 3）阈值
    include_h_contacts: bool = False
    max_clashes: int = 6                 # 超过则 warn
    max_severe_clashes: int = 0          # 超过则硬性 reject

    # -- 平面性 ------------------------------------------------------------
    aromatic_ring_rmsd_max: float = 0.12     # Å，芳香环平面性
    plane_tolerance: float = 0.25            # Å，整分子平面性统计用
    junction_dihedral_max: float = 75.0      # 芳环-芳环连接二面角上限（度）

    # -- 可合成性 ----------------------------------------------------------
    max_sascore: float = 6.5             # SAscore 超过则 warn/reject
    reject_sascore: float = 8.5          # 超过则硬性 reject
    max_undefined_stereo: int = 0        # 超过则 warn
    max_small_rings: int = 0             # 3/4 元环数量上限
    use_pains: bool = True
    use_brenk: bool = True

    # -- 评分 --------------------------------------------------------------
    weights: dict[str, float] = field(
        default_factory=lambda: {
            "validity": 0.30,
            "steric": 0.25,
            "planarity": 0.20,
            "synth": 0.25,
        }
    )
    pass_score: float = 0.62
    warn_score: float = 0.45

    # -- 局部松弛（可选，评估阶段执行） -------------------------------------
    relax: bool = False
    relax_max_iters: int = 300
    relax_radius: float = 6.0            # 距成键原子该半径外的原子固定


# --------------------------------------------------------------------------- #
# 核心与组合
# --------------------------------------------------------------------------- #
@dataclass
class CoreSpec:
    """核心定义：1 个片段，或 2 个片段按给定位点先拼成核心。

    units:      片段库中的 fragment_id 列表（1 或 2 个）
    joins:      当 units 为 2 个时：[(unit0 的 site 序号, unit1 的 site 序号)]
    join_bond_type: 两片段 core 的连接键级：
                0 = 按两个位点 H 数自动（1H+1H→单键；2H+2H→双键）；
                1 / 2 = 强制单键/双键（与 H 数规则不符会报错）。
    open_sites: 核心拼好后用于左右臂延伸的剩余位点序号（按片段内 site 列表顺序）；
                None 表示自动取前两个；顺序为 [L, R]。
    """

    core_id: str = "core"
    units: list[str] = field(default_factory=list)
    joins: list[tuple[int, int]] = field(default_factory=list)
    join_bond_type: int = 0
    open_sites: list[int] | None = None


@dataclass
class XtbFilterConfig:
    """每步拼接后的 xTB 优化 + 连接位点二面角过滤（可选，代价很高）。

    对每次成功 splice 的中间分子运行外部 ``xtb --opt --gfn <GFN>``（用户要求默认 GFN1），
    读取优化后几何，计算新键连接位点的二面角；超过阈值则丢弃该分支、继续尝试其他片段。
    默认关闭；启用时必须存在可用的 xTB 可执行文件。
    """

    enabled: bool = False
    xtb_bin: str = "xtb"             # xTB 可执行文件（PATH 或绝对路径）
    gfn: str = "1"                   # GFN 版本：0/1/2；"ff" = GFN-FF（--gfnff）
    max_dihedral_deg: float = 60.0   # 连接位点二面角阈值（度）
    timeout_sec: float = 600.0       # 单次 xTB 优化超时
    require_xtb: bool = True         # 启用时 xTB 不可用 → 运行前直接报错


@dataclass
class FfFilterConfig:
    """每步拼接后的力场优化 + 连接位点二面角过滤（可选，xTB 的快速替代）。

    对每次 splice 后的分子运行 MMFF94/UFF 最小化，读取优化后几何计算新键
    二面角；超过阈值则丢弃当前候选片段 job。默认关闭。与 xtb_filter 互斥。
    """

    enabled: bool = False
    ff: str = "MMFF"                 # MMFF | UFF
    max_dihedral_deg: float = 60.0   # 连接位点二面角阈值（度）
    max_iters: int = 500             # 力场最小化迭代上限


@dataclass
class AssemblyConfig:
    """逐层组合配置。"""

    core: CoreSpec = field(default_factory=CoreSpec)
    layers: int = 2                      # 每个臂延伸的片段层数 n（总片段数 = core + 2n）
    fragment_ids: list[str] | None = None   # 参与组合的片段；None = 库中全部
    min_inner_sites: int = 2             # 内层片段至少需要的潜在位点数量
    allow_terminal_monotopic: bool = True   # 最外层允许只有 1 个位点的片段
    growth_site_strategy: str = "farthest"  # farthest(拓扑最远) | first | all
    max_products: int | None = None      # 最终产物数量上限（达到即停止）
    max_states_per_layer: int | None = None  # 每层中间态上限（防爆炸）
    dedupe_against_db: bool = True       # 最终产物与 DB 已有分子去重
    symmetric: bool = False               # 对称组合模式：core 对称位点 + 两臂相同 fragment/对称位点
    verify_3d_c2: bool = False            # 额外验证近似三维 C2 空间旋转对称（graph 对称通过后）
    c2_3d_tolerance: float = 0.5          # 三维 C2 检查的 RMSD 阈值（Å）
    assess_intermediates: bool = False   # 是否评估中间态（默认只评估最终产物）
    store_rejected: bool = False         # 是否把 reject 产物也写入 DB
    store_intermediates: bool = True     # 必须为 True（回放/追溯依赖中间态入库）
    n_workers: int = 0                   # 0 = 自动（min(8, cpu)）
    chunk_size: int = 64                 # 每批并行任务 chunk
    run_id: str = ""                     # 空 = 自动生成
    assess: AssessConfig = field(default_factory=AssessConfig)
    splice: SpliceConfig = field(default_factory=SpliceConfig)
    xtb_filter: XtbFilterConfig = field(default_factory=XtbFilterConfig)
    ff_filter: FfFilterConfig = field(default_factory=FfFilterConfig)
    # auto_core 专用的 core join 过滤器；run_assembly 用它过滤 core，
    # xtb_filter/ff_filter 只用于后续层 splice。
    core_xtb_filter: XtbFilterConfig = field(default_factory=XtbFilterConfig)
    core_ff_filter: FfFilterConfig = field(default_factory=FfFilterConfig)


# --------------------------------------------------------------------------- #
# 片段 3D 获取 / 优化（CSV 流水线）
# --------------------------------------------------------------------------- #
@dataclass
class PrepConfig:
    """片段从 SMILES 获取 3D 构象的两阶段优化配置。

    阶段：ETKDG 3D 嵌入 -> 力场优化（MMFF94s/UFF）-> xTB 半经验优化（可选）。
    ``method="auto"`` 时：检测到 xTB 可执行文件就用 xTB，否则只做力场优化。
    """

    method: str = "auto"            # auto | ff | xtb | none
    ff: str = "MMFF"                # MMFF | UFF
    ff_max_iters: int = 500
    seed: int = 0xF00D              # ETKDG 随机种子（同 SMILES 可复现）
    xtb_bin: str = "xtb"            # xTB 可执行文件名/绝对路径
    xtb_gfn: str = "2"              # xTB GFN 版本：0/1/2；"ff" = GFN-FF（--gfnff）
    xtb_extra_args: tuple[str, ...] = ()   # 追加给 xtb 的参数，如 ("--alpb","water")
    xtb_timeout_sec: float = 900.0
    require_xtb: bool = False       # True 时 xTB 不可用/失败 → 该片段 FAILED；False 则回退力场
    n_workers: int = 0              # 0 = 自动（min(4, cpu)）


@dataclass
class IngestConfig:
    """CSV 片段提供流水线配置（状态机：接收→校验→去重→3D→入库）。"""

    smiles_col: str = "smiles"
    name_col: str = "name"
    id_col: str = ""                # 可选：自定义 fragment_id 列
    site_elements: tuple[str, ...] = ("C",)   # 结合位点元素（默认仅碳）
    include_methyl: bool = False    # 甲基(CH3)是否作为结合位点（默认否）
    allow_unsaturated_2h_as_1h: bool = True   # =CH2 是否作为 1H 单键位点（默认开启）
    limit: int | None = None        # 只处理前 N 行（调试）
    dry_run: bool = False           # 只跑流水线、不写 fragments 表
    overwrite: bool = False         # 重复片段是否用本次 3D 覆盖已有记录
    report_json: str = ""           # 处理报告输出路径（JSON）
    prep: PrepConfig = field(default_factory=PrepConfig)


def prep_config_from_dict(data: dict[str, Any] | None) -> PrepConfig:
    cfg = PrepConfig()
    for k, v in _filter_fields(PrepConfig, data or {}).items():
        if k == "xtb_extra_args" and isinstance(v, (list, tuple)):
            cfg.xtb_extra_args = tuple(str(x) for x in v)
        else:
            setattr(cfg, k, v)
    return cfg


def ingest_config_from_dict(data: dict[str, Any]) -> IngestConfig:
    cfg = IngestConfig()
    for k in ("smiles_col", "name_col", "id_col", "limit", "dry_run", "overwrite", "report_json"):
        if k in data:
            setattr(cfg, k, data[k])
    cfg.prep = prep_config_from_dict(data.get("prep"))
    return cfg


# --------------------------------------------------------------------------- #
# JSON 读写
# --------------------------------------------------------------------------- #
def _filter_fields(cls: Any, data: dict[str, Any]) -> dict[str, Any]:
    names = set(cls.__dataclass_fields__)  # type: ignore[attr-defined]
    return {k: v for k, v in data.items() if k in names}


def assess_config_from_dict(data: dict[str, Any] | None) -> AssessConfig:
    cfg = AssessConfig()
    for k, v in _filter_fields(AssessConfig, data or {}).items():
        if k == "weights" and isinstance(v, dict):
            cfg.weights = {str(a): float(b) for a, b in v.items()}
        else:
            setattr(cfg, k, v)
    return cfg


def splice_config_from_dict(data: dict[str, Any] | None) -> SpliceConfig:
    cfg = SpliceConfig()
    for k, v in _filter_fields(SpliceConfig, data or {}).items():
        setattr(cfg, k, v)
    return cfg


def core_spec_from_dict(data: dict[str, Any] | None) -> CoreSpec:
    data = data or {}
    cfg = CoreSpec(
        core_id=str(data.get("core_id", "core")),
        units=[str(x) for x in data.get("units", [])],
        joins=[tuple(int(y) for y in j) for j in data.get("joins", [])],  # type: ignore[misc]
        join_bond_type=int(data.get("join_bond_type", 0) or 0),
        open_sites=(
            [int(x) for x in data["open_sites"]]
            if data.get("open_sites") is not None
            else None
        ),
    )
    return cfg


def xtb_filter_config_from_dict(data: dict[str, Any] | None) -> XtbFilterConfig:
    cfg = XtbFilterConfig()
    for k, v in _filter_fields(XtbFilterConfig, data or {}).items():
        setattr(cfg, k, v)
    return cfg


def ff_filter_config_from_dict(data: dict[str, Any] | None) -> FfFilterConfig:
    cfg = FfFilterConfig()
    for k, v in _filter_fields(FfFilterConfig, data or {}).items():
        setattr(cfg, k, v)
    return cfg


def assembly_config_from_dict(data: dict[str, Any]) -> AssemblyConfig:
    cfg = AssemblyConfig()
    for k in ("layers", "min_inner_sites", "allow_terminal_monotopic",
              "growth_site_strategy", "max_products",
              "max_states_per_layer", "dedupe_against_db", "assess_intermediates", "symmetric",
              "store_rejected", "store_intermediates", "n_workers", "chunk_size",
              "run_id", "fragment_ids", "verify_3d_c2", "c2_3d_tolerance"):
        if k in data:
            setattr(cfg, k, data[k])
    cfg.core = core_spec_from_dict(data.get("core"))
    cfg.assess = assess_config_from_dict(data.get("assess"))
    cfg.splice = splice_config_from_dict(data.get("splice"))
    cfg.xtb_filter = xtb_filter_config_from_dict(data.get("xtb_filter"))
    cfg.ff_filter = ff_filter_config_from_dict(data.get("ff_filter"))
    cfg.core_xtb_filter = xtb_filter_config_from_dict(data.get("core_xtb_filter"))
    cfg.core_ff_filter = ff_filter_config_from_dict(data.get("core_ff_filter"))
    if cfg.fragment_ids is not None:
        cfg.fragment_ids = [str(x) for x in cfg.fragment_ids]
    return cfg


def load_assembly_config(path: str | Path) -> AssemblyConfig:
    with open(path, "r", encoding="utf-8") as fh:
        return assembly_config_from_dict(json.load(fh))


def config_to_dict(cfg: AssemblyConfig) -> dict[str, Any]:
    return asdict(cfg)
