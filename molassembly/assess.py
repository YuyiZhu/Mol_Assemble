"""分子结构评估模块（owner: assess-engineer）。

本模块实现 :func:`assess_molecule` / :func:`assess_molblock`，按
``docs/INTERFACES.md`` 第 4 节契约对「两分子按 X–H 位点 3D 拼接」得到的
产物（或任意有机小分子）做结构与可合成性体检，输出 :class:`AssessmentResult`。

评估内容
--------
1. **化学有效性**：拷贝后重新 sanitize、``Chem.DetectChemistryProblems`` 价态检查、
   连通性（单分子）、元素白名单、自由基 / 形式电荷。
2. **位阻**：重原子（可选含 H）非键接触比 ``d / (r_i + r_j)``，排除拓扑距离 ≤ 2；
   拓扑距离 3（1–4 对）使用更宽松的 ``config.vdw_scale_14`` 阈值；
   统计 ``n_clashes`` / ``n_severe_clashes`` / ``min_contact_ratio``。
3. **平面性**：芳香环 / 稠合芳环系最佳拟合平面的 RMSD 与最大偏差；
   当 ``junction_atoms`` 两端都是芳环原子时计算两环平面二面角
   ``junction_dihedral``（0–90°）；整分子平面性只作为 metric。
4. **成键几何**：新键键长、junction 原子处键角相对理想杂化角（sp=180°、
   sp2=120°、sp3=109.47°）的最大偏差。
5. **可合成性**：RDKit Contrib ``SA_Score``（不可用时跳过该项）、PAINS / Brenk
   过滤器、小环（3/4 元环）计数、未定义手性中心、新键类型与元素组合、
   ``context`` 中的层数 / 片段数复杂度。
6. **可选局部松弛**：``config.relax=True`` 且有 ``junction_atoms`` 时，用 MMFF
   （无参数退 UFF）固定距 junction 原子超过 ``config.relax_radius`` 的原子做局部
   最小化，返回松弛后的 molblock 与前后能量 / clash 指标。失败不抛异常。

评分与状态
----------
``scores`` 恒含 ``validity`` / ``steric`` / ``planarity`` / ``synth`` / ``total``，
均落在 ``[0, 1]``；``total`` 按 ``config.weights`` 归一化加权。
状态规则（契约 §4）：

* 有 ``hard_failures`` → ``reject``；
* ``total >= config.pass_score`` 且 ``flags`` 中不含 major flag → ``pass``；
* 其余 → ``warn``。

``config.warn_score`` 当前仅记录在 ``details["thresholds"]`` 中，不参与状态判定
（契约规定的状态只有上述三档）。

工程约定
--------
* 纯函数：入参 ``mol`` 只读（内部先 ``Chem.Mol(mol)`` 深拷贝），无 print，
  无随机性；模块导入时一次性初始化 sascorer / FilterCatalog 缓存（worker 安全）。
* 所有数值为 JSON 可序列化 Python 原生类型（numpy 标量显式转换）。
* 输入非法（``mol is None``、无 conformer、sanitize 抛错等）返回
  ``status="reject"``、``valid=False`` 的完整结果，不抛异常。
* 性能目标：常规有机小分子（< 120 原子）单次评估 < 30 ms（不含 relax），
  relax 开启 < 150 ms。
"""

from __future__ import annotations

import math
import os
import sys
from typing import Any, Sequence

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, Lipinski, rdMolDescriptors
from rdkit.Chem import FilterCatalog as _FilterCatalog

from .config import AssessConfig
from .models import AssessmentResult, Status

__all__ = ["assess_molecule", "assess_molblock"]


# --------------------------------------------------------------------------- #
# 常量
# --------------------------------------------------------------------------- #
_SCORE_COMPONENT_KEYS: tuple[str, ...] = ("validity", "steric", "planarity", "synth")

#: 契约 §4 建议的 vdW 半径表（单位 Å）；缺失元素回退 1.80。
_VDW_RADII: dict[str, float] = {
    "H": 1.20,
    "C": 1.70,
    "N": 1.55,
    "O": 1.52,
    "S": 1.80,
    "F": 1.47,
    "Cl": 1.75,
    "Br": 1.85,
    "I": 1.98,
    "P": 1.80,
    "B": 1.92,
    "Si": 2.10,
}
_DEFAULT_VDW_RADIUS = 1.80

#: 拓扑距离 ≤ 该值的原子对不算非键接触。
_MAX_EXCLUDED_TOPO_DISTANCE = 2

#: junction 原子键角相对理想杂化角的最大允许偏差（度）。契约未提供配置字段，
#: 使用内部常量；超过则打 ``JUNCTION_ANGLE`` flag（major，会使状态降为 warn）。
_JUNCTION_ANGLE_MAX_DEV_DEG = 35.0

#: 会使 ``pass`` 降级为 ``warn`` 的「重大质量 flag」。``STERIC_CLASH`` /
#: ``SMALL_RING`` / ``UNDEFINED_STEREO`` 属于提示性 flag，不阻断 pass。
_MAJOR_FLAGS: frozenset[str] = frozenset(
    {
        "NONPLANAR_AROMATIC",
        "JUNCTION_TWIST",
        "JUNCTION_ANGLE",
        "HIGH_SA",
        "PAINS",
        "BRENK",
        "MULTIPLE_FRAGMENTS",
    }
)

#: SA_Score 低于该值视为「容易合成」，不扣 synth 分。
_SA_SCORE_EASY = 3.0

#: 新键元素组合中优先信任的（C–C / C–N / C–O / C–S 单键最佳）。
_PREFERRED_JUNCTION_PAIRS: frozenset[str] = frozenset(
    {"C-C", "C-N", "C-O", "C-S", "N-C", "O-C", "S-C"}
)

#: details 中过滤命中 / 环平面等列表的最大记录条数（避免结果膨胀）。
_MAX_DETAIL_ITEMS = 12

#: 未定义手性中心、小环等提示性 flag 的默认扣分系数。
_STERIC_SEVERE_WEIGHT = 0.70
_STERIC_CLASH_WEIGHT = 0.30
_PLANARITY_RING_WEIGHT = 0.75
_PLANARITY_JUNCTION_WEIGHT = 0.25

#: 一次性初始化的 RDKit 资源（模块导入时建立，之后只读使用）。
_SASCORER: Any = None
_FILTER_CATALOGS: dict[str, Any] = {}


# --------------------------------------------------------------------------- #
# 模块级一次性资源初始化
# --------------------------------------------------------------------------- #
def _init_rdkit_resources() -> None:
    """初始化 SA_Score 与 PAINS / Brenk FilterCatalog 并预热（幂等、只读缓存）。

    * ``sascorer`` 位于 ``RDConfig.RDContribDir/SA_Score``，需要临时注入 ``sys.path``；
      其首次 ``calculateScore`` 有约 0.2 s 的惰性初始化开销，这里预热一次，
      保证单分子评估稳定在毫秒级。
    * FilterCatalog 构建约 25 ms，同样缓存复用。
    * 任一资源不可用时置空，对应指标跳过而不影响其余评估（契约要求）。
    """
    global _SASCORER
    if _SASCORER is None:  # False 表示初始化失败，不再重试
        try:
            from rdkit.Chem import RDConfig

            contrib_dir = os.path.join(RDConfig.RDContribDir, "SA_Score")
            if os.path.isdir(contrib_dir) and contrib_dir not in sys.path:
                sys.path.insert(0, contrib_dir)
            import sascorer  # type: ignore[import-not-found]

            sascorer.calculateScore(Chem.MolFromSmiles("CC"))  # 预热惰性初始化
            _SASCORER = sascorer
        except Exception:  # pragma: no cover - 环境缺 SA_Score 时的兜底
            _SASCORER = False

    if not _FILTER_CATALOGS:
        try:
            for name in ("PAINS", "BRENK"):
                params = _FilterCatalog.FilterCatalogParams()
                params.AddCatalog(getattr(params.FilterCatalogs, name))
                catalog = _FilterCatalog.FilterCatalog(params)
                catalog.GetMatches(Chem.MolFromSmiles("CC"))  # 预热匹配器
                _FILTER_CATALOGS[name] = catalog
        except Exception:  # pragma: no cover - 环境缺 FilterCatalog 时的兜底
            _FILTER_CATALOGS.clear()


try:  # 资源初始化失败不应影响模块导入
    _init_rdkit_resources()
except Exception:  # pragma: no cover
    pass


# --------------------------------------------------------------------------- #
# 公共接口
# --------------------------------------------------------------------------- #
def assess_molecule(
    mol: Chem.Mol,
    config: AssessConfig | None = None,
    *,
    junction_atoms: Sequence[int] = (),
    molblock: str | None = None,
    context: dict | None = None,
) -> AssessmentResult:
    """评估单个分子（已 sanitize、含 3D conformer，可能含显式 H）。

    参数
    ----
    mol:
        RDKit ``Chem.Mol``；函数内部先深拷贝，**不修改入参**。
    config:
        评估配置，``None`` 时使用 :class:`AssessConfig` 默认值。
    junction_atoms:
        本次新成键的两个原子在 ``mol`` 内的 0-based 索引（可多于 2 个，取前两个）。
        用于成键几何指标、芳环连接二面角与可选局部松弛；为空则跳过。
    molblock:
        可选 molblock；当 ``mol`` 不可用（``None``）或无 conformer 时作为坐标来源兜底。
    context:
        可选装配上下文 ``{"layer": int, "n_fragments": int, "bond_type": int}``，
        用于可合成性复杂度评分；缺失时按默认（layer=0, n_fragments=1, bond_type=1）。

    返回
    ----
    :class:`AssessmentResult`：``scores`` / ``metrics`` / ``flags`` / ``hard_failures``
    等字段按契约 §4 填充；非法输入返回 reject 结果而不抛异常。
    """
    cfg = config if config is not None else AssessConfig()
    junction = _normalise_junction_atoms(junction_atoms)
    result = _new_result()

    try:
        _run_assessment(mol, cfg, junction, molblock, context, result)
    except Exception as exc:  # pragma: no cover - 极端兜底，正常流程不应触发
        _add_hard_failure(result, "ASSESS_ERROR")
        result.details["error"] = f"{type(exc).__name__}: {exc}"

    return _finalize(result, cfg)


def assess_molblock(
    molblock: str,
    config: AssessConfig | None = None,
    *,
    junction_atoms: Sequence[int] = (),
    context: dict | None = None,
) -> AssessmentResult:
    """解析 V2000 molblock 后评估（等价于先 ``MolFromMolBlock`` 再 :func:`assess_molecule`）。

    解析失败时返回 ``status="reject"``、``valid=False`` 的完整结果，不抛异常。
    """
    cfg = config if config is not None else AssessConfig()
    mol: Chem.Mol | None = None
    if isinstance(molblock, str) and molblock.strip():
        try:
            mol = Chem.MolFromMolBlock(molblock, sanitize=False, removeHs=False)
        except Exception:
            mol = None
    if mol is None:
        result = _new_result()
        _add_hard_failure(result, "INVALID_INPUT")
        result.details["molblock_error"] = "empty_or_unparseable"
        return _finalize(result, cfg)
    return assess_molecule(
        mol,
        cfg,
        junction_atoms=junction_atoms,
        molblock=molblock,
        context=context,
    )


# --------------------------------------------------------------------------- #
# 顶层流程
# --------------------------------------------------------------------------- #
def _normalise_junction_atoms(junction_atoms: Sequence[int]) -> tuple[int, ...]:
    """把 junction_atoms 转成确定性的 int 元组；非法输入静默丢弃。"""
    if not junction_atoms:
        return ()
    try:
        return tuple(int(x) for x in junction_atoms)
    except (TypeError, ValueError):
        return ()


def _run_assessment(
    mol: Any,
    cfg: AssessConfig,
    junction: tuple[int, ...],
    molblock: str | None,
    context: dict | None,
    result: AssessmentResult,
) -> None:
    """评估主流程：填充 ``result`` 的 metrics / flags / hard_failures / scores。"""
    work = _resolve_molecule(mol, molblock, result)
    if work is None:
        return

    _apply_basic_metrics(work, result)
    sanitized = _check_chemistry(work, result)
    if not sanitized:
        # sanitize 失败时环信息可能未初始化，尽量补齐以便统计小环/芳环。
        try:
            Chem.GetSymmSSSR(work)
        except Exception:
            pass
    _check_atoms(work, cfg, result)
    _check_connectivity(work, result)
    _apply_molecular_metrics(work, result)

    junction_info: dict[str, Any] = {
        "valid": False,
        "applicable": False,
        "bonded": False,
        "bond_type": 1.0,
    }
    if work.GetNumConformers() > 0:
        coords = _coordinates(work)
        result.details["is_3d"] = bool(work.GetConformer().Is3D())
        _apply_steric_metrics(work, cfg, result)
        _apply_ring_planarity_metrics(work, cfg, result)
        _apply_whole_plane_metrics(work, cfg, result)
        junction_info = _analyse_junction(work, cfg, junction, coords, result)
        if cfg.relax and junction_info.get("valid"):
            _apply_relax(work, cfg, junction, junction_info, result)
    else:
        _add_hard_failure(result, "NO_CONFORMER")

    synth_score = _apply_synth_metrics(work, cfg, junction_info, context, result)

    validity_score = 0.0 if result.hard_failures else 1.0
    result.scores.update(
        {
            "validity": validity_score,
            "steric": _steric_score(cfg, result.metrics),
            "planarity": _planarity_score(cfg, result.metrics, junction_info),
            "synth": synth_score,
        }
    )


# --------------------------------------------------------------------------- #
# 结果对象 / 通用小工具
# --------------------------------------------------------------------------- #
def _new_result() -> AssessmentResult:
    """构造初始 AssessmentResult（reject 兜底状态 + 全量默认 metrics）。"""
    return AssessmentResult(
        status=Status.REJECT.value,
        valid=False,
        hard_failures=[],
        flags=[],
        scores={key: 0.0 for key in (*_SCORE_COMPONENT_KEYS, "total")},
        metrics=_empty_metrics(),
        details={},
        relaxed_molblock=None,
    )


def _empty_metrics() -> dict[str, Any]:
    """契约 §4 要求的最小 metrics 集合的默认值。"""
    return {
        "n_atoms": 0,
        "n_heavy_atoms": 0,
        "mw": 0.0,
        "min_contact_ratio": 1.0,
        "n_clashes": 0,
        "n_severe_clashes": 0,
        "ring_max_rmsd": 0.0,
        "ring_max_dev": 0.0,
        "plane_rmsd": 0.0,
        "plane_fraction": 1.0,
        "junction_dihedral": 0.0,
        "sascore": 0.0,
        "n_pains": 0,
        "n_brenk": 0,
        "n_undefined_stereo": 0,
        "n_small_rings": 0,
        "n_aromatic_rings": 0,
        "rotatable_bonds": 0,
        "fsp3": 0.0,
    }


def _add_hard_failure(result: AssessmentResult, name: str) -> None:
    """追加稳定的大写硬性失败枚举（去重、保序）。"""
    tag = str(name).strip().upper()
    if tag and tag not in result.hard_failures:
        result.hard_failures.append(tag)


def _add_flag(result: AssessmentResult, name: str) -> None:
    """追加稳定的大写提示 flag（去重、保序）。"""
    tag = str(name).strip().upper()
    if tag and tag not in result.flags:
        result.flags.append(tag)


def _clamp01(value: float) -> float:
    """把数值裁剪到 [0, 1]；非有限值按 0 处理。"""
    try:
        number = float(value)
    except (TypeError, ValueError):
        return 0.0
    if not math.isfinite(number):
        return 0.0
    return 0.0 if number < 0.0 else (1.0 if number > 1.0 else number)


def _finite_float(value: Any, default: float = 0.0) -> float:
    """尽力转 float，非有限值返回 default。"""
    try:
        number = float(value)
    except (TypeError, ValueError):
        return default
    return number if math.isfinite(number) else default


def _json_number(value: Any) -> int | float:
    """把任意数值转成 JSON 可序列化的 int / float。"""
    try:
        if isinstance(value, bool):
            return int(value)
        if isinstance(value, (int, np.integer)):
            return int(value)
        number = float(value)
    except (TypeError, ValueError):
        return 0.0
    return number if math.isfinite(number) else 0.0


def _rounded(value: float, digits: int = 6) -> float:
    """数值统一四舍五入，保证跨平台输出稳定。"""
    return round(_clamp01(value), digits)


# --------------------------------------------------------------------------- #
# 输入解析
# --------------------------------------------------------------------------- #
def _parse_molblock(text: str | None, result: AssessmentResult) -> Chem.Mol | None:
    """解析 molblock（保留显式 H、不 sanitize），失败时记录原因并返回 None。"""
    if not isinstance(text, str) or not text.strip():
        result.details["molblock_error"] = "empty"
        return None
    try:
        parsed = Chem.MolFromMolBlock(text, sanitize=False, removeHs=False)
    except Exception as exc:
        result.details["molblock_error"] = f"{type(exc).__name__}: {exc}"
        return None
    if parsed is None:
        result.details["molblock_error"] = "parse_failed"
        return None
    result.details["molblock_atoms"] = int(parsed.GetNumAtoms())
    result.details["molblock_conformers"] = int(parsed.GetNumConformers())
    return parsed


def _resolve_molecule(
    mol: Any,
    molblock: str | None,
    result: AssessmentResult,
) -> Chem.Mol | None:
    """确定评估用的分子对象：优先入参 ``mol`` 的深拷贝，必要时用 molblock 兜底。"""
    mol_usable = isinstance(mol, Chem.Mol)
    if not mol_usable:
        if molblock is not None:
            parsed = _parse_molblock(molblock, result)
            if parsed is not None:
                result.details["used_molblock"] = True
                return Chem.Mol(parsed)
        _add_hard_failure(result, "INVALID_INPUT")
        result.details["invalid_input"] = f"mol 类型为 {type(mol).__name__}，预期 rdkit.Chem.Mol"
        return None

    work = Chem.Mol(mol)  # 防御性深拷贝：后续 sanitize / 松弛均不触碰入参
    if (
        work.GetNumConformers() == 0
        and molblock is not None
        and isinstance(molblock, str)
    ):
        parsed = _parse_molblock(molblock, result)
        if parsed is not None and parsed.GetNumConformers() > 0:
            result.details["used_molblock_conformer"] = True
            work = Chem.Mol(parsed)
    return work


# --------------------------------------------------------------------------- #
# 基础指标 / 化学有效性
# --------------------------------------------------------------------------- #
def _apply_basic_metrics(work: Chem.Mol, result: AssessmentResult) -> None:
    """原子数、重原子数、分子量、精确质量、分子式等基础 metrics。"""
    n_atoms = int(work.GetNumAtoms())
    n_heavy = int(sum(1 for atom in work.GetAtoms() if atom.GetAtomicNum() > 1))
    result.metrics["n_atoms"] = n_atoms
    result.metrics["n_heavy_atoms"] = n_heavy

    try:
        result.metrics["mw"] = _finite_float(Descriptors.MolWt(work))
    except Exception:
        result.metrics["mw"] = 0.0
    try:
        result.details["exact_mass"] = _finite_float(Descriptors.ExactMolWt(work))
    except Exception:
        result.details["exact_mass"] = 0.0
    try:
        result.details["formula"] = str(rdMolDescriptors.CalcMolFormula(work))
    except Exception:
        result.details["formula"] = ""


def _check_chemistry(work: Chem.Mol, result: AssessmentResult) -> bool:
    """价态问题检测 + 重新 sanitize；返回 sanitize 是否成功。

    * ``Chem.DetectChemistryProblems`` 命中 → 硬性失败 ``INVALID_VALENCE`` /
      ``SANITIZE_FAILED``；
    * ``Chem.SanitizeMol`` 抛错 → 硬性失败 ``SANITIZE_FAILED``。
    """
    problems: list[Any] = []
    try:
        problems = list(Chem.DetectChemistryProblems(work))
    except Exception:
        problems = []
    if problems:
        messages: list[str] = []
        for problem in problems[: _MAX_DETAIL_ITEMS]:
            try:
                messages.append(f"{problem.GetType()}: {problem.Message()}")
            except Exception:
                messages.append(str(problem))
        result.details["chemistry_problems"] = messages
        _add_hard_failure(result, "INVALID_VALENCE")
        _add_hard_failure(result, "SANITIZE_FAILED")

    try:
        Chem.SanitizeMol(work)
        result.details["sanitized"] = True
        return True
    except Exception as exc:
        result.details["sanitized"] = False
        result.details["sanitize_error"] = f"{type(exc).__name__}: {exc}"
        _add_hard_failure(result, "SANITIZE_FAILED")
        return False


def _check_atoms(work: Chem.Mol, cfg: AssessConfig, result: AssessmentResult) -> None:
    """元素白名单、自由基、形式电荷检查。"""
    allowed = {str(element) for element in cfg.allowed_elements}
    forbidden: set[str] = set()
    radical_atoms: list[int] = []
    charged_atoms: dict[int, int] = {}
    for atom in work.GetAtoms():
        symbol = str(atom.GetSymbol())
        if symbol not in allowed:
            forbidden.add(symbol)
        if int(atom.GetNumRadicalElectrons()) > 0:
            radical_atoms.append(int(atom.GetIdx()))
        charge = int(atom.GetFormalCharge())
        if charge != 0:
            charged_atoms[int(atom.GetIdx())] = charge

    if forbidden:
        _add_hard_failure(result, "FORBIDDEN_ELEMENT")
        result.details["forbidden_elements"] = sorted(forbidden)
    if radical_atoms and not cfg.allow_radicals:
        _add_hard_failure(result, "RADICAL")

    total_charge = int(sum(charged_atoms.values()))
    charge_is_bad = False
    if charged_atoms:
        if not cfg.allow_charges:
            charge_is_bad = True
        else:
            max_abs_charge = int(cfg.max_abs_charge)
            charge_is_bad = abs(total_charge) > max_abs_charge or any(
                abs(charge) > max_abs_charge for charge in charged_atoms.values()
            )
    if charge_is_bad:
        _add_hard_failure(result, "CHARGE")

    result.details["n_radicals"] = len(radical_atoms)
    result.details["formal_charge"] = total_charge
    result.details["n_charged_atoms"] = len(charged_atoms)
    # 明细列表仅在存在问题时记录，避免正常产物 assessment_json 膨胀。
    if radical_atoms:
        result.details["radical_atoms"] = radical_atoms[: _MAX_DETAIL_ITEMS]
    if charged_atoms:
        result.details["charged_atoms"] = [
            {"atom": atom_idx, "charge": charge}
            for atom_idx, charge in sorted(charged_atoms.items())[: _MAX_DETAIL_ITEMS]
        ]


def _check_connectivity(work: Chem.Mol, result: AssessmentResult) -> None:
    """连通性检查：拼接产物必须是单一连通分量。"""
    try:
        fragments = Chem.GetMolFrags(work, asMols=False, sanitizeFrags=False)
        n_components = len(fragments)
    except Exception:
        n_components = 1
    result.details["n_components"] = int(n_components)
    if n_components > 1:
        _add_hard_failure(result, "DISCONNECTED")
        _add_flag(result, "MULTIPLE_FRAGMENTS")


# --------------------------------------------------------------------------- #
# 分子拓扑指标（环 / 手性 / 描述符）
# --------------------------------------------------------------------------- #
def _apply_molecular_metrics(work: Chem.Mol, result: AssessmentResult) -> None:
    """环计数、未定义手性中心、可旋转键、fsp3 等拓扑指标。"""
    rings = _collect_rings(work)
    aromatic_rings = _aromatic_rings(work, rings)
    result.metrics["n_small_rings"] = int(
        sum(1 for ring in rings if len(ring) in (3, 4))
    )
    result.metrics["n_aromatic_rings"] = int(len(aromatic_rings))
    result.details["n_rings"] = int(len(rings))
    result.details["ring_sizes"] = [int(len(ring)) for ring in rings[: _MAX_DETAIL_ITEMS]]
    if int(work.GetNumAtoms()) == 0:
        # 空分子：后续 RDKit 描述符调用会触发无意义告警，直接跳过。
        return

    try:
        centers = Chem.FindMolChiralCenters(
            work, includeUnassigned=True, useLegacyImplementation=False
        )
    except Exception:
        centers = []
    undefined = [(int(idx), str(tag)) for idx, tag in centers if str(tag) == "?"]
    result.metrics["n_undefined_stereo"] = int(len(undefined))
    if undefined:
        result.details["stereo_centers"] = [
            {"atom": idx, "tag": tag} for idx, tag in undefined[: _MAX_DETAIL_ITEMS]
        ]

    try:
        result.metrics["rotatable_bonds"] = int(Lipinski.NumRotatableBonds(work))
    except Exception:
        result.metrics["rotatable_bonds"] = 0
    try:
        result.metrics["fsp3"] = _clamp01(rdMolDescriptors.CalcFractionCSP3(work))
    except Exception:
        result.metrics["fsp3"] = 0.0


def _collect_rings(work: Chem.Mol) -> list[list[int]]:
    """读取环信息并返回原子索引列表；失败时返回空列表。"""
    rings: list[list[int]] = []
    try:
        ring_info = work.GetRingInfo()
        for ring in ring_info.AtomRings():
            indices = [int(idx) for idx in ring]
            if len(indices) >= 3:
                rings.append(indices)
    except Exception:
        return []
    return rings


def _aromatic_rings(work: Chem.Mol, rings: list[list[int]]) -> list[list[int]]:
    """筛出所有原子均标记为芳香性的环。"""
    aromatic: list[list[int]] = []
    for ring in rings:
        try:
            if all(work.GetAtomWithIdx(int(idx)).GetIsAromatic() for idx in ring):
                aromatic.append(list(ring))
        except Exception:
            continue
    return aromatic


def _fused_ring_systems(rings: list[list[int]]) -> list[list[int]]:
    """按共享原子把环聚成稠合环系，返回按最小原子索引排序的原子列表。"""
    if not rings:
        return []
    parent = list(range(len(rings)))

    def find(node: int) -> int:
        while parent[node] != node:
            parent[node] = parent[parent[node]]
            node = parent[node]
        return node

    def union(left: int, right: int) -> None:
        root_left, root_right = find(left), find(right)
        if root_left != root_right:
            parent[root_right] = root_left

    atom_owner: dict[int, int] = {}
    for ring_index, ring in enumerate(rings):
        for atom_idx in ring:
            if atom_idx in atom_owner:
                union(ring_index, atom_owner[atom_idx])
            else:
                atom_owner[atom_idx] = ring_index

    groups: dict[int, set[int]] = {}
    for ring_index, ring in enumerate(rings):
        groups.setdefault(find(ring_index), set()).update(int(idx) for idx in ring)
    systems = [sorted(atoms) for atoms in groups.values()]
    systems.sort(key=lambda atoms: atoms[0] if atoms else -1)
    return systems


# --------------------------------------------------------------------------- #
# 几何工具
# --------------------------------------------------------------------------- #
def _coordinates(mol: Chem.Mol) -> np.ndarray:
    """返回 (n_atoms, 3) float64 坐标数组（取第一个 conformer）。"""
    n_atoms = mol.GetNumAtoms()
    coords = np.zeros((n_atoms, 3), dtype=np.float64)
    if n_atoms == 0:
        return coords
    conformer = mol.GetConformer()
    for atom_idx in range(n_atoms):
        point = conformer.GetAtomPosition(atom_idx)
        coords[atom_idx, 0] = float(point.x)
        coords[atom_idx, 1] = float(point.y)
        coords[atom_idx, 2] = float(point.z)
    return coords


def _fit_plane(points: np.ndarray) -> tuple[float, float, np.ndarray]:
    """最佳拟合平面：返回 (RMSD, 最大绝对偏差, 单位法向量)。

    点数不足 3 时返回零平面统计与 (0, 0, 1) 法向量。
    """
    if points.shape[0] < 3:
        return 0.0, 0.0, np.array([0.0, 0.0, 1.0], dtype=np.float64)
    centered = points - points.mean(axis=0, keepdims=True)
    try:
        _, _, vt = np.linalg.svd(centered, full_matrices=False)
        normal = vt[2]
    except np.linalg.LinAlgError:  # pragma: no cover - 极端数值退化
        return 0.0, 0.0, np.array([0.0, 0.0, 1.0], dtype=np.float64)
    norm = float(np.linalg.norm(normal))
    if norm <= 1e-12:  # pragma: no cover
        normal = np.array([0.0, 0.0, 1.0], dtype=np.float64)
    else:
        normal = normal / norm
    deviations = np.abs(centered @ normal)
    rmsd = float(np.sqrt(float(np.mean(deviations * deviations))))
    return rmsd, float(np.max(deviations)), normal


# --------------------------------------------------------------------------- #
# 位阻（非键接触）
# --------------------------------------------------------------------------- #
def _vdw_radius(symbol: str) -> float:
    """按元素符号取 vdW 半径，缺失元素回退 1.80 Å。"""
    return _VDW_RADII.get(str(symbol), _DEFAULT_VDW_RADIUS)


def _selected_contact_atoms(work: Chem.Mol, cfg: AssessConfig) -> list[int]:
    """参与非键接触统计的原子：默认仅重原子，``include_h_contacts`` 时含 H。"""
    if cfg.include_h_contacts:
        return list(range(int(work.GetNumAtoms())))
    return [
        int(atom.GetIdx()) for atom in work.GetAtoms() if atom.GetAtomicNum() > 1
    ]


def _topo_distance_matrix(work: Chem.Mol, selected: list[int]) -> np.ndarray:
    """计算所选原子两两之间的受限拓扑距离矩阵（只记录 1/2/3，其余记 0=更远）。"""
    size = len(selected)
    topo = np.zeros((size, size), dtype=np.int64)
    if size < 2:
        return topo
    index_of = {atom_idx: pos for pos, atom_idx in enumerate(selected)}
    adjacency = [
        [int(neighbor.GetIdx()) for neighbor in work.GetAtomWithIdx(idx).GetNeighbors()]
        for idx in range(work.GetNumAtoms())
    ]
    for start_pos, start_atom in enumerate(selected):
        visited: dict[int, int] = {start_atom: 0}
        frontier = [start_atom]
        for depth in (1, 2, 3):
            next_frontier: list[int] = []
            for current in frontier:
                for neighbor in adjacency[current]:
                    if neighbor in visited:
                        continue
                    visited[neighbor] = depth
                    target_pos = index_of.get(neighbor)
                    if target_pos is not None:
                        topo[start_pos, target_pos] = depth
                    next_frontier.append(neighbor)
            frontier = next_frontier
    topo = np.maximum(topo, topo.T)
    return topo


def _contact_analysis(work: Chem.Mol, cfg: AssessConfig) -> dict[str, int | float]:
    """非键接触统计。

    排除拓扑距离 ≤ 2 的原子对；拓扑距离 3（1–4 对）使用 ``cfg.vdw_scale_14``
    作为 clash 阈值（更宽松），严重阈值统一用 ``cfg.vdw_scale_severe``。

    返回 ``n_clashes`` / ``n_severe_clashes`` / ``n_contact_pairs`` /
    ``min_contact_ratio``。
    """
    output: dict[str, int | float] = {
        "n_clashes": 0,
        "n_severe_clashes": 0,
        "n_contact_pairs": 0,
        "min_contact_ratio": 1.0,
    }
    selected = _selected_contact_atoms(work, cfg)
    size = len(selected)
    if size < 2 or work.GetNumConformers() == 0:
        return output

    coords = _coordinates(work)
    positions = coords[np.asarray(selected, dtype=np.int64)]
    deltas = positions[:, None, :] - positions[None, :, :]
    distances = np.sqrt(np.einsum("ijk,ijk->ij", deltas, deltas))
    radii = np.asarray(
        [_vdw_radius(work.GetAtomWithIdx(int(idx)).GetSymbol()) for idx in selected],
        dtype=np.float64,
    )
    radius_sums = radii[:, None] + radii[None, :]
    ratios = np.divide(
        distances,
        radius_sums,
        out=np.full_like(distances, np.inf),
        where=radius_sums > 0.0,
    )
    topo = _topo_distance_matrix(work, selected)

    upper = np.triu_indices(size, 1)
    pair_ratios = ratios[upper]
    pair_topo = topo[upper]
    # 只保留拓扑距离 > 2 的原子对；0 表示拓扑距离 > 3 或不可达。
    valid = (pair_topo == 0) | (pair_topo > _MAX_EXCLUDED_TOPO_DISTANCE)
    if not bool(np.any(valid)):
        return output

    clash_threshold = np.where(pair_topo == 3, cfg.vdw_scale_14, cfg.vdw_scale_clash)
    n_clashes = int(np.count_nonzero(valid & (pair_ratios < clash_threshold)))
    n_severe = int(np.count_nonzero(valid & (pair_ratios < cfg.vdw_scale_severe)))
    min_ratio = float(np.min(pair_ratios[valid]))
    if not math.isfinite(min_ratio):  # pragma: no cover - 半径全为零的极端配置
        min_ratio = 1.0

    output["n_clashes"] = n_clashes
    output["n_severe_clashes"] = n_severe
    output["n_contact_pairs"] = int(np.count_nonzero(valid))
    output["min_contact_ratio"] = min_ratio
    return output


def _apply_steric_metrics(
    work: Chem.Mol, cfg: AssessConfig, result: AssessmentResult
) -> None:
    """位阻统计写入 metrics / flags / hard_failures。"""
    stats = _contact_analysis(work, cfg)
    result.metrics.update(stats)
    result.details["contact_stats"] = {
        "include_h_contacts": bool(cfg.include_h_contacts),
        "vdw_scale_clash": float(cfg.vdw_scale_clash),
        "vdw_scale_severe": float(cfg.vdw_scale_severe),
        "vdw_scale_14": float(cfg.vdw_scale_14),
    }
    n_clashes = int(stats["n_clashes"])
    n_severe = int(stats["n_severe_clashes"])
    if n_clashes > int(cfg.max_clashes):
        _add_flag(result, "STERIC_CLASH")
    if n_severe > int(cfg.max_severe_clashes):
        _add_hard_failure(result, "SEVERE_CLASH")


# --------------------------------------------------------------------------- #
# 平面性
# --------------------------------------------------------------------------- #
def _apply_ring_planarity_metrics(
    work: Chem.Mol, cfg: AssessConfig, result: AssessmentResult
) -> None:
    """芳香环 / 稠合芳环系最佳拟合平面 RMSD 与最大偏差，并打 NONPLANAR_AROMATIC。

    为了控制 ``AssessmentResult.details`` 的 JSON 体积（每个产物都会入库），
    逐环明细仅在检测到非平面芳香环（需要人工排查）时记录，且最多记 3 条；
    正常产物的平面性信息由 metrics 的 ``ring_max_rmsd`` / ``ring_max_dev`` 承载。
    """
    rings = _collect_rings(work)
    aromatic_rings = _aromatic_rings(work, rings)
    if not aromatic_rings:
        return
    coords = _coordinates(work)

    ring_measurements: list[tuple[float, float, list[int]]] = []
    max_rmsd = 0.0
    max_dev = 0.0
    for ring in aromatic_rings:
        order = sorted(int(idx) for idx in ring)
        rmsd, dev, _ = _fit_plane(coords[np.asarray(order, dtype=np.int64)])
        max_rmsd = max(max_rmsd, rmsd)
        max_dev = max(max_dev, dev)
        ring_measurements.append((rmsd, dev, order))

    # 稠合芳环系（≥2 个环）单独拟合平面；单环体系与逐环结果重复，不再记录。
    system_measurements: list[tuple[float, float, int, int]] = []
    for atoms in _fused_ring_systems(aromatic_rings):
        order = sorted(int(idx) for idx in atoms)
        ring_count = sum(
            1 for ring in aromatic_rings if all(int(idx) in order for idx in ring)
        )
        rmsd, dev, _ = _fit_plane(coords[np.asarray(order, dtype=np.int64)])
        max_rmsd = max(max_rmsd, rmsd)
        max_dev = max(max_dev, dev)
        if ring_count > 1:
            system_measurements.append((rmsd, dev, len(order), ring_count))

    result.metrics["ring_max_rmsd"] = _finite_float(max_rmsd)
    result.metrics["ring_max_dev"] = _finite_float(max_dev)
    if max_rmsd > float(cfg.aromatic_ring_rmsd_max):
        _add_flag(result, "NONPLANAR_AROMATIC")
        ring_measurements.sort(key=lambda item: (-item[0], item[2]))
        result.details["ring_planes"] = [
            {"ring": order, "rmsd": _finite_float(rmsd), "max_dev": _finite_float(dev)}
            for rmsd, dev, order in ring_measurements[:3]
        ]
        if system_measurements:
            system_measurements.sort(key=lambda item: (-item[0], item[2]))
            result.details["aromatic_system_planes"] = [
                {
                    "n_atoms": n_atoms,
                    "n_rings": n_rings,
                    "rmsd": _finite_float(rmsd),
                    "max_dev": _finite_float(dev),
                }
                for rmsd, dev, n_atoms, n_rings in system_measurements[:3]
            ]


def _apply_whole_plane_metrics(
    work: Chem.Mol, cfg: AssessConfig, result: AssessmentResult
) -> None:
    """整分子平面性 metric（只报告，不参与 reject / 评分）。"""
    heavy_atoms = [
        int(atom.GetIdx()) for atom in work.GetAtoms() if atom.GetAtomicNum() > 1
    ]
    if len(heavy_atoms) < 3:
        result.metrics["plane_rmsd"] = 0.0
        result.metrics["plane_fraction"] = 1.0
        return
    coords = _coordinates(work)
    points = coords[np.asarray(heavy_atoms, dtype=np.int64)]
    rmsd, _, normal = _fit_plane(points)
    centered = points - points.mean(axis=0, keepdims=True)
    deviations = np.abs(centered @ normal)
    fraction = float(np.mean(deviations <= float(cfg.plane_tolerance)))
    result.metrics["plane_rmsd"] = _finite_float(rmsd)
    result.metrics["plane_fraction"] = _clamp01(fraction)


def _planarity_score(
    cfg: AssessConfig, metrics: dict[str, Any], junction_info: dict[str, Any]
) -> float:
    """平面性评分：芳香环平面性（主）+ junction 芳环二面角（次）。"""
    n_aromatic_rings = int(metrics.get("n_aromatic_rings", 0) or 0)
    ring_rmsd = _finite_float(metrics.get("ring_max_rmsd", 0.0))
    threshold = float(cfg.aromatic_ring_rmsd_max)
    if n_aromatic_rings <= 0:
        ring_component = 1.0
    elif threshold <= 0.0:
        ring_component = 1.0 if ring_rmsd <= 0.0 else 0.0
    elif ring_rmsd <= threshold:
        ring_component = 1.0
    else:
        ring_component = _clamp01(threshold / ring_rmsd)

    junction_component = 1.0
    if bool(junction_info.get("applicable")):
        dihedral = _finite_float(metrics.get("junction_dihedral", 0.0))
        max_dihedral = float(cfg.junction_dihedral_max)
        if dihedral > max_dihedral:
            span = max(90.0 - max_dihedral, 1e-6)
            junction_component = _clamp01((90.0 - dihedral) / span)

    return _clamp01(
        _PLANARITY_RING_WEIGHT * ring_component
        + _PLANARITY_JUNCTION_WEIGHT * junction_component
    )


# --------------------------------------------------------------------------- #
# junction 几何（键长 / 键角 / 二面角）
# --------------------------------------------------------------------------- #
def _ideal_bond_angle(atom: Chem.Atom) -> float:
    """按杂化类型给出理想键角（度）：sp=180，sp2=120，sp3=109.47，其余 120。"""
    try:
        hybridization = atom.GetHybridization()
    except Exception:  # pragma: no cover
        return 120.0
    if hybridization == Chem.HybridizationType.SP:
        return 180.0
    if hybridization == Chem.HybridizationType.SP2:
        return 120.0
    if hybridization == Chem.HybridizationType.SP3:
        return 109.47
    return 120.0


def _junction_angle_deviation(
    work: Chem.Mol, coords: np.ndarray, center: int, other: int
) -> float | None:
    """junction 原子处新键与各重原子邻居之间键角相对理想值的最大偏差（度）。

    无重原子邻居时返回 ``None``。
    """
    try:
        atom = work.GetAtomWithIdx(int(center))
    except Exception:  # pragma: no cover
        return None
    ideal = _ideal_bond_angle(atom)
    vector_new = coords[int(other)] - coords[int(center)]
    norm_new = float(np.linalg.norm(vector_new))
    if norm_new <= 1e-9:
        return None
    max_deviation: float | None = None
    for neighbor in atom.GetNeighbors():
        neighbor_idx = int(neighbor.GetIdx())
        if neighbor_idx == int(other) or neighbor.GetAtomicNum() == 1:
            continue
        vector_neighbor = coords[neighbor_idx] - coords[int(center)]
        norm_neighbor = float(np.linalg.norm(vector_neighbor))
        if norm_neighbor <= 1e-9:  # pragma: no cover
            continue
        cosine = float(np.dot(vector_new, vector_neighbor)) / (norm_new * norm_neighbor)
        cosine = max(-1.0, min(1.0, cosine))
        angle = math.degrees(math.acos(cosine))
        deviation = abs(angle - ideal)
        max_deviation = deviation if max_deviation is None else max(max_deviation, deviation)
    return max_deviation


def _largest_ring_containing(
    aromatic_rings: list[list[int]], atom_idx: int
) -> list[int] | None:
    """返回包含指定原子的最大芳香环（等大时取最小原子索引序，保证确定性）。"""
    candidates = [ring for ring in aromatic_rings if int(atom_idx) in ring]
    if not candidates:
        return None
    candidates.sort(key=lambda ring: (-len(ring), sorted(int(idx) for idx in ring)))
    return candidates[0]


def _junction_dihedral(
    work: Chem.Mol,
    coords: np.ndarray,
    aromatic_rings: list[list[int]],
    first: int,
    second: int,
) -> float | None:
    """两个 junction 原子所在芳环平面的二面角（0–90°）；非芳环场景返回 None。"""
    try:
        if not (
            work.GetAtomWithIdx(int(first)).GetIsAromatic()
            and work.GetAtomWithIdx(int(second)).GetIsAromatic()
        ):
            return None
    except Exception:  # pragma: no cover
        return None
    ring_first = _largest_ring_containing(aromatic_rings, int(first))
    ring_second = _largest_ring_containing(aromatic_rings, int(second))
    if ring_first is None or ring_second is None:
        return None
    if set(ring_first) == set(ring_second):
        return 0.0
    _, _, normal_first = _fit_plane(
        coords[np.asarray(sorted(int(idx) for idx in ring_first), dtype=np.int64)]
    )
    _, _, normal_second = _fit_plane(
        coords[np.asarray(sorted(int(idx) for idx in ring_second), dtype=np.int64)]
    )
    cosine = abs(float(np.dot(normal_first, normal_second)))
    cosine = max(0.0, min(1.0, cosine))
    return math.degrees(math.acos(cosine))


def _analyse_junction(
    work: Chem.Mol,
    cfg: AssessConfig,
    junction: tuple[int, ...],
    coords: np.ndarray,
    result: AssessmentResult,
) -> dict[str, Any]:
    """计算 junction 键长 / 键角偏差 / 芳环二面角，写入 metrics 与 flags。"""
    info: dict[str, Any] = {
        "valid": False,
        "applicable": False,
        "bonded": False,
        "bond_type": 1.0,
    }
    n_atoms = int(work.GetNumAtoms())
    if len(junction) < 2:
        return info
    first, second = int(junction[0]), int(junction[1])
    if (
        first == second
        or first < 0
        or second < 0
        or first >= n_atoms
        or second >= n_atoms
    ):
        result.details["junction_error"] = "junction_atoms 索引非法或重复"
        return info

    info["valid"] = True
    info["atoms"] = [first, second]
    bond = work.GetBondBetweenAtoms(first, second)
    if bond is not None:
        info["bonded"] = True
        info["bond_type"] = _finite_float(bond.GetBondTypeAsDouble(), 1.0)

    bond_length = float(np.linalg.norm(coords[first] - coords[second]))
    result.metrics["junction_bond_length"] = _finite_float(bond_length)
    info["bond_length"] = _finite_float(bond_length)

    deviations: list[dict[str, float]] = []
    angle_values: list[float] = []
    for center, other in ((first, second), (second, first)):
        deviation = _junction_angle_deviation(work, coords, center, other)
        if deviation is not None:
            angle_values.append(deviation)
            deviations.append(
                {
                    "atom": int(center),
                    "ideal_angle": _finite_float(_ideal_bond_angle(work.GetAtomWithIdx(center))),
                    "max_deviation": _finite_float(deviation),
                }
            )
    angle_max_dev = max(angle_values) if angle_values else 0.0
    result.metrics["junction_angle_max_dev"] = _finite_float(angle_max_dev)
    info["angle_deviations"] = deviations
    if angle_max_dev > _JUNCTION_ANGLE_MAX_DEV_DEG:
        _add_flag(result, "JUNCTION_ANGLE")

    aromatic_rings = _aromatic_rings(work, _collect_rings(work))
    dihedral = _junction_dihedral(work, coords, aromatic_rings, first, second)
    if dihedral is not None:
        info["applicable"] = True
        result.metrics["junction_dihedral"] = _finite_float(dihedral)
        info["dihedral"] = _finite_float(dihedral)
        if dihedral > float(cfg.junction_dihedral_max):
            _add_flag(result, "JUNCTION_TWIST")

    result.details["junction"] = info
    return info


# --------------------------------------------------------------------------- #
# 可选局部松弛
# --------------------------------------------------------------------------- #
def _apply_relax(
    work: Chem.Mol,
    cfg: AssessConfig,
    junction: tuple[int, ...],
    junction_info: dict[str, Any],
    result: AssessmentResult,
) -> None:
    """执行可选 MMFF/UFF 局部松弛，并把前后指标写入 metrics / relaxed_molblock。"""
    clashes_before = int(result.metrics.get("n_clashes", 0) or 0)
    molblock, info = _relax(work, cfg, junction)
    result.relaxed_molblock = molblock
    result.metrics["clashes_before"] = clashes_before
    result.metrics["clashes_after"] = int(info.get("n_clashes_after", clashes_before))
    result.metrics["relax_energy_before"] = _finite_float(
        info.get("energy_before", 0.0)
    )
    result.metrics["relax_energy_after"] = _finite_float(info.get("energy_after", 0.0))
    result.details["relax"] = {
        "kind": str(info.get("kind", "")),
        "n_fixed": int(info.get("n_fixed", 0) or 0),
        "n_moved": int(info.get("n_moved", 0) or 0),
        "max_iters": int(cfg.relax_max_iters),
        "relax_radius": float(cfg.relax_radius),
        "n_severe_clashes_after": int(info.get("n_severe_clashes_after", 0) or 0),
        "error": str(info.get("error", "") or ""),
    }
    if junction_info.get("bonded"):
        result.details["relax"]["junction"] = list(junction[:2])


def _relax(
    work: Chem.Mol, cfg: AssessConfig, junction: tuple[int, ...]
) -> tuple[str | None, dict[str, Any]]:
    """局部最小化：固定距 junction 原子 > relax_radius 的原子，MMFF 失败退 UFF。

    返回 ``(relaxed_molblock | None, 统计信息)``；任何失败都不抛异常。
    """
    info: dict[str, Any] = {
        "kind": "",
        "n_fixed": 0,
        "n_moved": 0,
        "energy_before": 0.0,
        "energy_after": 0.0,
        "n_clashes_after": 0,
        "n_severe_clashes_after": 0,
        "error": "",
    }
    try:
        clone = Chem.Mol(work)
    except Exception as exc:  # pragma: no cover
        info["error"] = f"{type(exc).__name__}: {exc}"
        return None, info
    if clone.GetNumConformers() == 0:  # pragma: no cover - 调用前已保证
        info["error"] = "no_conformer"
        return None, info

    coords_before = _coordinates(clone)
    try:
        first, second = int(junction[0]), int(junction[1])
        distances_first = np.linalg.norm(coords_before - coords_before[first], axis=1)
        distances_second = np.linalg.norm(coords_before - coords_before[second], axis=1)
        distances = np.minimum(distances_first, distances_second)
        fixed_atoms = [
            int(idx) for idx in np.where(distances > float(cfg.relax_radius))[0]
        ]
    except Exception as exc:  # pragma: no cover
        info["error"] = f"{type(exc).__name__}: {exc}"
        return None, info
    info["n_fixed"] = len(fixed_atoms)

    force_field = None
    kind = ""
    try:
        properties = AllChem.MMFFGetMoleculeProperties(clone)
        if properties is not None:
            force_field = AllChem.MMFFGetMoleculeForceField(clone, properties)
            kind = "MMFF"
    except Exception:
        force_field = None
    if force_field is None:
        try:
            force_field = AllChem.UFFGetMoleculeForceField(clone)
            kind = "UFF"
        except Exception:
            force_field = None
    if force_field is None:
        info["error"] = "no_force_field"
        return None, info
    info["kind"] = kind

    try:
        force_field.Initialize()
        for atom_idx in fixed_atoms:
            force_field.AddFixedPoint(int(atom_idx))
        info["energy_before"] = _finite_float(force_field.CalcEnergy())
        force_field.Minimize(maxIts=int(cfg.relax_max_iters))
        info["energy_after"] = _finite_float(force_field.CalcEnergy())
        coordinates_after = _coordinates(clone)
        moved = np.linalg.norm(coordinates_after - coords_before, axis=1)
        info["n_moved"] = int(np.count_nonzero(np.isfinite(moved) & (moved > 1e-3)))
        relaxed_molblock = Chem.MolToMolBlock(clone)
    except Exception as exc:
        info["error"] = f"{type(exc).__name__}: {exc}"
        return None, info

    try:
        after_stats = _contact_analysis(clone, cfg)
        info["n_clashes_after"] = int(after_stats["n_clashes"])
        info["n_severe_clashes_after"] = int(after_stats["n_severe_clashes"])
    except Exception:  # pragma: no cover - 松弛后统计失败不影响主结果
        pass
    return relaxed_molblock, info


# --------------------------------------------------------------------------- #
# 可合成性
# --------------------------------------------------------------------------- #
def _normalise_context(context: dict | None) -> dict[str, int]:
    """规范化 context：layer / n_fragments / bond_type，缺失或非法时取默认。"""
    output = {"layer": 0, "n_fragments": 1, "bond_type": 1}
    if not isinstance(context, dict):
        return output
    for key, default in (("layer", 0), ("n_fragments", 1), ("bond_type", 1)):
        if key not in context:
            continue
        try:
            value = int(context[key])
        except (TypeError, ValueError):
            output[key] = default
            continue
        if key == "n_fragments":
            output[key] = max(1, value)
        elif key == "layer":
            output[key] = max(0, value)
        else:
            output[key] = value if value > 0 else 1
    return output


def _filter_catalog_matches(
    name: str, mol: Chem.Mol | None
) -> tuple[int, list[str]]:
    """在缓存的 FilterCatalog 上匹配，返回 (命中数, 命中的描述列表)。"""
    if mol is None:
        return 0, []
    catalog = _FILTER_CATALOGS.get(name)
    if catalog is None:
        return 0, []
    try:
        matches = list(catalog.GetMatches(mol))
    except Exception:  # pragma: no cover
        return 0, []
    descriptions: list[str] = []
    for match in matches[: _MAX_DETAIL_ITEMS]:
        try:
            descriptions.append(str(match.GetDescription()))
        except Exception:  # pragma: no cover
            descriptions.append("?")
    return len(matches), descriptions


def _compute_sascore(mol: Chem.Mol | None) -> tuple[float, bool]:
    """计算 SA_Score；sascorer 不可用或计算失败时返回 (0.0, False)。

    注意：官方 SA_Score 模型基于「隐式氢」SMILES 分子构建，必须先用
    ``Chem.RemoveHs`` 去掉显式 H，否则分数会被系统性高估（苯 7.08 vs 1.00）。
    """
    if _SASCORER is None or _SASCORER is False or mol is None:
        return 0.0, False
    try:
        score = float(_SASCORER.calculateScore(mol))
    except Exception:  # pragma: no cover - 非标准元素等
        return 0.0, False
    if not math.isfinite(score):
        return 0.0, False
    return score, True


def _apply_synth_metrics(
    work: Chem.Mol,
    cfg: AssessConfig,
    junction_info: dict[str, Any],
    context: dict | None,
    result: AssessmentResult,
) -> float:
    """可合成性指标、flags 与 synth 评分。"""
    metrics = result.metrics
    context_data = _normalise_context(context)
    result.details["context"] = dict(context_data)

    heavy_view: Chem.Mol | None = None
    if int(work.GetNumAtoms()) > 0:
        try:
            heavy_view = Chem.RemoveHs(Chem.Mol(work))
        except Exception:
            heavy_view = None
        if heavy_view is not None and int(heavy_view.GetNumAtoms()) == 0:
            heavy_view = None  # 例如 [H][H]：无重原子，SA_Score 无意义

    # -- SA_Score -------------------------------------------------------
    sascore, sascore_available = _compute_sascore(heavy_view)
    metrics["sascore"] = _finite_float(sascore)
    result.details["sascore_available"] = bool(sascore_available)
    if sascore_available:
        if sascore > float(cfg.reject_sascore):
            _add_hard_failure(result, "HIGH_SA")
            _add_flag(result, "HIGH_SA")
        elif sascore > float(cfg.max_sascore):
            _add_flag(result, "HIGH_SA")

    # -- PAINS / Brenk --------------------------------------------------
    n_pains, pains_matches = (0, [])
    n_brenk, brenk_matches = (0, [])
    if bool(cfg.use_pains):
        n_pains, pains_matches = _filter_catalog_matches("PAINS", heavy_view)
    if bool(cfg.use_brenk):
        n_brenk, brenk_matches = _filter_catalog_matches("BRENK", heavy_view)
    metrics["n_pains"] = int(n_pains)
    metrics["n_brenk"] = int(n_brenk)
    result.details["filter_matches"] = {
        "PAINS": pains_matches,
        "BRENK": brenk_matches,
    }
    if n_pains > 0:
        _add_flag(result, "PAINS")
    if n_brenk > 0:
        _add_flag(result, "BRENK")

    # -- 小环 / 未定义手性 ----------------------------------------------
    n_small_rings = int(metrics.get("n_small_rings", 0) or 0)
    n_undefined_stereo = int(metrics.get("n_undefined_stereo", 0) or 0)
    if n_small_rings > int(cfg.max_small_rings):
        _add_flag(result, "SMALL_RING")
    if n_undefined_stereo > int(cfg.max_undefined_stereo):
        _add_flag(result, "UNDEFINED_STEREO")

    # -- 新键类型 / 元素组合 --------------------------------------------
    new_bond_type = int(context_data["bond_type"])
    if context_data["bond_type"] == 1 and junction_info.get("bonded"):
        new_bond_type = int(round(float(junction_info.get("bond_type", 1.0) or 1.0)))
    junction_pair = ""
    if junction_info.get("valid"):
        atoms = junction_info.get("atoms") or []
        if len(atoms) >= 2:
            try:
                symbols = sorted(
                    [
                        str(work.GetAtomWithIdx(int(atoms[0])).GetSymbol()),
                        str(work.GetAtomWithIdx(int(atoms[1])).GetSymbol()),
                    ]
                )
                junction_pair = f"{symbols[0]}-{symbols[1]}"
            except Exception:  # pragma: no cover
                junction_pair = ""
    result.details["junction_pair"] = junction_pair
    result.details["new_bond_type"] = int(new_bond_type)

    # -- synth 评分 ------------------------------------------------------
    synth_score = 1.0
    if sascore_available:
        if sascore > float(cfg.max_sascore):
            synth_score -= 0.35
        elif sascore > _SA_SCORE_EASY:
            span = max(float(cfg.max_sascore) - _SA_SCORE_EASY, 1e-6)
            synth_score -= 0.35 * _clamp01((sascore - _SA_SCORE_EASY) / span)
    synth_score -= min(0.40, 0.20 * n_pains)
    synth_score -= min(0.30, 0.15 * n_brenk)
    synth_score -= min(
        0.30, 0.10 * max(0, n_small_rings - int(cfg.max_small_rings))
    )
    synth_score -= min(
        0.20,
        0.05 * max(0, n_undefined_stereo - int(cfg.max_undefined_stereo)),
    )
    if new_bond_type != 1:
        synth_score -= 0.10 * min(2, abs(int(new_bond_type) - 1))
    if junction_pair and junction_pair not in _PREFERRED_JUNCTION_PAIRS:
        synth_score -= 0.05
    complexity = 0.03 * max(0, int(context_data["layer"]) - 1) + 0.02 * max(
        0, int(context_data["n_fragments"]) - 1
    )
    synth_score -= min(0.20, complexity)

    result.details["thresholds"] = {
        "pass_score": float(cfg.pass_score),
        "warn_score": float(cfg.warn_score),
        "max_sascore": float(cfg.max_sascore),
        "reject_sascore": float(cfg.reject_sascore),
        "max_clashes": int(cfg.max_clashes),
        "max_severe_clashes": int(cfg.max_severe_clashes),
        "junction_dihedral_max": float(cfg.junction_dihedral_max),
        "aromatic_ring_rmsd_max": float(cfg.aromatic_ring_rmsd_max),
    }
    return _clamp01(synth_score)


# --------------------------------------------------------------------------- #
# 评分汇总 / 状态判定
# --------------------------------------------------------------------------- #
def _steric_score(cfg: AssessConfig, metrics: dict[str, Any]) -> float:
    """位阻评分：严重 clash 权重 0.7、超额 moderate clash 权重 0.3。"""
    n_clashes = int(metrics.get("n_clashes", 0) or 0)
    n_severe = int(metrics.get("n_severe_clashes", 0) or 0)
    severe_limit = max(1, int(cfg.max_severe_clashes) + 1)
    severe_term = min(1.0, n_severe / severe_limit)
    clash_limit = max(1, int(cfg.max_clashes))
    excess = max(0, n_clashes - clash_limit)
    clash_term = min(1.0, excess / clash_limit)
    return _clamp01(
        1.0
        - _STERIC_SEVERE_WEIGHT * severe_term
        - _STERIC_CLASH_WEIGHT * clash_term
    )


def _finalize(result: AssessmentResult, cfg: AssessConfig) -> AssessmentResult:
    """补齐 metrics / 计算 total / 判定 status；保证 JSON 可序列化且确定性。"""
    result.valid = not bool(result.hard_failures)

    # 契约要求的最小 metrics 全部兜底，并统一成 JSON 安全的数值类型。
    for key, default in _empty_metrics().items():
        value = result.metrics.get(key, default)
        if isinstance(default, int):
            number = _json_number(value)
            result.metrics[key] = int(number)
        else:
            result.metrics[key] = _finite_float(value, float(default))
    for key in list(result.metrics.keys()):
        result.metrics[key] = _json_number(result.metrics[key])

    raw_scores = {
        "validity": 0.0 if result.hard_failures else 1.0,
        "steric": _steric_score(cfg, result.metrics),
        "planarity": _planarity_score(
            cfg, result.metrics, result.details.get("junction", {})
        ),
        "synth": _clamp01(_finite_float(result.scores.get("synth", 0.0))),
    }

    weights: dict[str, float] = {}
    configured = cfg.weights if isinstance(cfg.weights, dict) else {}
    for key in _SCORE_COMPONENT_KEYS:
        try:
            value = float(configured.get(key, 0.0))
        except (TypeError, ValueError):
            value = 0.0
        weights[key] = value if math.isfinite(value) and value > 0.0 else 0.0
    weight_sum = sum(weights.values())
    if weight_sum <= 0.0:
        weights = {key: 1.0 for key in _SCORE_COMPONENT_KEYS}
        weight_sum = float(len(_SCORE_COMPONENT_KEYS))
    total = sum(weights[key] * raw_scores[key] for key in _SCORE_COMPONENT_KEYS) / weight_sum

    result.scores = {
        key: _rounded(value) for key, value in raw_scores.items()
    }
    result.scores["total"] = _rounded(total)

    if result.hard_failures:
        result.status = Status.REJECT.value
    elif result.scores["total"] >= float(cfg.pass_score) and not (
        _MAJOR_FLAGS & set(result.flags)
    ):
        result.status = Status.PASS.value
    else:
        result.status = Status.WARN.value
    return result
