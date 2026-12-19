"""分子 3D 拼接核心（owner: Lead）。

在原 ``Molecule_Splicing_3D`` 的向量对齐拼接基础上，修复并增强：

1. **修复反向向量旋转 bug**：原实现两向量反向时直接返回 ``-I``（行列式 -1，是镜像变换），
   会把片段的手性/立体化学翻转。这里始终构造 det=+1 的刚体旋转（绕垂直轴转 π）。
2. **位点识别可配置**：通用 X–H 偶联位点（C/N/O/S，价态可行性校验、对称性去重）。
3. **新键轴二面角采样**：拼接后有 1 个绕新键轴的自由度，采样择优显著降低初始位阻。
4. **原子级映射**：返回合并原子 → 最终原子索引映射、被删 H 索引，供逐原子溯源。
"""

from __future__ import annotations

import logging
import math
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable, Sequence

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, rdMolDescriptors, rdMolTransforms

from .config import SiteConfig, SpliceConfig
from .models import JunctionInfo, SiteRef, SiteSpec

logger = logging.getLogger(__name__)

_PERIODIC_TABLE = Chem.GetPeriodicTable()

#: 常用元素的范德华半径（Å），缺失元素回退 1.80
VDW_RADII: dict[int, float] = {
    1: 1.20, 5: 1.92, 6: 1.70, 7: 1.55, 8: 1.52, 9: 1.47, 14: 2.10,
    15: 1.80, 16: 1.80, 17: 1.75, 35: 1.85, 53: 1.98,
}
DEFAULT_VDW = 1.80
_EPS = 1e-8


# --------------------------------------------------------------------------- #
# 数据类
# --------------------------------------------------------------------------- #
@dataclass
class SpliceResult:
    """一次拼接的结构化结果（含原子映射，供溯源/回放使用）。"""

    ok: bool = False
    mol: Chem.Mol | None = None
    smiles: str = ""
    inchi_key: str = ""
    molblock: str = ""
    formula: str = ""
    mw: float = 0.0
    exact_mass: float = 0.0
    n_atoms: int = 0
    n_heavy_atoms: int = 0
    junction: JunctionInfo | None = None
    #: 合并分子（parent + fragment）原子索引 -> 删 H 后最终原子索引
    merged_to_final: dict[int, int] = field(default_factory=dict)
    num_parent_atoms: int = 0
    num_fragment_atoms: int = 0
    #: 被删除的冗余 H 在合并分子中的索引
    deleted_merged: list[int] = field(default_factory=list)
    vector_angle: float = 180.0
    torsion_deg: float = 0.0
    error: str = ""

# --------------------------------------------------------------------------- #
# 基础工具
# --------------------------------------------------------------------------- #
def vdw_radius(atomic_num: int) -> float:
    return VDW_RADII.get(int(atomic_num), DEFAULT_VDW)


def has_3d_conformer(mol: Chem.Mol) -> bool:
    if mol is None or mol.GetNumConformers() == 0:
        return False
    try:
        return bool(mol.GetConformer().Is3D())
    except Exception:  # pragma: no cover - 防御
        return True


def load_mol(path: str | Path, *, sanitize: bool = True) -> Chem.Mol:
    """读取 .mol/.sdf/.pdb，保留显式 H 与 3D 坐标。"""
    path = Path(path)
    suffix = path.suffix.lower()
    mol: Chem.Mol | None
    if suffix == ".mol":
        mol = Chem.MolFromMolFile(str(path), removeHs=False, sanitize=sanitize)
    elif suffix in (".sdf", ".sd"):
        supplier = Chem.SDMolSupplier(str(path), removeHs=False, sanitize=sanitize)
        mol = next(iter(supplier), None)
    elif suffix == ".pdb":
        mol = Chem.MolFromPDBFile(str(path), removeHs=False, sanitize=sanitize)
    else:
        raise ValueError(f"仅支持 .mol/.sdf/.pdb，当前输入：{path.suffix}")
    if mol is None:
        raise ValueError(f"分子加载失败：{path}")
    if not has_3d_conformer(mol):
        raise ValueError(f"分子缺少 3D 构象：{path}")
    if sanitize:
        Chem.SanitizeMol(mol)
    return mol


def load_molblock(molblock: str, *, sanitize: bool = True) -> Chem.Mol:
    """从 V2000 molblock 加载分子（保留显式 H）。"""
    if not molblock:
        raise ValueError("空 molblock")
    mol = Chem.MolFromMolBlock(molblock, removeHs=False, sanitize=sanitize)
    if mol is None:
        raise ValueError("molblock 解析失败")
    if sanitize:
        Chem.SanitizeMol(mol)
    return mol


def mol_to_molblock(mol: Chem.Mol) -> str:
    return Chem.MolToMolBlock(mol, kekulize=True)


def ensure_3d(mol: Chem.Mol, *, seed: int = 0xF00D, optimize: bool = True) -> Chem.Mol:
    """保证分子含显式 H 且具备 3D 构象；2D 输入自动 ETKDG 嵌入。"""
    if mol.GetNumAtoms() == 0:
        raise ValueError("空分子")
    # AddHs 依赖隐式价态计算，先 sanitize（对已 sanitize 的分子无副作用）
    try:
        Chem.SanitizeMol(mol)
    except Exception:
        pass
    if not any(a.GetAtomicNum() == 1 for a in mol.GetAtoms()):
        mol = Chem.AddHs(mol)
    if not has_3d_conformer(mol):
        params = AllChem.ETKDGv3()
        params.randomSeed = int(seed) % (2**31 - 1)
        if AllChem.EmbedMolecule(mol, params) != 0:
            params.useRandomCoords = True
            if AllChem.EmbedMolecule(mol, params) != 0:
                raise ValueError("3D 构象生成失败")
    if optimize:
        try:
            if AllChem.MMFFHasAllMoleculeParams(mol):
                AllChem.MMFFOptimizeMolecule(mol, maxIters=500)
            else:
                AllChem.UFFOptimizeMolecule(mol, maxIters=500)
        except Exception:  # pragma: no cover - 某些元素无参数
            pass
    return mol


def mol_properties(mol: Chem.Mol) -> dict[str, object]:
    """SMILES / InChIKey / 分子式 / 质量等身份与描述符。"""
    mol_no_h: Chem.Mol | None
    try:
        mol_no_h = Chem.RemoveHs(mol)
    except Exception:
        mol_no_h = mol
    # 身份计算必须是"图/立体标签"决定，而不是 3D 坐标决定的：
    # InChI 会从 3D 坐标推断未显式指定的手性中心，导致同一结构因构象不同得到不同 InChIKey。
    # 因此计算身份前缀掉构象（SMILES 只依赖手性标签；InChI 只保留显式立体信息）。
    if mol_no_h is not None:
        mol_no_h = Chem.Mol(mol_no_h)
        if mol_no_h.GetNumConformers():
            mol_no_h.RemoveAllConformers()
        if any(atom.GetAtomMapNum() for atom in mol_no_h.GetAtoms()):
            for atom in mol_no_h.GetAtoms():
                atom.SetAtomMapNum(0)
    smiles = Chem.MolToSmiles(mol_no_h) if mol_no_h is not None else ""
    inchi_key = ""
    if mol_no_h is not None:
        try:
            inchi_key = Chem.MolToInchiKey(mol_no_h)
        except Exception:  # pragma: no cover - 极端结构
            inchi_key = ""
    try:
        formula = rdMolDescriptors.CalcMolFormula(mol)
    except Exception:  # pragma: no cover
        formula = ""
    return {
        "smiles": smiles,
        "inchi_key": inchi_key,
        "formula": formula,
        "mw": float(Descriptors.MolWt(mol)),
        "exact_mass": float(Descriptors.ExactMolWt(mol)),
        "n_atoms": int(mol.GetNumAtoms()),
        "n_heavy_atoms": int(sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() > 1)),
    }


# --------------------------------------------------------------------------- #
# 位点识别
# --------------------------------------------------------------------------- #
def _canonical_ranks(mol: Chem.Mol) -> list[int]:
    """原子对称性等价类（相同 rank 的原子化学环境等价）。"""
    try:
        return list(Chem.CanonicalRankAtoms(mol, breakTies=False))
    except Exception:  # pragma: no cover
        return [i for i in range(mol.GetNumAtoms())]


def element_symbol(atomic_num: int) -> str:
    return _PERIODIC_TABLE.GetElementSymbol(int(atomic_num))


def can_form_bond(atom: Chem.Atom, bond_order: int = 1) -> bool:
    """删除该原子上的一个显式 H 后，再形成一个 ``bond_order`` 键是否价态可行。"""
    atomic_num = atom.GetAtomicNum()
    try:
        valence_list = list(_PERIODIC_TABLE.GetValenceList(atomic_num))
    except Exception:  # pragma: no cover
        valence_list = []
    if not valence_list:
        return False
    allowed = max(valence_list)
    charge = atom.GetFormalCharge()
    if charge > 0:
        allowed += charge
    elif charge < 0:
        allowed += charge  # 减小允许价态
    explicit_val = int(atom.GetValence(Chem.ValenceType.EXPLICIT))
    new_valence = explicit_val - 1 + int(bond_order)
    return 0 < new_valence <= allowed


def _validate_site_ref(mol: Chem.Mol, ref: SiteRef, *, label: str = "site") -> None:
    n = mol.GetNumAtoms()
    if not (0 <= int(ref.atom_idx) < n) or not (0 <= int(ref.h_idx) < n):
        raise ValueError(f"{label} 索引越界：{ref}（分子共 {n} 原子）")
    heavy = mol.GetAtomWithIdx(int(ref.atom_idx))
    hydrogen = mol.GetAtomWithIdx(int(ref.h_idx))
    if heavy.GetAtomicNum() == 1:
        raise ValueError(f"{label} 的 atom_idx 是 H：{ref}")
    if hydrogen.GetAtomicNum() != 1:
        raise ValueError(f"{label} 的 h_idx 不是 H：{ref}")
    bond = mol.GetBondBetweenAtoms(int(ref.atom_idx), int(ref.h_idx))
    if bond is None:
        raise ValueError(f"{label} 两原子不成键：{ref}")
    if bond.GetBondType() != Chem.BondType.SINGLE:
        raise ValueError(f"{label} 不是单键 X–H：{ref}")


def _make_site_spec(mol: Chem.Mol, ref: SiteRef, ranks: Sequence[int], heavy_degree: int | None = None) -> SiteSpec:
    atom = mol.GetAtomWithIdx(int(ref.atom_idx))
    if heavy_degree is None:
        heavy_degree = sum(1 for nb in atom.GetNeighbors() if nb.GetAtomicNum() > 1)
    return SiteSpec(
        atom_idx=int(ref.atom_idx),
        h_idx=int(ref.h_idx),
        element=element_symbol(atom.GetAtomicNum()),
        heavy_degree=int(heavy_degree),
        aromatic=bool(atom.GetIsAromatic()),
        symmetry_rank=int(ranks[int(ref.atom_idx)]) if int(ref.atom_idx) < len(ranks) else -1,
        h_count=sum(1 for nb in atom.GetNeighbors() if nb.GetAtomicNum() == 1),
    )


def is_saturated_carbon(atom: Chem.Atom) -> bool:
    """碳原子在成键前是否为饱和 C（只连单键；含双/三/芳香键即不饱和）。"""
    if atom.GetAtomicNum() != 6:
        return False
    for bond in atom.GetBonds():
        if bond.GetBondType() in (Chem.BondType.DOUBLE, Chem.BondType.TRIPLE, Chem.BondType.AROMATIC):
            return False
    return True


def is_ethyl_ch2(atom: Chem.Atom) -> bool:
    """是否为乙基上的 CH2（R–CH2–CH3）：2H、饱和、两个重邻居且其中一个是端基 CH3。"""
    if atom.GetAtomicNum() != 6:
        return False
    heavy = [nb for nb in atom.GetNeighbors() if nb.GetAtomicNum() > 1]
    h_neighbors = [nb for nb in atom.GetNeighbors() if nb.GetAtomicNum() == 1]
    if len(heavy) != 2 or len(h_neighbors) != 2 or not is_saturated_carbon(atom):
        return False
    methyl_like = [
        nb for nb in heavy
        if nb.GetAtomicNum() == 6
        and sum(1 for x in nb.GetNeighbors() if x.GetAtomicNum() > 1) == 1
        and sum(1 for x in nb.GetNeighbors() if x.GetAtomicNum() == 1) == 3
    ]
    non_methyl = [nb for nb in heavy if nb not in methyl_like]
    return len(methyl_like) == 1 and len(non_methyl) == 1


def find_coupling_sites(
    mol: Chem.Mol,
    config: SiteConfig | None = None,
    *,
    explicit: Iterable[SiteRef | tuple[int, int]] | None = None,
) -> list[SiteSpec]:
    """识别片段上的可偶联 X–H 位点。

    Parameters
    ----------
    mol:
        RDKit 分子（建议显式 H + 3D）。
    config:
        位点规则；None 用默认。
    explicit:
        显式指定的位点列表 ``(atom_idx, h_idx)``；给定时跳过自动识别，
        但仍做成键/元素校验（便于用户在片段 JSON 中精确指定反应位点）。

    同一原子上有多个等价 H 时只保留一个代表位点（同原子只允许接一个片段）；
    对称等价原子通过 ``symmetry_rank`` 标记，可用于枚举去重。
    """
    cfg = config or SiteConfig()
    ranks = _canonical_ranks(mol)

    if explicit is not None:
        out: list[SiteSpec] = []
        seen_atoms: set[int] = set()
        for item in explicit:
            ref = item if isinstance(item, SiteRef) else SiteRef(int(item[0]), int(item[1]))
            _validate_site_ref(mol, ref, label="explicit site")
            atom = mol.GetAtomWithIdx(int(ref.atom_idx))
            out.append(_make_site_spec(mol, ref, ranks))
            seen_atoms.add(int(ref.atom_idx))
        out.sort(key=lambda s: (s.atom_idx, s.h_idx))
        return out

    allowed_elements = set(cfg.elements)
    out = []
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() == 1:
            continue
        symbol = element_symbol(atom.GetAtomicNum())
        if symbol not in allowed_elements:
            continue
        h_neighbors = [nb.GetIdx() for nb in atom.GetNeighbors() if nb.GetAtomicNum() == 1]
        if not h_neighbors:
            continue
        heavy_degree = sum(1 for nb in atom.GetNeighbors() if nb.GetAtomicNum() > 1)
        if heavy_degree < int(cfg.min_heavy_degree):
            continue
        if not cfg.include_aromatic and atom.GetIsAromatic():
            continue
        # 2H 饱和碳才能形成双键；不饱和 2H 碳（如 =CH2）不是有效双键位点。
        # 可选规则：把 =CH2 当作 1H 单键位点（删除一个 H，保留原有 C=C）。
        if symbol == "C" and len(h_neighbors) == 2 and not is_saturated_carbon(atom):
            if not cfg.allow_unsaturated_2h_as_1h:
                continue
            if not can_form_bond(atom, int(cfg.bond_order_for_site)):
                continue
            ref = SiteRef(atom.GetIdx(), min(h_neighbors))
            spec = _make_site_spec(mol, ref, ranks, heavy_degree=heavy_degree)
            spec.h_count = 1
            out.append(spec)
            if len(out) >= int(cfg.max_sites_per_fragment):
                break
            continue
        # 乙基上的 CH2（R–CH2–CH3）不作为结合位点
        if is_ethyl_ch2(atom):
            continue
        if not cfg.include_methyl and symbol == "C" and heavy_degree == 1 and len(h_neighbors) == 3:
            continue
        if not can_form_bond(atom, int(cfg.bond_order_for_site)):
            continue
        # 同一原子只保留一个代表 H（最低索引）
        ref = SiteRef(atom.GetIdx(), min(h_neighbors))
        out.append(_make_site_spec(mol, ref, ranks, heavy_degree=heavy_degree))
        if len(out) >= int(cfg.max_sites_per_fragment):
            logger.warning(
                "位点数量达到上限 %d，截断（分子 %d 原子）",
                cfg.max_sites_per_fragment,
                mol.GetNumAtoms(),
            )
            break
    out.sort(key=lambda s: (s.atom_idx, s.h_idx))
    return out


def unique_site_classes(sites: Sequence[SiteSpec]) -> list[SiteSpec]:
    """按对称性等价类去重，返回每类第一个代表位点。"""
    seen: set[int] = set()
    out: list[SiteSpec] = []
    for site in sites:
        if site.symmetry_rank in seen:
            continue
        seen.add(site.symmetry_rank)
        out.append(site)
    return out


def sites_after_attachment(
    sites: Sequence[SiteSpec],
    attach_atom: int,
) -> list[SiteSpec]:
    """片段接上一个新键后，仍可作为继续延伸的剩余位点。

    同一原子只允许接一个片段（该原子上其它 H 位点一并失效），保证组合是
    "一条链"而不是在同一原子上分支。
    """
    return [site for site in sites if site.atom_idx != int(attach_atom)]


def _atom_position(mol: Chem.Mol, idx: int) -> np.ndarray:
    return np.asarray(mol.GetConformer().GetAtomPosition(int(idx)), dtype=np.float64)


def choose_growth_site(
    fragment_mol: Chem.Mol,
    sites: Sequence[SiteSpec],
    attach_site: SiteSpec,
    strategy: str = "farthest",
) -> SiteSpec | None:
    """选择片段接上后用于继续延伸的下一代位点（确定性、与 3D 构象细节无关）。

    * ``first``：最小原子索引；
    * ``farthest``：**拓扑距离**（BFS 键数）最远的位点；并列时按对称序/原子索引确定性打破。
      （用拓扑距离而非 3D 距离，避免同一片段在不同构象/优化精度下把相近的
      邻/间/对位候选选乱，导致组合结果依赖构象细节、不可复现。）
    * ``all``：返回 None（由 :func:`growth_site_options` 枚举全部候选）。

    对刚性芳环而言，拓扑最远点天然对应"对位"，链更舒展，与原先的 3D 最远启发式一致。
    """
    if strategy == "all":
        return None
    remaining = sites_after_attachment(sites, attach_site.atom_idx)
    if not remaining:
        return None
    # 每个原子取一个代表位点（同一原子只接一个片段）
    by_atom: dict[int, SiteSpec] = {}
    for site in remaining:
        by_atom.setdefault(site.atom_idx, site)
    candidates = list(by_atom.values())
    if strategy == "first":
        return min(candidates, key=lambda s: (s.atom_idx, s.h_idx))
    try:
        topo = np.asarray(Chem.GetDistanceMatrix(fragment_mol), dtype=np.int32)
        attach_idx = int(attach_site.atom_idx)
    except Exception:  # pragma: no cover - 防御
        return min(candidates, key=lambda s: (s.atom_idx, s.h_idx))
    return min(
        candidates,
        key=lambda s: (
            -int(topo[attach_idx, s.atom_idx]),
            int(s.symmetry_rank),
            int(s.atom_idx),
            int(s.h_idx),
        ),
    )


def growth_site_options(
    fragment_mol: Chem.Mol,
    sites: Sequence[SiteSpec],
    attach_site: SiteSpec,
    strategy: str = "farthest",
) -> list[SiteSpec]:
    """返回全部可行的"下一代延伸位点"候选（用于 ``all`` 策略枚举分支）。

    注意：片段接上后其对称性被成键点破坏（如苯环上邻/间/对位不再等价），
    因此 ``all`` 策略不按孤立片段对称类去重，而是枚举所有不同原子上的位点；
    真正等价的产物会在去重阶段按 InChIKey 合并。
    """
    if strategy != "all":
        chosen = choose_growth_site(fragment_mol, sites, attach_site, strategy)
        return [] if chosen is None else [chosen]
    remaining = sites_after_attachment(sites, attach_site.atom_idx)
    by_atom: dict[int, SiteSpec] = {}
    for site in remaining:
        by_atom.setdefault(site.atom_idx, site)
    return sorted(by_atom.values(), key=lambda s: (s.atom_idx, s.h_idx))


def choose_core_open_sites(
    mol: Chem.Mol,
    sites: Sequence[SiteSpec],
    *,
    indices: Sequence[int] | None = None,
) -> list[SiteSpec]:
    """为核心选择左右臂的两个开放位点。

    ``indices`` 给定时按 ``sites`` 列表序号取（顺序即 [L, R]）；否则自动取
    第一个对称类代表 + 距其最远的另一个对称类代表（苯环即对位）。
    """
    if len(sites) < 2:
        raise ValueError(f"核心至少需要 2 个潜在位点，当前 {len(sites)} 个")
    if indices is not None:
        if len(indices) != 2:
            raise ValueError(f"core.open_sites 需要 2 个序号，当前 {list(indices)}")
        out = []
        for i in indices:
            if not (0 <= int(i) < len(sites)):
                raise ValueError(f"core.open_sites 序号越界：{i}（共 {len(sites)} 位点）")
            out.append(sites[int(i)])
        return out
    ordered = unique_site_classes(sorted(sites, key=lambda s: (s.atom_idx, s.h_idx)))
    if len(ordered) < 2:
        # 对称等价类只有一个但实际有多个位点（如苯环）：取原子索引最小 + 距其最远
        candidates = sorted(sites, key=lambda s: (s.atom_idx, s.h_idx))
        first = candidates[0]
        best = max(
            (s for s in candidates if s.atom_idx != first.atom_idx),
            key=lambda s: (
                float(np.linalg.norm(_atom_position(mol, s.atom_idx) - _atom_position(mol, first.atom_idx))),
                -s.atom_idx,
            ),
        )
        return [first, best]
    first = ordered[0]
    second = max(
        (s for s in ordered if s.atom_idx != first.atom_idx),
        key=lambda s: (
            float(np.linalg.norm(_atom_position(mol, s.atom_idx) - _atom_position(mol, first.atom_idx))),
            -s.atom_idx,
        ),
    )
    return [first, second]


# --------------------------------------------------------------------------- #
# 3D 旋转 / 变换
# --------------------------------------------------------------------------- #
def normalize(vec: np.ndarray) -> np.ndarray:
    norm = float(np.linalg.norm(vec))
    if norm < _EPS:
        raise ValueError("零向量")
    return np.asarray(vec, dtype=np.float64) / norm


def rotation_matrix(v_from: np.ndarray, v_to: np.ndarray) -> np.ndarray:
    """构造把单位向量 v_from 转到 v_to 的 **刚体旋转矩阵**（det=+1）。

    修复原原型对反向向量直接返回 ``-I``（镜像、det=-1）的 bug。
    """
    a = normalize(v_from)
    b = normalize(v_to)
    dot = float(np.clip(np.dot(a, b), -1.0, 1.0))
    if dot > 1.0 - 1e-12:
        return np.eye(3)
    if dot < -1.0 + 1e-12:
        # 反向平行：绕任意垂直轴旋转 π（始终是 proper rotation）
        axis = np.cross(a, np.array([1.0, 0.0, 0.0]))
        if float(np.linalg.norm(axis)) < 1e-6:
            axis = np.cross(a, np.array([0.0, 1.0, 0.0]))
        axis = normalize(axis)
        return _rotation_about_axis(axis, math.pi)
    cross = np.cross(a, b)
    axis = normalize(cross)
    angle = math.acos(dot)
    return _rotation_about_axis(axis, angle)


def _rotation_about_axis(axis: np.ndarray, angle: float) -> np.ndarray:
    """Rodrigues 旋转公式，``axis`` 需已归一化。"""
    k = np.asarray(axis, dtype=np.float64)
    k = k / np.linalg.norm(k)
    kx, ky, kz = k
    K = np.array([[0.0, -kz, ky], [kz, 0.0, -kx], [-ky, kx, 0.0]], dtype=np.float64)
    return np.eye(3) + math.sin(angle) * K + (1.0 - math.cos(angle)) * (K @ K)


def transform_coords(mol: Chem.Mol, R: np.ndarray, T: np.ndarray) -> None:
    """原位刚体变换：``coord' = R @ coord + T``（向量化）。"""
    conf = mol.GetConformer()
    pts = np.asarray(conf.GetPositions(), dtype=np.float64)
    conf.SetPositions(pts @ np.asarray(R, dtype=np.float64).T + np.asarray(T, dtype=np.float64))


def rotate_coords_about_axis(mol: Chem.Mol, point: np.ndarray, axis: np.ndarray, angle: float) -> None:
    """绕通过 ``point``、方向 ``axis`` 的直线旋转分子坐标。"""
    R = _rotation_about_axis(normalize(axis), float(angle))
    conf = mol.GetConformer()
    pts = np.asarray(conf.GetPositions(), dtype=np.float64)
    conf.SetPositions((pts - point) @ R.T + point)


def _best_torsion_angle(
    parent_mol: Chem.Mol,
    fragment_mol: Chem.Mol,
    xa_idx: int,
    xb_idx: int,
    *,
    samples: int,
) -> tuple[float, int, float]:
    """绕新键轴采样二面角，选择位阻最小（次选最近接触最大）的角度。

    向量化实现：一次性构造 S 个旋转矩阵并按样本分批计算 parent–fragment 距离矩阵，
    相比逐样本 Python 循环显著更快；对原子数较大的分子用 12 Å 局部预筛减少无效对。

    Returns
    -------
    (angle_rad, clash_count, min_contact_ratio)
    """
    if samples <= 1:
        return (0.0, -1, 0.0)
    samples = int(samples)
    parent_pts = np.asarray(parent_mol.GetConformer().GetPositions(), dtype=np.float64)
    frag_pts = np.asarray(fragment_mol.GetConformer().GetPositions(), dtype=np.float64)
    xa = parent_pts[xa_idx]
    xb = frag_pts[xb_idx]
    axis = normalize(xb - xa)

    # 拓扑距离（排除 1-2 / 1-3 近邻）
    try:
        da = np.asarray(Chem.GetDistanceMatrix(parent_mol), dtype=np.int32)
        db = np.asarray(Chem.GetDistanceMatrix(fragment_mol), dtype=np.int32)
        topo = (da[:, xa_idx][:, None] + db[xb_idx, :][None, :] + 1).astype(np.int32)
    except Exception:  # pragma: no cover
        topo = np.full((parent_pts.shape[0], frag_pts.shape[0]), 99, dtype=np.int32)
    valid = topo > 2

    parent_z = np.array([int(n.GetAtomicNum()) for n in parent_mol.GetAtoms()], dtype=np.int32)
    frag_z = np.array([int(n.GetAtomicNum()) for n in fragment_mol.GetAtoms()], dtype=np.int32)
    r_parent = np.array([vdw_radius(z) for z in parent_z], dtype=np.float64)
    r_frag = np.array([vdw_radius(z) for z in frag_z], dtype=np.float64)
    thresh = 0.8 * (r_parent[:, None] + r_frag[None, :])

    # 局部预筛：与成键原子距离过远的原子对不可能构成显著位阻
    p_sel = np.flatnonzero(np.linalg.norm(parent_pts - xa, axis=1) <= 12.0)
    f_sel = np.flatnonzero(np.linalg.norm(frag_pts - xb, axis=1) <= 12.0)
    if p_sel.size == 0:
        p_sel = np.arange(parent_pts.shape[0])
    if f_sel.size == 0:
        f_sel = np.arange(frag_pts.shape[0])
    p_pts = parent_pts[p_sel]
    valid_sel = valid[np.ix_(p_sel, f_sel)]
    thresh_sel = thresh[np.ix_(p_sel, f_sel)]
    rel = frag_pts[f_sel] - xb

    angles = (np.arange(samples, dtype=np.float64) * (2.0 * math.pi / samples))
    Rstack = np.stack([_rotation_about_axis(axis, float(a)) for a in angles])

    best: tuple[tuple[float, float, float], float, int, float] | None = None
    batch = max(1, int(2_000_000 // max(1, p_pts.shape[0] * rel.shape[0] * 3)))
    batch = min(batch, samples)
    for start in range(0, samples, batch):
        stop = min(start + batch, samples)
        Rs = Rstack[start:stop]
        rot = np.einsum("sij,nj->sni", Rs, rel) + xb          # (S, nF, 3)
        diff = p_pts[None, :, None, :] - rot[:, None, :, :]    # (S, nA, nF, 3)
        dist = np.sqrt(np.einsum("sijk,sijk->sij", diff, diff))
        ratio = dist / thresh_sel[None, :, :]
        mask = np.broadcast_to(valid_sel[None, :, :], ratio.shape)
        clash_count = np.sum(mask & (ratio < 1.0), axis=(1, 2))
        ratio_masked = np.where(mask, ratio, np.inf)
        min_ratio = ratio_masked.reshape(stop - start, -1).min(axis=1)
        for k in range(stop - start):
            key = (float(clash_count[k]), -float(min_ratio[k]), float(angles[start + k]))
            if best is None or key < best[0]:
                best = (key, float(angles[start + k]), int(clash_count[k]), float(min_ratio[k]))
    assert best is not None
    return (best[1], best[2], best[3])


def contact_metrics(mol: Chem.Mol, *, threshold_scale: float = 0.8) -> tuple[int, float]:
    """全分子非键接触指标：返回 (clash_count, min_contact_ratio)。

    与 ``_best_torsion_angle`` 使用同一阈值：distance < threshold_scale * (vdW_i + vdW_j)
    记为 clash；拓扑距离 <= 2 的原子对排除。
    """
    if mol is None or mol.GetNumConformers() == 0:
        return 0, 1.0
    conf = mol.GetConformer()
    positions = np.asarray(conf.GetPositions(), dtype=np.float64)
    atoms = list(mol.GetAtoms())
    radii = np.array([vdw_radius(a.GetAtomicNum()) for a in atoms], dtype=np.float64)
    n = len(atoms)
    try:
        topo = np.asarray(Chem.GetDistanceMatrix(mol), dtype=np.int32)
    except Exception:  # pragma: no cover
        return 0, 1.0
    clash = 0
    min_ratio = 1.0
    for i in range(n):
        for j in range(i + 1, n):
            if topo[i, j] <= 2:
                continue
            ratio = float(np.linalg.norm(positions[i] - positions[j])) / (float(radii[i] + radii[j]) or 1.0)
            if ratio < threshold_scale:
                clash += 1
            if ratio < min_ratio:
                min_ratio = ratio
    return clash, min_ratio


# --------------------------------------------------------------------------- #
# 拼接主函数
# --------------------------------------------------------------------------- #
def _junction_angles(mol: Chem.Mol, parent_atom: int, fragment_atom: int) -> tuple[float, float]:
    conf = mol.GetConformer()
    parent_angle = 0.0
    fragment_angle = 0.0
    try:
        p_nbrs = [nb.GetIdx() for nb in mol.GetAtomWithIdx(int(parent_atom)).GetNeighbors() if nb.GetIdx() != int(fragment_atom)]
        if p_nbrs:
            parent_angle = float(rdMolTransforms.GetAngleDeg(conf, p_nbrs[0], int(parent_atom), int(fragment_atom)))
        f_nbrs = [nb.GetIdx() for nb in mol.GetAtomWithIdx(int(fragment_atom)).GetNeighbors() if nb.GetIdx() != int(parent_atom)]
        if f_nbrs:
            fragment_angle = float(rdMolTransforms.GetAngleDeg(conf, f_nbrs[0], int(fragment_atom), int(parent_atom)))
    except Exception:  # pragma: no cover
        pass
    return parent_angle, fragment_angle


def _plane_normal(coords: np.ndarray) -> np.ndarray | None:
    """点集最佳拟合平面的单位法向量（SVD；点数<3 或退化返回 None）。"""
    pts = np.asarray(coords, dtype=np.float64)
    if pts.ndim != 2 or pts.shape[0] < 3:
        return None
    centroid = pts.mean(axis=0)
    try:
        _, singular, vh = np.linalg.svd(pts - centroid)
    except np.linalg.LinAlgError:  # pragma: no cover
        return None
    if len(singular) < 3 or float(singular[-1]) <= 1e-12:
        return None
    normal = vh[-1]
    norm = float(np.linalg.norm(normal))
    return normal / norm if norm > 1e-9 else None


def junction_dihedral(
    mol: Chem.Mol,
    parent_atom: int,
    fragment_atom: int,
) -> tuple[float | None, str]:
    """新键连接位点的二面角（0–90°）及定义。

    优先使用"两侧环平面法向夹角"（与结构评估中的 junction_dihedral 同口径，
    适用于芳香/环状砌块）；若任一侧不在环上，则退化为绕新键的四原子二面角
    （取两侧各一个重原子邻居，折叠到 0–90°）。无法计算时返回 ``(None, "unavailable")``。
    """
    try:
        ring_info = mol.GetRingInfo()
        rings = [list(map(int, ring)) for ring in ring_info.AtomRings()]

        def largest_ring(atom_idx: int) -> list[int] | None:
            candidates = [ring for ring in rings if int(atom_idx) in ring]
            if not candidates:
                return None
            candidates.sort(key=lambda ring: (-len(ring), sorted(ring)))
            return candidates[0]

        left_ring = largest_ring(int(parent_atom))
        right_ring = largest_ring(int(fragment_atom))
        if left_ring is not None and right_ring is not None:
            if set(left_ring) == set(right_ring):
                return 0.0, "ring_plane"
            conf = mol.GetConformer()
            left_pts = np.asarray([list(conf.GetAtomPosition(i)) for i in sorted(left_ring)], dtype=np.float64)
            right_pts = np.asarray([list(conf.GetAtomPosition(i)) for i in sorted(right_ring)], dtype=np.float64)
            n_left = _plane_normal(left_pts)
            n_right = _plane_normal(right_pts)
            if n_left is not None and n_right is not None:
                cosine = max(-1.0, min(1.0, abs(float(np.dot(n_left, n_right)))))
                return float(math.degrees(math.acos(cosine))), "ring_plane"
    except Exception:  # noqa: BLE001 - 几何不完整时退化为 torsion
        pass

    try:
        conf = mol.GetConformer()

        def heavy_neighbor(atom_idx: int, exclude: int) -> int | None:
            candidates = [
                nb.GetIdx()
                for nb in mol.GetAtomWithIdx(int(atom_idx)).GetNeighbors()
                if nb.GetAtomicNum() > 1 and nb.GetIdx() != int(exclude)
            ]
            return min(candidates) if candidates else None

        a = heavy_neighbor(int(parent_atom), int(fragment_atom))
        b = heavy_neighbor(int(fragment_atom), int(parent_atom))
        if a is not None and b is not None:
            deg = float(
                rdMolTransforms.GetDihedralDeg(
                    conf, int(a), int(parent_atom), int(fragment_atom), int(b)
                )
            )
            deg = abs(deg)
            if deg > 90.0:
                deg = 180.0 - deg
            return float(deg), "torsion"
    except Exception:  # noqa: BLE001
        pass
    return None, "unavailable"


def _site_hydrogen_indices(mol: Chem.Mol, atom_idx: int) -> list[int]:
    """位点原子上的显式 H 邻居索引。"""
    atom = mol.GetAtomWithIdx(int(atom_idx))
    return [int(nb.GetIdx()) for nb in atom.GetNeighbors() if nb.GetAtomicNum() == 1]


def resolve_bond_order(
    parent_mol: Chem.Mol,
    parent_site: SiteRef,
    fragment_mol: Chem.Mol,
    fragment_site: SiteRef,
    config: "SpliceConfig | None" = None,
) -> int:
    """按用户规则确定新键键级：1H+1H→单键；2H+2H→双键；其它（含 1H+2H）不成键。

    此外只允许**碳原子**作为结合位点，并拒绝甲基（CH3，heavy_degree=1 + 3H）。
    ``SpliceConfig.bond_type``（默认 0=auto）仅作为兼容校验：非 0 且与规则不符时报错。
    """
    cfg = config or SpliceConfig()
    parent_atom = parent_mol.GetAtomWithIdx(int(parent_site.atom_idx))
    fragment_atom = fragment_mol.GetAtomWithIdx(int(fragment_site.atom_idx))
    if parent_atom.GetAtomicNum() != 6 or fragment_atom.GetAtomicNum() != 6:
        raise ValueError("只允许碳原子作为结合位点（C–H）")
    parent_h = _site_hydrogen_indices(parent_mol, int(parent_site.atom_idx))
    fragment_h = _site_hydrogen_indices(fragment_mol, int(fragment_site.atom_idx))

    def effective_h(atom, hs) -> int:
        """=CH2 在允许规则下按 1H 处理（删一个 H，保留双键）。"""
        if (
            len(hs) == 2
            and atom.GetAtomicNum() == 6
            and not is_saturated_carbon(atom)
            and bool(getattr(cfg, "allow_unsaturated_2h_as_1h", False))
        ):
            return 1
        return len(hs)
    for label, atom, hs in (
        ("parent", parent_atom, parent_h),
        ("fragment", fragment_atom, fragment_h),
    ):
        heavy_degree = sum(1 for nb in atom.GetNeighbors() if nb.GetAtomicNum() > 1)
        if heavy_degree == 1 and len(hs) == 3:
            raise ValueError(f"{label} 位点是甲基（CH3），不作为结合位点")
        if is_ethyl_ch2(atom):
            raise ValueError(f"{label} 位点是乙基上的 CH2（2H），不作为结合位点")
        if len(hs) not in (1, 2):
            raise ValueError(f"{label} 位点 H 数={len(hs)}，只支持 1H/2H 碳位点")
    parent_effective = effective_h(parent_atom, parent_h)
    fragment_effective = effective_h(fragment_atom, fragment_h)
    if parent_effective == 1 and fragment_effective == 1:
        order = 1
    elif parent_effective == 2 and fragment_effective == 2:
        # 2H+2H 只在两个位点都是饱和 C 时形成双键；含双/三/芳香键的 C 为不饱和，不成键
        if not is_saturated_carbon(parent_atom) or not is_saturated_carbon(fragment_atom):
            raise ValueError("2H 位点含不饱和碳（成键前有双键/芳香键），不能形成双键")
        order = 2
    else:
        raise ValueError(
            f"位点 H 数不匹配：parent {parent_effective}H + fragment {fragment_effective}H；"
            "规则为 1H+1H→单键、2H+2H→双键，混合不成键"
        )
    declared = int(getattr(cfg, "bond_type", 0) or 0)
    if declared not in (0, order):
        raise ValueError(f"SpliceConfig.bond_type={declared} 与位点 H 数规则（应={order}）冲突")
    return order


def splice_molecules(
    parent_mol: Chem.Mol,
    parent_site: SiteRef,
    fragment_mol: Chem.Mol,
    fragment_site: SiteRef,
    config: SpliceConfig | None = None,
    torsion_angle: float | None = None,
) -> SpliceResult:
    """按 X–H 位点把 ``fragment_mol`` 向量对齐拼接到 ``parent_mol`` 上。

    流程：位点校验 → 方向向量 → proper rotation（反向平行也 det=+1）→ 平移定位 →
    绕新键轴二面角采样 → CombineMols → 成新键 → 删两个冗余 H → sanitize → 几何指标。

    返回 ``SpliceResult``；失败时 ``ok=False`` 且 ``error`` 说明原因，不抛异常。
    """
    cfg = config or SpliceConfig()
    result = SpliceResult()
    try:
        if parent_mol is None or fragment_mol is None:
            raise ValueError("parent/fragment 分子为空")
        if not has_3d_conformer(parent_mol) or not has_3d_conformer(fragment_mol):
            raise ValueError("parent/fragment 缺少 3D 构象")
        _validate_site_ref(parent_mol, parent_site, label="parent site")
        _validate_site_ref(fragment_mol, fragment_site, label="fragment site")
        bond_order = resolve_bond_order(parent_mol, parent_site, fragment_mol, fragment_site, cfg)

        parent = parent_mol
        fragment = Chem.Mol(fragment_mol)
        num_a = parent.GetNumAtoms()
        num_b = fragment.GetNumAtoms()

        xa = _atom_position(parent, parent_site.atom_idx)
        ha = _atom_position(parent, parent_site.h_idx)
        xb = _atom_position(fragment, fragment_site.atom_idx)
        hb = _atom_position(fragment, fragment_site.h_idx)
        vec_a = ha - xa
        vec_b = hb - xb
        unit_a = normalize(vec_a)
        unit_b = normalize(vec_b)

        # 1) 把 fragment 的 X–H 方向转到与 parent 的 X–H 反向平行并平移到成键位置
        R = rotation_matrix(unit_b, -unit_a)
        target_length = float(cfg.target_bond_length)
        if bond_order == 2 and abs(target_length - 1.54) < 1e-9:
            target_length = 1.34  # 双键默认键长；显式覆盖 target_bond_length 时尊重配置
        target_xb = xa + unit_a * target_length
        T = target_xb - R @ xb
        transform_coords(fragment, R, T)

        # 2) 绕新键轴二面角采样（降低初始位阻）；torsion_angle 用于外层多采样选择
        torsion_deg = 0.0
        if torsion_angle is not None:
            angle = float(torsion_angle)
            rotate_coords_about_axis(fragment, target_xb, unit_a, angle)
            torsion_deg = math.degrees(angle)
        elif int(cfg.torsion_samples) > 1:
            angle, _, _ = _best_torsion_angle(
                parent, fragment, parent_site.atom_idx, fragment_site.atom_idx,
                samples=int(cfg.torsion_samples),
            )
            rotate_coords_about_axis(fragment, target_xb, unit_a, angle)
            torsion_deg = math.degrees(angle)

        # 3) 合并 + 成键 + 删冗余 H
        merged = Chem.CombineMols(parent, fragment)
        xb_merged = num_a + int(fragment_site.atom_idx)
        ha_merged = int(parent_site.h_idx)
        hb_merged = num_a + int(fragment_site.h_idx)
        rw = Chem.RWMol(merged)
        rw.AddBond(int(parent_site.atom_idx), int(xb_merged), _bond_type(bond_order))
        deleted = [ha_merged, hb_merged]
        if bond_order == 2:
            # 双键：每个位点原子需再删一个 H（2H 位点 → 无 H + C=C）
            for atom_idx, primary_h in (
                (int(parent_site.atom_idx), ha_merged),
                (int(xb_merged), hb_merged),
            ):
                hs = _site_hydrogen_indices(merged, atom_idx)
                extra = [h for h in hs if h != primary_h]
                if not extra:
                    raise ValueError("双键拼接需要每个位点原子至少 2 个 H")
                deleted.append(min(extra))
        deleted = sorted(set(int(x) for x in deleted))
        for idx in sorted(deleted, reverse=True):
            rw.RemoveAtom(int(idx))
        mol = rw.GetMol()

        total = num_a + num_b
        deleted_set = set(deleted)
        kept = [i for i in range(total) if i not in deleted_set]
        merged_to_final = {old: new for new, old in enumerate(kept)}

        if cfg.sanitize:
            Chem.SanitizeMol(mol)

        props = mol_properties(mol)
        junction = JunctionInfo(
            parent_atom=int(merged_to_final[int(parent_site.atom_idx)]),
            fragment_atom=int(merged_to_final[int(xb_merged)]),
            parent_site_atom=int(parent_site.atom_idx),
            parent_site_h=int(parent_site.h_idx),
            fragment_site_atom=int(fragment_site.atom_idx),
            fragment_site_h=int(fragment_site.h_idx),
            bond_type=int(bond_order),
        )
        conf = mol.GetConformer()
        pa = junction.parent_atom
        fa = junction.fragment_atom
        junction.bond_length = float(
            np.linalg.norm(
                np.asarray(conf.GetAtomPosition(pa), dtype=np.float64)
                - np.asarray(conf.GetAtomPosition(fa), dtype=np.float64)
            )
        )
        junction.parent_angle, junction.fragment_angle = _junction_angles(mol, pa, fa)

        # 4) 校验向量夹角（应 ≈180°）
        hb_final_vec = normalize(np.asarray(fragment.GetConformer().GetAtomPosition(fragment_site.h_idx), dtype=np.float64) - target_xb)
        vector_angle = math.degrees(math.acos(float(np.clip(np.dot(unit_a, hb_final_vec), -1.0, 1.0))))

        result = SpliceResult(
            ok=True,
            mol=mol,
            smiles=str(props["smiles"]),
            inchi_key=str(props["inchi_key"]),
            molblock=mol_to_molblock(mol),
            formula=str(props["formula"]),
            mw=float(props["mw"]),
            exact_mass=float(props["exact_mass"]),
            n_atoms=int(props["n_atoms"]),
            n_heavy_atoms=int(props["n_heavy_atoms"]),
            junction=junction,
            merged_to_final=merged_to_final,
            num_parent_atoms=num_a,
            num_fragment_atoms=num_b,
            deleted_merged=deleted,
            vector_angle=vector_angle,
            torsion_deg=torsion_deg,
        )
        return result
    except Exception as exc:  # noqa: BLE001 - 单个拼接失败不应中断整批组合
        result.ok = False
        result.error = f"{type(exc).__name__}: {exc}"
        return result


def _bond_type(order: int) -> Chem.BondType:
    mapping = {
        1: Chem.BondType.SINGLE,
        2: Chem.BondType.DOUBLE,
        3: Chem.BondType.TRIPLE,
        4: Chem.BondType.AROMATIC,
    }
    return mapping.get(int(order), Chem.BondType.SINGLE)
