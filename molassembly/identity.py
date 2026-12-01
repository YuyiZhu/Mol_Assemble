"""分子唯一标识与多语义去重键（owner: Lead）。

同一个分子的"身份"取决于业务语义：3D 构象不同、互变异构、立体化学、同位素、
质子化状态都可能被算作"同一分子"或"不同分子"。本模块把常见语义做成显式模式：

===================  ==========================================================
``DEDUPE_MODES``     含义
===================  ==========================================================
``inchi_key``        标准 InChIKey（默认去重键；区分立体/同位素；不合并互变异构）
``inchi``            完整标准 InChI 字符串（可逆、无哈希碰撞，比 InChIKey 更严格）
``smiles``           RDKit canonical isomeric SMILES（人工可读；工具/版本相关）
``connectivity``     去立体 + 去同位素 canonical SMILES（只按连接性判同）
``tautomer``         TautomerEnumerator 规范化后 canonical SMILES（合并互变异构）
``molhash_tautomer`` RDKit MolHash HetAtomTautomer（官能团级互变异构不敏感）
``formula``          分子式（**仅用于预筛选，不唯一**）
===================  ==========================================================

另外提供 :func:`identity_keys` 一次算出完整标识集合（InChI/InChIKey/SMILES/
去立体/去同位素/互变异构/RDKit MolHash 家族/分子式/精确质量），以及
:func:`same_molecule` 双分子对比。所有函数尽量不抛异常：无法计算时返回空串。
"""

from __future__ import annotations

from typing import Any

from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolHash
from rdkit.Chem import inchi as rd_inchi
from rdkit.Chem.MolStandardize import rdMolStandardize

__all__ = [
    "DEDUPE_MODES",
    "MOLHASH_KINDS",
    "canonical_smiles",
    "inchi_string",
    "inchi_key",
    "inchi_key_from_string",
    "molhash",
    "strip_stereo",
    "strip_isotopes",
    "canonical_tautomer",
    "dedupe_key",
    "identity_keys",
    "same_molecule",
    "describe",
]

#: 去重语义模式：mode -> 人类可读说明
DEDUPE_MODES: dict[str, str] = {
    "inchi_key": "标准 InChIKey（默认；区分立体/同位素，不合并互变异构）",
    "inchi": "完整标准 InChI 字符串（可逆、无哈希碰撞，比 InChIKey 更严格）",
    "smiles": "RDKit canonical isomeric SMILES（含立体，工具/版本相关）",
    "connectivity": "去立体 + 去同位素 canonical SMILES（只按连接性判同）",
    "tautomer": "TautomerEnumerator 规范化后 canonical SMILES（合并互变异构）",
    "molhash_tautomer": "RDKit MolHash HetAtomTautomer（官能团级互变异构不敏感）",
    "formula": "分子式（仅预筛选，不唯一）",
}

#: :func:`identity_keys` 默认输出的 RDKit MolHash 种类
MOLHASH_KINDS: tuple[str, ...] = (
    "CanonicalSmiles",
    "AnonymousGraph",
    "ElementGraph",
    "MurckoScaffold",
    "ExtendedMurcko",
    "HetAtomTautomer",
    "HetAtomProtomer",
    "Mesomer",
    "RedoxPair",
    "Regioisomer",
    "NetCharge",
    "AtomBondCounts",
    "DegreeVector",
)


# --------------------------------------------------------------------------- #
# 内部工具
# --------------------------------------------------------------------------- #
def _prepare(mol: Chem.Mol | None) -> Chem.Mol | None:
    """统一预处理：去显式 H、剥离 atom map（与 ``chem.mol_properties`` 口径一致）。"""
    if mol is None:
        return None
    try:
        work = Chem.RemoveHs(mol)
    except Exception:
        work = Chem.Mol(mol)
    # 身份必须由图结构/显式立体标签决定，不能由 3D 坐标决定（InChI 会从 3D 推断手性）
    if work.GetNumConformers():
        work.RemoveAllConformers()
    if any(atom.GetAtomMapNum() for atom in work.GetAtoms()):
        work = Chem.Mol(work)
        for atom in work.GetAtoms():
            atom.SetAtomMapNum(0)
    return work


def _enum_value(value: Any) -> Any:
    try:
        if isinstance(value, str):
            return getattr(rdMolHash.HashFunction, value)
        return value
    except AttributeError as exc:  # pragma: no cover - 参数校验
        raise ValueError(f"未知 MolHash 种类：{value!r}") from exc


def _safe(func, *args, default: str = "", **kwargs) -> str:
    try:
        value = func(*args, **kwargs)
    except Exception:
        return default
    return default if value is None else str(value)


# --------------------------------------------------------------------------- #
# 单一标识
# --------------------------------------------------------------------------- #
def canonical_smiles(mol: Chem.Mol | None, *, isomeric: bool = True) -> str:
    """RDKit canonical SMILES（isomeric=True 保留立体化学与同位素）。"""
    work = _prepare(mol)
    if work is None:
        return ""
    return _safe(Chem.MolToSmiles, work, isomericSmiles=bool(isomeric))


def inchi_string(mol: Chem.Mol | None, *, fixed_h: bool = False) -> str:
    """完整 InChI 字符串。``fixed_h=True`` 使用非标准 InChI ``/FixedH`` 选项。"""
    work = _prepare(mol)
    if work is None:
        return ""
    options = "/FixedH" if fixed_h else ""
    return _safe(rd_inchi.MolToInchi, work, options=options)


def inchi_key(mol: Chem.Mol | None) -> str:
    """标准 InChIKey（27 字符）。与 ``chem.mol_properties`` 中口径保持一致。"""
    work = _prepare(mol)
    if work is None:
        return ""
    return _safe(Chem.MolToInchiKey, work)


def inchi_key_from_string(inchi_str: str) -> str:
    """由任意 InChI 字符串（含非标准 InChI）计算 InChIKey。"""
    if not inchi_str:
        return ""
    return _safe(rd_inchi.InchiToInchiKey, str(inchi_str))


def molhash(mol: Chem.Mol | None, kind: str) -> str:
    """RDKit MolHash：按 ``kind``（如 ``"HetAtomTautomer"``）返回哈希/规范化字符串。"""
    work = _prepare(mol)
    if work is None:
        return ""
    return _safe(rdMolHash.MolHash, work, _enum_value(kind))


def strip_stereo(mol: Chem.Mol | None) -> Chem.Mol | None:
    """返回去立体化学的分子副本（手性标签、键立体、键方向全部清空）。"""
    work = _prepare(mol)
    if work is None:
        return None
    rw = Chem.RWMol(work)
    for atom in rw.GetAtoms():
        atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    for bond in rw.GetBonds():
        bond.SetStereo(Chem.BondStereo.STEREONONE)
        bond.SetBondDir(Chem.BondDir.NONE)
    out = rw.GetMol()
    try:
        Chem.SanitizeMol(out)
    except Exception:  # pragma: no cover
        pass
    return out


def strip_isotopes(mol: Chem.Mol | None) -> Chem.Mol | None:
    """返回去同位素标记的分子副本。"""
    work = _prepare(mol)
    if work is None:
        return None
    rw = Chem.RWMol(work)
    for atom in rw.GetAtoms():
        atom.SetIsotope(0)
    out = rw.GetMol()
    try:
        Chem.SanitizeMol(out)
    except Exception:  # pragma: no cover
        pass
    return out


_TAUTOMER_ENUMERATOR: Any = None


def _tautomer_enumerator() -> Any:
    """惰性初始化并复用 TautomerEnumerator（构造有一定开销）。"""
    global _TAUTOMER_ENUMERATOR
    if _TAUTOMER_ENUMERATOR is None:
        _TAUTOMER_ENUMERATOR = rdMolStandardize.TautomerEnumerator()
    return _TAUTOMER_ENUMERATOR


def canonical_tautomer(mol: Chem.Mol | None) -> Chem.Mol | None:
    """用 RDKit TautomerEnumerator 规范化为该分子的"标准互变异构体"。"""
    work = _prepare(mol)
    if work is None:
        return None
    try:
        return _tautomer_enumerator().Canonicalize(work)
    except Exception:
        return None


# --------------------------------------------------------------------------- #
# 语义化去重键
# --------------------------------------------------------------------------- #
def dedupe_key(mol: Chem.Mol | None, mode: str = "inchi_key") -> str:
    """按指定语义模式计算去重键。

    Parameters
    ----------
    mode:
        ``DEDUPE_MODES`` 中的键（inchi_key/inchi/smiles/connectivity/tautomer/
        molhash_tautomer/formula）。
    """
    mode = str(mode)
    if mode not in DEDUPE_MODES:
        raise ValueError(f"未知去重模式：{mode!r}；可选：{sorted(DEDUPE_MODES)}")
    if mode == "inchi_key":
        return inchi_key(mol)
    if mode == "inchi":
        return inchi_string(mol)
    if mode == "smiles":
        return canonical_smiles(mol)
    if mode == "connectivity":
        stripped = strip_isotopes(strip_stereo(mol))
        return canonical_smiles(stripped)
    if mode == "tautomer":
        canon = canonical_tautomer(mol)
        if canon is None:
            return ""
        return canonical_smiles(canon)
    if mode == "molhash_tautomer":
        return molhash(mol, "HetAtomTautomer")
    if mode == "formula":
        return formula_of(mol)
    raise AssertionError("unreachable")  # pragma: no cover


def formula_of(mol: Chem.Mol | None) -> str:
    """分子式（描述符；不唯一，仅作预筛选）。"""
    work = _prepare(mol)
    if work is None:
        return ""
    try:
        from rdkit.Chem import rdMolDescriptors

        return str(rdMolDescriptors.CalcMolFormula(work))
    except Exception:
        return ""


# --------------------------------------------------------------------------- #
# 多标识集合 / 对比
# --------------------------------------------------------------------------- #
def identity_keys(mol: Chem.Mol | None, *, molhash_kinds: tuple[str, ...] = MOLHASH_KINDS) -> dict[str, str]:
    """一次算出常用身份标识集合（JSON 友好，值均为字符串）。"""
    work = _prepare(mol)
    keys: dict[str, str] = {
        "inchi": inchi_string(work),
        "inchi_key": inchi_key(work),
        "inchi_fixed_h": inchi_string(work, fixed_h=True),
        "smiles": canonical_smiles(work, isomeric=True),
        "smiles_no_stereo": canonical_smiles(strip_stereo(work), isomeric=False),
        "smiles_no_isotope": canonical_smiles(strip_isotopes(work)),
        "connectivity_key": dedupe_key(work, "connectivity"),
        "tautomer_key": dedupe_key(work, "tautomer"),
        "formula": formula_of(work),
    }
    for kind in molhash_kinds:
        try:
            keys[f"molhash_{kind}"] = molhash(work, kind)
        except ValueError:
            keys[f"molhash_{kind}"] = ""
    return keys


def describe(mol: Chem.Mol | None) -> dict[str, Any]:
    """身份相关描述符（JSON 友好）。"""
    work = _prepare(mol)
    if work is None:
        return {}
    try:
        return {
            "formula": formula_of(work),
            "n_atoms": int(work.GetNumAtoms()),
            "exact_mass": float(Descriptors.ExactMolWt(work)),
            "mw": float(Descriptors.MolWt(work)),
            "net_charge": int(sum(atom.GetFormalCharge() for atom in work.GetAtoms())),
        }
    except Exception:
        return {"formula": formula_of(work)}


def same_molecule(
    a: Chem.Mol | None,
    b: Chem.Mol | None,
    mode: str = "inchi_key",
) -> bool:
    """按指定语义判断两个分子是否"同一分子"（键为空时返回 False）。"""
    key_a = dedupe_key(a, mode)
    key_b = dedupe_key(b, mode)
    return bool(key_a) and key_a == key_b
