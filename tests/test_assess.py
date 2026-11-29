"""结构评估模块测试（tests/test_assess.py，owner: assess-engineer）。

覆盖 ``docs/INTERFACES.md`` §4 契约要求：

* 正常苯 / 联苯 → ``pass``；严重原子重叠 / 五价碳 → ``reject``；
* 非平面环（环己烷椅式）不因「非平面」误杀；
* 芳香环共平面得高分；PAINS / Brenk、小环、未定义手性等 flag；
* junction 成键几何（键长 / 键角 / 芳环二面角）、``JUNCTION_TWIST`` /
  ``JUNCTION_ANGLE``、可选 MMFF 局部松弛（``relaxed_molblock``）；
* 确定性、JSON 可序列化、阈值边界、纯函数（不修改入参、无 print）。

所有测试可离线运行，使用 ``tests/conftest.py`` 提供的 ``mol_from_smiles`` /
``molblock_from_smiles`` fixture（3D + 显式 H，固定随机种子）。
"""

from __future__ import annotations

import json
import math
import time

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Geometry import Point3D

from molassembly.assess import assess_molblock, assess_molecule
from molassembly.config import AssessConfig
from molassembly.models import AssessmentResult, Status

# --------------------------------------------------------------------------- #
# 契约常量
# --------------------------------------------------------------------------- #
REQUIRED_METRICS: frozenset[str] = frozenset(
    {
        "n_atoms",
        "n_heavy_atoms",
        "mw",
        "min_contact_ratio",
        "n_clashes",
        "n_severe_clashes",
        "ring_max_rmsd",
        "ring_max_dev",
        "plane_rmsd",
        "plane_fraction",
        "junction_dihedral",
        "sascore",
        "n_pains",
        "n_brenk",
        "n_undefined_stereo",
        "n_small_rings",
        "n_aromatic_rings",
        "rotatable_bonds",
        "fsp3",
    }
)
SCORE_KEYS: frozenset[str] = frozenset(
    {"validity", "steric", "planarity", "synth", "total"}
)
RELAX_METRICS: tuple[str, ...] = (
    "clashes_before",
    "clashes_after",
    "relax_energy_before",
    "relax_energy_after",
)
ALLOWED_HARD_FAILURES: frozenset[str] = frozenset(
    {
        "SANITIZE_FAILED",
        "INVALID_VALENCE",
        "DISCONNECTED",
        "FORBIDDEN_ELEMENT",
        "RADICAL",
        "CHARGE",
        "SEVERE_CLASH",
        "HIGH_SA",
        "INVALID_INPUT",
        "NO_CONFORMER",
        "ASSESS_ERROR",
    }
)
ALLOWED_FLAGS: frozenset[str] = frozenset(
    {
        "STERIC_CLASH",
        "NONPLANAR_AROMATIC",
        "JUNCTION_TWIST",
        "JUNCTION_ANGLE",
        "HIGH_SA",
        "SMALL_RING",
        "UNDEFINED_STEREO",
        "PAINS",
        "BRENK",
        "MULTIPLE_FRAGMENTS",
    }
)


# --------------------------------------------------------------------------- #
# 测试辅助函数
# --------------------------------------------------------------------------- #
def _coords(mol: Chem.Mol) -> np.ndarray:
    """返回 (n_atoms, 3) numpy 坐标数组。"""
    conformer = mol.GetConformer()
    return np.asarray(
        [list(conformer.GetAtomPosition(idx)) for idx in range(mol.GetNumAtoms())],
        dtype=np.float64,
    )


def _set_coords(mol: Chem.Mol, coords: np.ndarray) -> None:
    """把坐标数组写回分子 conformer。"""
    conformer = mol.GetConformer()
    for idx in range(mol.GetNumAtoms()):
        point = coords[idx]
        conformer.SetAtomPosition(
            idx, Point3D(float(point[0]), float(point[1]), float(point[2]))
        )


def _heavy_rings(mol: Chem.Mol) -> list[list[int]]:
    """返回环信息中的环原子列表（显式 H 不参与成环）。"""
    return [[int(idx) for idx in ring] for ring in mol.GetRingInfo().AtomRings()]


def _biphenyl_junction_atoms(mol: Chem.Mol) -> tuple[int, int]:
    """在联苯中找出连接两个苯环的单键两端原子索引。"""
    rings = _heavy_rings(mol)
    for bond in mol.GetBonds():
        begin = int(bond.GetBeginAtomIdx())
        end = int(bond.GetEndAtomIdx())
        if not (
            mol.GetAtomWithIdx(begin).GetIsAromatic()
            and mol.GetAtomWithIdx(end).GetIsAromatic()
        ):
            continue
        if any(begin in ring and end in ring for ring in rings):
            continue  # 环内键，不是连接两个芳环的 junction 键
        return begin, end
    raise AssertionError("联苯中找不到连接两个芳环的 junction 键")


def _ring_containing(mol: Chem.Mol, atom_idx: int) -> list[int]:
    """返回包含指定原子的环（找第一个）。"""
    for ring in _heavy_rings(mol):
        if atom_idx in ring:
            return ring
    raise AssertionError(f"原子 {atom_idx} 不在任何环中")


def _atoms_with_hydrogens(mol: Chem.Mol, indices: set[int]) -> set[int]:
    """把给定原子及其直接相连的显式 H 一起纳入（刚性旋转时保持局部几何）。"""
    selected = {int(idx) for idx in indices}
    for atom_idx in list(selected):
        for neighbor in mol.GetAtomWithIdx(atom_idx).GetNeighbors():
            if neighbor.GetAtomicNum() == 1:
                selected.add(int(neighbor.GetIdx()))
    return selected


def _rotate_about_axis(
    coords: np.ndarray,
    indices: set[int],
    origin: np.ndarray,
    axis: np.ndarray,
    angle_rad: float,
) -> np.ndarray:
    """把指定原子绕「过 origin、方向 axis」的轴刚性旋转 angle_rad。"""
    axis = np.asarray(axis, dtype=np.float64)
    norm = float(np.linalg.norm(axis))
    if norm <= 1e-12:  # pragma: no cover
        return coords.copy()
    axis = axis / norm
    output = coords.copy()
    cosine = math.cos(angle_rad)
    sine = math.sin(angle_rad)
    for atom_idx in indices:
        vector = coords[atom_idx] - origin
        output[atom_idx] = (
            origin
            + vector * cosine
            + np.cross(axis, vector) * sine
            + axis * float(np.dot(axis, vector)) * (1.0 - cosine)
        )
    return output


def _twisted_junction_copy(
    mol: Chem.Mol, junction: tuple[int, int], angle_deg: float, sign: float
) -> Chem.Mol:
    """把 junction 一侧的芳环绕新键轴旋转，制造 junction 二面角。"""
    ring = _ring_containing(mol, junction[1])
    moving = _atoms_with_hydrogens(mol, set(ring) - {junction[1]})
    moved = Chem.Mol(mol)
    coords = _coords(moved)
    new_coords = _rotate_about_axis(
        coords,
        moving,
        coords[junction[0]],
        coords[junction[1]] - coords[junction[0]],
        math.radians(angle_deg) * sign,
    )
    _set_coords(moved, new_coords)
    return moved


def _bent_junction_copy(
    mol: Chem.Mol, junction: tuple[int, int], neighbor: int, target_deg: float
) -> Chem.Mol:
    """旋转 junction 一侧，把 junction 原子处键角压到 target_deg（度）。"""
    center, other = int(junction[0]), int(junction[1])
    moved = Chem.Mol(mol)
    coords = _coords(moved)
    vector_neighbor = coords[neighbor] - coords[center]
    vector_other = coords[other] - coords[center]
    cosine = float(
        np.dot(vector_neighbor, vector_other)
        / (np.linalg.norm(vector_neighbor) * np.linalg.norm(vector_other))
    )
    current = math.degrees(math.acos(max(-1.0, min(1.0, cosine))))
    axis = np.cross(vector_neighbor, vector_other)

    # 把 other 一侧（other、其非 center 邻居重原子及它们的显式 H）整体刚性旋转。
    moving = {other}
    for neighbor_atom in moved.GetAtomWithIdx(other).GetNeighbors():
        atom_idx = int(neighbor_atom.GetIdx())
        if atom_idx != center:
            moving.add(atom_idx)
    moving = _atoms_with_hydrogens(moved, moving)
    moving.discard(center)

    new_coords = _rotate_about_axis(
        coords, moving, coords[center], axis, math.radians(current - target_deg)
    )
    _set_coords(moved, new_coords)
    return moved


def _overlapped_biphenyl_copy(mol: Chem.Mol) -> Chem.Mol:
    """把联苯第二个苯环整体平移，使其质心与第一个苯环质心重合（制造严重重叠）。"""
    rings = _heavy_rings(mol)
    first, second = rings[0], rings[1]
    moved = Chem.Mol(mol)
    coords = _coords(moved)
    shift = coords[first].mean(axis=0) - coords[second].mean(axis=0)
    coords[second] = coords[second] + shift
    _set_coords(moved, coords)
    return moved


def _nonplanar_benzene_copy(mol: Chem.Mol) -> Chem.Mol:
    """把一个环原子沿环平面法向拉出，制造非平面芳香环。"""
    ring = _heavy_rings(mol)[0]
    moved = Chem.Mol(mol)
    coords = _coords(moved)
    points = coords[ring]
    centered = points - points.mean(axis=0, keepdims=True)
    normal = np.linalg.svd(centered, full_matrices=False)[2][2]
    coords[ring[0]] = coords[ring[0]] + 0.5 * normal
    _set_coords(moved, coords)
    return moved


def _pentavalent_carbon_molblock() -> str:
    """构造含五价碳的 molblock（6 原子：C + 5H，3D 坐标）。"""
    editable = Chem.RWMol()
    carbon = editable.AddAtom(Chem.Atom(6))
    hydrogens = [editable.AddAtom(Chem.Atom(1)) for _ in range(5)]
    for hydrogen in hydrogens:
        editable.AddBond(carbon, hydrogen, Chem.BondType.SINGLE)
    mol = editable.GetMol()
    conformer = Chem.Conformer(mol.GetNumAtoms())
    for idx in range(mol.GetNumAtoms()):
        conformer.SetAtomPosition(idx, Point3D(1.5 * idx, 0.0, 0.0))
    mol.AddConformer(conformer)
    return Chem.MolToMolBlock(mol)


def _assert_contract_result(result: AssessmentResult) -> None:
    """通用契约断言：scores / metrics / 枚举字符串 / JSON 安全性。"""
    assert result.status in {
        Status.PASS.value,
        Status.WARN.value,
        Status.REJECT.value,
    }
    assert SCORE_KEYS <= set(result.scores)
    for key in SCORE_KEYS:
        value = result.scores[key]
        assert isinstance(value, float), f"{key} 必须是 float"
        assert 0.0 <= value <= 1.0, f"{key}={value} 越界"
    assert REQUIRED_METRICS <= set(result.metrics)
    for key, value in result.metrics.items():
        assert isinstance(value, (int, float)), f"metric {key} 类型非法: {type(value)}"
        assert math.isfinite(float(value)), f"metric {key} 非有限值"
    for tag in [*result.hard_failures, *result.flags]:
        assert isinstance(tag, str) and tag and tag == tag.upper(), f"非大写枚举: {tag!r}"
        assert tag in (ALLOWED_HARD_FAILURES | ALLOWED_FLAGS), f"未定义枚举: {tag!r}"
    # 状态与 valid 语义：有硬性失败 → reject 且 valid=False。
    assert result.valid == (result.status != Status.REJECT.value)
    if result.hard_failures:
        assert result.status == Status.REJECT.value

    payload = result.to_dict()
    text = json.dumps(payload, allow_nan=False)
    assert text
    restored = AssessmentResult.from_dict(json.loads(text))
    assert restored is not None
    assert restored.status == result.status
    assert restored.valid == result.valid
    assert restored.hard_failures == result.hard_failures
    assert restored.flags == result.flags
    assert restored.scores == pytest.approx(result.scores)
    assert set(restored.metrics) == set(result.metrics)


# --------------------------------------------------------------------------- #
# 1. 正常分子：苯 / 联苯 → pass
# --------------------------------------------------------------------------- #
def test_benzene_assessment_passes(mol_from_smiles):
    """正常苯 → pass，scores / metrics 齐全且在合理范围。"""
    mol = mol_from_smiles("c1ccccc1")
    result = assess_molecule(mol)
    _assert_contract_result(result)

    assert result.status == Status.PASS.value
    assert result.valid is True
    assert result.hard_failures == []
    assert result.flags == []
    assert result.scores["total"] >= AssessConfig().pass_score
    assert result.scores["total"] > 0.9

    metrics = result.metrics
    assert metrics["n_atoms"] == mol.GetNumAtoms()
    assert metrics["n_heavy_atoms"] == 6
    assert metrics["mw"] == pytest.approx(78.114, abs=0.01)
    assert metrics["n_aromatic_rings"] == 1
    assert metrics["n_severe_clashes"] == 0
    assert metrics["n_clashes"] == 0
    assert 0.5 <= metrics["min_contact_ratio"] <= 1.5
    assert metrics["ring_max_rmsd"] <= AssessConfig().aromatic_ring_rmsd_max
    assert 1.0 <= metrics["sascore"] <= 10.0
    assert metrics["plane_fraction"] == pytest.approx(1.0)


def test_biphenyl_assessment_passes(mol_from_smiles):
    """正常联苯 → pass（含两个芳环、一个可旋转键）。"""
    result = assess_molecule(mol_from_smiles("c1ccccc1-c2ccccc2"))
    _assert_contract_result(result)
    assert result.status == Status.PASS.value
    assert result.valid is True
    assert result.hard_failures == []
    assert result.metrics["n_aromatic_rings"] == 2
    assert result.metrics["n_severe_clashes"] == 0
    assert result.metrics["rotatable_bonds"] >= 1
    assert result.metrics["min_contact_ratio"] > 0.5


def test_naphthalene_fused_aromatic_passes(mol_from_smiles):
    """稠合芳环（萘）→ pass，环系平面性极好。"""
    result = assess_molecule(mol_from_smiles("c1ccc2ccccc2c1"))
    _assert_contract_result(result)
    assert result.status == Status.PASS.value
    assert result.metrics["n_aromatic_rings"] == 2
    assert result.metrics["ring_max_dev"] <= 0.05


# --------------------------------------------------------------------------- #
# 2. 硬性失败 → reject
# --------------------------------------------------------------------------- #
def test_pentavalent_carbon_rejected():
    """五价碳：DetectChemistryProblems / sanitize 失败 → reject，不抛异常。"""
    result = assess_molblock(_pentavalent_carbon_molblock())
    _assert_contract_result(result)
    assert result.status == Status.REJECT.value
    assert result.valid is False
    assert "SANITIZE_FAILED" in result.hard_failures
    assert any("VALENCE" in tag for tag in result.hard_failures)
    assert result.scores["validity"] == 0.0
    # 非法输入也必须返回完整的 metrics 兜底，避免下游 KeyError。
    assert REQUIRED_METRICS <= set(result.metrics)


def test_disconnected_molecule_rejected(mol_from_smiles):
    """不连通分子 → reject + DISCONNECTED / MULTIPLE_FRAGMENTS。"""
    result = assess_molecule(mol_from_smiles("c1ccccc1.C"))
    _assert_contract_result(result)
    assert result.status == Status.REJECT.value
    assert "DISCONNECTED" in result.hard_failures
    assert "MULTIPLE_FRAGMENTS" in result.flags


def test_forbidden_element_rejected(mol_from_smiles):
    """元素白名单外的原子（吡啶 N，配置只允许 C/H）→ reject。"""
    mol = mol_from_smiles("c1ccncc1")
    config = AssessConfig(allowed_elements=("C", "H"))
    result = assess_molecule(mol, config)
    _assert_contract_result(result)
    assert result.status == Status.REJECT.value
    assert "FORBIDDEN_ELEMENT" in result.hard_failures
    assert result.details["forbidden_elements"] == ["N"]


def test_radical_rejected_and_configurable(mol_from_smiles):
    """自由基默认 → reject；allow_radicals=True 可放行。"""
    mol = mol_from_smiles("[CH3]")
    rejected = assess_molecule(mol)
    _assert_contract_result(rejected)
    assert "RADICAL" in rejected.hard_failures
    assert rejected.status == Status.REJECT.value

    allowed = assess_molecule(mol, AssessConfig(allow_radicals=True))
    assert "RADICAL" not in allowed.hard_failures


def test_formal_charge_rejected_and_configurable(mol_from_smiles):
    """形式电荷默认 → reject；允许电荷且 |q| ≤ max_abs_charge 时放行。"""
    mol = mol_from_smiles("C[N+](C)(C)C")
    rejected = assess_molecule(mol)
    _assert_contract_result(rejected)
    assert "CHARGE" in rejected.hard_failures
    assert rejected.status == Status.REJECT.value

    allowed = assess_molecule(mol, AssessConfig(allow_charges=True, max_abs_charge=1))
    assert "CHARGE" not in allowed.hard_failures

    too_strict = assess_molecule(mol, AssessConfig(allow_charges=True, max_abs_charge=0))
    assert "CHARGE" in too_strict.hard_failures


def test_severe_atom_overlap_rejected(mol_from_smiles):
    """严重原子重叠（一个苯环压到另一个上）→ reject + SEVERE_CLASH。"""
    base = mol_from_smiles("c1ccccc1-c2ccccc2")
    overlapped = _overlapped_biphenyl_copy(base)
    result = assess_molecule(overlapped)
    _assert_contract_result(result)
    assert result.status == Status.REJECT.value
    assert "SEVERE_CLASH" in result.hard_failures
    assert result.metrics["n_severe_clashes"] > 0
    assert result.metrics["min_contact_ratio"] < 0.5
    assert result.scores["steric"] < 0.5


def test_severe_clash_threshold_boundary(mol_from_smiles):
    """把 max_severe_clashes 放宽后同一重叠分子不再因 SEVERE_CLASH 被拒绝。"""
    base = mol_from_smiles("c1ccccc1-c2ccccc2")
    overlapped = _overlapped_biphenyl_copy(base)

    strict = assess_molecule(overlapped)
    assert "SEVERE_CLASH" in strict.hard_failures

    relaxed = assess_molecule(overlapped, AssessConfig(max_severe_clashes=1000))
    _assert_contract_result(relaxed)
    assert relaxed.metrics["n_severe_clashes"] > 0  # metric 仍如实统计
    assert "SEVERE_CLASH" not in relaxed.hard_failures
    assert relaxed.status != Status.REJECT.value


# --------------------------------------------------------------------------- #
# 3. 平面性：非平面环不误杀 / 芳香环高分 / 非平面芳环 flag
# --------------------------------------------------------------------------- #
def test_cyclohexane_not_rejected_for_nonplanarity(mol_from_smiles):
    """环己烷椅式非平面：整分子平面性只作 metric，不触发 reject / flag。"""
    result = assess_molecule(mol_from_smiles("C1CCCCC1"))
    _assert_contract_result(result)
    assert result.status != Status.REJECT.value
    assert "NONPLANAR_AROMATIC" not in result.flags
    assert result.scores["planarity"] >= 0.95
    assert result.metrics["n_aromatic_rings"] == 0
    assert result.metrics["ring_max_rmsd"] == 0.0
    # 椅式构象整体并不共面，但该指标只报告、不影响拒绝。
    assert result.metrics["plane_rmsd"] > 0.01


def test_aromatic_rings_are_planar_high_score(mol_from_smiles):
    """芳香环（苯 / 萘）共平面 → ring_max_rmsd 很小、planarity 接近满分。"""
    for smiles in ("c1ccccc1", "c1ccc2ccccc2c1"):
        result = assess_molecule(mol_from_smiles(smiles))
        config = AssessConfig()
        assert result.metrics["ring_max_rmsd"] <= config.aromatic_ring_rmsd_max
        assert result.metrics["ring_max_dev"] <= 0.05
        assert result.scores["planarity"] >= 0.95
        assert "NONPLANAR_AROMATIC" not in result.flags


def test_nonplanar_aromatic_flagged_but_not_rejected(mol_from_smiles):
    """人为扭曲芳香环 → NONPLANAR_AROMATIC flag（warn），而非 reject。"""
    base = mol_from_smiles("c1ccccc1")
    distorted = _nonplanar_benzene_copy(base)
    result = assess_molecule(distorted)
    _assert_contract_result(result)
    assert "NONPLANAR_AROMATIC" in result.flags
    assert "SEVERE_CLASH" not in result.hard_failures
    assert result.status == Status.WARN.value
    assert result.metrics["ring_max_rmsd"] > AssessConfig().aromatic_ring_rmsd_max
    assert result.scores["planarity"] < 1.0
    assert result.scores["total"] >= AssessConfig().pass_score  # 仅被 major flag 降级


# --------------------------------------------------------------------------- #
# 4. 可合成性 flags
# --------------------------------------------------------------------------- #
def test_pains_and_brenk_flags(mol_from_smiles):
    """偶氮苯命中 PAINS / Brenk → 出 flag，valid=True 但状态 warn。"""
    result = assess_molecule(mol_from_smiles("c1ccc(cc1)N=Nc1ccccc1"))
    _assert_contract_result(result)
    assert result.valid is True
    assert "PAINS" in result.flags
    assert "BRENK" in result.flags
    assert result.metrics["n_pains"] >= 1
    assert result.metrics["n_brenk"] >= 1
    assert result.details["filter_matches"]["PAINS"]
    # major flag 阻止 pass（即使总分很高）。
    assert result.status == Status.WARN.value
    assert result.scores["total"] >= AssessConfig().pass_score


def test_small_ring_flag_is_non_major(mol_from_smiles):
    """环丙烷 → SMALL_RING 提示 flag（非 major，仍可 pass）。"""
    result = assess_molecule(mol_from_smiles("C1CC1"))
    _assert_contract_result(result)
    assert "SMALL_RING" in result.flags
    assert result.metrics["n_small_rings"] >= 1
    assert result.status == Status.PASS.value


def test_undefined_stereo_flag_is_non_major(mol_from_smiles):
    """2-丁醇未定义手性中心 → UNDEFINED_STEREO 提示 flag（非 major）。"""
    result = assess_molecule(mol_from_smiles("CCC(C)O"))
    _assert_contract_result(result)
    assert "UNDEFINED_STEREO" in result.flags
    assert result.metrics["n_undefined_stereo"] >= 1
    assert result.status == Status.PASS.value


def test_high_sascore_thresholds(mol_from_smiles):
    """SA_Score：max_sascore 触发 HIGH_SA flag（warn），reject_sascore 触发硬性 reject。"""
    mol = mol_from_smiles("c1ccccc1")

    flagged = assess_molecule(
        mol, AssessConfig(max_sascore=0.5, reject_sascore=9.9)
    )
    _assert_contract_result(flagged)
    assert "HIGH_SA" in flagged.flags
    assert "HIGH_SA" not in flagged.hard_failures
    assert flagged.status == Status.WARN.value

    rejected = assess_molecule(
        mol, AssessConfig(max_sascore=0.4, reject_sascore=0.5)
    )
    _assert_contract_result(rejected)
    assert "HIGH_SA" in rejected.hard_failures
    assert rejected.status == Status.REJECT.value


def test_context_complexity_reduces_synth_score(mol_from_smiles):
    """context 中 layer / n_fragments / bond_type 越大，synth 分越低。"""
    mol = mol_from_smiles("c1ccccc1")
    simple = assess_molecule(mol)
    complex_result = assess_molecule(
        mol, context={"layer": 5, "n_fragments": 11, "bond_type": 2}
    )
    assert complex_result.details["context"] == {
        "layer": 5,
        "n_fragments": 11,
        "bond_type": 2,
    }
    assert complex_result.scores["synth"] < simple.scores["synth"]
    # context 不应影响结构类指标。
    assert complex_result.metrics["n_atoms"] == simple.metrics["n_atoms"]
    assert complex_result.metrics["n_clashes"] == simple.metrics["n_clashes"]


# --------------------------------------------------------------------------- #
# 5. junction 成键几何
# --------------------------------------------------------------------------- #
def test_junction_geometry_metrics(mol_from_smiles):
    """联苯 junction：键长 ~1.4 Å、键角偏差小、二面角在 0–90° 且不超阈值。"""
    mol = mol_from_smiles("c1ccccc1-c2ccccc2")
    junction = _biphenyl_junction_atoms(mol)
    result = assess_molecule(mol, junction_atoms=junction)
    _assert_contract_result(result)

    assert 1.2 < result.metrics["junction_bond_length"] < 1.8
    assert 0.0 <= result.metrics["junction_dihedral"] <= 90.0
    assert result.metrics["junction_angle_max_dev"] < 15.0
    assert "JUNCTION_ANGLE" not in result.flags
    # 该构象二面角 < 默认 75° 上限，不应打 JUNCTION_TWIST。
    assert result.metrics["junction_dihedral"] <= AssessConfig().junction_dihedral_max
    assert "JUNCTION_TWIST" not in result.flags
    assert result.status == Status.PASS.value

    junction_details = result.details["junction"]
    assert junction_details["valid"] is True
    assert junction_details["bonded"] is True
    assert junction_details["applicable"] is True
    assert set(junction_details["atoms"]) == set(junction)


def test_junction_twist_flag(mol_from_smiles):
    """把联苯一侧苯环绕新键旋转 35° → junction_dihedral > 上限并打 JUNCTION_TWIST。"""
    base = mol_from_smiles("c1ccccc1-c2ccccc2")
    junction = _biphenyl_junction_atoms(base)
    threshold = AssessConfig().junction_dihedral_max

    candidates = [
        _twisted_junction_copy(base, junction, 35.0, sign) for sign in (1.0, -1.0)
    ]
    results = [assess_molecule(mol, junction_atoms=junction) for mol in candidates]
    worst = max(results, key=lambda item: item.metrics["junction_dihedral"])
    _assert_contract_result(worst)
    assert worst.metrics["junction_dihedral"] > threshold
    assert "JUNCTION_TWIST" in worst.flags
    assert worst.status == Status.WARN.value
    assert worst.scores["planarity"] < 1.0


def test_junction_angle_flag_blocks_pass(mol_from_smiles):
    """把丁烷 junction 键角压到 69° → JUNCTION_ANGLE flag（major）使总分高仍为 warn。"""
    mol = mol_from_smiles("CCCC")
    junction = (1, 2)
    bent = _bent_junction_copy(mol, junction, neighbor=0, target_deg=69.0)
    result = assess_molecule(bent, junction_atoms=junction)
    _assert_contract_result(result)

    assert result.metrics["junction_angle_max_dev"] > 35.0
    assert result.details["junction"]["valid"] is True
    assert "JUNCTION_ANGLE" in result.flags
    # 无芳环连接 → 不计算 junction_dihedral（保持 0），not applicable。
    assert result.details["junction"]["applicable"] is False
    assert result.metrics["junction_dihedral"] == 0.0
    # 非重叠几何：不因位阻被 reject；major flag 使状态 warn。
    assert "SEVERE_CLASH" not in result.hard_failures
    assert result.status == Status.WARN.value
    assert result.scores["total"] >= AssessConfig().pass_score


# --------------------------------------------------------------------------- #
# 6. 可选局部松弛
# --------------------------------------------------------------------------- #
def test_relax_returns_relaxed_molblock(mol_from_smiles):
    """relax=True 且有 junction：返回可解析的 relaxed_molblock 与前后能量 / clash。"""
    base = mol_from_smiles("c1ccccc1-c2ccccc2")
    junction = _biphenyl_junction_atoms(base)
    # 先把一侧苯环扭转 70° 制造能量应力，便于验证局部最小化确实降低能量。
    distorted = _twisted_junction_copy(base, junction, 70.0, 1.0)
    before_block = Chem.MolToMolBlock(distorted)

    result = assess_molecule(
        distorted, AssessConfig(relax=True, relax_radius=2.5), junction_atoms=junction
    )
    _assert_contract_result(result)
    assert result.relaxed_molblock is not None
    assert "V2000" in result.relaxed_molblock
    relaxed_mol = Chem.MolFromMolBlock(result.relaxed_molblock, sanitize=False)
    assert relaxed_mol is not None
    assert relaxed_mol.GetNumAtoms() == distorted.GetNumAtoms()
    assert relaxed_mol.GetNumConformers() == 1
    assert relaxed_mol.GetConformer().Is3D()

    for key in RELAX_METRICS:
        assert key in result.metrics
        assert math.isfinite(float(result.metrics[key]))
    assert result.metrics["relax_energy_before"] > 0.0
    assert result.metrics["relax_energy_after"] <= result.metrics["relax_energy_before"]
    assert result.metrics["clashes_before"] >= 0
    assert result.metrics["clashes_after"] >= 0
    assert result.details["relax"]["kind"] in {"MMFF", "UFF"}
    assert result.details["relax"]["n_fixed"] > 0
    assert result.details["relax"]["error"] == ""
    # 松弛不得原地修改入参。
    assert Chem.MolToMolBlock(distorted) == before_block


def test_relax_disabled_by_default(mol_from_smiles):
    """默认 relax=False：不返回 relaxed_molblock，也没有 relax 相关 metrics。"""
    mol = mol_from_smiles("c1ccccc1-c2ccccc2")
    junction = _biphenyl_junction_atoms(mol)
    result = assess_molecule(mol, junction_atoms=junction)
    assert result.relaxed_molblock is None
    for key in RELAX_METRICS:
        assert key not in result.metrics


def test_relax_without_junction_is_noop(mol_from_smiles):
    """relax=True 但没有 junction_atoms：按契约跳过局部松弛，不报错。"""
    mol = mol_from_smiles("c1ccccc1-c2ccccc2")
    result = assess_molecule(mol, AssessConfig(relax=True))
    _assert_contract_result(result)
    assert result.relaxed_molblock is None
    for key in RELAX_METRICS:
        assert key not in result.metrics


# --------------------------------------------------------------------------- #
# 7. 输入非法 / 纯函数 / 确定性 / 序列化 / 性能
# --------------------------------------------------------------------------- #
def test_invalid_inputs_return_reject_without_raising():
    """非法输入（None / 非 Mol / 坏 molblock / 无 conformer）→ 完整 reject 结果。"""
    cases = [
        assess_molecule(None),
        assess_molecule("not-a-molecule"),  # type: ignore[arg-type]
        assess_molblock("this is not a molblock"),
        assess_molblock(""),
    ]
    for result in cases:
        _assert_contract_result(result)
        assert result.status == Status.REJECT.value
        assert result.valid is False
        assert result.hard_failures

    no_conformer = assess_molecule(Chem.MolFromSmiles("c1ccccc1"))
    _assert_contract_result(no_conformer)
    assert "NO_CONFORMER" in no_conformer.hard_failures
    assert no_conformer.status == Status.REJECT.value


def test_assess_molblock_equivalent_to_assess_molecule(molblock_from_smiles):
    """assess_molblock 与「解析后再 assess_molecule」结果一致。"""
    block = molblock_from_smiles("c1ccccc1-c2ccccc2")
    mol = Chem.MolFromMolBlock(block, sanitize=False, removeHs=False)
    assert mol is not None
    from_block = assess_molblock(block)
    from_molecule = assess_molecule(mol)
    assert from_block.status == from_molecule.status
    assert from_block.hard_failures == from_molecule.hard_failures
    assert from_block.flags == from_molecule.flags
    assert from_block.scores == pytest.approx(from_molecule.scores)
    assert set(from_block.metrics) == set(from_molecule.metrics)


def test_result_is_deterministic(molblock_from_smiles):
    """同一输入两次评估 → to_dict 完全一致（确定性）。"""
    block = molblock_from_smiles("c1ccccc1-c2ccccc2")
    first = assess_molblock(block).to_dict()
    second = assess_molblock(block).to_dict()
    assert first == second

    mol = Chem.MolFromMolBlock(block, sanitize=True, removeHs=False)
    assert mol is not None
    junction = _biphenyl_junction_atoms(mol)
    relaxed_first = assess_molecule(
        mol, AssessConfig(relax=True), junction_atoms=junction
    ).to_dict()
    relaxed_second = assess_molecule(
        mol, AssessConfig(relax=True), junction_atoms=junction
    ).to_dict()
    assert relaxed_first == relaxed_second


def test_input_mol_not_modified(mol_from_smiles):
    """纯函数：评估（含 relax）不修改入参分子的坐标 / 芳香性 / 环信息。"""
    mol = mol_from_smiles("c1ccccc1-c2ccccc2")
    junction = _biphenyl_junction_atoms(mol)
    block_before = Chem.MolToMolBlock(mol)
    aromatic_before = [atom.GetIsAromatic() for atom in mol.GetAtoms()]
    rings_before = sorted(tuple(sorted(ring)) for ring in _heavy_rings(mol))

    assess_molecule(mol, AssessConfig(relax=True, relax_radius=2.5), junction_atoms=junction)

    assert Chem.MolToMolBlock(mol) == block_before
    assert [atom.GetIsAromatic() for atom in mol.GetAtoms()] == aromatic_before
    assert sorted(tuple(sorted(ring)) for ring in _heavy_rings(mol)) == rings_before


def test_no_stdout_output(capsys, mol_from_smiles):
    """库函数不得 print（stdout 必须为空）。"""
    assess_molecule(mol_from_smiles("c1ccccc1"))
    captured = capsys.readouterr()
    assert captured.out == ""


def test_weights_are_normalised(mol_from_smiles):
    """total 为各分量按 config.weights 归一化加权；单权重时等于对应分量。"""
    mol = mol_from_smiles("CCC(C)O")  # synth < 1，便于区分权重
    baseline = assess_molecule(mol)

    only_validity = assess_molecule(
        mol, AssessConfig(weights={"validity": 1.0, "steric": 0.0, "planarity": 0.0, "synth": 0.0})
    )
    assert only_validity.scores["total"] == pytest.approx(baseline.scores["validity"])
    for key in ("steric", "planarity", "synth"):
        assert only_validity.scores[key] == pytest.approx(baseline.scores[key])

    equal = assess_molecule(
        mol, AssessConfig(weights={"validity": 1.0, "steric": 1.0, "planarity": 1.0, "synth": 1.0})
    )
    expected = sum(
        equal.scores[key] for key in ("validity", "steric", "planarity", "synth")
    ) / 4.0
    assert equal.scores["total"] == pytest.approx(expected, abs=1e-6)


def test_pass_score_boundary(mol_from_smiles):
    """状态阈值边界：total >= pass_score 才 pass；略高一点即 warn。"""
    mol = mol_from_smiles("c1ccccc1")  # total == 1.0
    config = AssessConfig()
    perfect = assess_molecule(mol, config)
    assert perfect.scores["total"] == pytest.approx(1.0)

    at_boundary = assess_molecule(mol, AssessConfig(pass_score=perfect.scores["total"]))
    assert at_boundary.status == Status.PASS.value

    above_boundary = assess_molecule(
        mol, AssessConfig(pass_score=perfect.scores["total"] + 0.01)
    )
    assert above_boundary.status == Status.WARN.value


def test_major_flag_blocks_pass_even_with_high_total(mol_from_smiles):
    """major flag（PAINS）存在时即使 total 高于 pass_score 也只能 warn。"""
    result = assess_molecule(mol_from_smiles("c1ccc(cc1)N=Nc1ccccc1"))
    assert result.scores["total"] > AssessConfig().pass_score
    assert result.flags
    assert result.status == Status.WARN.value


def test_include_h_contacts_option(mol_from_smiles):
    """include_h_contacts=True 时把 H 纳入非键接触统计。"""
    mol = mol_from_smiles("c1ccccc1")
    heavy_only = assess_molecule(mol)
    with_hydrogen = assess_molecule(mol, AssessConfig(include_h_contacts=True))

    assert with_hydrogen.metrics["n_contact_pairs"] > heavy_only.metrics["n_contact_pairs"]
    assert with_hydrogen.metrics["n_clashes"] >= heavy_only.metrics["n_clashes"]
    assert with_hydrogen.metrics["n_severe_clashes"] >= heavy_only.metrics["n_severe_clashes"]


def test_conventional_molecule_assessment_performance(mol_from_smiles):
    """常规有机小分子（< 120 原子）单次评估中位数 < 30 ms（不含 relax）。"""
    molecules = [
        mol_from_smiles("c1ccccc1"),
        mol_from_smiles("c1ccccc1-c2ccccc2"),
        mol_from_smiles("CC(C)Cc1ccc(cc1)C(C)C(=O)O"),  # 布洛芬
    ]
    for mol in molecules:
        assess_molecule(mol)  # 预热一次性缓存
        assert mol.GetNumAtoms() < 120

    durations: list[float] = []
    for mol in molecules:
        for _ in range(5):
            start = time.perf_counter()
            assess_molecule(mol)
            durations.append(time.perf_counter() - start)
    median = sorted(durations)[len(durations) // 2]
    assert median < 0.030, f"单次评估中位数 {median * 1000:.1f} ms ≥ 30 ms"


# --------------------------------------------------------------------------- #
# 8. 参数化契约检查（覆盖各类正常 / 异常分子）
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize(
    "smiles",
    [
        "c1ccccc1",                    # 苯
        "c1ccccc1-c2ccccc2",           # 联苯
        "C1CCCCC1",                    # 环己烷（非平面）
        "C1CC1",                       # 环丙烷（小环）
        "CCC(C)O",                     # 未定义手性中心
        "c1ccc(cc1)N=Nc1ccccc1",       # PAINS / Brenk
        "[CH3]",                       # 自由基 → reject
        "C[N+](C)(C)C",                # 形式电荷 → reject
        "c1ccccc1.C",                  # 不连通 → reject
        "c1ccc2ccccc2c1",              # 稠合芳环
    ],
)
def test_contract_invariants_across_molecules(smiles, mol_from_smiles):
    """对多种分子统一校验 scores / metrics / flags / JSON / 确定性契约。"""
    mol = mol_from_smiles(smiles)
    result = assess_molecule(mol)
    _assert_contract_result(result)

    # 输入非法 → reject 结果也必须给出完整的 scores / metrics（这里反证合法输入）。
    if result.status == Status.REJECT.value:
        assert result.hard_failures
        assert result.valid is False
    else:
        assert result.valid is True
        assert not result.hard_failures

    again = assess_molecule(mol)
    assert again.to_dict() == result.to_dict()
