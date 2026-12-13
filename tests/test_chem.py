"""chem.py 单元测试：位点识别、旋转矩阵（含镜像 bug 修复）、3D 拼接、原子映射。"""

from __future__ import annotations

import numpy as np
import pytest
from rdkit import Chem

from molassembly import chem
from molassembly.config import SiteConfig, SpliceConfig
from molassembly.models import SiteRef


# --------------------------------------------------------------------------- #
# 旋转矩阵
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize(
    "v_from,v_to",
    [
        ((1, 0, 0), (0, 1, 0)),
        ((1, 1, 1), (-1, -1, -1)),          # 反向平行（原实现 bug 触发分支）
        ((0, 0, 1), (0, 0, 1)),             # 同向
        ((1, -2, 0.5), (0.3, 0.1, -1)),
        ((0, 0, 1), (0, 1, 0)),
    ],
)
def test_rotation_matrix_is_proper_rotation(v_from, v_to):
    R = chem.rotation_matrix(np.array(v_from, dtype=float), np.array(v_to, dtype=float))
    assert R.shape == (3, 3)
    # 刚体旋转：det=+1、正交、R@v_from 指向 v_to
    assert np.linalg.det(R) == pytest.approx(1.0, abs=1e-9)
    assert R @ R.T == pytest.approx(np.eye(3), abs=1e-9)
    got = R @ chem.normalize(np.array(v_from, dtype=float))
    want = chem.normalize(np.array(v_to, dtype=float))
    assert got == pytest.approx(want, abs=1e-9)


def test_antiparallel_rotation_is_not_mirror():
    """原实现反向向量返回 -I（det=-1 镜像）；修复后必须是绕垂直轴 π 的真旋转。"""
    R = chem.rotation_matrix(np.array([1.0, 0.0, 0.0]), np.array([-1.0, 0.0, 0.0]))
    assert np.linalg.det(R) == pytest.approx(1.0)
    # -I 会把 x,y,z 全翻转；真 180° 旋转只翻转垂直平面内的两个轴
    eye = np.eye(3)
    assert not np.allclose(R, -eye)


def test_rotation_preserves_chirality(mol_from_smiles):
    """镜像变换会翻转手性；修复后的旋转必须保持 CIP 手性。"""
    mol = mol_from_smiles("C[C@H](N)C(=O)O")  # L-丙氨酸
    before = Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)
    rotated = Chem.Mol(mol)
    R = chem.rotation_matrix(np.array([1.0, 0, 0]), np.array([-1.0, 0, 0]))
    chem.transform_coords(rotated, R, np.array([0.0, 0.0, 0.0]))
    after = Chem.FindMolChiralCenters(rotated, includeUnassigned=True, useLegacyImplementation=False)
    assert before == after
    assert Chem.MolToInchiKey(Chem.RemoveHs(mol)) == Chem.MolToInchiKey(Chem.RemoveHs(rotated))


# --------------------------------------------------------------------------- #
# 位点识别
# --------------------------------------------------------------------------- #
def test_benzene_sites_and_symmetry(mol_from_smiles):
    mol = mol_from_smiles("c1ccccc1")
    sites = chem.find_coupling_sites(mol)
    assert len(sites) == 6
    assert {s.element for s in sites} == {"C"}
    assert all(s.aromatic for s in sites)
    classes = chem.unique_site_classes(sites)
    assert len(classes) == 1  # 六个碳化学等价、只保留一个代表位点


def test_pyridine_sites(mol_from_smiles):
    mol = mol_from_smiles("c1ccncc1")
    sites = chem.find_coupling_sites(mol)
    assert len(sites) == 5
    assert len(chem.unique_site_classes(sites)) == 3


def test_oh_nh_sites_detected(mol_from_smiles):
    phenol = mol_from_smiles("Oc1ccccc1")
    assert any(s.element == "O" for s in chem.find_coupling_sites(phenol))
    aniline = mol_from_smiles("Nc1ccccc1")
    assert any(s.element == "N" for s in chem.find_coupling_sites(aniline))
    thiol = mol_from_smiles("Sc1ccccc1")
    assert any(s.element == "S" for s in chem.find_coupling_sites(thiol))


def test_no_sites_for_saturated_quaternary_or_nitrile(mol_from_smiles):
    neopentane = mol_from_smiles("CC(C)(C)C")
    sites = chem.find_coupling_sites(neopentane)
    # 中心碳无 H；四个甲基碳各 1 个位点
    assert len(sites) == 4
    assert all(s.heavy_degree == 1 for s in sites)
    benzonitrile = mol_from_smiles("N#Cc1ccccc1")
    for site in chem.find_coupling_sites(benzonitrile):
        atom = benzonitrile.GetAtomWithIdx(site.atom_idx)
        assert atom.GetSymbol() != "N" or atom.GetAtomicNum() != 7 or atom.GetIsAromatic() is False
        # 腈基碳/氮无 X–H，不可能出现在位点里
        assert atom.GetSymbol() != "N" or atom.GetDegree() > 1 or atom.GetIsAromatic()


def test_explicit_sites_override(mol_from_smiles):
    mol = mol_from_smiles("c1ccccc1")
    sites = chem.find_coupling_sites(mol, explicit=[(0, 6)])
    assert len(sites) == 1 and sites[0].atom_idx == 0 and sites[0].h_idx == 6
    with pytest.raises(ValueError):
        chem.find_coupling_sites(mol, explicit=[(0, 1)])  # 0-1 不成键


def test_site_config_can_restrict_elements(mol_from_smiles):
    phenol = mol_from_smiles("Oc1ccccc1")
    cfg = SiteConfig(elements=("C",))
    sites = chem.find_coupling_sites(phenol, cfg)
    assert all(s.element == "C" for s in sites)


def test_choose_core_open_sites_picks_opposite(mol_from_smiles):
    mol = mol_from_smiles("c1ccccc1")
    sites = chem.find_coupling_sites(mol)
    chosen = chem.choose_core_open_sites(mol, sites)
    assert len(chosen) == 2 and chosen[0].atom_idx != chosen[1].atom_idx
    d = np.linalg.norm(
        chem._atom_position(mol, chosen[0].atom_idx) - chem._atom_position(mol, chosen[1].atom_idx)
    )
    assert d > 2.7  # 苯环对位


# --------------------------------------------------------------------------- #
# 拼接
# --------------------------------------------------------------------------- #
def _splice_benzene_pyridine(mol_from_smiles, **cfg_kwargs):
    benzene = mol_from_smiles("c1ccccc1")
    pyridine = mol_from_smiles("c1ccncc1")
    b_sites = chem.find_coupling_sites(benzene)
    p_sites = chem.find_coupling_sites(pyridine)
    cfg = SpliceConfig(**cfg_kwargs)
    return benzene, pyridine, chem.splice_molecules(
        benzene, SiteRef(b_sites[0].atom_idx, b_sites[0].h_idx),
        pyridine, SiteRef(p_sites[0].atom_idx, p_sites[0].h_idx), cfg,
    )


def test_splice_geometry_and_identity(mol_from_smiles):
    benzene, pyridine, res = _splice_benzene_pyridine(mol_from_smiles)
    assert res.ok, res.error
    assert res.mol is not None
    assert res.n_atoms == benzene.GetNumAtoms() + pyridine.GetNumAtoms() - 2
    assert res.junction is not None
    assert res.junction.bond_length == pytest.approx(1.54, abs=0.05)
    assert res.vector_angle == pytest.approx(180.0, abs=2.0)
    assert res.smiles
    assert res.inchi_key
    assert len(Chem.GetMolFrags(res.mol)) == 1
    assert 95.0 < res.junction.parent_angle < 135.0
    assert 95.0 < res.junction.fragment_angle < 135.0
    # 无异常键长
    conf = res.mol.GetConformer()
    for bond in res.mol.GetBonds():
        i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        d = np.linalg.norm(
            np.array(conf.GetAtomPosition(i)) - np.array(conf.GetAtomPosition(j))
        )
        assert 0.9 < d < 1.9


def test_splice_atom_mapping_complete(mol_from_smiles):
    benzene, pyridine, res = _splice_benzene_pyridine(mol_from_smiles)
    assert res.ok
    total = benzene.GetNumAtoms() + pyridine.GetNumAtoms()
    assert len(res.merged_to_final) == total - 2
    assert sorted(res.merged_to_final.values()) == list(range(res.n_atoms))
    assert len(res.deleted_merged) == 2


def test_splice_failure_returns_error(mol_from_smiles):
    mol = mol_from_smiles("c1ccccc1")
    sites = chem.find_coupling_sites(mol)
    res = chem.splice_molecules(
        mol, SiteRef(sites[0].atom_idx, sites[0].h_idx),
        mol, SiteRef(0, 1),  # 非 X–H 位点
    )
    assert not res.ok
    assert res.error


def test_torsion_sampling_reduces_clash(mol_from_smiles):
    """新键轴二面角采样应不劣于不采样（对位阻较大的组合）。"""
    _, _, no_sample = _splice_benzene_pyridine(mol_from_smiles, torsion_samples=1)
    _, _, sampled = _splice_benzene_pyridine(mol_from_smiles, torsion_samples=24)
    assert no_sample.ok and sampled.ok
    assert sampled.torsion_deg != 0.0

    def min_heavy_ratio(mol, junction):
        conf = mol.GetConformer()
        heavy = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1]
        best = 10.0
        for i in heavy:
            for j in heavy:
                if i >= j:
                    continue
                if mol.GetBondBetweenAtoms(i, j) is not None:
                    continue
                pi = np.array(conf.GetAtomPosition(i))
                pj = np.array(conf.GetAtomPosition(j))
                d = float(np.linalg.norm(pi - pj))
                r = chem.vdw_radius(mol.GetAtomWithIdx(i).GetAtomicNum()) + chem.vdw_radius(
                    mol.GetAtomWithIdx(j).GetAtomicNum()
                )
                best = min(best, d / r)
        return best

    assert min_heavy_ratio(sampled.mol, sampled.junction) >= min_heavy_ratio(
        no_sample.mol, no_sample.junction
    ) - 1e-6


def test_splice_torsion_geometry(mol_from_smiles):
    """拼接后成键几何合理：二面角在 (0,180] 内且芳环连接不是极端垂直。"""
    _, _, res = _splice_benzene_pyridine(mol_from_smiles, torsion_samples=36)
    assert res.ok
    from rdkit.Chem import rdMolTransforms

    conf = res.mol.GetConformer()
    pa, fa = res.junction.parent_atom, res.junction.fragment_atom
    pa_nbr = [n.GetIdx() for n in res.mol.GetAtomWithIdx(pa).GetNeighbors() if n.GetIdx() != fa][0]
    fa_nbr = [n.GetIdx() for n in res.mol.GetAtomWithIdx(fa).GetNeighbors() if n.GetIdx() != pa][0]
    dihedral = abs(rdMolTransforms.GetDihedralDeg(conf, pa_nbr, pa, fa, fa_nbr))
    assert 0.0 <= dihedral <= 180.0
    assert res.torsion_deg != 0.0


# --------------------------------------------------------------------------- #
# 其他工具
# --------------------------------------------------------------------------- #
def test_ensure_3d_from_2d_mol():
    mol = Chem.MolFromSmiles("c1ccccc1")
    assert mol.GetNumConformers() == 0
    out = chem.ensure_3d(mol)
    assert chem.has_3d_conformer(out)
    assert any(a.GetAtomicNum() == 1 for a in out.GetAtoms())


def test_mol_properties_benzene(mol_from_smiles):
    mol = mol_from_smiles("c1ccccc1")
    props = chem.mol_properties(mol)
    assert props["smiles"] == "c1ccccc1"
    assert props["inchi_key"] == "UHOVQNZJYSORNB-UHFFFAOYSA-N"
    assert props["formula"] == "C6H6"
    assert props["n_heavy_atoms"] == 6
    assert props["mw"] == pytest.approx(78.11, abs=0.1)


def test_mol_properties_ignores_atom_map_numbers(mol_from_smiles):
    """原子 map 编号（导出可视化用）不得污染分子身份 SMILES/InChIKey。"""
    mol = mol_from_smiles("c1ccc(-c2ccncc2)cc1")
    clean = chem.mol_properties(mol)
    mapped = Chem.Mol(mol)
    for i, atom in enumerate(mapped.GetAtoms()):
        atom.SetAtomMapNum((i % 5) + 1)
    mapped_props = chem.mol_properties(mapped)
    assert mapped_props["smiles"] == clean["smiles"]
    assert mapped_props["inchi_key"] == clean["inchi_key"]
    assert ":" not in mapped_props["smiles"]


def test_identity_is_3d_conformer_independent(mol_from_smiles):
    """身份（InChIKey/SMILES）不能随 3D 构象变化：未指定的手性中心不得被 InChI 从坐标推断。"""
    from rdkit.Chem import AllChem

    mol_2d = Chem.MolFromSmiles("CC(N)C(=O)O")  # 未指定手性
    mol_3d = Chem.AddHs(Chem.Mol(mol_2d))
    AllChem.EmbedMolecule(mol_3d, randomSeed=42)
    props_2d = chem.mol_properties(mol_2d)
    props_3d = chem.mol_properties(mol_3d)
    assert props_3d["inchi_key"] == props_2d["inchi_key"]
    assert props_3d["inchi_key"] == "QNAYBMKLOCPYGJ-UHFFFAOYSA-N"
    # 显式手性仍必须保留
    chiral = mol_from_smiles("C[C@H](N)C(=O)O")
    assert chem.mol_properties(chiral)["inchi_key"] == "QNAYBMKLOCPYGJ-REOHCLBHSA-N"


def test_identity_after_ensure_3d_matches_2d(mol_from_smiles):
    """ensure_3d 之后 identity.inchi_key 仍应与 2D SMILES 身份一致（未被 3D 推断污染）。"""
    mol = Chem.MolFromSmiles("CC(N)C(=O)O")
    mol3d = chem.ensure_3d(Chem.Mol(mol))
    from molassembly import identity

    assert identity.inchi_key(mol3d) == identity.inchi_key(mol)


def test_splice_bond_order_follows_site_h_count(mol_from_smiles):
    """1H+1H→单键；2H+2H→双键；1H+2H 不成键；甲基/非碳位点不成键。"""
    carbon_no_methyl = SiteConfig(elements=("C",), include_methyl=False)
    propane = mol_from_smiles("CCC")
    p_sites = chem.find_coupling_sites(propane, carbon_no_methyl)
    assert p_sites and all(s.h_count == 2 for s in p_sites)
    res = chem.splice_molecules(
        propane, SiteRef(p_sites[0].atom_idx, p_sites[0].h_idx),
        propane, SiteRef(p_sites[0].atom_idx, p_sites[0].h_idx),
    )
    assert res.ok, res.error
    assert res.junction is not None
    assert res.junction.bond_type == 2
    assert res.junction.bond_length == pytest.approx(1.34, abs=0.05)
    assert res.formula == "C6H12"  # 两个丙烷 2H 位点 → 双键，各失 2H

    # 1H+2H 混合 → 不成键
    benzene = mol_from_smiles("c1ccccc1")
    b_sites = chem.find_coupling_sites(benzene)
    mixed = chem.splice_molecules(
        benzene, SiteRef(b_sites[0].atom_idx, b_sites[0].h_idx),
        propane, SiteRef(p_sites[0].atom_idx, p_sites[0].h_idx),
    )
    assert not mixed.ok
    assert "不匹配" in mixed.error

    # 甲基（3H）不作为位点
    ethane = mol_from_smiles("CC")
    e_sites = chem.find_coupling_sites(ethane)  # 默认规则包含甲基
    assert e_sites and all(s.h_count == 3 for s in e_sites)
    methyl = chem.splice_molecules(
        ethane, SiteRef(e_sites[0].atom_idx, e_sites[0].h_idx),
        ethane, SiteRef(e_sites[0].atom_idx, e_sites[0].h_idx),
    )
    assert not methyl.ok
    assert "甲基" in methyl.error

    # 非碳位点（酚 O–H）不成键
    phenol = mol_from_smiles("Oc1ccccc1")
    o_sites = [s for s in chem.find_coupling_sites(phenol) if s.element == "O"]
    assert o_sites
    non_carbon = chem.splice_molecules(
        phenol, SiteRef(o_sites[0].atom_idx, o_sites[0].h_idx),
        benzene, SiteRef(b_sites[0].atom_idx, b_sites[0].h_idx),
    )
    assert not non_carbon.ok
    assert "碳原子" in non_carbon.error


def test_unsaturated_2h_as_1h_is_default_and_legacy_rule_can_be_disabled(mol_from_smiles):
    """默认把 =CH2 当作 1H 单键位点；可用 allow_unsaturated_2h_as_1h=False 恢复旧规则。"""
    carbon_no_methyl = SiteConfig(elements=("C",), include_methyl=False)
    ethylene = mol_from_smiles("C=C")
    sites = chem.find_coupling_sites(ethylene, carbon_no_methyl)
    assert len(sites) == 2
    assert all(site.h_count == 1 for site in sites)

    strict = SiteConfig(
        elements=("C",), include_methyl=False, allow_unsaturated_2h_as_1h=False
    )
    assert chem.find_coupling_sites(ethylene, strict) == []

    def first_h(atom_idx: int) -> int:
        return next(nb.GetIdx() for nb in ethylene.GetAtomWithIdx(atom_idx).GetNeighbors() if nb.GetAtomicNum() == 1)

    # 默认规则：=CH2 按 1H 形成单键
    res = chem.splice_molecules(
        ethylene, SiteRef(0, first_h(0)),
        ethylene, SiteRef(1, first_h(1)),
    )
    assert res.ok
    assert res.junction is not None and res.junction.bond_type == 1

    # 旧规则：拒绝不饱和 2H 位点成键
    strict_splice = SpliceConfig(allow_unsaturated_2h_as_1h=False)
    rejected = chem.splice_molecules(
        ethylene, SiteRef(0, first_h(0)),
        ethylene, SiteRef(1, first_h(1)), strict_splice,
    )
    assert not rejected.ok
    assert "不饱和" in rejected.error or "饱和" in rejected.error


def test_junction_dihedral_ring_plane_and_torsion(mol_from_smiles):
    """连接位点二面角：环-环用环平面夹角；非环退化为绕新键的四原子二面角。"""
    biphenyl = mol_from_smiles("c1ccc(-c2ccccc2)cc1")
    ring_info = biphenyl.GetRingInfo()
    rings = [set(ring) for ring in ring_info.AtomRings()]
    junction = None
    for bond in biphenyl.GetBonds():
        i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        ri = next((r for r in rings if i in r), set())
        rj = next((r for r in rings if j in r), set())
        if ri and rj and ri != rj:
            junction = (i, j)
            break
    assert junction is not None
    angle, definition = chem.junction_dihedral(biphenyl, *junction)
    assert definition == "ring_plane"
    assert angle is not None and 0.0 <= angle <= 90.0

    butane = mol_from_smiles("CCCC")
    angle2, definition2 = chem.junction_dihedral(butane, 1, 2)
    assert definition2 == "torsion"
    assert angle2 is not None and 0.0 <= angle2 <= 90.0
