"""fragments.py 单元测试：构建、位点、稳定 ID、JSON 持久化、payload 往返。"""

from __future__ import annotations

import json

import pytest
from rdkit import Chem

from molassembly.config import SiteConfig
from molassembly.fragments import FragmentLibrary, make_fragment_id
from molassembly.models import FragmentSpec, SiteSpec


def test_add_from_smiles_basic():
    lib = FragmentLibrary()
    frag = lib.add_from_smiles("苯", "c1ccccc1")
    assert isinstance(frag, FragmentSpec)
    assert frag.name == "苯"
    assert frag.inchi_key == "UHOVQNZJYSORNB-UHFFFAOYSA-N"
    assert frag.formula == "C6H6"
    assert frag.n_atoms == 12
    assert len(frag.sites) == 6
    assert frag.props["n_site_classes"] == 1
    assert frag.molblock and frag.smiles
    assert lib.get(frag.fragment_id) is frag
    assert frag.fragment_id in lib
    assert len(lib) == 1


def test_fragment_id_is_stable_and_molecule_specific():
    lib1 = FragmentLibrary()
    lib2 = FragmentLibrary()
    a1 = lib1.add_from_smiles("benzene", "c1ccccc1")
    a2 = lib2.add_from_smiles("benzene", "c1ccccc1")
    assert a1.fragment_id == a2.fragment_id
    b = lib2.add_from_smiles("pyridine", "c1ccncc1")
    assert b.fragment_id != a1.fragment_id
    assert make_fragment_id("benzene", a1.inchi_key) == a1.fragment_id


def test_add_duplicate_is_idempotent():
    lib = FragmentLibrary()
    f1 = lib.add_from_smiles("苯", "c1ccccc1")
    f2 = lib.add_from_smiles("苯", "c1ccccc1")
    assert f1 is f2
    assert len(lib) == 1


def test_add_duplicate_with_explicit_id_conflicts():
    lib = FragmentLibrary()
    lib.add_from_smiles("苯", "c1ccccc1", fragment_id="X")
    with pytest.raises(ValueError):
        lib.add_from_smiles("吡啶", "c1ccncc1", fragment_id="X")
    # overwrite=True 可替换
    lib.add_from_smiles("吡啶", "c1ccncc1", fragment_id="X", overwrite=True)
    assert lib.get("X").inchi_key == "JUJWROOIHBZHMG-UHFFFAOYSA-N"


def test_explicit_sites(mol_from_smiles):
    lib = FragmentLibrary()
    frag = lib.add("苯-单位点", mol_from_smiles("c1ccccc1"), explicit_sites=[(0, 6)])
    assert len(frag.sites) == 1
    assert frag.sites[0].atom_idx == 0
    assert frag.sites[0].h_idx == 6


def test_2d_molblock_auto_embed():
    mol = Chem.MolFromSmiles("c1ccncc1")
    block = Chem.MolToMolBlock(mol)  # 无 H、无 3D
    lib = FragmentLibrary()
    frag = lib.add("pyridine", block)
    assert len(frag.sites) == 5


def test_site_config_restricts_elements():
    lib = FragmentLibrary(site_config=SiteConfig(elements=("N", "O")))
    frag = lib.add_from_smiles("苯酚", "Oc1ccccc1")
    assert all(s.element in ("N", "O") for s in frag.sites)


def test_json_roundtrip(tmp_path):
    lib = FragmentLibrary()
    lib.add_from_smiles("苯", "c1ccccc1")
    lib.add_from_smiles("吡啶", "c1ccncc1")
    path = tmp_path / "fragments.json"
    lib.save_json(path)
    data = json.loads(path.read_text(encoding="utf-8"))
    assert len(data["fragments"]) == 2

    lib2 = FragmentLibrary.from_json(path)
    assert len(lib2) == 2
    for fid in lib.ids():
        a = lib.get(fid)
        b = lib2.get(fid)
        assert a.inchi_key == b.inchi_key
        assert a.smiles == b.smiles
        assert len(a.sites) == len(b.sites)
        assert [(s.atom_idx, s.h_idx) for s in a.sites] == [(s.atom_idx, s.h_idx) for s in b.sites]
        assert b.molblock


def test_from_directory(tmp_path):
    benzene = Chem.AddHs(Chem.MolFromSmiles("c1ccccc1"))
    from rdkit.Chem import AllChem

    AllChem.EmbedMolecule(benzene, randomSeed=7)
    (tmp_path / "benzene.mol").write_text(Chem.MolToMolBlock(benzene), encoding="utf-8")
    lib = FragmentLibrary.from_directory(tmp_path)
    assert len(lib) == 1
    frag = lib.fragments[0]
    assert frag.inchi_key == "UHOVQNZJYSORNB-UHFFFAOYSA-N"
    assert len(frag.sites) == 6


def test_payload_roundtrip():
    lib = FragmentLibrary()
    frag = lib.add_from_smiles("噻吩", "c1ccsc1")
    payload = lib.to_payload()
    lib2 = FragmentLibrary.from_payload(payload)
    assert len(lib2) == 1
    frag2 = lib2.get(frag.fragment_id)
    assert frag2.molblock == frag.molblock
    assert [(s.atom_idx, s.h_idx) for s in frag2.sites] == [(s.atom_idx, s.h_idx) for s in frag.sites]


def test_iteration_and_registry():
    lib = FragmentLibrary()
    ids = [lib.add_from_smiles(name, smi).fragment_id for name, smi in [
        ("苯", "c1ccccc1"), ("吡啶", "c1ccncc1"), ("噻吩", "c1ccsc1"),
    ]]
    assert sorted(lib.ids()) == sorted(ids)
    assert len(list(iter(lib))) == 3
    assert lib.maybe_get("不存在") is None
    with pytest.raises(KeyError):
        lib.get("不存在")
    assert isinstance(next(iter(lib)), FragmentSpec)
    assert all(isinstance(s, SiteSpec) for f in lib for s in f.sites)
