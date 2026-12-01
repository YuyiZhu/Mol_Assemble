"""identity.py 单元测试：多语义分子标识/去重键。"""

from __future__ import annotations

from rdkit import Chem

from molassembly import chem, identity


def _mol(smi: str) -> Chem.Mol:
    mol = Chem.MolFromSmiles(smi)
    assert mol is not None
    return mol


def test_inchi_key_matches_project_identity_convention():
    """identity.inchi_key 必须与 chem.mol_properties 的口径一致（含剥离 atom map）。"""
    mol = _mol("c1ccc(-c2ccncc2)cc1")
    props = chem.mol_properties(mol)
    assert identity.inchi_key(mol) == props["inchi_key"]
    assert identity.canonical_smiles(mol) == props["smiles"]


def test_atom_order_and_serialization_do_not_change_keys():
    a = _mol("c1ccc(-c2ccccc2)cc1")
    b = _mol("c1cc(-c2ccccc2)ccc1")
    for mode in ("inchi_key", "inchi", "smiles", "connectivity", "tautomer"):
        assert identity.dedupe_key(a, mode) == identity.dedupe_key(b, mode), mode


def test_stereo_modes():
    l = _mol("C[C@H](N)C(=O)O")
    d = _mol("C[C@@H](N)C(=O)O")
    unk = _mol("CC(N)C(=O)O")
    # 含立体：L/D 区分，且都区别于未指定
    assert identity.dedupe_key(l, "inchi_key") != identity.dedupe_key(d, "inchi_key")
    assert identity.dedupe_key(l, "smiles") != identity.dedupe_key(d, "smiles")
    # 只按连接性：三者相同
    assert identity.dedupe_key(l, "connectivity") == identity.dedupe_key(d, "connectivity")
    assert identity.dedupe_key(l, "connectivity") == identity.dedupe_key(unk, "connectivity")


def test_tautomer_mode_merges_keto_enol_but_inchikey_does_not():
    keto = _mol("CC(=O)CC(=O)C")
    enol = _mol("CC(O)=CC(=O)C")
    assert identity.dedupe_key(keto, "inchi_key") != identity.dedupe_key(enol, "inchi_key")
    assert identity.dedupe_key(keto, "tautomer") == identity.dedupe_key(enol, "tautomer")


def test_isotope_stripping():
    iso = _mol("[13CH]1=CC=CC=C1")
    plain = _mol("c1ccccc1")
    assert identity.dedupe_key(iso, "inchi_key") != identity.dedupe_key(plain, "inchi_key")
    assert identity.canonical_smiles(identity.strip_isotopes(iso)) == identity.canonical_smiles(plain)
    assert identity.dedupe_key(iso, "connectivity") == identity.dedupe_key(plain, "connectivity")


def test_molhash_families_stable_and_json_friendly():
    mol = _mol("c1ccc(-c2ccncc2)cc1")
    a = identity.identity_keys(mol)
    b = identity.identity_keys(_mol("c1cc(-c2ccncc2)ccc1"))
    assert a.keys() == b.keys()
    for key in ("inchi", "inchi_key", "smiles", "tautomer_key", "formula"):
        assert a[key] and a[key] == b[key], key
    assert a["molhash_CanonicalSmiles"] == b["molhash_CanonicalSmiles"]
    assert a["molhash_AnonymousGraph"] and a["molhash_NetCharge"] == "0"
    import json

    json.dumps(a)  # 必须可 JSON 序列化


def test_same_molecule_and_modes_table():
    a = _mol("C[C@H](N)C(=O)O")
    b = _mol("CC(N)C(=O)O")
    assert identity.same_molecule(a, a)
    assert not identity.same_molecule(a, b, "inchi_key")
    assert identity.same_molecule(a, b, "connectivity")
    assert "inchi_key" in identity.DEDUPE_MODES
    assert "tautomer" in identity.DEDUPE_MODES


def test_invalid_inputs_do_not_raise():
    assert identity.inchi_key(None) == ""
    assert identity.canonical_smiles(None) == ""
    assert identity.dedupe_key(None, "inchi_key") == ""
    assert identity.identity_keys(None)["formula"] == ""
    try:
        identity.dedupe_key(_mol("CCO"), "not-a-mode")
    except ValueError:
        pass
    else:  # pragma: no cover
        raise AssertionError("未知 mode 应抛 ValueError")


def test_fixed_h_inchi_differs_and_key_can_be_computed():
    mol = _mol("CC(=O)CC(=O)C")
    std = identity.inchi_string(mol)
    fixed = identity.inchi_string(mol, fixed_h=True)
    assert std.startswith("InChI=1S/")
    assert fixed.startswith("InChI=1/")
    assert identity.inchi_key_from_string(fixed)
