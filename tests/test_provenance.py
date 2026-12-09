"""provenance.py 单元测试：原子来源、装配链、回放重建、导出。"""

from __future__ import annotations

import json

import pytest
from rdkit import Chem

from molassembly import chem, provenance
from molassembly.config import CoreSpec, SpliceConfig
from molassembly.db import Database
from molassembly.fragments import FragmentLibrary
from molassembly.models import (
    AtomSource,
    Kind,
    OpenSite,
    ProductRecord,
    SiteRef,
    Status,
    atom_sources_from_json,
    atom_sources_to_json,
    open_sites_from_json,
    open_sites_to_json,
    utcnow_str,
)

# --------------------------------------------------------------------------- #
# fixture：核心 + 手工拼接一条链写入 DB
# --------------------------------------------------------------------------- #
def _seed_record(core, run_id: str) -> ProductRecord:
    now = utcnow_str()
    return ProductRecord(
        run_id=run_id, kind=Kind.CORE.value, layer=0,
        seed_fragment_ids=core.seed_fragment_ids,
        smiles=core.smiles, inchi_key=core.inchi_key, molblock=core.molblock,
        formula=core.formula, n_atoms=core.n_atoms, n_heavy_atoms=core.n_heavy_atoms,
        exact_mass=core.exact_mass, mw=core.mw,
        atom_sources=core.atom_sources, open_sites=core.open_sites,
        seed_json=core.seed_json, status=Status.CORE.value,
        created_at=now, updated_at=now,
    )


def _extend_record(
    parent: ProductRecord,
    parent_mol: Chem.Mol,
    parent_sources,
    fragment_id: str,
    fragment_mol: Chem.Mol,
    parent_site: SiteRef,
    fragment_site: SiteRef,
    output_mol,
    kind: str,
    layer: int,
    run_id: str,
    side: str,
) -> ProductRecord:
    now = utcnow_str()
    return ProductRecord(
        run_id=run_id, kind=kind, layer=layer, parent_id=parent.product_id,
        fragment_id=fragment_id, depth_l=1 if side == "L" else 0,
        depth_r=0 if side == "L" else 1,
        smiles=output_mol["smiles"], inchi_key=output_mol["inchi_key"],
        molblock=output_mol["molblock"], formula=output_mol["formula"],
        n_atoms=output_mol["n_atoms"], n_heavy_atoms=output_mol["n_heavy_atoms"],
        exact_mass=output_mol["exact_mass"], mw=output_mol["mw"], bond_type=1,
        site_parent_atom=parent_site.atom_idx, site_parent_h=parent_site.h_idx,
        site_fragment_atom=fragment_site.atom_idx, site_fragment_h=fragment_site.h_idx,
        side=side, atom_sources=output_mol["sources"],
        open_sites=[], status=Status.INTERMEDIATE.value if kind != Kind.PRODUCT.value else Status.PASS.value,
        created_at=now, updated_at=now,
    )


@pytest.fixture()
def chain_db(tmp_path):
    """构建 core(苯) -> 左臂接噻吩(arm) -> 右臂接吡啶(product) 的链并写入 DB。"""
    lib = FragmentLibrary()
    benzene = lib.add_from_smiles("苯", "c1ccccc1")
    thiophene = lib.add_from_smiles("噻吩", "c1ccsc1")
    pyridine = lib.add_from_smiles("吡啶", "c1ccncc1")

    core = provenance.build_core(CoreSpec(core_id="bz", units=[benzene.fragment_id]), lib)
    assert core.ok and core.mol is not None

    db = Database(tmp_path / "prov.db")
    run_id = "test-run"
    db.create_run(run_id, {"layers": 1}, started_at=utcnow_str())
    seed_rec = _seed_record(core, run_id)
    seed_id = db.insert_product(seed_rec)
    seed_rec.product_id = seed_id
    assert seed_id is not None

    # 左臂：seed 的 L 位点 + 噻吩的第一个位点
    t_mol = chem.load_molblock(thiophene.molblock)
    t_site = thiophene.sites[0]
    left = chem.splice_molecules(
        core.mol, SiteRef(core.open_sites[0].atom_idx, core.open_sites[0].h_idx),
        t_mol, SiteRef(t_site.atom_idx, t_site.h_idx), SpliceConfig(),
    )
    assert left.ok and left.mol is not None
    left_sources = provenance.merge_atom_sources(core.atom_sources, thiophene.fragment_id, left)
    props = chem.mol_properties(left.mol)
    left_rec = _extend_record(
        seed_rec, core.mol, core.atom_sources, thiophene.fragment_id, t_mol,
        SiteRef(core.open_sites[0].atom_idx, core.open_sites[0].h_idx),
        SiteRef(t_site.atom_idx, t_site.h_idx),
        props | {"sources": left_sources, "molblock": left.molblock}, Kind.ARM.value, 1, run_id, "L",
    )
    left_rec.molblock = left.molblock
    left_id = db.insert_product(left_rec)
    left_rec.product_id = left_id

    # 右臂：seed 的 R 位点 + 吡啶第一个位点，得到 product
    p_mol = chem.load_molblock(pyridine.molblock)
    p_site = pyridine.sites[0]
    right = chem.splice_molecules(
        left.mol, SiteRef(left.merged_to_final[core.open_sites[1].atom_idx],
                          left.merged_to_final[core.open_sites[1].h_idx]),
        p_mol, SiteRef(p_site.atom_idx, p_site.h_idx), SpliceConfig(),
    )
    assert right.ok and right.mol is not None
    right_sources = provenance.merge_atom_sources(left_sources, pyridine.fragment_id, right)
    props2 = chem.mol_properties(right.mol)
    prod_rec = _extend_record(
        left_rec, left.mol, left_sources, pyridine.fragment_id, p_mol,
        SiteRef(right.junction.parent_site_atom, right.junction.parent_site_h),
        SiteRef(p_site.atom_idx, p_site.h_idx),
        props2 | {"sources": right_sources, "molblock": right.molblock}, Kind.PRODUCT.value, 1, run_id, "R",
    )
    prod_rec.molblock = right.molblock
    prod_rec.open_sites = []
    prod_id = db.insert_product(prod_rec)
    prod_rec.product_id = prod_id
    assert prod_id is not None
    yield db, lib, seed_rec, left_rec, prod_rec
    db.close()


# --------------------------------------------------------------------------- #
# 原子来源
# --------------------------------------------------------------------------- #
def test_atom_source_rle_roundtrip():
    sources = [AtomSource("A", 0), AtomSource("A", 1), AtomSource("A", 2), AtomSource("B", 0), AtomSource("A", 3)]
    text = atom_sources_to_json(sources)
    assert json.loads(text) == [["A", 0, 3], ["B", 0, 1], ["A", 3, 1]]
    back = atom_sources_from_json(text)
    assert [(s.fragment_id, s.frag_atom_idx) for s in back] == [
        (s.fragment_id, s.frag_atom_idx) for s in sources
    ]
    assert atom_sources_from_json("") == []


def test_open_sites_roundtrip():
    sites = [OpenSite(1, 2, "L"), OpenSite(3, 4, "R")]
    assert open_sites_from_json(open_sites_to_json(sites)) == sites


def test_build_core_single_fragment():
    lib = FragmentLibrary()
    benzene = lib.add_from_smiles("苯", "c1ccccc1")
    core = provenance.build_core(CoreSpec(core_id="bz", units=[benzene.fragment_id]), lib)
    assert core.ok and core.mol is not None
    assert core.n_atoms == 12
    assert len(core.open_sites) == 2
    assert {s.side for s in core.open_sites} == {"L", "R"}
    assert len(core.atom_sources) == core.n_atoms
    assert set(provenance.source_statistics(core.atom_sources)) == {benzene.fragment_id}
    seed = json.loads(core.seed_json)
    assert seed["units"] == [benzene.fragment_id]
    assert len(seed["open_sites"]) == 2


def test_build_core_two_fragments():
    lib = FragmentLibrary()
    pyridine = lib.add_from_smiles("吡啶", "c1ccncc1")
    thiophene = lib.add_from_smiles("噻吩", "c1ccsc1")
    core = provenance.build_core(
        CoreSpec(core_id="dual", units=[pyridine.fragment_id, thiophene.fragment_id], joins=[(0, 0)]), lib
    )
    assert core.ok and core.mol is not None
    assert core.n_atoms == pyridine.n_atoms + thiophene.n_atoms - 2
    stats = provenance.source_statistics(core.atom_sources)
    assert set(stats) == {pyridine.fragment_id, thiophene.fragment_id}
    assert len(core.open_sites) == 2
    assert core.join_junction is not None
    assert core.join_junction.bond_length == pytest.approx(1.54, abs=0.05)


def test_build_core_invalid_units():
    lib = FragmentLibrary()
    benzene = lib.add_from_smiles("苯", "c1ccccc1")
    bad = provenance.build_core(CoreSpec(core_id="x", units=["not-exist"]), lib)
    assert not bad.ok and bad.error
    bad2 = provenance.build_core(
        CoreSpec(core_id="x", units=[benzene.fragment_id, benzene.fragment_id]), lib
    )
    assert not bad2.ok and "joins" in bad2.error


# --------------------------------------------------------------------------- #
# 可信追溯 + 回放
# --------------------------------------------------------------------------- #
def test_lineage_and_trace_output(chain_db):
    db, lib, seed, left, prod = chain_db
    text = provenance.format_lineage(db, prod.product_id, lib)
    assert "装配链" in text
    assert f"#{seed.product_id}" in text
    assert f"#{left.product_id}" in text
    assert "片段原子来源统计" in text
    atom_text = provenance.trace_atom(db, prod.product_id, 0)
    assert "来源片段" in atom_text
    tree = provenance.format_children_tree(db, seed.product_id, library=lib)
    assert f"#{left.product_id}" in tree


def test_verify_provenance_ok(chain_db):
    db, lib, _seed, _left, prod = chain_db
    report = provenance.verify_provenance(db, lib, prod.product_id)
    assert report["ok"], report["errors"]
    assert report["n_atoms"] == len(prod.atom_sources)


def test_replay_product_ok(chain_db):
    db, lib, _seed, _left, prod = chain_db
    replay = provenance.replay_product(db, lib, prod.product_id)
    assert replay.ok, replay.error
    assert replay.final_inchi_key == prod.inchi_key
    assert [s["inchi_key_match"] for s in replay.steps] == [True, True, True]


def test_verify_provenance_detects_corruption(chain_db):
    db, lib, _seed, left, prod = chain_db
    # 破坏中间节点的新键父原子索引
    assert db.update_product(left.product_id, site_parent_atom=999)
    report = provenance.verify_provenance(db, lib, prod.product_id)
    assert not report["ok"]
    assert report["errors"]


def test_replay_unknown_product(chain_db):
    db, lib, *_ = chain_db
    replay = provenance.replay_product(db, lib, 99999)
    assert not replay.ok and "不存在" in replay.error


# --------------------------------------------------------------------------- #
# 导出
# --------------------------------------------------------------------------- #
def test_export_sdf_csv_jsonl(chain_db, tmp_path):
    db, lib, seed, left, prod = chain_db
    sdf_path = tmp_path / "out.sdf"
    n = provenance.export_sdf(db, sdf_path, filters={"kind": Kind.PRODUCT.value})
    assert n == 1
    text = sdf_path.read_text(encoding="utf-8")
    assert "$$$$" in text
    assert "atom_sources_rle" in text
    assert prod.inchi_key in text
    # SDF 可被 RDKit 读回
    suppl = Chem.SDMolSupplier(str(sdf_path), removeHs=False)
    mols = [m for m in suppl if m is not None]
    assert len(mols) == 1
    assert mols[0].GetProp("inchi_key") == prod.inchi_key

    csv_path = tmp_path / "out.csv"
    assert provenance.export_csv(db, csv_path) == 1
    header = csv_path.read_text(encoding="utf-8").splitlines()[0]
    assert "product_id" in header and "atom_sources" not in header

    jsonl_path = tmp_path / "out.jsonl"
    assert provenance.export_jsonl(db, jsonl_path, include_molblock=False) == 1
    data = json.loads(jsonl_path.read_text(encoding="utf-8").splitlines()[0])
    assert data["inchi_key"] == prod.inchi_key
    assert "atom_sources_rle" in data and "molblock" not in data


def test_depict_provenance_svg(chain_db):
    db, lib, _seed, _left, prod = chain_db
    svg = provenance.depict_provenance_svg(prod, size=(400, 300))
    assert svg.startswith("<?xml") or svg.startswith("<svg") or "<svg" in svg
    assert "svg" in svg


def test_verify_replay_handles_new_stereocenters_across_serialization(tmp_path):
    """回归：arm 分子以 molblock 跨进程传递；回放必须模拟该序列化边界。

    含手性中心的核心 + 两层组合会生成"新手性中心"；若回放直接用内存分子拼接，
    父分子的显式立体标签与组装时不一致，verify 会误报 InChIKey mismatch。
    """
    from molassembly.assembly import run_assembly
    from molassembly.config import AssemblyConfig, CoreSpec
    from molassembly.db import Database
    from molassembly.fragments import FragmentLibrary

    db = Database(tmp_path / "stereo.db")
    try:
        lib = FragmentLibrary()
        core = lib.add_from_smiles("chiral-core", "C1[C@H]2CC[C@@H]1C2")
        arm = lib.add_from_smiles("benzene", "c1ccccc1")
        for frag in (core, arm):
            db.upsert_fragment(frag)
        # 选两个 1H 位点作核心开放位点，与 1H 苯端基形成单键（新产生手性中心）
        one_h = [i for i, site in enumerate(core.sites) if site.h_count == 1]
        assert len(one_h) >= 2
        cfg = AssemblyConfig(
            core=CoreSpec(core_id="chiral", units=[core.fragment_id], open_sites=one_h[:2]),
            layers=1,
            fragment_ids=[arm.fragment_id],
            n_workers=1,
            chunk_size=16,
            max_products=20,
        )
        result = run_assembly(db, lib, cfg)
        assert result.ok, result.error
        products = db.list_products(kind="product", limit=5)
        assert products
        for product in products:
            report = provenance.verify_provenance(db, lib, product.product_id)
            assert report["ok"], report["errors"]
    finally:
        db.close()


def test_build_core_two_fragments_double_bond():
    """两片段 core 的 2H+2H 连接应为双键；显式 join_bond_type=2 也应生效。"""
    lib = FragmentLibrary()
    ring = lib.add_from_smiles("环己烷", "C1CCCCC1")
    assert ring.sites and all(site.h_count == 2 for site in ring.sites)
    auto = provenance.build_core(
        CoreSpec(core_id="dbl-auto", units=[ring.fragment_id, ring.fragment_id], joins=[(0, 0)]), lib
    )
    forced = provenance.build_core(
        CoreSpec(
            core_id="dbl-forced",
            units=[ring.fragment_id, ring.fragment_id],
            joins=[(0, 0)],
            join_bond_type=2,
        ),
        lib,
    )
    for core in (auto, forced):
        assert core.ok, core.error
        assert core.join_junction is not None
        assert core.join_junction.bond_type == 2
        assert core.join_junction.bond_length == pytest.approx(1.34, abs=0.03)
        seed = json.loads(core.seed_json)
        assert seed["join_bond_type"] in (0, 2)


def test_build_core_two_fragments_explicit_single_conflicts_with_double_sites():
    lib = FragmentLibrary()
    ring = lib.add_from_smiles("环己烷", "C1CCCCC1")
    result = provenance.build_core(
        CoreSpec(
            core_id="conflict",
            units=[ring.fragment_id, ring.fragment_id],
            joins=[(0, 0)],
            join_bond_type=1,
        ),
        lib,
    )
    assert not result.ok
    assert "H 数规则" in result.error
