"""assembly.py 集成测试：逐层组合、并行确定性、去重、层 0、双片段核心、拒绝与剪枝。"""

from __future__ import annotations

import json

import pytest

from molassembly import provenance
from molassembly.assembly import run_assembly
from molassembly.config import AssemblyConfig, CoreSpec
from molassembly.db import Database
from molassembly.fragments import FragmentLibrary
from molassembly.models import Kind


@pytest.fixture(scope="session")
def small_lib():
    lib = FragmentLibrary()
    lib.add_from_smiles("苯", "c1ccccc1")
    lib.add_from_smiles("吡啶", "c1ccncc1")
    lib.add_from_smiles("噻吩", "c1ccsc1")
    return lib


def _cfg(lib: FragmentLibrary, *, layers: int = 1, workers: int = 1, **kwargs) -> AssemblyConfig:
    ids = lib.ids()
    cfg = AssemblyConfig(
        core=CoreSpec(core_id="bz", units=[ids[0]]),
        layers=layers,
        fragment_ids=ids,
        n_workers=workers,
        chunk_size=16,
    )
    for key, value in kwargs.items():
        if key == "assess":
            for k2, v2 in value.items():
                setattr(cfg.assess, k2, v2)
        else:
            setattr(cfg, key, value)
    return cfg


def _product_keys(db: Database) -> set[str]:
    return {r.inchi_key for r in db.iter_products(kind=Kind.PRODUCT.value)}


def test_run_layers1_basic(small_lib, tmp_path):
    db = Database(tmp_path / "a.db")
    try:
        result = run_assembly(db, small_lib, _cfg(small_lib, layers=1, workers=1))
        assert result.ok, result.error
        st = result.stats
        # 3 片段：臂层 1 共 6 个状态（苯1 + 吡啶3 + 噻吩2）
        assert st["phase_l"]["1"] == 6
        # 左右臂对称去重后 C(6+1,2)=21 个唯一产物
        assert st["final_products"] == 21
        assert st["assessed"] == 21
        assert st["rejected"] == 0
        assert st["splice_fail"] == 0
        assert st["inserted"]["core"] == 1
        assert st["inserted"]["arm"] == 6
        assert st["inserted"]["product"] == 21

        products = list(db.iter_products(kind=Kind.PRODUCT.value))
        assert len(products) == 21
        assert all(p.kind == Kind.PRODUCT.value for p in products)
        assert all(p.layer == 1 and p.depth_l == 1 and p.depth_r == 1 for p in products)
        assert all(p.assessment is not None for p in products)
        assert all(p.status in ("pass", "warn") for p in products)
        assert all(len(p.atom_sources) == p.n_atoms for p in products)
        assert all(len(p.open_sites) == 0 for p in products)
        # 每个产物装配链都是 core -> arm -> product（共 2 次拼接）
        core_id = small_lib.ids()[0]
        for p in products:
            assert core_id in {s.fragment_id for s in p.atom_sources}
            assert len(db.get_ancestors(int(p.product_id))) + 1 == 3
        # 运行记录
        runs = db.list_runs()
        assert len(runs) == 1 and runs[0]["status"] == "completed"
        assert runs[0]["stats"]["final_products"] == 21
        assert result.final_product_ids
    finally:
        db.close()


def test_provenance_of_assembly_product(small_lib, tmp_path):
    db = Database(tmp_path / "p.db")
    try:
        result = run_assembly(db, small_lib, _cfg(small_lib, layers=1, workers=1))
        assert result.ok
        pid = int(result.final_product_ids[0])
        report = provenance.verify_provenance(db, small_lib, pid)
        assert report["ok"], report["errors"]
        replay = provenance.replay_product(db, small_lib, pid)
        assert replay.ok, replay.error
        rec = db.get_product(pid)
        assert replay.final_inchi_key == rec.inchi_key
        chain = db.get_ancestors(pid) + [rec]
        assert [n.kind for n in chain] == [Kind.CORE.value, Kind.ARM.value, Kind.PRODUCT.value]
        assert chain[0].product_id == rec.parent_id or chain[-2].product_id == rec.parent_id
        # 追溯文本
        text = provenance.format_lineage(db, pid, small_lib)
        assert "装配链" in text and "片段原子来源统计" in text
        # 每个产物原子都能追溯到一个已注册片段
        for i, src in enumerate(rec.atom_sources):
            assert db.get_fragment(src.fragment_id) is not None
    finally:
        db.close()


def test_parallel_deterministic(small_lib, tmp_path):
    db1 = Database(tmp_path / "w1.db")
    db2 = Database(tmp_path / "w2.db")
    try:
        r1 = run_assembly(db1, small_lib, _cfg(small_lib, layers=1, workers=1))
        r2 = run_assembly(db2, small_lib, _cfg(small_lib, layers=1, workers=2))
        assert r1.ok and r2.ok
        assert _product_keys(db1) == _product_keys(db2)
        assert r1.stats["final_products"] == r2.stats["final_products"]
        # 并行路径确实启用（n_workers=2）
        assert r2.stats["n_workers"] == 2
    finally:
        db1.close()
        db2.close()


def test_rerun_dedupes_against_db(small_lib, tmp_path):
    db = Database(tmp_path / "d.db")
    try:
        r1 = run_assembly(db, small_lib, _cfg(small_lib, layers=1, workers=1))
        assert r1.ok
        n1 = r1.stats["final_products"]
        r2 = run_assembly(db, small_lib, _cfg(small_lib, layers=1, workers=1))
        assert r2.ok
        assert r2.stats["final_products"] == 0
        assert r2.stats["dedupe_db"] == n1
        assert r2.stats["inserted"]["product"] == 0
        # 去重在评估/入库之前完成，因此不会产生 duplicate-insert 计数
        assert r2.stats["duplicates"]["product"] == 0
        assert len(list(db.iter_products(kind=Kind.PRODUCT.value))) == n1
    finally:
        db.close()


def test_layers_zero_core_is_product(small_lib, tmp_path):
    db = Database(tmp_path / "z.db")
    try:
        cfg = _cfg(small_lib, layers=0, workers=1)
        r = run_assembly(db, small_lib, cfg)
        assert r.ok, r.error
        assert r.stats["final_products"] == 1
        products = list(db.iter_products(kind=Kind.PRODUCT.value))
        assert len(products) == 1
        core = db.get_product_by_inchi_key(products[0].inchi_key, kind=None)
        assert core is not None
        # identity 产物：parent 是 core，分子与 core 相同
        parent = db.get_product(int(products[0].parent_id))
        assert parent is not None and parent.kind == Kind.CORE.value
        assert parent.inchi_key == products[0].inchi_key
        report = provenance.verify_provenance(db, small_lib, int(products[0].product_id))
        assert report["ok"], report["errors"]
        # 再次运行只做去重
        r2 = run_assembly(db, small_lib, _cfg(small_lib, layers=0, workers=1))
        assert r2.ok and r2.stats["final_products"] == 0
        assert r2.stats["dedupe_db"] == 1
    finally:
        db.close()


def test_two_unit_core(small_lib, tmp_path):
    ids = small_lib.ids()
    cfg = AssemblyConfig(
        core=CoreSpec(core_id="dual", units=[ids[1], ids[2]], joins=[(0, 0)]),
        layers=1,
        fragment_ids=ids,
        n_workers=1,
        chunk_size=16,
    )
    db = Database(tmp_path / "c2.db")
    try:
        r = run_assembly(db, small_lib, cfg)
        assert r.ok, r.error
        seeds = [rec for rec in db.iter_products(kind=Kind.CORE.value)]
        assert len(seeds) == 1
        seed = seeds[0]
        assert seed.seed_fragment_ids == [ids[1], ids[2]]
        seed_data = json.loads(seed.seed_json)
        assert seed_data["units"] == [ids[1], ids[2]]
        assert seed_data["joins"] == [[0, 0]]
        assert seed_data["join_junction"]["bond_length"] == pytest.approx(1.54, abs=0.05)
        # 双片段核心产物可回放
        assert r.final_product_ids
        report = provenance.verify_provenance(db, small_lib, int(r.final_product_ids[0]))
        assert report["ok"], report["errors"]
    finally:
        db.close()


def test_max_products_cap(small_lib, tmp_path):
    db = Database(tmp_path / "cap.db")
    try:
        cfg = _cfg(small_lib, layers=1, workers=1, max_products=5)
        r = run_assembly(db, small_lib, cfg)
        assert r.ok
        assert r.stats["final_products"] == 5
        assert r.stats["truncated"] is True
        assert len(list(db.iter_products(kind=Kind.PRODUCT.value))) == 5
    finally:
        db.close()


def test_force_reject_via_config(small_lib, tmp_path):
    db = Database(tmp_path / "rej.db")
    try:
        cfg = _cfg(small_lib, layers=1, workers=1, assess={"max_severe_clashes": -1})
        r = run_assembly(db, small_lib, cfg)
        assert r.ok
        assert r.stats["rejected"] > 0
        assert r.stats["inserted"]["product"] == 0
        assert len(list(db.iter_products(kind=Kind.PRODUCT.value))) == 0
    finally:
        db.close()


def test_not_enough_inner_sites(tmp_path):
    """全部片段只有 1 个位点时无法做 2 层扩张，应给出清晰错误。"""
    lib = FragmentLibrary()
    mol = __import__("rdkit").Chem.AddHs(__import__("rdkit").Chem.MolFromSmiles("c1ccccc1"))
    from rdkit.Chem import AllChem

    AllChem.EmbedMolecule(mol, randomSeed=11)
    lib.add_from_smiles("苯", "c1ccccc1")  # 正常核心（6 个位点）
    one = lib.add(
        "苯-单位点", mol, fragment_id="benzene-mono", explicit_sites=[(0, 6)]
    )
    db = Database(tmp_path / "bad.db")
    try:
        cfg = AssemblyConfig(
            core=CoreSpec(core_id="bz", units=[lib.ids()[0]]),
            layers=2,
            fragment_ids=[one.fragment_id],  # 只有单点片段 → 无法作为内层
        )
        r = run_assembly(db, lib, cfg)
        assert not r.ok
        assert "内层" in r.error
    finally:
        db.close()


def test_growth_strategy_all_enumerates_more(small_lib, tmp_path):
    """growth_site_strategy='all' 应枚举更多延伸位点（不止最远点）。"""
    db1 = Database(tmp_path / "far.db")
    db2 = Database(tmp_path / "all.db")
    try:
        cfg_far = _cfg(small_lib, layers=2, workers=1, max_states_per_layer=30)
        cfg_far.growth_site_strategy = "farthest"
        r_far = run_assembly(db1, small_lib, cfg_far)
        cfg_all = _cfg(small_lib, layers=2, workers=1, max_states_per_layer=30)
        cfg_all.growth_site_strategy = "all"
        r_all = run_assembly(db2, small_lib, cfg_all)
        assert r_far.ok and r_all.ok
        # 臂层 1：farthest 只取每类 1 个延伸点 = 6；
        # all 枚举全部不同原子上的延伸位点 = 5(苯)+12(吡啶 3 类×4)+6(噻吩 2 类×3) = 23
        assert r_far.stats["phase_l"]["1"] == 6
        assert r_all.stats["phase_l"]["1"] == 23
        assert r_all.stats["phase_l"]["1"] > r_far.stats["phase_l"]["1"]
    finally:
        db1.close()
        db2.close()


def test_assess_intermediates(small_lib, tmp_path):
    db = Database(tmp_path / "ai.db")
    try:
        cfg = _cfg(small_lib, layers=1, workers=1)
        cfg.assess_intermediates = True
        r = run_assembly(db, small_lib, cfg)
        assert r.ok
        # 6 个 arm 中间态 + 1 个 core 种子也被评估
        assert r.stats["assessed"] == 21 + 6 + 1
        arms = list(db.iter_products(kind=Kind.ARM.value))
        assert len(arms) == 6
        assert all(a.assessment is not None for a in arms)
        assert all(a.status in ("pass", "warn", "reject") for a in arms)
        cores = list(db.iter_products(kind=Kind.CORE.value))
        assert len(cores) == 1
        assert cores[0].assessment is not None
        assert cores[0].status == "core"  # 角色状态保留 core，评估结果在 assessment/scores 中
    finally:
        db.close()


def test_store_intermediates_false_is_rejected(small_lib, tmp_path):
    db = Database(tmp_path / "si.db")
    try:
        cfg = _cfg(small_lib, layers=1, workers=1)
        cfg.store_intermediates = False
        r = run_assembly(db, small_lib, cfg)
        assert not r.ok
        assert "store_intermediates" in r.error
    finally:
        db.close()


def test_terminal_monotopic_fragment(tmp_path):
    """最外层允许只有 1 个位点的端基片段。"""
    lib = FragmentLibrary()
    mol = __import__("rdkit").Chem.AddHs(__import__("rdkit").Chem.MolFromSmiles("c1ccccc1"))
    from rdkit.Chem import AllChem

    AllChem.EmbedMolecule(mol, randomSeed=13)
    lib.add_from_smiles("苯", "c1ccccc1")  # 核心
    mono = lib.add("苯基单点", mol, fragment_id="phenyl-mono", explicit_sites=[(0, 6)])
    db = Database(tmp_path / "mono.db")
    try:
        cfg = AssemblyConfig(
            core=CoreSpec(core_id="bz", units=[lib.ids()[0]]),
            layers=1,
            fragment_ids=[mono.fragment_id],
            n_workers=1,
            chunk_size=16,
        )
        r = run_assembly(db, lib, cfg)
        assert r.ok, r.error
        assert r.stats["final_products"] >= 1
        products = list(db.iter_products(kind=Kind.PRODUCT.value))
        assert len(products) >= 1
        for p in products:
            assert mono.fragment_id in {s.fragment_id for s in p.atom_sources}
    finally:
        db.close()


def test_config_json_ignores_removed_fields(tmp_path):
    """旧 JSON 中已删除字段（allow_multisite_atom/seed/site）应被忽略而不是报错。"""
    from molassembly.config import assembly_config_from_dict

    cfg = assembly_config_from_dict({
        "core": {"units": ["x"]},
        "layers": 1,
        "allow_multisite_atom": True,
        "seed": 123,
        "site": {"elements": ["C"]},
        "assess": {"relax": False},
    })
    assert cfg.layers == 1
    assert not hasattr(cfg, "allow_multisite_atom")


def test_allow_terminal_monotopic_false_requires_sites(tmp_path):
    """allow_terminal_monotopic=False 时端基片段也必须有 >=2 个位点。"""
    mol = __import__("rdkit").Chem.AddHs(__import__("rdkit").Chem.MolFromSmiles("c1ccccc1"))
    from rdkit.Chem import AllChem

    AllChem.EmbedMolecule(mol, randomSeed=17)
    lib = FragmentLibrary()
    benzene = lib.add_from_smiles("苯", "c1ccccc1")
    mono = lib.add("苯基单点", mol, fragment_id="phenyl-mono", explicit_sites=[(0, 6)])

    # True（默认）：单点端基可用
    db1 = Database(tmp_path / "mono_ok.db")
    try:
        r = run_assembly(db1, lib, AssemblyConfig(
            core=CoreSpec(core_id="bz", units=[benzene.fragment_id]),
            layers=1, fragment_ids=[mono.fragment_id], n_workers=1, chunk_size=16,
        ))
        assert r.ok, r.error
        assert r.stats["final_products"] >= 1
    finally:
        db1.close()

    # False：只有单点片段 → 没有可用端基，应给出清晰错误
    db2 = Database(tmp_path / "mono_bad.db")
    try:
        cfg = AssemblyConfig(
            core=CoreSpec(core_id="bz", units=[benzene.fragment_id]),
            layers=1, fragment_ids=[mono.fragment_id], n_workers=1, chunk_size=16,
        )
        cfg.allow_terminal_monotopic = False
        r2 = run_assembly(db2, lib, cfg)
        assert not r2.ok
        assert "最外层" in r2.error
    finally:
        db2.close()

    # False + 多位点端基（苯 6 位点）→ 正常
    db3 = Database(tmp_path / "multi_ok.db")
    try:
        cfg3 = AssemblyConfig(
            core=CoreSpec(core_id="bz", units=[benzene.fragment_id]),
            layers=1, fragment_ids=[benzene.fragment_id], n_workers=1, chunk_size=16,
        )
        cfg3.allow_terminal_monotopic = False
        r3 = run_assembly(db3, lib, cfg3)
        assert r3.ok, r3.error
        assert r3.stats["final_products"] >= 1
    finally:
        db3.close()


def test_double_bond_rule_assembly(tmp_path):
    """2H+2H 碳位点自动形成双键（无需手动指定 bond_type）。"""
    from molassembly.config import SiteConfig

    lib = FragmentLibrary(site_config=SiteConfig(elements=("C",), include_methyl=False))
    # 环己烷的 CH2 不在乙基上，作为 2H 双键位点测试材料
    cyclo = lib.add_from_smiles("cyclohexane", "C1CCCCC1")
    assert len(cyclo.sites) >= 2 and all(site.h_count == 2 for site in cyclo.sites)
    db = Database(tmp_path / "double.db")
    try:
        db.upsert_fragment(cyclo)
        cfg = AssemblyConfig(
            core=CoreSpec(core_id="c6", units=[cyclo.fragment_id]),
            layers=1,
            fragment_ids=[cyclo.fragment_id],
            n_workers=1,
            chunk_size=16,
        )
        result = run_assembly(db, lib, cfg)
        assert result.ok, result.error
        products = db.list_products(kind="product", limit=None)
        assert products
        assert all(product.bond_type == 2 for product in products)
        assert any(product.formula == "C18H28" for product in products)
    finally:
        db.close()


def test_mixed_single_double_core_sides(tmp_path):
    """core/中间体左右两侧可分别成单键/双键（按各自位点 H 数独立判定）。"""
    from molassembly.config import SiteConfig

    lib = FragmentLibrary(site_config=SiteConfig(elements=("C",), include_methyl=False))
    core = lib.add_from_smiles("oxindole", "O=C1Cc2ccccc2N1")  # 含 1 个 2H + 多个 1H 碳位点
    two_h_partner = lib.add_from_smiles("cyclohexane", "C1CCCCC1")   # 2H 饱和位点
    one_h_partner = lib.add_from_smiles("benzene", "c1ccccc1")       # 1H 位点
    h2 = [i for i, s in enumerate(core.sites) if s.h_count == 2]
    h1 = [i for i, s in enumerate(core.sites) if s.h_count == 1]
    assert h2 and h1
    db = Database(tmp_path / "mixed.db")
    try:
        for frag in (core, two_h_partner, one_h_partner):
            db.upsert_fragment(frag)
        cfg = AssemblyConfig(
            core=CoreSpec(core_id="mixed", units=[core.fragment_id], open_sites=[h2[0], h1[0]]),
            layers=1,
            fragment_ids=[two_h_partner.fragment_id, one_h_partner.fragment_id],
            n_workers=1,
            chunk_size=16,
            store_rejected=True,  # 结构规则测试：即使评估拒收也保留节点以检查新键键级
        )
        result = run_assembly(db, lib, cfg)
        assert result.ok, result.error
        products = db.list_products(kind="product", limit=None)
        assert products
        from rdkit import Chem

        found = False
        for product in products:
            source = {i: s.fragment_id for i, s in enumerate(product.atom_sources)}
            mol = Chem.MolFromMolBlock(product.molblock, removeHs=False)
            assert mol is not None
            new_orders = sorted(
                bond.GetBondTypeAsDouble()
                for bond in mol.GetBonds()
                if source[bond.GetBeginAtomIdx()] != source[bond.GetEndAtomIdx()]
            )
            if new_orders == [1.0, 2.0]:
                found = True
                break
        assert found, "应至少有一个产物同时含单键和双键的新键"
    finally:
        db.close()


_FAKE_XTB = '''#!/usr/bin/env python3
"""fake xTB：--version / --opt；复制输入坐标到 xtbopt.xyz，供 per-splice 过滤测试。"""
import sys
from pathlib import Path

if "--version" in sys.argv:
    print("xtb version 6.6.1 (fake)")
    sys.exit(0)
input_path = Path(sys.argv[-1])
lines = [ln for ln in input_path.read_text().splitlines() if ln.strip()]
n = int(lines[0].split()[0])
out = [str(n), "energy: -5.0000 gnorm: 0.001 xtb: 6.6.1"]
out.extend(lines[2:2 + n])
Path("xtbopt.xyz").write_text("\\n".join(out) + "\\n")
print("TOTAL ENERGY      -5.0000 Eh")
'''


def test_xtb_per_splice_filter_accept_and_reject(small_lib, tmp_path):
    """每步 splice 后调用 fake xTB；阈值 90 接受、阈值 -1 拒绝所有分支。"""
    import stat

    fake = tmp_path / "fake_xtb"
    fake.write_text(_FAKE_XTB, encoding="utf-8")
    fake.chmod(fake.stat().st_mode | stat.S_IEXEC)

    db = Database(tmp_path / "xtb_accept.db")
    try:
        cfg = _cfg(small_lib, layers=1, workers=1)
        cfg.xtb_filter.enabled = True
        cfg.xtb_filter.xtb_bin = str(fake)
        cfg.xtb_filter.max_dihedral_deg = 90.0
        result = run_assembly(db, small_lib, cfg)
        assert result.ok, result.error
        assert result.stats["xtb_opt"] > 0
        assert result.stats["xtb_rejected"] == 0
        assert result.stats["final_products"] > 0
    finally:
        db.close()

    db2 = Database(tmp_path / "xtb_reject.db")
    try:
        strict = _cfg(small_lib, layers=1, workers=1)
        strict.xtb_filter.enabled = True
        strict.xtb_filter.xtb_bin = str(fake)
        strict.xtb_filter.max_dihedral_deg = -1.0  # 任何二面角都超阈值
        rejected = run_assembly(db2, small_lib, strict)
        assert rejected.ok, rejected.error
        assert rejected.stats["xtb_rejected"] > 0
        assert rejected.stats["final_products"] == 0
    finally:
        db2.close()


def test_xtb_filter_requires_available_binary(small_lib, tmp_path):
    db = Database(tmp_path / "xtb_missing.db")
    try:
        cfg = _cfg(small_lib, layers=1, workers=1)
        cfg.xtb_filter.enabled = True
        cfg.xtb_filter.xtb_bin = "definitely-no-such-xtb-binary"
        result = run_assembly(db, small_lib, cfg)
        assert not result.ok
        assert "xTB" in result.error
    finally:
        db.close()


def test_symmetric_assembly_basic_and_provenance(small_lib, tmp_path):
    """对称模式：core 对称位点 + 两臂相同 fragment 的对称位点。"""
    bz = next(f for f in small_lib if f.name == "苯")
    db = Database(tmp_path / "sym.db")
    try:
        db.upsert_fragment(bz)
        cfg = AssemblyConfig(
            core=CoreSpec(core_id="bz", units=[bz.fragment_id]),
            layers=1,
            fragment_ids=[bz.fragment_id],
            n_workers=1,
            symmetric=True,
        )
        result = run_assembly(db, small_lib, cfg)
        assert result.ok, result.error
        assert result.stats["symmetric"] is True
        products = db.list_products(kind="product", limit=None)
        assert products
        for product in products:
            report = provenance.verify_provenance(db, small_lib, product.product_id)
            assert report["ok"], report["errors"]
    finally:
        db.close()


def test_symmetric_assembly_rejects_asymmetric_core(tmp_path):
    """对称模式要求 core 有两个对称等价位点。"""
    from molassembly.config import SiteConfig

    lib = FragmentLibrary(site_config=SiteConfig(elements=("C",), include_methyl=False))
    mono = lib.add_from_smiles("mono", "CCN1C(=O)CSC1=S")  # 只有 1 个可用碳位点
    db = Database(tmp_path / "sym_bad.db")
    try:
        db.upsert_fragment(mono)
        cfg = AssemblyConfig(
            core=CoreSpec(core_id="mono", units=[mono.fragment_id]),
            layers=1,
            fragment_ids=[mono.fragment_id],
            n_workers=1,
            symmetric=True,
        )
        result = run_assembly(db, lib, cfg)
        assert not result.ok
        assert "对称" in result.error
    finally:
        db.close()


def test_symmetric_two_unit_core(small_lib, tmp_path):
    """对称模式支持两个相同 fragment 组成的对称 core。"""
    bz = next(f for f in small_lib if f.name == "苯")
    db = Database(tmp_path / "sym_dual.db")
    try:
        db.upsert_fragment(bz)
        cfg = AssemblyConfig(
            core=CoreSpec(
                core_id="dual", units=[bz.fragment_id, bz.fragment_id], joins=[(0, 0)]
            ),
            layers=1,
            fragment_ids=[bz.fragment_id],
            n_workers=1,
            symmetric=True,
        )
        result = run_assembly(db, small_lib, cfg)
        assert result.ok, result.error
        products = db.list_products(kind="product", limit=None)
        assert products
        assert provenance.verify_provenance(db, small_lib, products[0].product_id)["ok"]
    finally:
        db.close()


def test_symmetric_xtb_job_level_filter_accept_and_reject(small_lib, tmp_path, monkeypatch):
    """对称模式按候选片段 job 淘汰；每层左右各做一次 xTB 检查。"""
    from rdkit import Chem
    from molassembly import prep
    from molassembly.config import XtbFilterConfig

    bz = next(f for f in small_lib if f.name == "苯")
    monkeypatch.setattr(prep, "xtb_available", lambda _bin: True)
    monkeypatch.setattr(
        prep,
        "optimize_with_xtb",
        lambda mol, cfg: (Chem.Mol(mol), 0.0, "fake", ""),
    )

    def run(threshold: float):
        db = Database(tmp_path / f"sym_xtb_{threshold}.db")
        try:
            db.upsert_fragment(bz)
            cfg = AssemblyConfig(
                core=CoreSpec(core_id="bz", units=[bz.fragment_id]),
                layers=1,
                fragment_ids=[bz.fragment_id],
                symmetric=True,
                n_workers=1,
                xtb_filter=XtbFilterConfig(
                    enabled=True, xtb_bin="fake-xtb", max_dihedral_deg=threshold
                ),
            )
            result = run_assembly(db, small_lib, cfg)
            return result, db.list_products(kind="product", limit=None)
        finally:
            db.close()

    accepted, products = run(90.0)
    assert accepted.ok, accepted.error
    assert accepted.stats["xtb_opt"] > 0
    assert accepted.stats["xtb_rejected"] == 0
    assert products

    rejected, products = run(-1.0)
    assert rejected.ok, rejected.error
    assert rejected.stats["xtb_rejected"] > 0
    assert rejected.stats["final_products"] == 0
    assert not products


def test_symmetric_ordered_site_pair_orbit_benzene():
    """固定 attach 后，growth 的邻/间/对位属于不同有序位点对轨道。"""
    from rdkit import Chem

    from molassembly.symmetric import _labeled_site_pair_key

    mol = Chem.AddHs(Chem.MolFromSmiles("c1ccccc1"))
    ortho = _labeled_site_pair_key(mol, 0, 1)
    meta = _labeled_site_pair_key(mol, 0, 2)
    para = _labeled_site_pair_key(mol, 0, 3)
    assert len({ortho, meta, para}) == 3
    # 交换左右臂位点仍是同一轨道
    assert ortho == _labeled_site_pair_key(mol, 1, 0)


def test_symmetric_arm_swap_graph_and_3d_c2():
    """乙烷两个甲基互换：图检查与三维近似 C2 都应通过。"""
    from rdkit import Chem
    from rdkit.Chem import AllChem

    from molassembly.symmetric import _arms_3d_c2, _arms_graph_symmetric

    mol = Chem.AddHs(Chem.MolFromSmiles("CC"))
    AllChem.EmbedMolecule(mol, randomSeed=42)
    AllChem.MMFFOptimizeMolecule(mol)
    left = {0} | {
        n.GetIdx() for n in mol.GetAtomWithIdx(0).GetNeighbors() if n.GetAtomicNum() == 1
    }
    right = {1} | {
        n.GetIdx() for n in mol.GetAtomWithIdx(1).GetNeighbors() if n.GetAtomicNum() == 1
    }
    assert _arms_graph_symmetric(mol, left, right)
    assert _arms_3d_c2(mol, left, right, 0.5)
