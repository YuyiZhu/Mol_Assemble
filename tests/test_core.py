"""core.py 测试：核心候选特征/策略/自动选择/配置生成/组合集成。"""

from __future__ import annotations

import json

import pytest

from molassembly import core
from molassembly.assembly import run_assembly
from molassembly.config import AssemblyConfig, CoreSpec, load_assembly_config
from molassembly.db import Database
from molassembly.fragments import FragmentLibrary


@pytest.fixture(scope="module")
def library() -> FragmentLibrary:
    lib = FragmentLibrary()
    for name, smiles in [
        ("苯", "c1ccccc1"),
        ("吡啶", "c1ccncc1"),
        ("噻吩", "c1ccsc1"),
        ("呋喃", "c1ccoc1"),
        ("甲烷", "C"),  # 无 X–H 偶联位点（应被过滤）
    ]:
        lib.add_from_smiles(name, smiles)
    return lib


def test_rank_filters_and_features(library):
    ranked = core.rank_core_candidates(library.fragments)
    assert ranked, "应有可作核心的候选"
    assert all(c.n_sites >= 2 for c in ranked)
    assert all(c.smiles != "C" for c in ranked)
    ids = {c.fragment_id for c in ranked}
    methane = next(f for f in library if f.smiles == "C")
    assert methane.fragment_id not in ids
    first = ranked[0]
    assert first.score > 0
    assert "sites=" in ",".join(first.reasons)


def test_strategies_differ(library):
    auto = core.rank_core_candidates(library.fragments, strategy="auto")
    most_sites = core.rank_core_candidates(library.fragments, strategy="most-sites")
    smallest = core.rank_core_candidates(library.fragments, strategy="smallest")
    assert most_sites[0].n_sites == max(c.n_sites for c in auto)
    assert smallest[0].mw == min(c.mw for c in auto)
    by_name = core.rank_core_candidates(library.fragments, strategy="name:吡啶")
    assert len(by_name) == 1 and by_name[0].name == "吡啶"
    target = auto[1]
    by_id = core.rank_core_candidates(library.fragments, strategy=f"fragment:{target.fragment_id}")
    assert len(by_id) == 1 and by_id[0].fragment_id == target.fragment_id


def test_pick_core_and_empty_cases():
    lib = FragmentLibrary()
    lib.add_from_smiles("甲烷", "C")  # 0 个位点
    with pytest.raises(ValueError):
        core.pick_core(lib.fragments)
    with pytest.raises(ValueError):
        core.rank_core_candidates(lib.fragments, strategy="unknown-strategy")


def test_build_and_write_core_config(library, tmp_path):
    candidate = core.pick_core(library.fragments)
    cfg = core.build_core_config(candidate, layers=3)
    assert cfg["core"]["units"] == [candidate.fragment_id]
    assert cfg["layers"] == 3
    path = tmp_path / "core.json"
    written = core.write_core_config(candidate, path, layers=2)
    assert written == path
    loaded = load_assembly_config(path)
    assert isinstance(loaded, AssemblyConfig)
    assert loaded.core.units == [candidate.fragment_id]
    data = json.loads(path.read_text(encoding="utf-8"))
    assert data["core"]["units"] == [candidate.fragment_id]


def test_auto_core_to_assembly_integration(library, tmp_path):
    db = Database(tmp_path / "core.db")
    try:
        for frag in library:
            db.upsert_fragment(frag)
        fragments = db.list_fragments()
        candidate = core.pick_core(fragments)
        cfg = AssemblyConfig(
            core=CoreSpec(core_id="auto", units=[candidate.fragment_id]),
            layers=1,
            n_workers=1,
            chunk_size=16,
        )
        result = run_assembly(db, library, cfg)
        assert result.ok, result.error
        assert result.stats["final_products"] >= 1
    finally:
        db.close()
