"""legacy/ 目录清理约束：只保留原仓库的输入片段，不保留预组合产物。"""

from __future__ import annotations

from pathlib import Path

from molassembly.fragments import FragmentLibrary

ROOT = Path(__file__).resolve().parents[1]
LEGACY = ROOT / "legacy"


def test_legacy_keeps_only_original_input_fragments():
    """只保留 mol.mol / chain.mol 两个输入片段，删除原仓库组合产物。"""
    assert (LEGACY / "mol.mol").is_file()
    assert (LEGACY / "chain.mol").is_file()
    assert not (LEGACY / "A_B_merged_180.mol").exists(), "原仓库预组合产物应已删除"

    lib = FragmentLibrary.from_directory(LEGACY)
    by_name = {frag.name: frag for frag in lib}
    assert set(by_name) == {"mol", "chain"}

    benzene = by_name["mol"]
    assert benzene.formula == "C6H6"
    assert len(benzene.sites) == 6
    assert benzene.inchi_key == "UHOVQNZJYSORNB-UHFFFAOYSA-N"

    chain = by_name["chain"]
    assert chain.formula == "C7H16O3"
    assert len(chain.sites) >= 2  # 可作为内层片段
    assert chain.inchi_key


def test_legacy_fragments_can_be_used_as_core_and_terminal():
    """原仓库片段可以直接进入当前系统的组合语义（苯作核心、链状醚作端基）。"""
    from molassembly.config import AssemblyConfig, CoreSpec
    from molassembly.assembly import run_assembly
    from molassembly.db import Database
    import tempfile

    lib = FragmentLibrary.from_directory(LEGACY)
    by_name = {frag.name: frag for frag in lib}
    with tempfile.TemporaryDirectory() as tmp:
        db = Database(Path(tmp) / "legacy.db")
        try:
            cfg = AssemblyConfig(
                core=CoreSpec(core_id="legacy-core", units=[by_name["mol"].fragment_id]),
                layers=1,
                fragment_ids=[by_name["chain"].fragment_id],
                n_workers=1,
                chunk_size=16,
            )
            result = run_assembly(db, lib, cfg)
            assert result.ok, result.error
            assert result.stats["final_products"] >= 1
        finally:
            db.close()
