"""原始仓库 片段/源码 清理约束。

原仓库（Tiny-Cube/Molecule_Splicing_3D）的两个输入片段保留为示例数据，
已迁移到 ``examples/original_repo/``；原型源码/依赖锁不再随本项目分发。
"""

from __future__ import annotations

import tempfile
from pathlib import Path

from molassembly.fragments import FragmentLibrary

ROOT = Path(__file__).resolve().parents[1]
ORIGINAL = ROOT / "examples" / "original_repo"


def test_original_fragments_kept_and_legacy_removed():
    """只保留原仓库的两个输入片段；预组合产物与原型源码均已删除。"""
    assert (ORIGINAL / "mol.mol").is_file()
    assert (ORIGINAL / "chain.mol").is_file()
    # 原仓库预组合产物与原型源码不再随项目分发
    assert not (ROOT / "legacy").exists()
    assert not (ROOT / "legacy" / "A_B_merged_180.mol").exists()

    lib = FragmentLibrary.from_directory(ORIGINAL)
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


def test_original_fragments_can_be_used_as_core_and_terminal():
    """原仓库片段可以直接进入当前系统的组合语义（苯作核心、链状醚作端基）。"""
    from molassembly.assembly import run_assembly
    from molassembly.config import AssemblyConfig, CoreSpec
    from molassembly.db import Database

    lib = FragmentLibrary.from_directory(ORIGINAL)
    by_name = {frag.name: frag for frag in lib}
    with tempfile.TemporaryDirectory() as tmp:
        db = Database(Path(tmp) / "original.db")
        try:
            cfg = AssemblyConfig(
                core=CoreSpec(core_id="original-core", units=[by_name["mol"].fragment_id]),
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
