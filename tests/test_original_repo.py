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
    """原仓库片段可进入当前组合语义：链状醚有 2H 碳位点，可自偶联成双键产物。

    新偶联规则：只允许碳位点；1H+1H 单键、2H+2H 双键、1H+2H 不成键。
    苯只有 1H 位点，原仓库集合中没有第二个 1H 片段，因此苯-链醚混合不成键；
    这里用链状醚作核心+端基验证原片段本身仍可正常参与组合。
    """
    from molassembly.assembly import run_assembly
    from molassembly.config import AssemblyConfig, CoreSpec
    from molassembly.db import Database

    lib = FragmentLibrary.from_directory(ORIGINAL)
    by_name = {frag.name: frag for frag in lib}
    with tempfile.TemporaryDirectory() as tmp:
        db = Database(Path(tmp) / "original.db")
        try:
            chain = by_name["chain"]
            assert any(site.h_count == 2 for site in chain.sites)
            # 选两个 2H 碳位点作核心开放位点（与链醚 2H 端基匹配，形成双键）
            two_h = [i for i, site in enumerate(chain.sites) if site.h_count == 2]
            assert len(two_h) >= 2
            cfg = AssemblyConfig(
                core=CoreSpec(
                    core_id="original-core",
                    units=[chain.fragment_id],
                    open_sites=[two_h[0], two_h[1]],
                ),
                layers=1,
                fragment_ids=[chain.fragment_id],
                n_workers=1,
                chunk_size=16,
            )
            result = run_assembly(db, lib, cfg)
            assert result.ok, result.error
            # 2H+2H 位点形成双键的中间态可正常评估（该链醚自偶联产物偏拥挤，可能被评估拒收）
            assert result.stats["assessed"] >= 1
            assert result.stats["splice_fail"] >= 1  # 3H 甲基位点被拒绝
            arms = db.list_products(kind="arm", limit=None)
            assert arms and all(arm.bond_type == 2 for arm in arms)
        finally:
            db.close()
