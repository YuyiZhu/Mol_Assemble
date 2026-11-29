"""示例片段库与示例配置生成（owner: Lead）。

用于 demo / benchmark / 文档：一组 π-共轭有机小分子构建模块（SMILES 经 ETKDG 生成 3D），
以及默认 assembly 配置。所有片段都可从 SMILES 重建，保证示例可复现。
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Sequence

from rdkit import Chem

from .config import AssemblyConfig, CoreSpec
from .fragments import FragmentLibrary

#: 示例片段目录：(显示名, SMILES, 说明)
DEFAULT_FRAGMENTS: list[tuple[str, str, str]] = [
    ("苯", "c1ccccc1", "最常用的 π-共轭核心/连接单元（C–H 偶联，6 个对称位点）"),
    ("吡啶", "c1ccncc1", "缺电子芳环，3 类不等价位点"),
    ("噻吩", "c1ccsc1", "含硫五元芳环，2 类不等价位点"),
    ("呋喃", "c1ccoc1", "含氧五元芳环，2 类不等价位点"),
    ("联苯", "c1ccc(-c2ccccc2)cc1", "双芳环连接单元，链更长"),
    ("萘", "c1ccc2ccccc2c1", "稠环芳烃，共平面片段"),
    ("苯胺", "Nc1ccccc1", "N–H 偶联位点 + 芳环 C–H"),
    ("苯酚", "Oc1ccccc1", "O–H 偶联位点 + 芳环 C–H"),
    ("苯甲腈", "N#Cc1ccccc1", "吸电子取代基，调节能级"),
    ("9H-芴", "C1c2ccccc2-c2ccccc21", "富电子桥连单元（C–H/CH2 位点）"),
]

#: demo 默认使用的片段名（4 个 → layers=2 时约 2000 个最终产物，适合快速演示）
DEMO_FRAGMENT_NAMES: list[str] = ["苯", "吡啶", "噻吩", "呋喃"]


def make_example_library(
    names: Sequence[str] | None = None,
    *,
    seed: int = 0xF00D,
    site_config=None,
) -> FragmentLibrary:
    """按名称构建示例片段库（3D 构象由 ETKDG 生成，确定性）。"""
    wanted = set(names) if names is not None else None
    lib = FragmentLibrary(seed=seed, site_config=site_config)
    for name, smiles, _desc in DEFAULT_FRAGMENTS:
        if wanted is not None and name not in wanted:
            continue
        lib.add_from_smiles(name, smiles, source=f"examples:{smiles}")
    if wanted is not None:
        missing = wanted - set(frag.name for frag in lib)
        if missing:
            raise KeyError(f"未知示例片段：{sorted(missing)}；可用：{[f[0] for f in DEFAULT_FRAGMENTS]}")
    return lib


def default_demo_config(fragment_ids: Sequence[str], *, layers: int = 2, n_workers: int = 0) -> AssemblyConfig:
    """demo 默认配置：第一个片段作为单片段核心。"""
    if not fragment_ids:
        raise ValueError("至少需要一个片段")
    return AssemblyConfig(
        core=CoreSpec(core_id="demo-core", units=[fragment_ids[0]]),
        layers=layers,
        fragment_ids=list(fragment_ids),
        n_workers=n_workers,
    )


def write_examples(directory: str | Path, *, names: Sequence[str] | None = None) -> dict[str, Path]:
    """生成示例片段目录 + JSON + assembly 配置，返回各文件路径。"""
    directory = Path(directory)
    frag_dir = directory / "fragments"
    frag_dir.mkdir(parents=True, exist_ok=True)
    lib = make_example_library(names)
    for frag in lib:
        mol = Chem.MolFromMolBlock(frag.molblock, removeHs=False, sanitize=True)
        if mol is None:  # pragma: no cover
            continue
        (frag_dir / f"{frag.fragment_id}.mol").write_text(frag.molblock, encoding="utf-8")
    frag_json = directory / "fragments.json"
    lib.save_json(frag_json)
    ids = [f.fragment_id for f in lib]
    demo_fragment_ids = [f.fragment_id for f in lib if f.name in DEMO_FRAGMENT_NAMES] or ids
    config_path = directory / "assembly.json"
    config_path.write_text(
        json.dumps(
            {
                "core": {"core_id": "demo-core", "units": [ids[0]]},
                "layers": 2,
                "fragment_ids": demo_fragment_ids,
                "n_workers": 0,
                "chunk_size": 32,
                "assess": {"relax": False},
            },
            ensure_ascii=False,
            indent=2,
        ),
        encoding="utf-8",
    )
    two_unit_config = directory / "assembly_two_unit_core.json"
    if len(ids) >= 2:
        two_unit_config.write_text(
            json.dumps(
                {
                    "core": {
                        "core_id": "two-unit-core",
                        "units": [ids[1], ids[2] if len(ids) > 2 else ids[1]],
                        "joins": [[0, 0]],
                    },
                    "layers": 1,
                    "fragment_ids": demo_fragment_ids,
                    "n_workers": 0,
                },
                ensure_ascii=False,
                indent=2,
            ),
            encoding="utf-8",
        )
    return {
        "fragments_json": frag_json,
        "fragments_dir": frag_dir,
        "assembly_json": config_path,
        "two_unit_json": two_unit_config,
    }
