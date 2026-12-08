"""config.py 单元测试：JSON 加载/序列化、默认值、未知字段忽略、示例配置可加载。"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from molassembly.config import (
    AssemblyConfig,
    AssessConfig,
    CoreSpec,
    SiteConfig,
    SpliceConfig,
    assembly_config_from_dict,
    config_to_dict,
    load_assembly_config,
)

ROOT = Path(__file__).resolve().parents[1]


def test_defaults():
    cfg = AssemblyConfig()
    assert cfg.layers == 2
    assert cfg.min_inner_sites == 2
    assert cfg.growth_site_strategy == "farthest"
    assert cfg.n_workers == 0
    assert cfg.chunk_size == 64
    assert cfg.store_intermediates is True
    assert isinstance(cfg.assess, AssessConfig)
    assert isinstance(cfg.splice, SpliceConfig)
    assert cfg.assess.relax is False
    assert cfg.splice.torsion_samples == 24


def test_core_spec_from_dict():
    cfg = assembly_config_from_dict({
        "core": {"core_id": "dual", "units": ["A", "B"], "joins": [[0, 1]], "open_sites": [2, 3]},
        "layers": 3,
        "fragment_ids": ["A", "B"],
        "n_workers": 4,
        "assess": {"relax": True, "max_sascore": 5.0, "weights": {"synth": 0.5}},
        "splice": {"target_bond_length": 1.5, "torsion_samples": 12},
    })
    assert cfg.core.core_id == "dual"
    assert cfg.core.units == ["A", "B"]
    assert cfg.core.joins == [(0, 1)]
    assert cfg.core.open_sites == [2, 3]
    assert cfg.layers == 3
    assert cfg.fragment_ids == ["A", "B"]
    assert cfg.n_workers == 4
    assert cfg.assess.relax is True
    assert cfg.assess.max_sascore == 5.0
    assert cfg.assess.weights["synth"] == 0.5
    assert cfg.splice.target_bond_length == 1.5


def test_unknown_fields_ignored():
    cfg = assembly_config_from_dict({"layers": 1, "unknown_field": 123, "assess": {"nope": 1}})
    assert cfg.layers == 1
    assert not hasattr(cfg, "unknown_field")


def test_config_roundtrip_json(tmp_path):
    cfg = AssemblyConfig(
        core=CoreSpec(core_id="bz", units=["frag-a"]),
        layers=1,
        fragment_ids=["frag-a", "frag-b"],
        n_workers=2,
        assess=AssessConfig(relax=True),
    )
    data = config_to_dict(cfg)
    text = json.dumps(data, ensure_ascii=False)  # 必须可 JSON 序列化
    path = tmp_path / "cfg.json"
    path.write_text(text, encoding="utf-8")
    loaded = load_assembly_config(path)
    assert loaded.core.core_id == "bz"
    assert loaded.core.units == ["frag-a"]
    assert loaded.layers == 1
    assert loaded.assess.relax is True
    assert loaded.fragment_ids == ["frag-a", "frag-b"]


def test_example_assembly_configs_load():
    examples = ROOT / "examples"
    for name in ("assembly.json", "assembly_two_unit_core.json"):
        path = examples / name
        if not path.exists():
            pytest.skip(f"示例配置不存在：{path}")
        cfg = load_assembly_config(path)
        assert isinstance(cfg, AssemblyConfig)
        assert cfg.core.units
        assert cfg.layers >= 0


def test_site_config_defaults():
    site = SiteConfig()
    assert site.elements == ("C", "N", "O", "S")
    assert site.min_heavy_degree == 1
    assert site.include_aromatic is True


def test_xtb_filter_config_roundtrip():
    from molassembly.config import XtbFilterConfig

    cfg = assembly_config_from_dict({
        "xtb_filter": {
            "enabled": True,
            "xtb_bin": "/opt/xtb-6.6.1/bin/xtb",
            "gfn": "1",
            "max_dihedral_deg": 60.0,
            "timeout_sec": 120,
        }
    })
    assert isinstance(cfg.xtb_filter, XtbFilterConfig)
    assert cfg.xtb_filter.enabled is True
    assert cfg.xtb_filter.xtb_bin.endswith("xtb")
    assert cfg.xtb_filter.gfn == "1"
    assert cfg.xtb_filter.max_dihedral_deg == 60.0
    data = config_to_dict(cfg)
    assert data["xtb_filter"]["enabled"] is True
    assert data["xtb_filter"]["gfn"] == "1"


def test_symmetric_config_roundtrip():
    cfg = assembly_config_from_dict({"symmetric": True, "layers": 2})
    assert cfg.symmetric is True
    data = config_to_dict(cfg)
    assert data["symmetric"] is True
    assert assembly_config_from_dict(data).symmetric is True
