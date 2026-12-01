"""prep.py 测试：3D 获取、力场优化、xTB 适配器（fake 可执行文件）、回退/并行。"""

from __future__ import annotations

import stat
from pathlib import Path

import pytest
from rdkit import Chem

from molassembly import prep
from molassembly.config import PrepConfig

FAKE_XTB = '''#!/usr/bin/env python3
"""fake xTB：--version / --opt（输入 xyz -> xtbopt.xyz + 能量）。"""
import sys
from pathlib import Path

if "--version" in sys.argv:
    print("xtb version 6.6.1 (fake)")
    sys.exit(0)

input_path = Path(sys.argv[-1])
lines = [ln for ln in input_path.read_text().splitlines() if ln.strip()]
n = int(lines[0].split()[0])
out = [str(n), "energy: -12.3456 gnorm: 0.001 xtb: 6.6.1"]
for ln in lines[2:2 + n]:
    f = ln.split()
    x, y, z = float(f[1]) + 0.02, float(f[2]) + 0.02, float(f[3]) + 0.02
    out.append(f"{f[0]:2s} {x:.8f} {y:.8f} {z:.8f}")
Path("xtbopt.xyz").write_text("\\n".join(out) + "\\n")
print("TOTAL ENERGY      -12.3456 Eh")
'''


def _make_fake_xtb(tmp_path: Path) -> str:
    path = tmp_path / "fake_xtb"
    path.write_text(FAKE_XTB, encoding="utf-8")
    path.chmod(path.stat().st_mode | stat.S_IEXEC)
    return str(path)


def test_prepare_ff_only():
    result = prep.prepare_from_smiles("c1ccccc1", PrepConfig(method="ff"))
    assert result.ok, result.error
    assert result.method == "ff"
    assert result.ff in ("MMFF94", "UFF")
    assert result.ff_energy is not None
    assert result.inchi_key == "UHOVQNZJYSORNB-UHFFFAOYSA-N"
    mol = Chem.MolFromMolBlock(result.molblock, removeHs=False)
    assert mol is not None and mol.GetConformer().Is3D()
    assert sum(1 for atom in mol.GetAtoms() if atom.GetAtomicNum() == 1) == 6
    assert result.props["prep"]["method"] == "ff"
    assert result.props["prep"]["ff_energy_kcal"] is not None


def test_prepare_deterministic_identity_and_geometry():
    a = prep.prepare_from_smiles("c1ccncc1", PrepConfig(method="ff"))
    b = prep.prepare_from_smiles("c1ccncc1", PrepConfig(method="ff"))
    assert a.ok and b.ok
    assert a.inchi_key == b.inchi_key
    ma = Chem.MolFromMolBlock(a.molblock, removeHs=False)
    mb = Chem.MolFromMolBlock(b.molblock, removeHs=False)
    ca, cb = ma.GetConformer(), mb.GetConformer()
    for idx in range(ma.GetNumAtoms()):
        pa, pb = ca.GetAtomPosition(idx), cb.GetAtomPosition(idx)
        assert (pa.x, pa.y, pa.z) == pytest.approx((pb.x, pb.y, pb.z), abs=1e-6)


def test_prepare_with_fake_xtb(tmp_path):
    fake = _make_fake_xtb(tmp_path)
    config = PrepConfig(method="xtb", xtb_bin=fake)
    assert prep.xtb_available(fake)
    assert prep.xtb_version(fake) == "6.6.1"
    result = prep.prepare_from_smiles("c1ccncc1", config)
    assert result.ok, result.error
    assert result.method == "xtb"
    assert result.xtb_energy == pytest.approx(-12.3456)
    assert result.xtb_version == "6.6.1"
    assert result.props["prep"]["xtb_energy_eh"] == pytest.approx(-12.3456)


def test_auto_falls_back_to_ff_when_xtb_missing():
    config = PrepConfig(method="auto", xtb_bin="definitely-no-such-xtb-binary")
    result = prep.prepare_from_smiles("CCO", config)
    assert result.ok
    assert result.method == "ff"
    assert "xtb_fallback" in result.props


def test_require_xtb_missing_is_failure():
    config = PrepConfig(method="auto", xtb_bin="definitely-no-such-xtb-binary", require_xtb=True)
    result = prep.prepare_from_smiles("CCO", config)
    assert not result.ok
    assert "xTB 不可用" in result.error


def test_none_method_keeps_embedded_geometry():
    result = prep.prepare_from_smiles("c1ccccc1", PrepConfig(method="none"))
    assert result.ok
    assert result.method == "none"
    assert Chem.MolFromMolBlock(result.molblock, removeHs=False) is not None


def test_invalid_smiles_returns_structured_failure():
    result = prep.prepare_from_smiles("not-a-smiles", PrepConfig(method="ff"))
    assert not result.ok
    assert "SMILES" in result.error


def test_prepare_many_sequential_and_parallel_agree(tmp_path):
    smiles = ["c1ccccc1", "c1ccncc1", "c1ccsc1"]
    seq = prep.prepare_many(smiles, PrepConfig(method="ff", n_workers=1))
    par = prep.prepare_many(smiles, PrepConfig(method="ff", n_workers=2))
    assert all(r.ok for r in seq + par)
    assert [r.inchi_key for r in seq] == [r.inchi_key for r in par]
