"""pytest 共享 fixture：从 SMILES 快速构建带 3D 坐标/显式 H 的分子。

用法::

    def test_x(mol_from_smiles, molblock_from_smiles):
        mol = mol_from_smiles("c1ccccc1")
        block = molblock_from_smiles("c1ccccc1")

注意：本文件 owner 为 Lead，teammate 如需额外 fixture 请在各自测试文件内定义。
"""

from __future__ import annotations

import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

import pytest  # noqa: E402
from rdkit import Chem  # noqa: E402
from rdkit.Chem import AllChem  # noqa: E402

_DEFAULT_SEED = 0xF00D


def build_3d_mol(smiles: str, *, seed: int = _DEFAULT_SEED, optimize: bool = True) -> Chem.Mol:
    """SMILES -> 显式 H + ETKDG 3D 构象 + (可选) MMFF 优化。"""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"无法解析 SMILES: {smiles!r}")
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = int(seed)
    if AllChem.EmbedMolecule(mol, params) != 0:
        params.useRandomCoords = True
        if AllChem.EmbedMolecule(mol, params) != 0:
            raise RuntimeError(f"3D embedding 失败: {smiles!r}")
    if optimize:
        if AllChem.MMFFHasAllMoleculeParams(mol):
            AllChem.MMFFOptimizeMolecule(mol, maxIters=500)
        else:  # pragma: no cover - 少见元素兜底
            AllChem.UFFOptimizeMolecule(mol, maxIters=500)
    return mol


@pytest.fixture(scope="session")
def mol_from_smiles():
    """fixture: smiles -> Chem.Mol（3D, 显式 H, 已优化）。"""

    def _make(smiles: str, *, seed: int = _DEFAULT_SEED, optimize: bool = True) -> Chem.Mol:
        return build_3d_mol(smiles, seed=seed, optimize=optimize)

    return _make


@pytest.fixture(scope="session")
def molblock_from_smiles(mol_from_smiles):
    """fixture: smiles -> V2000 molblock（3D, 显式 H）。"""

    def _make(smiles: str, *, seed: int = _DEFAULT_SEED) -> str:
        return Chem.MolToMolBlock(mol_from_smiles(smiles, seed=seed))

    return _make
