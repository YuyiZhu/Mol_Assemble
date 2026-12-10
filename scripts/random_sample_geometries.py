#!/usr/bin/env python3
"""从组合产物数据库随机抽取分子，并把 3D 几何文件写到指定目录。

示例::

    # 从最新 run 随机抽 20 个最终产物，写 SDF
    uv run python scripts/random_sample_geometries.py \
        --db runs/example_csv_pipeline/products.db \
        --count 20 --out-dir sampled_geometries --seed 42

    # 指定 run、只抽 pass、写 xyz + manifest
    uv run python scripts/random_sample_geometries.py \
        --db runs/example_csv_pipeline/products.db \
        --run-id all --status pass --count 10 \
        --format xyz --out-dir sampled_xyz --manifest sampled_xyz/manifest.csv

只读取 `products` 表，不修改数据库；分子文件保留数据库中已有的 3D 坐标和显式 H。
文件名默认是 ``product_<product_id>_<row_number>.<fmt>``，其中 row_number 等价于
``ROW_NUMBER() OVER (ORDER BY product_id)`` 在所有最终产物中的序号；也可以用
``--numbering sample`` 改为本次采样顺序 1..N。
"""

from __future__ import annotations

import argparse
import csv
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from rdkit import Chem

from molassembly.db import Database
from molassembly.models import ProductRecord


class GeometrySampler:
    """从数据库按条件筛选最终产物并随机采样。

    参数:
        db_path: 组合产物 SQLite 路径。
        run_id: ``"latest"`` / ``"all"`` / 具体 run_id。
        count: 采样数量；可用产物不足时默认全部输出。
        seed: 随机种子，保证可复现。
        status: 可选状态过滤（pass/warn/reject）。
        formula: 可选分子式过滤。
        min_score: 可选最低总分。
    """

    def __init__(
        self,
        db_path: str | Path,
        *,
        run_id: str = "latest",
        count: int = 10,
        seed: int = 0xF00D,
        status: str = "",
        formula: str = "",
        min_score: float | None = None,
    ) -> None:
        self.db_path = Path(db_path)
        self.count = int(count)
        self.seed = int(seed)
        self.status = status
        self.formula = formula
        self.min_score = min_score
        self._db = Database(self.db_path, create=False)
        self.run_id = self._resolve_run_id(run_id)

    def _resolve_run_id(self, run_id: str) -> str | None:
        if run_id == "all":
            return None
        if run_id != "latest":
            return run_id
        runs = self._db.list_runs(limit=1)
        return runs[0]["run_id"] if runs else None

    def products(self) -> list[ProductRecord]:
        """返回满足条件的最终产物（kind='product'）。"""
        rows = []
        for product in self._db.list_products(kind="product", limit=None):
            if self.run_id is not None and product.run_id != self.run_id:
                continue
            if self.status and product.status != self.status:
                continue
            if self.formula and product.formula != self.formula:
                continue
            if self.min_score is not None:
                score = product.assessment.scores.get("total", 0.0) if product.assessment else 0.0
                if score < self.min_score:
                    continue
            if Chem.MolFromMolBlock(product.molblock, removeHs=False) is None:
                continue
            rows.append(product)
        return rows

    def row_numbers(self) -> dict[int, int]:
        """所有最终产物按 product_id 升序的 ROW_NUMBER()（从 1 开始）。"""
        rows = self._db.list_products(kind="product", limit=None)
        return {int(product.product_id): rank for rank, product in enumerate(rows, 1)}

    def sample(self) -> list[ProductRecord]:
        """随机无放回采样；产物不足时返回全部可用产物。"""
        rows = self.products()
        if self.count <= 0:
            return []
        return random.Random(self.seed).sample(rows, min(self.count, len(rows)))

    def write(
        self,
        out_dir: str | Path,
        *,
        fmt: str = "sdf",
        overwrite: bool = False,
        manifest: str | Path | None = None,
        numbering: str = "global",
    ) -> list[Path]:
        """导出采样分子的几何文件，返回实际写出的文件路径。"""
        fmt = fmt.lower()
        if fmt not in {"sdf", "mol", "xyz"}:
            raise ValueError("format 只支持 sdf / mol / xyz")
        out_dir = Path(out_dir).expanduser()
        out_dir.mkdir(parents=True, exist_ok=True)
        if numbering not in {"global", "sample"}:
            raise ValueError("numbering 只支持 global / sample")
        rows = self.sample()
        global_ranks = self.row_numbers() if numbering == "global" else {}
        written: list[Path] = []
        manifest_rows: list[dict[str, str]] = []
        for sample_index, product in enumerate(rows, 1):
            mol = Chem.MolFromMolBlock(product.molblock, removeHs=False)
            if mol is None:
                continue
            row_number = global_ranks.get(product.product_id, sample_index) if numbering == "global" else sample_index
            stem = f"product_{product.product_id}_{row_number}"
            path = out_dir / f"{stem}.{fmt}"
            if path.exists() and not overwrite:
                raise FileExistsError(f"文件已存在（加 --overwrite 覆盖）: {path}")
            if fmt == "sdf":
                writer = Chem.SDWriter(str(path))
                mol.SetProp("_Name", stem)
                for key, value in (
                    ("product_id", product.product_id), ("row_number", row_number),
                    ("run_id", product.run_id),
                    ("status", product.status), ("formula", product.formula),
                    ("mw", f"{product.mw:.3f}"), ("bond_type", product.bond_type),
                    ("inchi_key", product.inchi_key), ("smiles", product.smiles),
                ):
                    mol.SetProp(key, str(value))
                writer.write(mol)
                writer.close()
            elif fmt == "mol":
                mol.SetProp("_Name", stem)
                path.write_text(Chem.MolToMolBlock(mol), encoding="utf-8")
            else:
                path.write_text(Chem.MolToXYZBlock(mol), encoding="utf-8")
            written.append(path)
            manifest_rows.append({
                "file": path.name,
                "product_id": str(product.product_id),
                "row_number": str(row_number),
                "run_id": product.run_id,
                "status": product.status,
                "score": f"{product.assessment.scores.get('total', 0):.4f}",
                "formula": product.formula,
                "mw": f"{product.mw:.3f}",
                "bond_type": str(product.bond_type),
                "inchi_key": product.inchi_key,
                "smiles": product.smiles,
            })
        if manifest:
            manifest_path = Path(manifest).expanduser()
            manifest_path.parent.mkdir(parents=True, exist_ok=True)
            with manifest_path.open("w", newline="", encoding="utf-8") as handle:
                writer = csv.DictWriter(handle, fieldnames=list(manifest_rows[0]) if manifest_rows else [])
                if manifest_rows:
                    writer.writeheader()
                    writer.writerows(manifest_rows)
        return written

    def close(self) -> None:
        self._db.close()

    def __enter__(self) -> "GeometrySampler":
        return self

    def __exit__(self, *args) -> None:
        self.close()


def main() -> int:
    parser = argparse.ArgumentParser(description="从组合产物数据库随机抽取 3D 几何文件")
    parser.add_argument("--db", required=True, help="组合产物 SQLite")
    parser.add_argument("--count", type=int, default=10, help="采样数量（默认 10）")
    parser.add_argument("--out-dir", required=True, help="输出目录")
    parser.add_argument("--format", choices=("sdf", "mol", "xyz"), default="sdf")
    parser.add_argument("--run-id", default="latest", help="latest / all / 具体 run_id")
    parser.add_argument("--seed", type=int, default=0xF00D, help="随机种子")
    parser.add_argument("--status", default="", help="可选状态过滤 pass/warn/reject")
    parser.add_argument("--formula", default="", help="可选分子式过滤")
    parser.add_argument("--min-score", type=float, default=None, help="可选最低总分")
    parser.add_argument("--overwrite", action="store_true", help="覆盖已存在的同名文件")
    parser.add_argument("--manifest", default="", help="可选 manifest CSV 路径")
    parser.add_argument(
        "--numbering", choices=("global", "sample"), default="global",
        help="row_number 规则：global=SQL ROW_NUMBER()（默认），sample=本次采样顺序",
    )
    args = parser.parse_args()

    with GeometrySampler(
        args.db,
        run_id=args.run_id,
        count=args.count,
        seed=args.seed,
        status=args.status,
        formula=args.formula,
        min_score=args.min_score,
    ) as sampler:
        available = len(sampler.products())
        written = sampler.write(
            args.out_dir,
            fmt=args.format,
            overwrite=args.overwrite,
            manifest=args.manifest or None,
            numbering=args.numbering,
        )
    print(f"db={args.db}")
    print(f"run_id={sampler.run_id or 'all'}")
    print(f"available={available} sampled={len(written)} format={args.format}")
    for path in written:
        print(path)
    return 0 if written else 1


if __name__ == "__main__":
    raise SystemExit(main())
