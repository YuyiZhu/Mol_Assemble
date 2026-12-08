"""产物导出服务。

组合引擎只负责把结果写入 SQLite；本模块负责在需要时从数据库读取产物并生成
SDF / CSV / PNG。这样大规模组合不会因为同步生成图片或 SDF 而拖慢，也不会
重复占用磁盘。

典型用法::

    exporter = ProductExporter("runs/control_auto_core/auto_core_l2.db")
    exporter.export(
        sdf_path="out.sdf",
        csv_path="out.csv",
        png_path="out.png",
        formula="C64H34N10O10",
    )
"""

from __future__ import annotations

import csv
from pathlib import Path
from typing import Iterable

from rdkit import Chem
from rdkit.Chem import Draw

from .db import Database
from .models import ProductRecord


class ProductExporter:
    """从 molassembly 数据库按需读取并导出产物。

    这是一个**只读**服务：不会重新运行组合，也不会修改数据库。所有路径解析
    规则由调用方控制；本类只确保父目录存在。

    Args:
        db_path: SQLite 数据库路径。
        run_id: ``"latest"`` 表示最近一次 run，也可传具体 run_id。
    """

    def __init__(self, db_path: str | Path, run_id: str = "latest") -> None:
        self.db_path = Path(db_path)
        if not self.db_path.exists():
            raise FileNotFoundError(f"数据库不存在: {self.db_path}")
        self._db = Database(self.db_path, create=False)
        self.run_id = self._resolve_run_id(run_id)
        self._closed = False

    def _resolve_run_id(self, run_id: str) -> str | None:
        if run_id != "latest":
            return run_id
        runs = self._db.list_runs(limit=1)
        return runs[0]["run_id"] if runs else None

    @property
    def database(self) -> Database:
        """底层数据库连接（仅供高级只读查询使用）。"""
        return self._db

    def products(
        self,
        *,
        product_ids: Iterable[int] | None = None,
        formula: str | None = None,
        status: str | None = None,
        limit: int | None = None,
    ) -> list[ProductRecord]:
        """按 run/条件筛选产物，按总分降序返回。

        参数均为可选过滤条件；``product_ids`` 优先级最高，通常用于精确导出。
        """
        ids = {int(x) for x in product_ids} if product_ids else set()
        rows = [
            p for p in self._db.list_products(kind="product", limit=None)
            if self.run_id is None or p.run_id == self.run_id
        ]
        if ids:
            rows = [p for p in rows if p.product_id in ids]
        if formula:
            rows = [p for p in rows if p.formula == formula]
        if status:
            rows = [p for p in rows if p.status == status]
        rows.sort(key=lambda p: -p.assessment.scores.get("total", 0.0))
        return rows[:limit] if limit else rows

    def export(
        self,
        *,
        sdf_path: str | Path | None = None,
        csv_path: str | Path | None = None,
        png_path: str | Path | None = None,
        product_ids: Iterable[int] | None = None,
        formula: str | None = None,
        status: str | None = None,
        limit: int | None = None,
    ) -> list[ProductRecord]:
        """导出指定产物；返回实际导出的产物列表。

        只有显式给出路径的格式才会生成文件。SDF 保留数据库中的 3D molblock
        和显式 H；CSV 是轻量表格；PNG 用于快速人工查看（最多 12 个）。
        """
        rows = self.products(
            product_ids=product_ids, formula=formula, status=status, limit=limit
        )
        if sdf_path:
            self._write_sdf(rows, Path(sdf_path))
        if csv_path:
            self._write_csv(rows, Path(csv_path))
        if png_path:
            self._write_png(rows, Path(png_path))
        return rows

    @staticmethod
    def _ensure_parent(path: Path) -> None:
        path.parent.mkdir(parents=True, exist_ok=True)

    def _write_sdf(self, rows: list[ProductRecord], path: Path) -> None:
        self._ensure_parent(path)
        writer = Chem.SDWriter(str(path))
        try:
            for product in rows:
                mol = Chem.MolFromMolBlock(product.molblock, removeHs=False)
                if mol is None:
                    continue
                mol.SetProp("_Name", f"product_{product.product_id}")
                for key, value in (
                    ("product_id", product.product_id),
                    ("run_id", product.run_id),
                    ("status", product.status),
                    ("formula", product.formula),
                    ("mw", f"{product.mw:.3f}"),
                    ("bond_type", product.bond_type),
                    ("inchi_key", product.inchi_key),
                    ("smiles", product.smiles),
                ):
                    mol.SetProp(key, str(value))
                writer.write(mol)
        finally:
            writer.close()

    def _write_csv(self, rows: list[ProductRecord], path: Path) -> None:
        self._ensure_parent(path)
        with path.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle)
            writer.writerow([
                "product_id", "run_id", "status", "score", "formula",
                "mw", "bond_type", "inchi_key", "smiles",
            ])
            for product in rows:
                writer.writerow([
                    product.product_id, product.run_id, product.status,
                    f"{product.assessment.scores.get('total', 0):.4f}",
                    product.formula, f"{product.mw:.3f}",
                    product.bond_type, product.inchi_key, product.smiles,
                ])

    def _write_png(self, rows: list[ProductRecord], path: Path) -> None:
        self._ensure_parent(path)
        mols, legends = [], []
        for product in rows[:12]:
            mol = Chem.MolFromMolBlock(product.molblock, removeHs=False)
            if mol is None:
                continue
            mol = Chem.RemoveHs(mol)
            Chem.rdDepictor.Compute2DCoords(mol)
            mols.append(mol)
            legends.append(
                f"#{product.product_id} {product.status} "
                f"score={product.assessment.scores.get('total', 0):.3f} {product.formula}"
            )
        if mols:
            Draw.MolsToGridImage(
                mols, molsPerRow=3, subImgSize=(1000, 750), legends=legends
            ).save(str(path))

    def close(self) -> None:
        """关闭数据库连接；可重复调用。"""
        if not self._closed:
            self._db.close()
            self._closed = True

    def __enter__(self) -> "ProductExporter":
        return self

    def __exit__(self, *_exc_info) -> None:
        self.close()

    def __del__(self) -> None:  # pragma: no cover - 仅安全兜底
        try:
            self.close()
        except Exception:
            pass
