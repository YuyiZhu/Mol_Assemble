#!/usr/bin/env python3
"""CLI：从数据库按需导出产物（薄封装，业务逻辑在 molassembly.export）。"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from molassembly.export import ProductExporter


def main() -> int:
    parser = argparse.ArgumentParser(description="从 molassembly DB 导出产物")
    parser.add_argument("--db", required=True)
    parser.add_argument("--run-id", default="latest")
    parser.add_argument("--product-ids", default="")
    parser.add_argument("--formula", default="")
    parser.add_argument("--status", default="")
    parser.add_argument("--limit", type=int, default=0)
    parser.add_argument("--out-sdf", default="")
    parser.add_argument("--out-csv", default="")
    parser.add_argument("--out-png", default="")
    args = parser.parse_args()

    ids = [int(x) for x in args.product_ids.split(",") if x.strip()]
    with ProductExporter(args.db, run_id=args.run_id) as exporter:
        rows = exporter.export(
            sdf_path=args.out_sdf or None,
            csv_path=args.out_csv or None,
            png_path=args.out_png or None,
            product_ids=ids or None,
            formula=args.formula or None,
            status=args.status or None,
            limit=args.limit or None,
        )
    print(f"db={args.db} run_id={exporter.run_id} products={len(rows)}")
    for row in rows:
        print(
            f"  #{row.product_id} {row.status} {row.formula} MW={row.mw:.2f} "
            f"bond_type={row.bond_type} {row.inchi_key}"
        )
    return 0 if rows else 1


if __name__ == "__main__":
    raise SystemExit(main())
