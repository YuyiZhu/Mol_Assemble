#!/usr/bin/env python3
"""从 DB 按需导出产物，不重新运行组合。

示例：
  python3 scripts/export_products.py --db runs/.../all_double.db --run-id latest \
      --out-sdf out.sdf --out-csv out.csv --out-png out.png
  python3 scripts/export_products.py --db ... --formula C64H34N10O10 --out-sdf target.sdf
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from rdkit import Chem
from rdkit.Chem import Draw

from molassembly.db import Database


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--db", required=True)
    ap.add_argument("--run-id", default="latest", help="run_id 或 latest")
    ap.add_argument("--product-ids", default="", help="逗号分隔的 product_id")
    ap.add_argument("--formula", default="")
    ap.add_argument("--status", default="")
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--out-sdf", default="")
    ap.add_argument("--out-csv", default="")
    ap.add_argument("--out-png", default="")
    args = ap.parse_args()

    db = Database(args.db, create=False)
    try:
        if args.run_id == "latest":
            runs = db.list_runs(limit=1)
            run_id = runs[0]["run_id"] if runs else None
        else:
            run_id = args.run_id
        products = [p for p in db.list_products(kind="product", limit=None)
                    if run_id is None or p.run_id == run_id]
        ids = {int(x) for x in args.product_ids.split(",") if x.strip()}
        if ids:
            products = [p for p in products if p.product_id in ids]
        if args.formula:
            products = [p for p in products if p.formula == args.formula]
        if args.status:
            products = [p for p in products if p.status == args.status]
        products.sort(key=lambda p: -p.assessment.scores.get("total", 0))
        if args.limit:
            products = products[:args.limit]
        print(f"db={args.db} run_id={run_id} products={len(products)}")
        for p in products:
            print(f"  #{p.product_id} {p.status} {p.formula} MW={p.mw:.2f} bond_type={p.bond_type} {p.inchi_key}")
        if not products:
            return 1
        if args.out_sdf:
            path = Path(args.out_sdf).expanduser(); path.parent.mkdir(parents=True, exist_ok=True)
            w = Chem.SDWriter(str(path))
            for p in products:
                m = Chem.MolFromMolBlock(p.molblock, removeHs=False)
                if m is None: continue
                m.SetProp("_Name", f"product_{p.product_id}")
                for k, v in [("product_id", p.product_id), ("run_id", p.run_id), ("status", p.status),
                             ("formula", p.formula), ("mw", f"{p.mw:.3f}"), ("bond_type", p.bond_type),
                             ("inchi_key", p.inchi_key), ("smiles", p.smiles)]:
                    m.SetProp(k, str(v))
                w.write(m)
            w.close(); print(f"SDF: {path}")
        if args.out_csv:
            path = Path(args.out_csv).expanduser(); path.parent.mkdir(parents=True, exist_ok=True)
            with path.open("w", newline="", encoding="utf-8") as fh:
                wr = csv.writer(fh)
                wr.writerow(["product_id", "run_id", "status", "score", "formula", "mw", "bond_type", "inchi_key", "smiles"])
                for p in products:
                    wr.writerow([p.product_id, p.run_id, p.status, f"{p.assessment.scores.get('total',0):.4f}",
                                 p.formula, f"{p.mw:.3f}", p.bond_type, p.inchi_key, p.smiles])
            print(f"CSV: {path}")
        if args.out_png:
            path = Path(args.out_png).expanduser(); path.parent.mkdir(parents=True, exist_ok=True)
            mols, legends = [], []
            for p in products[:12]:
                m = Chem.MolFromMolBlock(p.molblock, removeHs=False)
                if m is None: continue
                m = Chem.RemoveHs(m); Chem.rdDepictor.Compute2DCoords(m)
                mols.append(m); legends.append(f"#{p.product_id} {p.status} score={p.assessment.scores.get('total',0):.3f} {p.formula}")
            if mols:
                Draw.MolsToGridImage(mols, molsPerRow=3, subImgSize=(1000, 750), legends=legends).save(str(path))
                print(f"PNG: {path}")
        return 0
    finally:
        db.close()


if __name__ == "__main__":
    raise SystemExit(main())
