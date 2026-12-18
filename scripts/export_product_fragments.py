#!/usr/bin/env python3
"""从组合产物数据库导出片段 ``id,smiles``。

组合数据库（prod_db）通常会导入所用片段到 ``fragments`` 表，同时 ``products`` 表里
的装配节点通过 ``fragment_id`` / ``seed_fragment_ids_json`` 引用这些片段。本脚本支持：

* 默认：导出 prod_db 的 ``fragments`` 表全部片段；
* ``--used-only``：只导出实际参与组合的片段（按 run 统计）；
* ``--run-id latest|all|<id>``：配合 ``--used-only`` 选择 run；
* 输出列固定为 ``id,smiles``，可直接作为 CSV 摄入输入。

示例::

    python scripts/export_product_fragments.py \
        --db db/products.db --out used_fragments.csv

    # 只导出最新 run 实际使用到的片段
    python scripts/export_product_fragments.py \
        --db db/products.db --used-only --run-id latest \
        --out latest_used_fragments.csv
"""

from __future__ import annotations

import argparse
import csv
import json
import sqlite3
import sys
from pathlib import Path


def _natural_id_key(value: str) -> tuple[int, object]:
    text = str(value)
    if text.isdigit():
        return (0, int(text))
    return (1, text.lower())


def _resolve_run_id(con: sqlite3.Connection, run_id: str) -> str | None:
    if run_id == "all":
        return None
    if run_id != "latest":
        return run_id
    row = con.execute("SELECT run_id FROM runs ORDER BY started_at DESC LIMIT 1").fetchone()
    return str(row[0]) if row else None


def _used_fragment_ids(con: sqlite3.Connection, run_id: str | None) -> set[str]:
    """从装配节点收集实际使用的片段 ID。"""
    sql = "SELECT kind, fragment_id, seed_fragment_ids_json FROM products"
    params: tuple = ()
    if run_id is not None:
        sql += " WHERE run_id = ?"
        params = (run_id,)
    used: set[str] = set()
    for kind, fragment_id, seed_json in con.execute(sql, params):
        if fragment_id:
            used.add(str(fragment_id))
        if str(kind) == "core" and seed_json:
            try:
                for item in json.loads(seed_json or "[]"):
                    if item:
                        used.add(str(item))
            except (TypeError, ValueError):
                pass
    return used


def read_fragments(
    db_path: str | Path,
    *,
    used_only: bool = False,
    run_id: str = "all",
    order: str = "id",
    limit: int | None = None,
) -> list[tuple[str, str]]:
    path = Path(db_path)
    if not path.exists():
        raise FileNotFoundError(f"数据库不存在: {path}")
    con = sqlite3.connect(f"file:{path.resolve()}?mode=ro", uri=True)
    try:
        selected_run = _resolve_run_id(con, run_id) if used_only else None
        used = _used_fragment_ids(con, selected_run) if used_only else None
        sql = "SELECT fragment_id, smiles FROM fragments"
        if order == "db":
            sql += " ORDER BY rowid"
        rows = [
            (str(fid), str(smiles or ""))
            for fid, smiles in con.execute(sql)
            if used is None or str(fid) in used
        ]
    finally:
        con.close()
    if order == "id":
        rows.sort(key=lambda item: _natural_id_key(item[0]))
    elif order != "db":
        raise ValueError("order 只支持 id / db")
    if limit is not None:
        rows = rows[: max(0, int(limit))]
    return rows


def export_fragments_from_products(
    db_path: str | Path,
    *,
    out_path: str | Path | None = None,
    used_only: bool = False,
    run_id: str = "all",
    order: str = "id",
    limit: int | None = None,
    header: bool = True,
) -> list[tuple[str, str]]:
    rows = read_fragments(
        db_path, used_only=used_only, run_id=run_id, order=order, limit=limit
    )
    if out_path is None:
        writer = csv.writer(sys.stdout, lineterminator="\n")
        if header:
            writer.writerow(["id", "smiles"])
        writer.writerows(rows)
        return rows
    target = Path(out_path).expanduser()
    target.parent.mkdir(parents=True, exist_ok=True)
    with target.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        if header:
            writer.writerow(["id", "smiles"])
        writer.writerows(rows)
    return rows


def main() -> int:
    parser = argparse.ArgumentParser(description="从组合产物数据库导出片段 id,smiles CSV")
    parser.add_argument("--db", required=True, help="组合产物数据库（products.db）")
    parser.add_argument("--out", default="", help="输出 CSV；为空时打印到 stdout")
    parser.add_argument("--used-only", action="store_true",
                        help="只导出实际参与组合的片段，而不是 fragments 表全部")
    parser.add_argument("--run-id", default="all",
                        help="配合 --used-only：all（默认）/ latest / 具体 run_id")
    parser.add_argument("--order", choices=("id", "db"), default="id",
                        help="排序：id=自然 ID（默认）；db=数据库插入顺序")
    parser.add_argument("--limit", type=int, default=None, help="只导出前 N 个")
    parser.add_argument("--no-header", action="store_true", help="不写表头")
    args = parser.parse_args()

    rows = export_fragments_from_products(
        args.db,
        out_path=args.out or None,
        used_only=args.used_only,
        run_id=args.run_id,
        order=args.order,
        limit=args.limit,
        header=not args.no_header,
    )
    if args.out:
        print(f"exported {len(rows)} fragments -> {args.out}", file=sys.stderr)
    return 0 if rows else 1


if __name__ == "__main__":
    raise SystemExit(main())
