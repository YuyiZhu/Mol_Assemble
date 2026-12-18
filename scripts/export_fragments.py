#!/usr/bin/env python3
"""从片段数据库导出 ``id,smiles`` CSV。

示例::

    # 导出全部片段到文件
    python scripts/export_fragments.py \
        --db db/fragments.db \
        --out fragments_export.csv

    # 输出到 stdout
    python scripts/export_fragments.py --db db/fragments.db

    # 只导出前 10 个、按数据库插入顺序
    python scripts/export_fragments.py \
        --db db/fragments.db --limit 10 --order db \
        --out fragments_first10.csv

只读取 ``fragments`` 表，不修改数据库；输出列为 ``id,smiles``，可直接作为
CSV 摄入的输入（id 即 fragment_id，smiles 为片段 SMILES）。
"""

from __future__ import annotations

import argparse
import csv
import sqlite3
import sys
from pathlib import Path


def _natural_id_key(value: str) -> tuple[int, object]:
    """数字 ID 按数值排序，其他 ID 按字典序；混合时数字在前。"""
    text = str(value)
    if text.isdigit():
        return (0, int(text))
    return (1, text.lower())


def read_fragments(db_path: Path, *, order: str = "id", limit: int | None = None) -> list[tuple[str, str]]:
    """读取 fragments 表中的 (fragment_id, smiles)。"""
    if not db_path.exists():
        raise FileNotFoundError(f"数据库不存在: {db_path}")
    # mode=ro 防止误写；WAL 中已提交的数据仍可读。
    uri = f"file:{db_path.resolve()}?mode=ro"
    con = sqlite3.connect(uri, uri=True)
    try:
        sql = "SELECT fragment_id, smiles FROM fragments"
        if order == "db":
            sql += " ORDER BY rowid"
        rows = [
            (str(fid), str(smiles or ""))
            for fid, smiles in con.execute(sql)
        ]
    finally:
        con.close()
    if order == "id":
        rows.sort(key=lambda item: _natural_id_key(item[0]))
    elif order == "db":
        pass  # SELECT 顺序 = 表的 rowid/插入顺序
    else:
        raise ValueError("order 只支持 id / db")
    if limit is not None:
        rows = rows[: max(0, int(limit))]
    return rows


def export_fragments(
    db_path: str | Path,
    *,
    out_path: str | Path | None = None,
    order: str = "id",
    limit: int | None = None,
    header: bool = True,
) -> list[tuple[str, str]]:
    """导出片段并返回写出的行。"""
    rows = read_fragments(Path(db_path), order=order, limit=limit)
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
    parser = argparse.ArgumentParser(description="从片段数据库导出 id,smiles CSV")
    parser.add_argument("--db", required=True, help="片段数据库 SQLite（fragments.db）")
    parser.add_argument("--out", default="", help="输出 CSV；为空时打印到 stdout")
    parser.add_argument("--order", choices=("id", "db"), default="id",
                        help="排序：id=自然 ID 顺序（默认）；db=数据库插入顺序")
    parser.add_argument("--limit", type=int, default=None, help="只导出前 N 个")
    parser.add_argument("--no-header", action="store_true", help="不写表头")
    args = parser.parse_args()

    rows = export_fragments(
        args.db,
        out_path=args.out or None,
        order=args.order,
        limit=args.limit,
        header=not args.no_header,
    )
    if args.out:
        print(f"exported {len(rows)} fragments -> {args.out}", file=sys.stderr)
    return 0 if rows else 1


if __name__ == "__main__":
    raise SystemExit(main())
