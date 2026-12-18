#!/usr/bin/env python3
"""读取 SQLite 数据库的 schema 关键字。

这里的“关键字”指数据库结构中的可检索标识符和约束：

* 表 / 视图名
* 列名
* 主键（PRIMARY KEY）
* 外键（FOREIGN KEY）
* 索引（INDEX / UNIQUE）及其列
* 建表 / 建索引 SQL（可选）

示例::

    # 文本摘要
    python scripts/db_keywords.py --db db/products.db

    # 机器可读 JSON
    python scripts/db_keywords.py --db db/products.db --format json \
        --out products_schema.json

    # 输出 DDL
    python scripts/db_keywords.py --db db/products.db --format sql

只读取数据库，不修改任何表。
"""

from __future__ import annotations

import argparse
import json
import sqlite3
import sys
from pathlib import Path


def _query(con: sqlite3.Connection, sql: str, params: tuple = ()) -> list[tuple]:
    return [tuple(row) for row in con.execute(sql, params)]


def inspect_database(db_path: str | Path, *, include_internal: bool = False) -> dict:
    path = Path(db_path).expanduser()
    if not path.exists():
        raise FileNotFoundError(f"数据库不存在: {path}")
    con = sqlite3.connect(f"file:{path.resolve()}?mode=ro", uri=True)
    try:
        version = int(con.execute("PRAGMA user_version").fetchone()[0])
        journal = str(con.execute("PRAGMA journal_mode").fetchone()[0])
        objects = _query(
            con,
            "SELECT name, type, sql FROM sqlite_master "
            "WHERE type IN ('table','view') ORDER BY name",
        )
        tables: dict[str, dict] = {}
        all_columns: list[str] = []
        all_indexes: list[str] = []
        all_foreign_tables: list[str] = []
        ddl: list[str] = []

        for name, obj_type, sql in objects:
            if not include_internal and str(name).startswith("sqlite_"):
                continue
            cols = []
            for cid, cname, ctype, notnull, default, pk in _query(
                con, f'PRAGMA table_info("{name}")'
            ):
                cols.append({
                    "cid": int(cid),
                    "name": str(cname),
                    "type": str(ctype or ""),
                    "notnull": bool(notnull),
                    "default": default,
                    "primary_key": int(pk) > 0,
                    "pk_order": int(pk),
                })
                all_columns.append(str(cname))

            indexes = []
            for seq, idx_name, unique, origin, partial in _query(
                con, f'PRAGMA index_list("{name}")'
            ):
                idx_cols = [
                    str(row[2]) if row[2] is not None else "<expr>"
                    for row in _query(con, f'PRAGMA index_info("{idx_name}")')
                ]
                idx_sql_row = con.execute(
                    "SELECT sql FROM sqlite_master WHERE type='index' AND name=?",
                    (str(idx_name),),
                ).fetchone()
                indexes.append({
                    "name": str(idx_name),
                    "unique": bool(unique),
                    "origin": str(origin),
                    "partial": bool(partial),
                    "columns": idx_cols,
                    "sql": str(idx_sql_row[0]) if idx_sql_row and idx_sql_row[0] else "",
                })
                if not str(idx_name).startswith("sqlite_autoindex"):
                    all_indexes.append(str(idx_name))

            fks = [
                {
                    "id": int(row[0]),
                    "seq": int(row[1]),
                    "table": str(row[2]),
                    "from": str(row[3]),
                    "to": str(row[4]) if row[4] is not None else None,
                    "on_update": str(row[5]),
                    "on_delete": str(row[6]),
                    "match": str(row[7]),
                }
                for row in _query(con, f'PRAGMA foreign_key_list("{name}")')
            ]
            all_foreign_tables.extend(fk["table"] for fk in fks)
            primary_key = [c["name"] for c in cols if c["primary_key"]]
            tables[str(name)] = {
                "type": str(obj_type),
                "columns": cols,
                "primary_key": primary_key,
                "foreign_keys": fks,
                "indexes": indexes,
                "sql": str(sql or ""),
            }
            if sql:
                ddl.append(str(sql))

        for row in con.execute(
            "SELECT sql FROM sqlite_master WHERE type='index' AND sql IS NOT NULL "
            "ORDER BY name"
        ):
            if row[0]:
                ddl.append(str(row[0]))
    finally:
        con.close()

    keywords = {
        "tables": sorted(tables),
        "columns": sorted(set(all_columns)),
        "indexes": sorted(set(all_indexes)),
        "foreign_key_targets": sorted(set(all_foreign_tables)),
    }
    return {
        "database": str(path.resolve()),
        "schema_version": version,
        "journal_mode": journal,
        "tables": tables,
        "keywords": keywords,
        "ddl": ddl,
    }


def render_text(info: dict) -> str:
    lines = [
        f"database: {info['database']}",
        f"schema_version: {info['schema_version']}  journal_mode: {info['journal_mode']}",
        f"tables ({len(info['keywords']['tables'])}): {', '.join(info['keywords']['tables'])}",
        "",
    ]
    for name, table in info["tables"].items():
        lines.append(f"[{table['type']}] {name}")
        lines.append(f"  primary_key: {', '.join(table['primary_key']) or '-'}")
        for col in table["columns"]:
            flags = []
            if col["primary_key"]:
                flags.append("PK")
            if col["notnull"]:
                flags.append("NOT NULL")
            lines.append(
                f"  - {col['name']}: {col['type']}"
                + (f"  [{', '.join(flags)}]" if flags else "")
            )
        for fk in table["foreign_keys"]:
            lines.append(
                f"  foreign_key: {fk['from']} -> {fk['table']}.{fk['to']} "
                f"(on_delete={fk['on_delete']})"
            )
        for idx in table["indexes"]:
            kind = "UNIQUE" if idx["unique"] else "INDEX"
            if idx["origin"] == "pk":
                kind = "PRIMARY KEY"
            suffix = " PARTIAL" if idx["partial"] else ""
            lines.append(
                f"  {kind}{suffix}: {idx['name']} ({', '.join(idx['columns'])})"
            )
        lines.append("")
    lines.append("keywords:")
    for key, values in info["keywords"].items():
        lines.append(f"  {key}: {', '.join(values)}")
    return "\n".join(lines) + "\n"


def render_sql(info: dict) -> str:
    return ";\n\n".join(stmt.strip().rstrip(";") for stmt in info["ddl"]) + ";\n"


def main() -> int:
    parser = argparse.ArgumentParser(description="读取 SQLite 数据库 schema 关键字")
    parser.add_argument("--db", required=True, help="SQLite 数据库路径")
    parser.add_argument("--format", choices=("text", "json", "sql"), default="text")
    parser.add_argument("--out", default="", help="输出文件；为空打印到 stdout")
    parser.add_argument("--include-internal", action="store_true",
                        help="包含 sqlite_* 内部对象（默认排除）")
    args = parser.parse_args()

    try:
        info = inspect_database(args.db, include_internal=args.include_internal)
    except (FileNotFoundError, sqlite3.Error) as exc:
        print(f"错误：{exc}", file=sys.stderr)
        return 2

    if args.format == "json":
        output = json.dumps(info, ensure_ascii=False, indent=2)
    elif args.format == "sql":
        output = render_sql(info)
    else:
        output = render_text(info)

    if args.out:
        target = Path(args.out).expanduser()
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(output, encoding="utf-8")
        print(f"written: {args.out}", file=sys.stderr)
    else:
        print(output, end="")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
