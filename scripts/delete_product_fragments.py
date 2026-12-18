#!/usr/bin/env python3
"""从组合产物数据库中删除指定片段及其组合树节点。

删除范围
--------
给定 ``--fragment-ids``（例如 ``24,26,31``）：

1. 从 ``fragments`` 表删除这些片段（如果存在）；
2. 找出所有直接使用这些片段的节点：
   * ``products.fragment_id`` 命中的 core/arm/product；
   * core 的 ``seed_fragment_ids_json`` 命中的 core；
   * 兜底扫描 ``atom_sources_json`` 命中的节点；
3. 删除这些节点及其所有后代（沿 ``parent_id`` 向下）；
4. 删除因此变空的 run；仍有节点保留的 run 会重算 ``stats_json`` 中的数量；
5. 把 ``fragment_ingest_rows`` 中对已删除片段的引用置空（保留历史行）。

默认只做 dry-run；确认后加 ``--apply`` 才真正修改数据库。建议同时使用
``--backup`` 先做 SQLite 在线备份。

示例::

    # 先看会删除什么
    python scripts/delete_product_fragments.py \
        --db db/products.db --fragment-ids 24,26,31

    # 备份后执行
    python scripts/delete_product_fragments.py \
        --db db/products.db --fragment-ids 24,26,31 \
        --backup db/products.before_delete.db --apply
"""

from __future__ import annotations

import argparse
import json
import sqlite3
import sys
from collections import defaultdict
from pathlib import Path


def _parse_fragment_ids(raw: str) -> list[str]:
    values: list[str] = []
    for item in str(raw or "").replace(";", ",").split(","):
        value = item.strip()
        if value and value not in values:
            values.append(value)
    if not values:
        raise ValueError("--fragment-ids 不能为空")
    return values


def _json_list(value: str | None) -> list:
    try:
        data = json.loads(value or "[]")
        return data if isinstance(data, list) else []
    except (TypeError, ValueError):
        return []


def _seed_ids(value: str | None) -> set[str]:
    return {str(item) for item in _json_list(value) if item is not None}


def _atom_source_ids(value: str | None) -> set[str]:
    ids: set[str] = set()
    for item in _json_list(value):
        if isinstance(item, (list, tuple)) and item:
            ids.add(str(item[0]))
        elif isinstance(item, str):
            ids.add(item)
    return ids


def plan_deletion(con: sqlite3.Connection, fragment_ids: list[str]) -> dict:
    """只读分析：返回受影响的节点、run、片段等。"""
    targets = set(fragment_ids)
    rows = list(con.execute(
        "SELECT product_id, parent_id, kind, run_id, fragment_id, "
        "seed_fragment_ids_json, atom_sources_json FROM products"
    ))
    by_id = {int(r[0]): r for r in rows}
    children: dict[int, list[int]] = defaultdict(list)
    for pid, parent_id, *_ in rows:
        if parent_id is not None:
            children[int(parent_id)].append(int(pid))

    roots: set[int] = set()
    for row in rows:
        pid, _parent, kind, _run, fragment_id, seed_json, atom_json = row
        if fragment_id is not None and str(fragment_id) in targets:
            roots.add(int(pid))
        if str(kind) == "core" and _seed_ids(seed_json) & targets:
            roots.add(int(pid))
        if _atom_source_ids(atom_json) & targets:
            roots.add(int(pid))

    affected: set[int] = set()
    stack = list(roots)
    while stack:
        pid = stack.pop()
        if pid in affected:
            continue
        affected.add(pid)
        stack.extend(children.get(pid, []))

    affected_runs = {str(by_id[pid][3]) for pid in affected}
    by_kind: dict[str, int] = defaultdict(int)
    by_run: dict[str, int] = defaultdict(int)
    for pid in affected:
        row = by_id[pid]
        by_kind[str(row[2])] += 1
        by_run[str(row[3])] += 1

    # 删除后每个 run 剩余节点
    remaining_runs = {
        str(run_id): sum(1 for r in rows if str(r[3]) == str(run_id) and int(r[0]) not in affected)
        for run_id in affected_runs
    }
    runs_to_delete = sorted(run for run, count in remaining_runs.items() if count == 0)
    runs_to_keep = sorted(run for run, count in remaining_runs.items() if count > 0)

    existing_fragments = [
        str(r[0]) for r in con.execute("SELECT fragment_id FROM fragments")
        if str(r[0]) in targets
    ]
    missing_fragments = sorted(targets - set(existing_fragments))

    # 计算每个受影响节点的深度，删除时子节点先删
    depths: dict[int, int] = {}
    for pid in affected:
        depth = 0
        current = pid
        seen: set[int] = set()
        while current in by_id and by_id[current][1] is not None and current not in seen:
            seen.add(current)
            current = int(by_id[current][1])
            depth += 1
        depths[pid] = depth

    return {
        "fragment_ids": sorted(targets),
        "existing_fragments": sorted(existing_fragments),
        "missing_fragments": missing_fragments,
        "affected_nodes": len(affected),
        "affected_by_kind": dict(by_kind),
        "affected_by_run": dict(by_run),
        "roots": sorted(roots),
        "affected_product_ids": sorted(
            int(pid) for pid in affected if str(by_id[pid][2]) == "product"
        ),
        "affected_ids": sorted(affected),
        "delete_order": sorted(affected, key=lambda pid: -depths[pid]),
        "runs_to_delete": runs_to_delete,
        "runs_to_keep": runs_to_keep,
    }


def _backup(db_path: Path, backup_path: Path) -> None:
    backup_path.parent.mkdir(parents=True, exist_ok=True)
    src = sqlite3.connect(str(db_path))
    dst = sqlite3.connect(str(backup_path))
    try:
        src.backup(dst)
    finally:
        src.close()
        dst.close()


def apply_deletion(con: sqlite3.Connection, plan: dict) -> dict:
    """在事务中执行删除。调用者负责提交/回滚。"""
    fragments = plan["fragment_ids"]
    affected = plan["affected_ids"]
    affected_runs = list(plan["affected_by_run"])

    for pid in plan["delete_order"]:
        con.execute("DELETE FROM products WHERE product_id = ?", (int(pid),))

    placeholders = ",".join("?" for _ in fragments)
    con.execute(f"DELETE FROM fragments WHERE fragment_id IN ({placeholders})", fragments)
    con.execute(
        f"UPDATE fragment_ingest_rows SET fragment_id = NULL "
        f"WHERE fragment_id IN ({placeholders})",
        fragments,
    )

    deleted_runs = list(plan["runs_to_delete"])
    if deleted_runs:
        placeholders_runs = ",".join("?" for _ in deleted_runs)
        con.execute(
            f"DELETE FROM runs WHERE run_id IN ({placeholders_runs})", deleted_runs
        )

    # 保留的 run 重算 inserted/final_products/final_ids
    for run_id in plan["runs_to_keep"]:
        kinds = dict(con.execute(
            "SELECT kind, COUNT(*) FROM products WHERE run_id = ? GROUP BY kind",
            (run_id,),
        ))
        final_ids = [
            int(r[0]) for r in con.execute(
                "SELECT product_id FROM products WHERE run_id = ? AND kind = 'product' "
                "ORDER BY product_id",
                (run_id,),
            )
        ]
        row = con.execute("SELECT stats_json FROM runs WHERE run_id = ?", (run_id,)).fetchone()
        if row is None:
            continue
        try:
            stats = json.loads(row[0] or "{}")
        except (TypeError, ValueError):
            stats = {}
        inserted = stats.get("inserted") if isinstance(stats.get("inserted"), dict) else {}
        for kind in ("core", "arm", "product"):
            inserted[kind] = int(kinds.get(kind, 0))
        stats["inserted"] = inserted
        stats["final_products"] = len(final_ids)
        stats["final_ids"] = final_ids
        con.execute(
            "UPDATE runs SET stats_json = ? WHERE run_id = ?",
            (json.dumps(stats, ensure_ascii=False), run_id),
        )

    return {
        "deleted_nodes": len(plan["delete_order"]),
        "deleted_fragments": plan["existing_fragments"],
        "deleted_runs": deleted_runs,
        "kept_runs": plan["runs_to_keep"],
    }


def main() -> int:
    parser = argparse.ArgumentParser(
        description="删除组合产物 DB 中的指定片段及其 product/core/子树节点"
    )
    parser.add_argument("--db", required=True, help="组合产物数据库 products.db")
    parser.add_argument("--fragment-ids", required=True,
                        help="要删除的片段 ID，逗号分隔，如 24,26,31")
    parser.add_argument("--apply", action="store_true",
                        help="真正执行删除；默认仅 dry-run")
    parser.add_argument("--backup", default="",
                        help="执行前 SQLite 备份路径（可选，建议）")
    parser.add_argument("--report-json", default="",
                        help="把删除计划/结果写入 JSON 文件")
    args = parser.parse_args()

    db_path = Path(args.db).expanduser()
    if not db_path.exists():
        print(f"错误：数据库不存在：{db_path}", file=sys.stderr)
        return 2
    try:
        fragment_ids = _parse_fragment_ids(args.fragment_ids)
    except ValueError as exc:
        print(f"错误：{exc}", file=sys.stderr)
        return 2

    # 分析阶段用只读连接，避免 dry-run 误写
    con = sqlite3.connect(f"file:{db_path.resolve()}?mode=ro", uri=True)
    try:
        plan = plan_deletion(con, fragment_ids)
    finally:
        con.close()

    print(f"db: {db_path}")
    print(f"target fragments: {fragment_ids}")
    print(f"existing: {plan['existing_fragments']}  missing: {plan['missing_fragments']}")
    print(f"affected nodes: {plan['affected_nodes']} {plan['affected_by_kind']}")
    print(f"affected products: {plan['affected_product_ids']}")
    print(f"affected runs: {plan['affected_by_run']}")
    print(f"runs to delete (empty after): {plan['runs_to_delete']}")
    print(f"runs to keep (partial): {plan['runs_to_keep']}")
    if not args.apply:
        print("DRY-RUN：未修改数据库；加 --apply 执行删除。")
        if args.report_json:
            Path(args.report_json).write_text(
                json.dumps(plan, ensure_ascii=False, indent=2), encoding="utf-8"
            )
        return 0

    if args.backup:
        _backup(db_path, Path(args.backup).expanduser())
        print(f"backup: {args.backup}")

    con = sqlite3.connect(str(db_path))
    try:
        con.execute("PRAGMA foreign_keys = ON")
        con.execute("BEGIN IMMEDIATE")
        result = apply_deletion(con, plan)
        con.commit()
    except Exception:
        con.rollback()
        raise
    finally:
        con.close()

    print("APPLIED:", result)
    print("integrity_check:", end=" ")
    check = sqlite3.connect(f"file:{db_path.resolve()}?mode=ro", uri=True)
    try:
        print(check.execute("PRAGMA integrity_check").fetchone()[0])
    finally:
        check.close()
    if args.report_json:
        Path(args.report_json).write_text(
            json.dumps({"plan": plan, "result": result}, ensure_ascii=False, indent=2),
            encoding="utf-8",
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
