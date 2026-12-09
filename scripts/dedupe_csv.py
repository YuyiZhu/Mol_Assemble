#!/usr/bin/env python3
"""CSV 分子去重（只读 CSV，不写数据库）。

规则：
* 完整 InChIKey 相同即视为同一分子；InChIKey 不可用时退化为 canonical isomeric SMILES；
* 无法解析的 SMILES 默认保留（不参与结构去重），可在报告中查看；--drop-invalid 丢弃；
* 保留第一次出现的行，后续重复行写入 duplicates CSV，并记录 duplicate_of；
* 输入/输出均为 CSV，不访问数据库。

用法::

    uv run python scripts/dedupe_csv.py input.csv -o unique.csv
    uv run python scripts/dedupe_csv.py input.csv -o unique.csv \
        --duplicates duplicates.csv --report report.json
    uv run python scripts/dedupe_csv.py input.csv -o unique.csv --smiles-col SMILES --id-col ID
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable

from rdkit import Chem


class CsvDeduplicator:
    """按分子身份去重 CSV 行。

    Args:
        smiles_col: SMILES 列名。
        id_col: 可选的 ID 列名；用于 duplicate_of 标注。
        drop_invalid: True 时丢弃无法解析的 SMILES；默认保留并单独报告。
    """

    def __init__(self, *, smiles_col: str = "smiles", id_col: str = "", drop_invalid: bool = False) -> None:
        self.smiles_col = smiles_col
        self.id_col = id_col
        self.drop_invalid = drop_invalid
        self._groups: dict[str, list[dict[str, str]]] = {}

    @staticmethod
    def _identity(smiles: str) -> tuple[str | None, str, str]:
        """返回 (dedupe_key, canonical_smiles, note)；invalid 时 key=None。"""
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return None, "", "SMILES parse error"
        canonical = Chem.MolToSmiles(mol, isomericSmiles=True)
        try:
            inchi_key = Chem.MolToInchiKey(mol)
        except Exception:
            inchi_key = ""
        key = inchi_key or f"canonical:{canonical}"
        return key, canonical, ""

    def run(self, rows: list[dict[str, str]]) -> tuple[list[dict[str, str]], list[dict[str, str]], dict]:
        """返回 (unique_rows, duplicate_rows, report)。"""
        unique: list[dict[str, str]] = []
        duplicates: list[dict[str, str]] = []
        invalid: list[dict[str, str]] = []
        for row_index, row in enumerate(rows, start=2):  # 2 = 首条数据行
            smiles = (row.get(self.smiles_col) or "").strip()
            if not smiles:
                invalid.append({"row": row_index, "id": row.get(self.id_col, ""), "error": "empty SMILES"})
                if not self.drop_invalid:
                    unique.append(dict(row))
                continue
            key, canonical, note = self._identity(smiles)
            if key is None:
                invalid.append({"row": row_index, "id": row.get(self.id_col, ""), "error": note, "smiles": smiles})
                if not self.drop_invalid:
                    out = dict(row)
                    out["_canonical_smiles"] = ""
                    out["_inchi_key"] = ""
                    out["_duplicate_of"] = ""
                    out["_duplicate_count"] = "1"
                    unique.append(out)
                continue
            enriched = dict(row)
            enriched["_canonical_smiles"] = canonical
            enriched["_inchi_key"] = key.removeprefix("canonical:") if key.startswith("canonical:") else key
            self._groups.setdefault(key, []).append(enriched)
            if len(self._groups[key]) == 1:
                unique.append(enriched)
            else:
                first = self._groups[key][0]
                enriched["_duplicate_of"] = first.get(self.id_col, "") or str(
                    next((i for i, r in enumerate(unique, 1) if r is first), "")
                )
                duplicates.append(enriched)
        # 统一回填重复组大小（unique 与 duplicates 都有值）
        for group in self._groups.values():
            for row in group:
                row["_duplicate_count"] = str(len(group))
        for row in unique:
            if "_duplicate_count" not in row:
                row["_duplicate_count"] = "1"
        report = {
            "total_rows": len(rows),
            "unique_rows": len(unique),
            "duplicate_rows": len(duplicates),
            "invalid_rows": len(invalid),
            "duplicate_groups": sum(1 for group in self._groups.values() if len(group) > 1),
            "invalid": invalid,
            "duplicates": [
                {"id": row.get(self.id_col, ""), "duplicate_of": row.get("_duplicate_of", ""),
                 "inchi_key": row.get("_inchi_key", "")}
                for row in duplicates
            ],
        }
        return unique, duplicates, report


def _read_csv(path: Path) -> tuple[list[dict[str, str]], list[str]]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        if not reader.fieldnames:
            raise ValueError("CSV 没有表头")
        rows = [dict(row) for row in reader]
        return rows, list(reader.fieldnames)


def _write_csv(path: Path, rows: Iterable[dict[str, str]], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def main() -> int:
    parser = argparse.ArgumentParser(description="CSV 分子去重（不写数据库）")
    parser.add_argument("input", type=Path)
    parser.add_argument("-o", "--output", type=Path, required=True, help="去重后 CSV")
    parser.add_argument("--duplicates", type=Path, default=None, help="重复行 CSV")
    parser.add_argument("--report", type=Path, default=None, help="JSON 报告")
    parser.add_argument("--smiles-col", default="smiles")
    parser.add_argument("--id-col", default="id")
    parser.add_argument("--drop-invalid", action="store_true", help="丢弃无法解析的 SMILES")
    args = parser.parse_args()

    rows, fieldnames = _read_csv(args.input)
    if args.smiles_col not in fieldnames:
        print(f"找不到 SMILES 列 {args.smiles_col!r}；实际列：{fieldnames}", file=sys.stderr)
        return 2
    deduper = CsvDeduplicator(
        smiles_col=args.smiles_col,
        id_col=args.id_col if args.id_col in fieldnames else "",
        drop_invalid=args.drop_invalid,
    )
    unique, duplicates, report = deduper.run(rows)
    extra = ["_canonical_smiles", "_inchi_key", "_duplicate_count"]
    if not duplicates:
        extra += []
    _write_csv(args.output, unique, fieldnames + extra)
    if args.duplicates:
        _write_csv(args.duplicates, duplicates, fieldnames + extra + ["_duplicate_of"])
    if args.report:
        args.report.parent.mkdir(parents=True, exist_ok=True)
        args.report.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"input={args.input} rows={len(rows)}")
    print(f"unique={len(unique)} duplicates={len(duplicates)} invalid={len(report['invalid'])} "
          f"duplicate_groups={report['duplicate_groups']}")
    print(f"output={args.output}")
    if args.duplicates:
        print(f"duplicates={args.duplicates}")
    if args.report:
        print(f"report={args.report}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
