#!/usr/bin/env python3
"""CLI：从 JSON 控制文件运行组合（业务逻辑在 molassembly.control）。"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from molassembly.control import ControlFileRunner


def main() -> int:
    parser = argparse.ArgumentParser(description="从 JSON 控制文件运行分子组合")
    parser.add_argument("control", help="控制文件路径 (JSON)")
    args = parser.parse_args()

    runner = ControlFileRunner(args.control)
    report = runner.run()
    print(f"control: {report.control_path}")
    print(f"run_id(s): {report.run_ids}")
    print(f"db: {runner.target_db_path}")
    print(f"imported fragments: {report.imported_fragments}")
    if report.auto_cores:
        print(f"auto cores: {report.auto_cores}")
    if report.skipped_runs:
        print(f"skipped runs: {len(report.skipped_runs)}")
        for skipped in report.skipped_runs:
            print(f"  skipped core={skipped.get('core_id')} layers={skipped.get('layers')}: {skipped.get('error')}")
    print(f"products: {len(report.products)}  statuses: {report.statuses}")
    print(f"verification: {report.verification_ok}/{len(report.products)} ok")
    for product in report.products:
        print(
            f"  #{product.product_id} {product.status} {product.formula} "
            f"MW={product.mw:.2f} bond_type={product.bond_type} "
            f"InChIKey={product.inchi_key}"
        )
    if not report.ok:
        print(f"组合失败：{report.error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
