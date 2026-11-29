#!/usr/bin/env python3
"""生成 examples/ 下的示例片段库与 assembly 配置。

用法::

    python3 scripts/make_examples.py                  # 写到 examples/
    python3 scripts/make_examples.py --out /tmp/ex    # 写到指定目录
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from molassembly.examples import DEFAULT_FRAGMENTS, make_example_library, write_examples  # noqa: E402


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="生成 molassembly 示例片段与配置")
    parser.add_argument("--out", default=str(ROOT / "examples"), help="输出目录（默认 examples/）")
    args = parser.parse_args(argv)

    out = Path(args.out)
    paths = write_examples(out)
    lib = make_example_library()
    print(f"示例片段库（{len(lib)} 个）：")
    print(f"{'fragment_id':24s} {'name':8s} {'sites':>5s} {'classes':>7s}  smiles")
    for frag in lib:
        print(
            f"{frag.fragment_id:24s} {frag.name:8s} {len(frag.sites):5d} "
            f"{frag.props.get('n_site_classes', 0):7d}  {frag.smiles}"
        )
    print("\n生成文件：")
    for key, path in paths.items():
        print(f"  {key:16s} {path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
