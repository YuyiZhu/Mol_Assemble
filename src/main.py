#!/usr/bin/env python3
"""应用入口：等价于 ``python -m molassembly`` / ``molassembly`` 命令。

推荐直接使用安装后的 console script::

    molassembly --help

开发环境（未安装）::

    PYTHONPATH=src python3 src/main.py --help
"""

from __future__ import annotations

import sys
from pathlib import Path

# 支持直接 `python3 src/main.py` 运行（无需先安装）
sys.path.insert(0, str(Path(__file__).resolve().parent))

from molassembly.cli import main  # noqa: E402


if __name__ == "__main__":
    raise SystemExit(main())
