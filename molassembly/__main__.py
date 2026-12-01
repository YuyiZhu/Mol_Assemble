"""支持 ``python -m molassembly <subcommand> ...``（等价于 ``python -m molassembly.cli``）。"""

from __future__ import annotations

import sys

from .cli import main

if __name__ == "__main__":  # pragma: no cover - 子进程入口
    sys.exit(main())
