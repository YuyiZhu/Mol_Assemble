#!/usr/bin/env bash
# 开发辅助：创建/使用 venv、安装可编辑包、运行测试与静态检查。
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
PYTHON="${PYTHON:-python3}"

if [[ ! -d .venv ]]; then
  "$PYTHON" -m venv .venv
fi
# shellcheck disable=SC1091
source .venv/bin/activate
python -m pip install -U pip >/dev/null
python -m pip install -e '.[dev]' --no-deps >/dev/null
python -m pip install pytest >/dev/null
echo "== pytest =="
python -m pytest tests/ -q
if command -v ruff >/dev/null 2>&1; then
  echo "== ruff (F/E) =="
  ruff check src/molassembly scripts --select F,E
fi
