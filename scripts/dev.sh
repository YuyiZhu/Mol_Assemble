#!/usr/bin/env bash
# 开发辅助：用 uv 管理环境、安装 dev 组、运行测试与静态检查。
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

if ! command -v uv >/dev/null 2>&1; then
  echo "未找到 uv；请先安装：https://docs.astral.sh/uv/getting-started/installation/" >&2
  exit 1
fi

# 某些机器 ~/.cache 只读；默认把 uv 缓存放在项目内（已 gitignore）
export UV_CACHE_DIR="${UV_CACHE_DIR:-$ROOT/.uv-cache}"

echo "== uv sync (dev) =="
uv sync --group dev

echo "== pytest =="
uv run pytest tests/ -q

echo "== ruff =="
uv run ruff check src/molassembly scripts
