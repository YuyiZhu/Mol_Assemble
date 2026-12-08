#!/usr/bin/env bash
# 部署辅助：构建 git bundle + 运行依赖 tar，传输到服务器。
# 通过环境变量配置目标，不在脚本中硬编码密码：
#   DEPLOY_HOST=user@host DEPLOY_PORT=22 DEPLOY_DIR=/home/user/dsh ./scripts/deploy.sh
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
HOST="${DEPLOY_HOST:?set DEPLOY_HOST, e.g. user@server}"
PORT="${DEPLOY_PORT:-22}"
REMOTE_DIR="${DEPLOY_DIR:?set DEPLOY_DIR, e.g. /home/user/dsh}"
ARCHIVE="${DEPLOY_ARCHIVE:-$ROOT/runs/deploy/deploy.tar.gz}"

mkdir -p "$ROOT/runs/deploy"
git bundle create "$ROOT/runs/deploy/molassembly_repo.bundle" --all
# 运行依赖请使用服务器已有 Python 环境；如需便携环境，自行放入 deploy.tar.gz。
if [[ -f "$ARCHIVE" ]]; then
  scp -P "$PORT" "$ROOT/runs/deploy/molassembly_repo.bundle" "$ARCHIVE" "$HOST:$REMOTE_DIR/"
  ssh -p "$PORT" "$HOST" "cd '$REMOTE_DIR' && rm -rf molassembly && git clone -b main molassembly_repo.bundle molassembly"
else
  scp -P "$PORT" "$ROOT/runs/deploy/molassembly_repo.bundle" "$HOST:$REMOTE_DIR/"
  ssh -p "$PORT" "$HOST" "cd '$REMOTE_DIR' && rm -rf molassembly && git clone -b main molassembly_repo.bundle molassembly"
fi
echo "deployed to $HOST:$REMOTE_DIR/molassembly"
