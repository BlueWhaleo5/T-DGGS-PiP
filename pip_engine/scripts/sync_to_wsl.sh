#!/usr/bin/env bash
# Đồng bộ mã nguồn từ ổ Windows (/mnt/d) sang filesystem WSL để build/benchmark.
# Build trên /mnt/d chậm và làm sai số đo benchmark, nên luôn build ở ~/pip_engine.
set -euo pipefail
SRC="${PIP_SRC:-/mnt/d/Code/T-DGGS-PiP/pip_engine}"
DST="${PIP_DST:-$HOME/pip_engine}"
mkdir -p "$DST"
rsync -a --delete --exclude 'build*/' --exclude '__pycache__/' "$SRC"/ "$DST"/
echo "Đã đồng bộ $SRC -> $DST"
