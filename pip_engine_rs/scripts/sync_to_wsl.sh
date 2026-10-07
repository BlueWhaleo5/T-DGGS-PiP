#!/usr/bin/env bash
# Đồng bộ thư mục thử nghiệm Rust từ ổ Windows sang filesystem WSL (build/đo trên /mnt/d chậm và làm sai số đo).
# Riêng với pip_engine: đích là ~/pip_engine_rs, không đụng ~/pip_engine.
set -euo pipefail
SRC="${PIPRS_SRC:-/mnt/d/Code/T-DGGS-PiP/pip_engine_rs}"
DST="${PIPRS_DST:-$HOME/pip_engine_rs}"
mkdir -p "$DST"
rsync -a --delete --exclude 'target/' --exclude 'build*/' --exclude '__pycache__/' --exclude 'results/' "$SRC"/ "$DST"/
echo "Đã đồng bộ $SRC -> $DST"
