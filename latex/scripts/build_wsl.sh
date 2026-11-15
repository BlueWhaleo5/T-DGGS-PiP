#!/usr/bin/env bash
# Biên dịch bài báo trong WSL bằng TeX Live cài ở ~/texlive (scratchpad cài đặt: xem README). Kết quả: latex/build/main.pdf.
set -euo pipefail
export PATH="$HOME/texlive/bin/x86_64-linux:$PATH"
SRC="$(cd "$(dirname "$0")/.." && pwd)"
W="$HOME/paper_build"   # biên dịch trên hệ tệp của WSL (nhanh hơn /mnt/d), rồi chép PDF về
mkdir -p "$W"; rsync -a --delete --exclude build "$SRC"/ "$W"/
cd "$W" && latexmk -interaction=nonstopmode -halt-on-error main.tex > build.log 2>&1 || { grep -E "^!|Error" -A4 build/main.log | head -40; exit 1; }
mkdir -p "$SRC/build" && cp build/main.pdf "$SRC/build/main.pdf"
grep -E "Output written" build/main.log; echo "Overfull: $(grep -c Overfull build/main.log || true)"
