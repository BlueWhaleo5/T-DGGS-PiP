#!/usr/bin/env bash
# Tái tạo MỌI biểu đồ Pha 5 từ results.csv bằng một lệnh (nền sáng + nền tối + bản họa tiết cho in đen trắng) và bảng tóm tắt.
#   scripts/make_figures.sh [results.csv] [out_dir]
# Cần: python3 với pandas, numpy, matplotlib (xem python/requirements.txt). Trong WSL của dự án: ~/pip_venv đã có đủ.
set -euo pipefail
HERE="$(cd "$(dirname "$0")/.." && pwd)"
CSV="${1:-$HERE/docs/results/results.csv}"
OUT="${2:-$HERE/docs/results/figures}"
if [[ -f "$HOME/pip_venv/bin/activate" ]]; then source "$HOME/pip_venv/bin/activate"; fi
python3 "$HERE/python/visualize_results.py" --csv "$CSV" --out "$OUT" --theme both --texture --formats png,svg
echo "Xong. Biểu đồ trong $OUT (bảng dữ liệu đi kèm: $OUT/tables, tóm tắt: $OUT/summary.md)"
