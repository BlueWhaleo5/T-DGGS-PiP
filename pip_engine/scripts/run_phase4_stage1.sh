#!/usr/bin/env bash
# Đo giá trị của Stage 1 (mặt nạ 8x8): tỉ lệ phân định và thông lượng BẬT / TỰ ĐỘNG / TẮT theo số cạnh K của ô.
# Quy tắc đo như run_phase4_bench.sh: không chạy việc khác song song.
#   scripts/run_phase4_stage1.sh [build_dir] [out_dir] [n_points]
set -euo pipefail
BUILD="${1:-$HOME/pip_engine/build}"
OUT="${2:-/mnt/d/Code/T-DGGS-PiP/pip_engine/docs/results}"
N="${3:-1000000}"
DATA="${PIP_DATA:-$HOME/pip_data}"
mkdir -p "$OUT"
BIN="$BUILD/phase4_report"
REPORT="$OUT/phase4_stage1_report.txt"
: > "$REPORT"
for pr in "VNM 9" "NOR 9" "IDN 8" "CHL 8" "USA 6" "RUS 6" "CAN 8" "NOR 6" "CHL 6" "IDN 6"; do
  set -- $pr
  "$BIN" stage1 "$DATA/$1.txt" "$2" "$N" | tee -a "$REPORT"
done
# đa giác sao tổng hợp 100K đỉnh: K ≈ 660 (res 7) .. 33 (res 10) cạnh/ô
for r in 7 8 9 10; do
  "$BIN" stage1 "star:100000" "$r" "$N" | tee -a "$REPORT"
done
echo "Xong. Kết quả trong $REPORT"
