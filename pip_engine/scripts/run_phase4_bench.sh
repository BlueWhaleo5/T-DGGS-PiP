#!/usr/bin/env bash
# Chạy toàn bộ benchmark Pha 4 tuần tự và ghi kết quả vào docs/results (cả .txt lẫn .csv).
# Quy tắc đo: KHÔNG build/chạy việc khác song song (số đo lệch ~2x); mỗi cấu hình lấy lần nhanh nhất của vài lượt; mọi so sánh
# dùng đường cơ sở đo TRONG CÙNG PHIÊN (xung nhịp CPU laptop khác nhau giữa các phiên).
#   scripts/run_phase4_bench.sh [build_dir] [out_dir] [n_points]
set -euo pipefail
BUILD="${1:-$HOME/pip_engine/build}"
OUT="${2:-/mnt/d/Code/T-DGGS-PiP/pip_engine/docs/results}"
N="${3:-1000000}"
DATA="${PIP_DATA:-$HOME/pip_data}"
mkdir -p "$OUT"
BIN="$BUILD/phase4_report"

echo "=== encoder ===";  "$BIN" enc 2000000 3,6,9,12,15 "$OUT/phase4_encoder.csv"      | tee "$OUT/phase4_encoder_report.txt"
echo "=== stage2 ===";   "$BIN" stage2 "$OUT/phase4_stage2.csv"                          | tee "$OUT/phase4_stage2_report.txt"

: > "$OUT/phase4_blocktable_report.txt"
for pr in "VNM 9" "NOR 9" "USA 6" "CAN 8"; do
  set -- $pr
  "$BIN" diag "$DATA/$1.txt" "$2" "$N" | tee -a "$OUT/phase4_blocktable_report.txt"
done

: > "$OUT/phase4_e2e_report.txt"
rm -f "$OUT"/phase4_e2e_*.csv
# đa giác thật: cùng res như báo cáo Pha 3 (ô nhỏ, K trung bình ~1.3) + res thô (K lớn: nơi kernel SIMD có tác dụng)
for pr in "VNM 9" "NOR 9" "IDN 8" "CHL 8" "USA 6" "RUS 6" "CAN 8" "NOR 6" "CHL 6" "IDN 6"; do
  set -- $pr
  "$BIN" e2e "$DATA/$1.txt" "$2" "$N" 1 "$OUT/phase4_e2e_$1$2.csv" | tee -a "$OUT/phase4_e2e_report.txt"
  echo | tee -a "$OUT/phase4_e2e_report.txt"
done
# đa giác sao tổng hợp 100K đỉnh (chế độ K lớn của RQ2): K ≈ 500 (res 7) .. 10 (res 11) cạnh/ô
for r in 7 8 9 10; do
  "$BIN" e2e "star:100000" "$r" "$N" 1 "$OUT/phase4_e2e_star100000_r$r.csv" | tee -a "$OUT/phase4_e2e_report.txt"
  echo | tee -a "$OUT/phase4_e2e_report.txt"
done
# giá trị của Stage 1 theo số cạnh K của ô (ghi phase4_stage1_report.txt)
bash "$(dirname "$0")/run_phase4_stage1.sh" "$BUILD" "$OUT" "$N"
echo "Xong. Kết quả trong $OUT"
