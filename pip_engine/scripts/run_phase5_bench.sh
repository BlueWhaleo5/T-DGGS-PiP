#!/usr/bin/env bash
# Chạy benchmark Pha 5 (RQ1–RQ4) và ghi results.csv + nhật ký + mô tả môi trường vào docs/results.
# Quy tắc đo: KHÔNG build/chạy việc khác song song (số đo lệch ~2x); mỗi phép đo lấy lần nhanh nhất của vài lượt; mọi so sánh dùng
# đường cơ sở đo TRONG CÙNG PHIÊN. Toàn bộ hồ sơ "full" mất khoảng một giờ trên máy dev.
#   scripts/run_phase5_bench.sh [full|quick] [build_dir] [out_dir] [thí nghiệm...]
#   ví dụ chỉ chạy lại RQ2:  scripts/run_phase5_bench.sh full "" "" e4
set -euo pipefail
PROFILE="${1:-full}"
BUILD="${2:-}"; BUILD="${BUILD:-$HOME/pip_engine/build}"
OUT="${3:-}"; OUT="${OUT:-/mnt/d/Code/T-DGGS-PiP/pip_engine/docs/results}"
shift $(( $# > 3 ? 3 : $# )) || true
EXPS=("$@")
[[ ${#EXPS[@]} -eq 0 ]] && EXPS=(all)
SUFFIX=""
[[ "$PROFILE" == "quick" ]] && SUFFIX="_quick"
mkdir -p "$OUT"
CSV="$OUT/results${SUFFIX}.csv"
# chạy toàn bộ => bắt đầu từ tệp trống; chạy một phần => nối thêm vào tệp hiện có
if [[ "${EXPS[0]}" == "all" ]]; then
  rm -f "$CSV" "${CSV%.csv}_build.csv" "$OUT/phase5_bench_log${SUFFIX}.txt"
fi
"$BUILD/phase5_bench" "${EXPS[@]}" --profile "$PROFILE" --out "$CSV" --env "$OUT/phase5_env.txt" | tee -a "$OUT/phase5_bench_log${SUFFIX}.txt"
echo "Xong. Kết quả: $CSV"
