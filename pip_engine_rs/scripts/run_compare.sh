#!/usr/bin/env bash
# Chạy bộ so sánh C++ ↔ Rust trên benchmark chuẩn v1 (7 quốc gia, 10M điểm đều + 1M điểm sát biên) rồi sinh báo cáo.
#   - Năm biến thể biên dịch (scripts/build.sh): gcc (như bản chính), clang, native, lto, rsnolto. Vòng ngoài theo quốc gia, vòng trong
#     theo biến thể với thứ tự xoay theo quốc gia, để xung nhịp trôi trong phiên rơi đều lên các biến thể.
#   - Đa luồng (T = 1, 2, 4, 6, 8, 12) chỉ đo với biến thể gcc (bản build thật của dự án); các biến thể khác chỉ đo một luồng.
# Kết quả ghi vào results/ của thư mục Windows (nguồn chính). Dùng (WSL):
#   bash scripts/run_compare.sh [full|quick] [build] [thư_mục_kết_quả]
set -euo pipefail
PROFILE="${1:-full}"
BUILD="${2:-}"
WIN=/mnt/d/Code/T-DGGS-PiP/pip_engine_rs
OUT="${3:-$WIN/results}"
ROOT="$HOME/pip_engine_rs"
bash "$WIN/scripts/sync_to_wsl.sh"
if [[ "$BUILD" == "build" ]]; then bash "$ROOT/scripts/build.sh"; fi
mkdir -p "$OUT"
rm -f "$OUT/results.csv" "$OUT/verify.csv" "$OUT/env.txt" "$OUT/log.txt"
if [[ "$PROFILE" == "quick" ]]; then COUNTRIES=(VNM USA); else COUNTRIES=(VNM NOR IDN CHL USA RUS CAN); fi
VARIANTS=(gcc clang native lto rsnolto)
NV=${#VARIANTS[@]}
echo "bắt đầu $(date -u '+%Y-%m-%d %H:%M:%S UTC'), profile $PROFILE" | tee -a "$OUT/log.txt"
i=0
for c in "${COUNTRIES[@]}"; do
  for ((k = 0; k < NV; k++)); do
    v="${VARIANTS[$(( (i + k) % NV ))]}"
    extra=()
    [[ "$v" != gcc ]] && extra=(--no-mt)
    echo "### $c — $v" | tee -a "$OUT/log.txt"
    "$ROOT/build_$v/rs_compare" --profile "$PROFILE" --only "$c" "${extra[@]}" \
      --out "$OUT/results.csv" --verify "$OUT/verify.csv" --env "$OUT/env.txt" 2>&1 | tee -a "$OUT/log.txt"
  done
  i=$((i + 1))
done
echo "kết thúc $(date -u '+%Y-%m-%d %H:%M:%S UTC')" | tee -a "$OUT/log.txt"
source "$HOME/pip_venv/bin/activate"
python3 "$WIN/python/report.py" --dir "$OUT"
