#!/usr/bin/env bash
# BENCHMARK CHUẨN (cố định, phiên bản 3 từ §30): Tri-State vs Juhász vs GEOS vs S2 SI1 trên 7 quốc gia Natural Earth (điểm đều trong hộp
# bao + điểm đều trong đa giác + điểm sát biên; kèm hai phép kiểm công bằng: Tri-State phẳng không lưới thô và Juhász với bảng băm tối ưu),
# đánh đổi theo res cho VNM, đa luồng 1–12 luồng cho mọi phương pháp (bench_mt, §14), và phần đo theo thước đo của Juhász
# (juhasz_bench, §15: total latency theo pha, encode rate, vector / DGGS matched, join speedup; London đô thị + Brazil / Nam Phi toàn cầu),
# rồi juhasz_bench adaptive (§27: on-the-fly có chọn res thích nghi, Level 2 có bộ lọc hộp bao ở cả hai phía).
# Ghi results.csv + results_juhasz.csv + adaptive.csv + juhasz_map_*.csv + phase5_env.txt + juhasz_env.txt + bench_log.txt rồi sinh README.md + figures/.
#   scripts/run_benchmark.sh [full|quick] [build_dir] [out_dir]
#   PIP_BENCH_FLAGS="--no-coarse" scripts/run_benchmark.sh ...   (Tri-State PHẲNG như §1–§16, không lưới thô §17; mặc định BẬT lưới thô)
# Cần ~/pip_data/{VNM,NOR,IDN,CHL,USA,RUS,CAN,BRA,ZAF,LON_URBAN}.txt (tools/export_ne.py; LON_URBAN từ ne_10m_urban_areas, xem §15).
# Quy tắc đo: KHÔNG chạy việc nặng khác song song; giữ máy cắm sạc, mở nắp suốt lượt đo. Phiên bản 3 (§30): mọi số là TRUNG VỊ của 7
# lượt xoay vòng (tứ phân vị trong results.csv), bench_mt ở 1 / 6 / 12 luồng, không còn slab; S2 chỉ có khi build với -DPIP_WITH_S2=ON.
# Thời gian thực của lượt: xem bench_log.txt.
# Lượt mới GHI ĐÈ out_dir: muốn giữ lượt cũ thì chuyển các tệp *.csv / *_env.txt / bench_log.txt vào archive/<tên lượt>/ bên trong
# docs/results/history.zip trước (vd. cd docs/results && zip -r history.zip archive/<tên lượt>).
# Sau mỗi lượt: đối chiếu với phiên trước (canary không thấy tranh chấp bộ nhớ) và kiểm nhật ký System của Windows trong khoảng
# «bench start» – «bench end» (Kernel-Power 42 / 105 / 506: ngủ, đổi nguồn điện, standby) — §14.4.
set -euo pipefail
PROFILE="${1:-full}"
BUILD="${2:-}"; BUILD="${BUILD:-$HOME/pip_engine/build}"
OUT="${3:-}"; OUT="${OUT:-/mnt/d/Code/T-DGGS-PiP/pip_engine/docs/results/benchmark}"
HERE="$(cd "$(dirname "$0")/.." && pwd)"
FLAGS="${PIP_BENCH_FLAGS:-}"
mkdir -p "$OUT"
rm -f "$OUT/results.csv" "$OUT/results_juhasz.csv" "$OUT/adaptive.csv" "$OUT"/juhasz_map_*.csv
{
  date -u +"bench start %F %T UTC"
  "$BUILD/phase5_bench" bench bench_res bench_mt --profile "$PROFILE" --out "$OUT/results.csv" --env "$OUT/phase5_env.txt" $FLAGS
  echo
  date -u +"juhasz_bench start %F %T UTC"
  "$BUILD/juhasz_bench" --profile "$PROFILE" --out "$OUT/results_juhasz.csv" --dir "$OUT" --env "$OUT/juhasz_env.txt" $FLAGS
  echo
  date -u +"juhasz_bench adaptive start %F %T UTC"
  "$BUILD/juhasz_bench" adaptive --profile "$PROFILE" --out "$OUT/adaptive.csv"
  date -u +"bench end %F %T UTC"
} 2>&1 | tee "$OUT/bench_log.txt"
if [[ -f "$HOME/pip_venv/bin/activate" ]]; then source "$HOME/pip_venv/bin/activate"; fi
python3 "$HERE/python/report_benchmark.py" --dir "$OUT"
echo "Xong. Báo cáo: $OUT/README.md"
