#!/usr/bin/env bash
# Đo A/B LTO (§14) trên benchmark chuẩn «bench» (một luồng, 7 quốc gia, 10M điểm đều + 1M điểm sát biên). Cùng mã nguồn, hai bản build:
#   build/        LTO bật (mặc định từ §14)
#   build-nolto/  -DPIP_ENABLE_LTO=OFF, mọi cờ khác như build/
# chạy XEN KẼ theo quốc gia (thứ tự hai bản đổi ở mỗi quốc gia) để xung nhịp trôi trong phiên rơi đều lên cả hai. GEOS là thư viện ngoài,
# KHÔNG được LTO ở cả hai bản: tỉ số GEOS giữa hai bản là mốc kiểm phiên đo (mong đợi ~×1). Rồi sinh <out>/README.md + figures/ bằng
# python/summarize_lto_ab.py.
#   scripts/run_lto_ab.sh [full|quick] [out_dir]
# Quy tắc đo: KHÔNG chạy việc nặng khác song song. Hồ sơ full ~8 phút (chưa kể lần build đầu của build-nolto, có GEOS).
set -euo pipefail
PROFILE="${1:-full}"
OUT="${2:-/mnt/d/Code/T-DGGS-PiP/pip_engine/docs/results/opt4_lto}"
ROOT="$HOME/pip_engine"
HERE="$(cd "$(dirname "$0")/.." && pwd)"
if [[ -f "$HOME/pip_venv/bin/activate" ]]; then source "$HOME/pip_venv/bin/activate"; fi
cd "$ROOT"
if [[ ! -f build-nolto/CMakeCache.txt ]]; then  # cùng trình biên dịch / cờ với build/, chỉ tắt LTO; dùng lại mã nguồn h3 / GEOS đã tải
  cmake -S . -B build-nolto -G Ninja -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_COMPILER=g++-13 -DCMAKE_C_COMPILER=gcc-13 -DPIP_ENABLE_LTO=OFF \
    -DPIP_BUILD_TESTS=OFF -DFETCHCONTENT_SOURCE_DIR_H3="$ROOT/build/_deps/h3-src" -DFETCHCONTENT_SOURCE_DIR_GEOS="$ROOT/build/_deps/geos-src" \
    > /tmp/build_nolto_cmake.log
fi
cmake --build build --target phase5_bench
cmake --build build-nolto --target phase5_bench
mkdir -p "$OUT"
rm -f "$OUT"/results_lto.csv "$OUT"/results_nolto.csv
if [[ "$PROFILE" == quick ]]; then COUNTRIES=(VNM USA); else COUNTRIES=(VNM NOR IDN CHL USA RUS CAN); fi
i=0
{
  date -u +"start %F %T UTC"
  for c in "${COUNTRIES[@]}"; do
    if (( i % 2 == 0 )); then ORDER=(lto nolto); else ORDER=(nolto lto); fi
    for v in "${ORDER[@]}"; do
      dir=build
      if [[ $v == nolto ]]; then dir=build-nolto; fi
      echo "### $c — $v"
      "$ROOT/$dir/phase5_bench" bench --profile "$PROFILE" --only "$c" --out "$OUT/results_$v.csv" --env "$OUT/env_$v.txt"
    done
    i=$((i + 1))
  done
  date -u +"end %F %T UTC"
} 2>&1 | tee "$OUT/log.txt"
python3 "$HERE/python/summarize_lto_ab.py" --dir "$OUT"
