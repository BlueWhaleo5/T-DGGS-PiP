#!/usr/bin/env bash
# Kiểm chứng mã cuối của một pha: g++-13 (toàn bộ test), clang-17 (toàn bộ test), g++ + ASan/UBSan (toàn bộ test, PIP_TEST_QUICK=1)
# → docs/results/<tag>_verification.txt. Intel SDE (AVX-512) chạy riêng bằng scripts/run_sde_tests.sh.
#   scripts/run_verification.sh [tag=phase5] [out_file]
# Cần ~/pip_engine đã đồng bộ (scripts/sync_to_wsl.sh) và các thư mục build đã cấu hình: build/, build-clang/, build-asan/.
set -uo pipefail
TAG="${1:-phase5}"
OUT="${2:-/mnt/d/Code/T-DGGS-PiP/pip_engine/docs/results/${TAG}_verification.txt}"
ROOT="$HOME/pip_engine"
[[ -f "$HOME/pip_venv/bin/activate" ]] && source "$HOME/pip_venv/bin/activate"
cd "$ROOT"

summ() {  # in dòng tổng kết của gtest
  grep -E '^\[  (PASSED|FAILED)  \]|^\[==========\] [0-9]+ tests' "$1" | tail -n 3
}

run_cfg() {  # run_cfg <tiêu đề> <thư mục build> <biến môi trường...>
  local title="$1" dir="$2"; shift 2
  echo "== ${title} =="
  if ! cmake --build "$dir" --target pip_tests -j 10 >"/tmp/${TAG}_build_$(basename "$dir").log" 2>&1; then
    echo "BUILD LỖI (xem /tmp/${TAG}_build_$(basename "$dir").log)"; tail -n 15 "/tmp/${TAG}_build_$(basename "$dir").log"; return
  fi
  local log="/tmp/${TAG}_test_$(basename "$dir").log"
  env "$@" "$dir/pip_tests" >"$log" 2>&1
  echo "exit code: $?"
  summ "$log"
  if [[ "$dir" == *asan* ]]; then
    echo "số báo cáo sanitizer: $(grep -c -E 'runtime error:|ERROR: AddressSanitizer|ERROR: LeakSanitizer|SUMMARY: (Address|Undefined|Leak)Sanitizer' "$log")"
  fi
  grep -E '^\[  FAILED  \]' "$log" | sort -u | head -n 20
  echo
}

{
  echo "Kiểm chứng ${TAG} trên mã cuối — $(date +%F)"
  echo "Máy: $(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2- | sed 's/^ *//'), WSL2 $(grep -m1 PRETTY_NAME /etc/os-release | cut -d= -f2- | tr -d '"')."
  echo "Lệnh tái lập: scripts/run_verification.sh ${TAG}; AVX-512: scripts/run_sde_tests.sh."
  echo
  run_cfg "1. g++-13 -O3 (build/): toàn bộ test" build PIP_TEST_QUICK=0
  run_cfg "2. clang-17 (build-clang/): toàn bộ test" build-clang PIP_TEST_QUICK=0
  run_cfg "3. g++-13 + AddressSanitizer + UBSan (build-asan/), PIP_TEST_QUICK=1: toàn bộ test" build-asan PIP_TEST_QUICK=1
  echo "Ghi chú: ASan chạy ở chế độ quick (số mẫu / 50)."
  if python -c "import pip_engine" 2>/dev/null; then  # Pha 6: module Python (cài bằng pip install -e .) + pipeline + app
    echo
    echo "== 4. Python: pip install -e . (build lại module) + pytest tests/python =="
    pip install -q --no-build-isolation -e . >"/tmp/${TAG}_pip_install.log" 2>&1 && echo "pip install -e .: OK" || { echo "pip install LỖI"; tail -n 15 "/tmp/${TAG}_pip_install.log"; }
    python -m pytest -q tests/python 2>&1 | tail -n 3
  fi
} | tee "$OUT"
