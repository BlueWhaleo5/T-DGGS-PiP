#!/usr/bin/env bash
# Setup môi trường build/benchmark trong WSL (Ubuntu 22.04/24.04).
# Không cần sudo: cmake/ninja/pybind11 được cài bằng pip vào venv ~/pip_venv.
set -euo pipefail

VENV="${PIP_VENV:-$HOME/pip_venv}"

echo "== CPU =="
grep -m1 'model name' /proc/cpuinfo || true
for f in avx2 bmi2 popcnt fma; do
  if grep -qw "$f" /proc/cpuinfo; then echo "  $f: yes"; else echo "  $f: NO"; fi
done
if grep -q 'avx512' /proc/cpuinfo; then
  echo "  avx512: yes ($(grep -o 'avx512[a-z_0-9]*' /proc/cpuinfo | sort -u | tr '\n' ' '))"
else
  echo "  avx512: NO (đường AVX-512 chỉ kiểm đúng bằng Intel SDE; xem docs/implementation suggest.md)"
fi

echo "== Toolchain =="
command -v g++-13 >/dev/null || { echo "Thiếu g++-13 (sudo apt install g++-13)"; exit 1; }
g++-13 --version | head -1
command -v git >/dev/null || { echo "Thiếu git"; exit 1; }

echo "== Python venv: $VENV =="
if [ ! -d "$VENV" ]; then python3 -m venv "$VENV"; fi
# shellcheck disable=SC1091
source "$VENV/bin/activate"
python -m pip install --quiet --upgrade pip
python -m pip install --quiet cmake ninja pybind11 numpy pandas shapely
cmake --version | head -1
ninja --version

echo "Xong. Kích hoạt bằng: source $VENV/bin/activate"
