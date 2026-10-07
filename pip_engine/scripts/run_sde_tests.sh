#!/usr/bin/env bash
# Chạy test dưới Intel SDE để KIỂM ĐÚNG đường AVX-512 trên máy không có AVX-512 (vd. AMD Zen 3).
# SDE giả lập CPU Skylake-X (-skx: avx512f/dq/bw/vl/cd) hoặc Sapphire Rapids (-spr); chậm hơn thật 20-100 lần nên
# bộ test chạy ở chế độ quick (PIP_TEST_QUICK=1: số mẫu / 50). KHÔNG dùng để đo hiệu năng.
#
# Dùng:  scripts/run_sde_tests.sh [build_dir] [gtest_filter] [skx|spr]
#   build_dir    mặc định ~/pip_engine/build
#   gtest_filter mặc định: các nhóm test có đường SIMD
#   SDE_HOME     thư mục SDE đã giải nén (mặc định ~/tools/sde-external-*-lin)
#
# Cài SDE (không cần sudo): tải tarball sde-external-*-lin.tar.xz từ Intel (downloadmirror.intel.com) và giải nén vào ~/tools.
set -euo pipefail
BUILD="${1:-$HOME/pip_engine/build}"
FILTER="${2:-Div7*:DigitKernel*:DigitTables*:SinCos*:Encoder.*:Stage2*:SimdStore*:SimdIndex*:*AllConfigs*}"
CPU="${3:-skx}"
SDE_HOME="${SDE_HOME:-$(ls -d "$HOME"/tools/sde-external-*-lin 2>/dev/null | sort | tail -1)}"
if [[ -z "$SDE_HOME" || ! -x "$SDE_HOME/sde64" ]]; then
  echo "Không tìm thấy SDE (đặt SDE_HOME hoặc giải nén vào ~/tools)." >&2
  exit 2
fi
echo "SDE: $SDE_HOME  | CPU giả lập: -$CPU | filter: $FILTER"
export PIP_TEST_QUICK=1
exec "$SDE_HOME/sde64" "-$CPU" -- "$BUILD/pip_tests" --gtest_filter="$FILTER"
