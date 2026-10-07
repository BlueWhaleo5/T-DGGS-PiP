#!/usr/bin/env bash
# Dựng thử nghiệm Rust: ba bản thư viện Rust (cargo) rồi bộ so sánh C++ rs_compare NĂM lần. Mỗi biến thể đổi đúng MỘT yếu tố so với gcc:
#   build_gcc     : engine C++ bằng g++-13 (đúng như bản chính); Rust: opt-level=3, LTO fat, codegen-units=1, x86-64 + popcnt
#   build_clang   : engine C++ bằng clang++-17 (cùng họ LLVM với rustc)                        -> ảnh hưởng của trình biên dịch C++
#   build_native  : g++-13 -march=native và Rust target-cpu=native                              -> cờ theo đúng CPU này (cả hai bên)
#   build_lto     : engine C++ bật LTO (-flto)                                                  -> tối ưu toàn chương trình phía C++
#   build_rsnolto : Rust theo hồ sơ release mặc định của cargo (không LTO, 16 codegen unit)     -> tối ưu toàn crate phía Rust
# libh3 (C) giữ cờ mặc định ở mọi biến thể. Dùng (trong WSL, sau scripts/sync_to_wsl.sh; mã nguồn pip_engine phải đã đồng bộ ở
# ~/pip_engine và đã build một lần ở ~/pip_engine/build):
#   bash scripts/build.sh
set -euo pipefail
source "$HOME/.cargo/env"
source "$HOME/pip_venv/bin/activate"  # cmake + ninja của dự án
ROOT="${PIPRS_DST:-$HOME/pip_engine_rs}"
cd "$ROOT"
export PIP_H3_LIB_DIR="$HOME/pip_engine/build/_deps/h3-build/lib"  # chỉ cho cargo test
cargo build --release
CARGO_TARGET_DIR="$ROOT/target_native" RUSTFLAGS="-C target-cpu=native" cargo build --release
CARGO_TARGET_DIR="$ROOT/target_nolto" CARGO_PROFILE_RELEASE_LTO=false CARGO_PROFILE_RELEASE_CODEGEN_UNITS=16 cargo build --release
H3SRC="$HOME/pip_engine/build/_deps/h3-src"  # dùng lại mã nguồn h3 đã tải, không tải lại
for v in gcc clang native lto rsnolto; do
  CC=gcc-13
  CXX=g++-13
  LIB="$ROOT/target/release/libpip_rs.a"
  extra=()
  case $v in
    clang) CC=clang-17; CXX=clang++-17 ;;
    native) LIB="$ROOT/target_native/release/libpip_rs.a"; extra=(-DCMAKE_CXX_FLAGS=-march=native -DRS_COMPARE_FLAVOR=native) ;;
    lto) extra=(-DRS_COMPARE_CXX_LTO=ON -DRS_COMPARE_FLAVOR=lto) ;;
    rsnolto) LIB="$ROOT/target_nolto/release/libpip_rs.a"; extra=(-DRS_COMPARE_FLAVOR=rsnolto) ;;
  esac
  cmake -S bench -B "build_$v" -G Ninja -DCMAKE_BUILD_TYPE=Release -DCMAKE_C_COMPILER=$CC -DCMAKE_CXX_COMPILER=$CXX \
    -DPIP_RS_LIB="$LIB" -DFETCHCONTENT_SOURCE_DIR_H3="$H3SRC" -DFETCHCONTENT_FULLY_DISCONNECTED=ON "${extra[@]}" > "build_$v.cmake.log"
  cmake --build "build_$v" --target rs_compare
done
echo "OK: build_{gcc,clang,native,lto,rsnolto}/rs_compare"
