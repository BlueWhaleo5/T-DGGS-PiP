cmake_minimum_required(VERSION 3.25)
project(pip_rs_compare LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 20)  # như pip_engine (set() trong thư mục con không lan ra đây)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Bộ so sánh C++ ↔ Rust. Dùng mã nguồn pip_engine (chỉ đọc, đồng bộ ở ~/pip_engine) như một thư mục con, nên engine C++ được biên dịch
# với ĐÚNG cờ của dự án (-O3, -ffp-contract=off, -mpopcnt, TU kernel -mavx2 -mfma) bằng trình biên dịch chọn khi cấu hình (g++-13 hoặc
# clang++-17). Không dựng GEOS / GoogleTest (không cần cho phép so sánh này).
set(PIP_ENGINE_DIR "$ENV{HOME}/pip_engine" CACHE PATH "Mã nguồn pip_engine (chỉ đọc)")
set(PIP_RS_LIB "${CMAKE_CURRENT_LIST_DIR}/../target/release/libpip_rs.a" CACHE FILEPATH "staticlib Rust (cargo build --release)")
set(PIP_BUILD_TESTS OFF CACHE BOOL "" FORCE)
set(PIP_WITH_GEOS OFF CACHE BOOL "" FORCE)
# pip_engine bật LTO mặc định từ §14 của nó (2026-10-06). Thử nghiệm này đo các biến thể như lúc chạy: chỉ biến thể «lto» bật LTO cho
# engine C++, các biến thể khác tắt — giữ kết quả trong results/ tái lập được.
option(RS_COMPARE_CXX_LTO "Bật LTO cho engine C++" OFF)
set(PIP_ENABLE_LTO ${RS_COMPARE_CXX_LTO} CACHE BOOL "" FORCE)
add_subdirectory(${PIP_ENGINE_DIR} pip_engine EXCLUDE_FROM_ALL)

find_package(Threads REQUIRED)
# Nhãn biến thể ghi vào cột compiler của results.csv: rỗng = cờ mặc định của dự án; "native" = -march=native / target-cpu=native.
set(RS_COMPARE_FLAVOR "" CACHE STRING "Nhãn biến thể biên dịch")
add_executable(rs_compare compare.cpp)
target_compile_definitions(rs_compare PRIVATE RS_COMPARE_FLAVOR="${RS_COMPARE_FLAVOR}")
target_include_directories(rs_compare PRIVATE ${PIP_ENGINE_DIR}/tools)
# Tối ưu toàn chương trình (LTO) cho phần C++: engine (pip_core, pip_datagen) và bộ so sánh. libh3 (C) giữ nguyên cờ.
if(RS_COMPARE_CXX_LTO)
  include(CheckIPOSupported)
  check_ipo_supported()
  set_property(TARGET pip_core pip_datagen rs_compare PROPERTY INTERPROCEDURAL_OPTIMIZATION TRUE)
endif()
# Thứ tự: staticlib Rust trước h3 (Rust gọi latLngToCell và vài hàm nội bộ của libh3 ở đường hiếm của encoder).
target_link_libraries(rs_compare PRIVATE pip_options pip_datagen pip_core ${PIP_RS_LIB} h3 Threads::Threads ${CMAKE_DL_LIBS} m rt util)
