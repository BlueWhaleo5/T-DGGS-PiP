cmake_minimum_required(VERSION 3.25)
project(pip_engine LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "" FORCE)
endif()

option(PIP_BUILD_TESTS "Build unit/property tests" ON)
option(PIP_BUILD_BENCH "Build Google Benchmark suite (Pha 5)" OFF)
option(PIP_BUILD_PYTHON "Build pybind11 module (Pha 6)" OFF)
option(PIP_ENABLE_SANITIZERS "ASan + UBSan" OFF)
option(PIP_WITH_GEOS "Dựng GEOS (tĩnh) làm baseline R-tree/GEOS của Pha 5" ON)

# Module Python (Pha 6) là thư viện chia sẻ => mọi thư viện tĩnh liên kết vào nó (pip_core, h3) phải biên dịch -fPIC.
if(PIP_BUILD_PYTHON)
  set(CMAKE_POSITION_INDEPENDENT_CODE ON)
endif()

# Cờ cảnh báo/độ chính xác chỉ áp cho target của dự án (không áp cho h3/gtest).
# -ffp-contract=off: cấm trình biên dịch tự gộp a*b+c thành FMA, vì
# exact_predicates dựa vào phép tính dấu phẩy động đúng thứ tự (two_sum/two_product).
add_library(pip_options INTERFACE)
target_compile_options(pip_options INTERFACE -Wall -Wextra -Wpedantic -ffp-contract=off)
# popcnt (SSE4.2) là yêu cầu tối thiểu của thư viện: rank/select, mặt nạ Stage 1... dùng popcount liên tục.
if(CMAKE_SYSTEM_PROCESSOR MATCHES "x86_64|AMD64|amd64")
  target_compile_options(pip_options INTERFACE -mpopcnt)
endif()
if(PIP_ENABLE_SANITIZERS)
  target_compile_options(pip_options INTERFACE -fsanitize=address,undefined -fno-omit-frame-pointer)
  target_link_options(pip_options INTERFACE -fsanitize=address,undefined)
endif()

include(FetchContent)

# ---- H3 (oracle + baseline Juhász) -------------------------------------------
set(BUILD_TESTING OFF CACHE BOOL "" FORCE)
set(BUILD_BENCHMARKS OFF CACHE BOOL "" FORCE)
set(BUILD_FILTERS OFF CACHE BOOL "" FORCE)
set(BUILD_GENERATORS OFF CACHE BOOL "" FORCE)
set(BUILD_FUZZERS OFF CACHE BOOL "" FORCE)
set(ENABLE_FORMAT OFF CACHE BOOL "" FORCE)
set(ENABLE_LINTING OFF CACHE BOOL "" FORCE)
set(ENABLE_DOCS OFF CACHE BOOL "" FORCE)
set(WARNINGS_AS_ERRORS OFF CACHE BOOL "" FORCE)
FetchContent_Declare(h3
  GIT_REPOSITORY https://github.com/uber/h3.git
  GIT_TAG v4.1.0
  GIT_SHALLOW TRUE)
FetchContent_MakeAvailable(h3)

# ---- GEOS (baseline "R-tree/GEOS" của RQ1, đồng thời là oracle độc lập với ground truth tự viết) -----
# Dùng C API (GEOSPrepared*XY_r, GEOS >= 3.12): hình học được "prepare" một lần, mỗi điểm truy vấn không cấp phát.
if(PIP_WITH_GEOS)
  set(BUILD_DOCUMENTATION OFF CACHE BOOL "" FORCE)
  set(BUILD_ASTYLE OFF CACHE BOOL "" FORCE)
  set(BUILD_SHARED_LIBS OFF CACHE BOOL "" FORCE)
  FetchContent_Declare(geos
    GIT_REPOSITORY https://github.com/libgeos/geos.git
    GIT_TAG 3.13.1
    GIT_SHALLOW TRUE)
  FetchContent_MakeAvailable(geos)
endif()

# ---- GoogleTest ---------------------------------------------------------------
if(PIP_BUILD_TESTS)
  set(INSTALL_GTEST OFF CACHE BOOL "" FORCE)
  FetchContent_Declare(googletest
    GIT_REPOSITORY https://github.com/google/googletest.git
    GIT_TAG v1.14.0
    GIT_SHALLOW TRUE)
  FetchContent_MakeAvailable(googletest)
endif()

# ---- Tối ưu xuyên tệp (LTO / IPO, §14) -----------------------------------------
# Chỉ cho mã của dự án: đặt SAU các FetchContent nên h3 / GEOS / GoogleTest giữ nguyên cờ của chúng; chỉ ở cấu hình Release; tắt khi bật
# sanitizer. Đo ở §14: đường nóng (TriStateIndex::batch_staged) gọi encoder ở TU khác (h3_encoder.cpp), LTO cho phép tối ưu xuyên qua
# ranh giới đó. Kết quả không đổi: mọi TU của dự án vẫn -ffp-contract=off (lặp lại ở bước link cho chắc), kernel AVX2/AVX-512 vẫn nằm
# ở TU riêng và chỉ được gọi sau khi kiểm tra CPU (kiểm bằng Intel SDE giả lập CPU không có AVX, xem §14).
option(PIP_ENABLE_LTO "Bật LTO cho mã của dự án ở bản Release" ON)
if(PIP_ENABLE_LTO AND NOT PIP_ENABLE_SANITIZERS)
  include(CheckIPOSupported)
  check_ipo_supported(RESULT PIP_IPO_OK OUTPUT PIP_IPO_MSG LANGUAGES CXX)
  if(PIP_IPO_OK)
    set(CMAKE_INTERPROCEDURAL_OPTIMIZATION_RELEASE ON)
    target_link_options(pip_options INTERFACE $<$<CONFIG:Release>:-ffp-contract=off>)
    message(STATUS "pip_engine: LTO bật cho bản Release")
  else()
    message(WARNING "pip_engine: trình biên dịch không hỗ trợ LTO, bỏ qua: ${PIP_IPO_MSG}")
  endif()
endif()

# ---- Thư viện lõi -------------------------------------------------------------
add_library(pip_core STATIC
  src/exact_predicates.cpp
  src/bbox_edge_set.cpp
  src/delta_bound.cpp
  src/interior_flood.cpp
  src/coarse_raster.cpp
  src/tri_state_grid.cpp
  src/resolution_advisor.cpp
  src/juhasz_baseline.cpp
  src/h3_encoder.cpp
  src/h3_encoder_scalar.cpp
  src/succinct_bitvec.cpp
  src/stage2_kernel.cpp
  src/boundary_store.cpp
  src/fast_boundary_store.cpp
  src/succinct_boundary_store.cpp
  src/rtree_baseline.cpp
  src/slab_baseline.cpp
  src/polygon_join.cpp)
# Kernel theo ISA: mỗi ISA một TU riêng biên dịch với cờ riêng, chọn lúc chạy bằng cpuid (dispatch).
#   AVX2    : -mavx2 -mfma                               (máy dev Zen 3: chạy và đo được)
#   AVX-512 : -mavx512f -mavx512dq -mavx512bw -mavx512vl (biên dịch được ở mọi nơi compiler hỗ trợ; chỉ chạy được trên
#             CPU có AVX-512 hoặc dưới Intel SDE — xem scripts/run_sde_tests.sh)
# scalar thật sự vô hướng: cấm tự vector hóa trong TU này (không thì phép đo tăng tốc scalar -> SIMD bị sai lệch)
set_source_files_properties(src/h3_encoder_scalar.cpp PROPERTIES COMPILE_OPTIONS "-fno-tree-vectorize;-fno-tree-slp-vectorize")
if(CMAKE_SYSTEM_PROCESSOR MATCHES "x86_64|AMD64|amd64")
  # scalar + FMA phần cứng: đường cơ sở công bằng cho đo đạc (Auto không chọn)
  target_sources(pip_core PRIVATE src/h3_encoder_scalar_fma.cpp)
  set_source_files_properties(src/h3_encoder_scalar_fma.cpp PROPERTIES COMPILE_OPTIONS "-mfma;-fno-tree-vectorize;-fno-tree-slp-vectorize")
  target_compile_definitions(pip_core PUBLIC PIP_HAVE_SCALAR_FMA_KERNEL=1)

  target_sources(pip_core PRIVATE src/h3_encoder_avx2.cpp src/stage2_avx2.cpp)
  set_source_files_properties(src/h3_encoder_avx2.cpp src/stage2_avx2.cpp PROPERTIES COMPILE_OPTIONS "-mavx2;-mfma")
  target_compile_definitions(pip_core PUBLIC PIP_HAVE_AVX2_KERNEL=1)

  include(CheckCXXCompilerFlag)
  check_cxx_compiler_flag("-mavx512f -mavx512dq -mavx512bw -mavx512vl" PIP_COMPILER_HAS_AVX512)
  if(PIP_COMPILER_HAS_AVX512)
    target_sources(pip_core PRIVATE src/h3_encoder_avx512.cpp src/stage2_avx512.cpp)
    set_source_files_properties(src/h3_encoder_avx512.cpp src/stage2_avx512.cpp
      PROPERTIES COMPILE_OPTIONS "-mavx2;-mfma;-mavx512f;-mavx512dq;-mavx512bw;-mavx512vl")
    target_compile_definitions(pip_core PUBLIC PIP_HAVE_AVX512_KERNEL=1)
  endif()
endif()
target_include_directories(pip_core PUBLIC include)
target_link_libraries(pip_core PUBLIC h3 PRIVATE pip_options)
if(PIP_WITH_GEOS)
  target_sources(pip_core PRIVATE src/geos_baseline.cpp)
  target_link_libraries(pip_core PUBLIC geos_c)
  target_compile_definitions(pip_core PUBLIC PIP_HAVE_GEOS=1)
endif()

# ---- Sinh dữ liệu synthetic (dùng chung cho test và benchmark) ----------------
add_library(pip_datagen STATIC benchmark/data_generator.cpp)
target_include_directories(pip_datagen PUBLIC benchmark)
target_link_libraries(pip_datagen PUBLIC pip_core PRIVATE pip_options)

# ---- CLI ground truth (đối chiếu với shapely/GEOS) -----------------------------
add_executable(gt_cli tools/gt_cli.cpp)
target_link_libraries(gt_cli PRIVATE pip_core pip_options)

# ---- Benchmark Pha 5 (RQ1–RQ4 -> results.csv) -----------------------------------------
add_executable(phase5_bench tools/phase5_bench.cpp)
target_include_directories(phase5_bench PRIVATE tools)
target_link_libraries(phase5_bench PRIVATE pip_core pip_datagen pip_options)

# ---- Benchmark theo thước đo của Juhász (Fig. 3–5 của bài demo SIGSPATIAL '26): phần Bảng 4 của benchmark chuẩn (§15) ----
add_executable(juhasz_bench tools/juhasz_bench.cpp)
target_include_directories(juhasz_bench PRIVATE tools)
target_link_libraries(juhasz_bench PRIVATE pip_core pip_datagen pip_options)

# ---- Phân rã chi phí mỗi điểm theo tầng pipeline, Tri-State vs Juhász (spec §12.3, §23.1) ----
add_executable(cost_breakdown tools/cost_breakdown.cpp)
target_include_directories(cost_breakdown PRIVATE tools)
target_link_libraries(cost_breakdown PRIVATE pip_core pip_datagen pip_options)

# ---- Kiểm phản chứng chuỗi lập luận về tính chính xác: encoder, hộp ô, chỉ mục thật (spec §25) ----
add_executable(exactness_probe tools/exactness_probe.cpp)
target_include_directories(exactness_probe PRIVATE tools)
target_link_libraries(exactness_probe PRIVATE pip_core pip_options)

# ---- Lỗi của cách tắt «tổ tiên của mã res 15» theo cách phân loại ô (lục giác / hộp ô / vùng tiền tố) trên dữ liệu NYC (spec §29) ----
add_executable(nesting_probe tools/nesting_probe.cpp)
target_include_directories(nesting_probe PRIVATE tools)
target_link_libraries(nesting_probe PRIVATE pip_core pip_options)

# ---- Baseline Google S2ShapeIndex: join nhiều đa giác NYC (tools/nyc_bench, spec §26) và đa giác quốc gia của benchmark chuẩn
# (phase5_bench, spec §30) ----
# Tùy chọn: cần abseil + s2geometry đã cài vào PIP_S2_ROOT (vd. ~/local; không có trong FetchContent vì dựng lâu và cần OpenSSL).
option(PIP_WITH_S2 "Dựng tools/nyc_bench và baseline S2 của phase5_bench (cần PIP_S2_ROOT)" OFF)
if(PIP_WITH_S2)
  set(PIP_S2_ROOT "$ENV{HOME}/local" CACHE PATH "Thư mục cài abseil + s2geometry")
  find_package(absl REQUIRED CONFIG PATHS "${PIP_S2_ROOT}" NO_DEFAULT_PATH)
  find_package(OpenSSL REQUIRED)
  find_library(PIP_S2_LIB s2 PATHS "${PIP_S2_ROOT}/lib" NO_DEFAULT_PATH REQUIRED)
  set(PIP_S2_LIBS "${PIP_S2_LIB}" OpenSSL::Crypto
    absl::base absl::btree absl::check absl::config absl::core_headers absl::dynamic_annotations absl::endian absl::fixed_array absl::flags
    absl::flat_hash_map absl::flat_hash_set absl::hash absl::inlined_vector absl::int128 absl::log absl::log_severity absl::memory absl::span
    absl::status absl::str_format absl::strings absl::type_traits absl::utility absl::vlog_is_on absl::synchronization)
  add_executable(nyc_bench tools/nyc_bench.cpp)
  target_include_directories(nyc_bench PRIVATE tools "${PIP_S2_ROOT}/include")
  target_link_libraries(nyc_bench PRIVATE pip_core pip_options ${PIP_S2_LIBS})
  target_include_directories(phase5_bench PRIVATE "${PIP_S2_ROOT}/include")
  target_link_libraries(phase5_bench PRIVATE ${PIP_S2_LIBS})
  target_compile_definitions(phase5_bench PRIVATE PIP_HAVE_S2=1)
endif()

# ---- Tests --------------------------------------------------------------------
if(PIP_BUILD_TESTS)
  enable_testing()
  add_executable(pip_tests
    tests/test_exact_predicates.cpp
    tests/test_ground_truth.cpp
    tests/test_bbox_edge_set.cpp
    tests/test_delta_bound.cpp
    tests/test_accelerated_pip.cpp
    tests/test_tri_state.cpp
    tests/test_h3_encoder.cpp
    tests/test_h3_digits.cpp
    tests/test_stage2_kernel.cpp
    tests/test_simd_index.cpp
    tests/test_succinct_bitvec.cpp
    tests/test_boundary_store.cpp
    tests/test_baselines.cpp
    tests/test_polygon_join.cpp
    tests/test_parallel.cpp
    tests/test_interior_flood.cpp
    tests/test_builder_exactness.cpp
    tests/test_coarse.cpp
    tests/test_coarse_index.cpp
    tests/test_parallel_build.cpp
    tests/test_input_domain.cpp
    tests/test_succinct_store.cpp
    tests/test_resolution_advisor.cpp)
  target_link_libraries(pip_tests PRIVATE pip_core pip_datagen pip_options GTest::gtest_main)
  include(GoogleTest)
  gtest_discover_tests(pip_tests DISCOVERY_TIMEOUT 120)
endif()

# ---- Module Python pip_engine._core (Pha 6) ---------------------------------------------------------------------------
# Cài bằng `pip install -e .` (scikit-build-core, xem pyproject.toml: chỉ build target _core, không GEOS, không test).
if(PIP_BUILD_PYTHON)
  find_package(Python 3.10 COMPONENTS Interpreter Development.Module REQUIRED)
  find_package(pybind11 CONFIG QUIET)
  if(NOT pybind11_FOUND)  # pybind11 cài bằng pip: hỏi chính gói đó đường dẫn CMake
    execute_process(COMMAND "${Python_EXECUTABLE}" -m pybind11 --cmakedir OUTPUT_VARIABLE PIP_PYBIND11_DIR OUTPUT_STRIP_TRAILING_WHITESPACE)
    find_package(pybind11 CONFIG REQUIRED HINTS "${PIP_PYBIND11_DIR}")
  endif()
  pybind11_add_module(_core MODULE bindings/bindings.cpp)
  target_link_libraries(_core PRIVATE pip_core pip_options)
  install(TARGETS _core LIBRARY DESTINATION pip_engine COMPONENT python)
endif()
