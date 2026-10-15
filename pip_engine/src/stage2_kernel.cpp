#include "pip/index/stage2_kernel.hpp"

#include <atomic>
#include <stdexcept>

namespace pip::s2 {

namespace {
std::atomic<ExactFallback> g_exact_fallback{ExactFallback::Adaptive};
}  // namespace

void set_exact_fallback(ExactFallback mode) { g_exact_fallback.store(mode, std::memory_order_relaxed); }
ExactFallback exact_fallback() { return g_exact_fallback.load(std::memory_order_relaxed); }

const char* name(ExactFallback mode) { return mode == ExactFallback::Adaptive ? "adaptive" : "expansion"; }

int orient_unsure(Point a, Point b, Point c) {
  return g_exact_fallback.load(std::memory_order_relaxed) == ExactFallback::Adaptive ? orient2d_adaptive(a, b, c) : orient2d(a, b, c);
}

bool avx2_supported() {
#if defined(PIP_HAVE_AVX2_KERNEL) && (defined(__x86_64__) || defined(__i386__))
  return __builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma");
#else
  return false;
#endif
}

bool avx512_supported() {
#if defined(PIP_HAVE_AVX512_KERNEL) && (defined(__x86_64__) || defined(__i386__))
  return __builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx512dq") &&
         __builtin_cpu_supports("avx512bw") && __builtin_cpu_supports("avx512vl") && __builtin_cpu_supports("avx2") &&
         __builtin_cpu_supports("fma");
#else
  return false;
#endif
}

SimdLevel resolve(SimdLevel requested) {
  switch (requested) {
    case SimdLevel::Auto:
      return avx512_supported() ? SimdLevel::Avx512 : (avx2_supported() ? SimdLevel::Avx2 : SimdLevel::Scalar);
    case SimdLevel::Scalar: return SimdLevel::Scalar;
    case SimdLevel::Avx2:
      if (!avx2_supported()) throw std::runtime_error("SIMD AVX2 không khả dụng (chưa biên dịch hoặc CPU thiếu avx2/fma)");
      return SimdLevel::Avx2;
    case SimdLevel::Avx512:
      if (!avx512_supported())
        throw std::runtime_error("SIMD AVX-512 không khả dụng (chưa biên dịch hoặc CPU thiếu avx512f/dq/bw/vl)");
      return SimdLevel::Avx512;
  }
  return SimdLevel::Scalar;
}

ScanFn scan_fn(SimdLevel resolved, ScanKernel kernel) {
  const bool hybrid = kernel == ScanKernel::Hybrid;
  switch (resolved) {
#if defined(PIP_HAVE_AVX2_KERNEL)
    case SimdLevel::Avx2: return hybrid ? &scan_avx2_hybrid : &scan_avx2;
#endif
#if defined(PIP_HAVE_AVX512_KERNEL)
    case SimdLevel::Avx512: return hybrid ? &scan_avx512_hybrid : &scan_avx512;
#endif
    default: return &scan_filtered;
  }
}

IdsScanFn ids_scan_fn(SimdLevel resolved) {
  switch (resolved) {
#if defined(PIP_HAVE_AVX2_KERNEL)
    case SimdLevel::Avx2:
    case SimdLevel::Avx512: return &scan_ids_avx2;  // TU AVX-512 cũng có AVX2; 4 cạnh / lượt đã đủ cho danh sách ngắn của bố cục Succinct
#endif
    default: return &scan_ids_pairs;
  }
}

const char* name(ScanKernel kernel) { return kernel == ScanKernel::Hybrid ? "hybrid" : "skip"; }

const char* name(SimdLevel resolved) {
  switch (resolved) {
    case SimdLevel::Scalar: return "scalar";
    case SimdLevel::Avx2: return "avx2";
    case SimdLevel::Avx512: return "avx512";
    case SimdLevel::Auto: return "auto";
  }
  return "?";
}

}  // namespace pip::s2
