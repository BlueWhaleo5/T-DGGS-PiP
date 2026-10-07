#pragma once
// Đo phân rã chi phí theo tầng của các vòng lặp xử lý lô (§12.3): TriStateIndex::contains_batch_profiled và
// JuhaszBaseline::contains_batch_profiled. Chỉ dùng để đo; bản thường của các vòng lặp không đọc đồng hồ.
#include <cstdint>
#if defined(__x86_64__) || defined(__i386__)
#include <x86intrin.h>
#else
#include <chrono>
#endif

namespace pip {

// x86: lfence + rdtsc + lfence (tick TSC: tần số cố định, không theo xung nhịp lõi; lfence ngăn lệnh hai bên mốc chạy chồng qua mốc).
// Nơi khác: steady_clock. Nơi gọi tự quy đổi tick ra ns bằng cách đo song song với steady_clock.
static inline std::uint64_t profile_tick() {
#if defined(__x86_64__) || defined(__i386__)
  _mm_lfence();
  const std::uint64_t t = __rdtsc();
  _mm_lfence();
  return t;
#else
  return static_cast<std::uint64_t>(std::chrono::steady_clock::now().time_since_epoch().count());
#endif
}

// Ở ranh giới mỗi tầng (TriStateIndex: 5 lần mỗi khúc 256 điểm) đọc kCounters bộ đếm và cộng hiệu vào tầng vừa xong: [0] = tick TSC;
// [1..] = bộ đếm do hàm `sample` của nơi gọi đọc thêm (vd. chu kỳ lõi, lệnh, nhánh đoán sai, trượt L1D qua rdpmc); sample = nullptr:
// chỉ TSC. Tầng của TriStateIndex: kEnc = encode; kProbe (A) = băm + prefetch bảng khối; kTable (B) = tra bảng khối (Cin/Cout xong;
// ô biên: prefetch bản ghi); kHead (C) = đầu truy vấn ô biên (hộp, Stage 1, lưới con, Stage 2 cho ô <= 2 cạnh; ô nhiều cạnh: prefetch
// SoA); kScan (D) = quét SoA. JuhaszBaseline dùng kEnc và kTable (tra bảng băm).
struct StageProfile {
  enum Stage : int { kEnc = 0, kProbe, kTable, kHead, kScan, kStages };
  static constexpr int kCounters = 5;
  using SampleFn = void (*)(std::uint64_t* out);  // ghi out[0, kCounters); out[0] phải là tick TSC
  SampleFn sample = nullptr;
  std::uint64_t acc[kStages][kCounters] = {};
  std::uint64_t points = 0, boundary = 0, ext = 0, ext_slots = 0;  // số điểm; vào tầng C; vào tầng D; tổng số khe SoA tầng D đã quét
  std::uint64_t total(int counter = 0) const {
    std::uint64_t t = 0;
    for (int s = 0; s < kStages; ++s) t += acc[s][counter];
    return t;
  }
};

// Đọc mốc: đầu khúc gọi stage_mark(p, mark); cuối mỗi tầng gọi stage_lap(p, mark, tầng).
static inline void stage_mark(const StageProfile* p, std::uint64_t* mark) {
  if (p->sample != nullptr) p->sample(mark);
  else mark[0] = profile_tick();
}
static inline void stage_lap(StageProfile* p, std::uint64_t* mark, int stage) {
  std::uint64_t now[StageProfile::kCounters] = {};
  stage_mark(p, now);
  for (int j = 0; j < StageProfile::kCounters; ++j) {
    p->acc[stage][j] += now[j] - mark[j];
    mark[j] = now[j];
  }
}

}  // namespace pip
