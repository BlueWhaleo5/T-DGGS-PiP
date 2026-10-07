#pragma once
// Bộ đếm phần cứng cho công cụ đo (§12.3–12.4): 4 sự kiện trong một nhóm perf_event (chu kỳ lõi, lệnh, nhánh đoán sai, trượt L1D; chỉ
// user space), đọc bằng rdpmc theo giao thức seqlock của trang mmap (linux/perf_event.h) — không cần công cụ perf hay quyền root (WSL2
// có PMU ảo hóa, perf_event_paranoid = 2). Chu kỳ lõi không phụ thuộc xung nhịp đang dao động của laptop nên là thước đo chính cho A/B.
#include <linux/perf_event.h>
#include <sys/ioctl.h>
#include <sys/mman.h>
#include <sys/syscall.h>
#include <unistd.h>
#include <x86intrin.h>

#include <cerrno>
#include <cstdint>
#include <cstring>
#include <string>
#include <utility>

namespace pmu {

constexpr int kEvents = 4;
inline const char* const kNames[kEvents] = {"cycles", "instructions", "branch_misses", "l1d_misses"};

struct State {
  int fd[kEvents] = {-1, -1, -1, -1};
  const perf_event_mmap_page* pg[kEvents] = {};
  bool ok = false;
};
inline State g_state;

inline std::uint64_t read_pmc(const perf_event_mmap_page* pc) {
  std::uint32_t seq;
  std::uint64_t count;
  do {
    seq = pc->lock;
    asm volatile("" ::: "memory");
    count = pc->offset;
    const std::uint32_t idx = pc->index;
    if (pc->cap_user_rdpmc && idx != 0) {
      std::int64_t pmc = static_cast<std::int64_t>(__rdpmc(static_cast<int>(idx - 1)));
      const int w = pc->pmc_width;
      pmc = static_cast<std::int64_t>(static_cast<std::uint64_t>(pmc) << (64 - w)) >> (64 - w);
      count += static_cast<std::uint64_t>(pmc);
    }
    asm volatile("" ::: "memory");
  } while (pc->lock != seq);
  return count;
}

// c[0] = tick TSC, c[1..4] = bốn bộ đếm (khớp StageProfile::sample: kCounters = 5).
inline void sample(std::uint64_t* c) {
  _mm_lfence();
  c[0] = __rdtsc();
  for (int i = 0; i < kEvents; ++i) c[1 + i] = read_pmc(g_state.pg[i]);
  _mm_lfence();
}

// Mở nhóm sự kiện cho luồng hiện tại. "" = thành công; ngược lại là lý do (khi đó chỉ đo được thời gian).
inline std::string open() {
  perf_event_attr a;
  const std::pair<std::uint32_t, std::uint64_t> ev[kEvents] = {
      {PERF_TYPE_HARDWARE, PERF_COUNT_HW_CPU_CYCLES},
      {PERF_TYPE_HARDWARE, PERF_COUNT_HW_INSTRUCTIONS},
      {PERF_TYPE_HARDWARE, PERF_COUNT_HW_BRANCH_MISSES},
      {PERF_TYPE_HW_CACHE, PERF_COUNT_HW_CACHE_L1D | (PERF_COUNT_HW_CACHE_OP_READ << 8) | (PERF_COUNT_HW_CACHE_RESULT_MISS << 16)}};
  for (int i = 0; i < kEvents; ++i) {
    std::memset(&a, 0, sizeof a);
    a.size = sizeof a;
    a.type = ev[i].first;
    a.config = ev[i].second;
    a.disabled = i == 0 ? 1 : 0;
    a.exclude_kernel = 1;
    a.exclude_hv = 1;
    a.pinned = i == 0 ? 1 : 0;
    g_state.fd[i] = static_cast<int>(syscall(SYS_perf_event_open, &a, 0, -1, i == 0 ? -1 : g_state.fd[0], 0));
    if (g_state.fd[i] < 0) return std::string("perf_event_open(") + kNames[i] + "): " + std::strerror(errno);
    void* p = mmap(nullptr, static_cast<std::size_t>(sysconf(_SC_PAGESIZE)), PROT_READ, MAP_SHARED, g_state.fd[i], 0);
    if (p == MAP_FAILED) return std::string("mmap: ") + std::strerror(errno);
    g_state.pg[i] = static_cast<const perf_event_mmap_page*>(p);
  }
  ioctl(g_state.fd[0], PERF_EVENT_IOC_RESET, PERF_IOC_FLAG_GROUP);
  ioctl(g_state.fd[0], PERF_EVENT_IOC_ENABLE, PERF_IOC_FLAG_GROUP);
  for (int i = 0; i < kEvents; ++i)
    if (!g_state.pg[i]->cap_user_rdpmc || g_state.pg[i]->index == 0) return std::string("rdpmc không dùng được cho ") + kNames[i];
  g_state.ok = true;
  return "";
}

}  // namespace pmu
