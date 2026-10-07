#pragma once
// Song song hóa theo khúc cho truy vấn chỉ đọc (§14): T luồng lấy dần từng khúc qua một bộ đếm nguyên tử (cân tải động). Mọi chỉ mục
// của thư viện (TriStateIndex, Juhász, slab, R-tree) là bất biến sau khi dựng nên dùng chung giữa các luồng không cần khóa; mỗi luồng
// ghi vào khoảng đầu ra riêng của khúc nó nhận. Luồng gọi cũng làm việc (chỉ tạo T - 1 luồng mới).
#include <algorithm>
#include <atomic>
#include <cstddef>
#include <exception>
#include <thread>
#include <vector>

namespace pip {

// Khúc mặc định (điểm): đủ lớn để chi phí lấy khúc (một fetch_add) không đáng kể, đủ nhỏ để cân tải — 1M điểm là 61 khúc cho 12 luồng.
// Đo ở §14: cùng sơ đồ này cho 12 luồng ×5–6 so với một luồng trên CPU 6 lõi / 12 luồng.
inline constexpr std::size_t kParallelChunk = std::size_t{1} << 14;

// Số luồng thực dùng: 0 = mọi luồng phần cứng.
inline unsigned resolve_threads(unsigned threads) {
  return threads != 0 ? threads : std::max(1U, std::thread::hardware_concurrency());
}

// Gọi f(worker, begin, end) cho mọi khúc [begin, end) của [0, n), mỗi khúc `chunk` phần tử (khúc cuối có thể ngắn hơn), bằng tối đa
// `threads` luồng (0 = mọi luồng phần cứng; không bao giờ nhiều hơn số khúc). worker ∈ [0, số luồng): dùng để chọn bộ đệm / tài nguyên
// riêng của luồng. Một luồng (hoặc n <= chunk): một lời gọi f(0, 0, n) trên luồng gọi, không tạo luồng nào. Ngoại lệ đầu tiên trong f
// được ném lại ở luồng gọi sau khi mọi luồng đã dừng (các luồng khác thôi nhận khúc mới).
template <class F>
void parallel_chunks(std::size_t n, std::size_t chunk, unsigned threads, F&& f) {
  if (n == 0) return;
  chunk = std::max<std::size_t>(chunk, 1);
  const std::size_t n_chunks = (n - 1) / chunk + 1;
  const unsigned T = static_cast<unsigned>(std::min<std::size_t>(resolve_threads(threads), n_chunks));
  if (T <= 1) {
    f(0U, std::size_t{0}, n);
    return;
  }
  std::atomic<std::size_t> next{0};
  std::vector<std::exception_ptr> errs(T);
  auto work = [&](unsigned w) {
    try {
      for (;;) {
        const std::size_t a = next.fetch_add(chunk, std::memory_order_relaxed);
        if (a >= n) break;
        f(w, a, std::min(n, a + chunk));
      }
    } catch (...) {
      errs[w] = std::current_exception();
      next.store(n, std::memory_order_relaxed);  // các luồng khác thôi nhận khúc mới
    }
  };
  std::vector<std::thread> th;
  th.reserve(T - 1);
  for (unsigned w = 1; w < T; ++w) {
    try {
      th.emplace_back(work, w);
    } catch (...) {  // hệ thống không cho tạo thêm luồng: các luồng đã có (kể cả luồng gọi) làm nốt mọi khúc
      break;
    }
  }
  work(0);
  for (auto& t : th) t.join();
  for (const auto& e : errs)
    if (e) std::rethrow_exception(e);
}

}  // namespace pip
