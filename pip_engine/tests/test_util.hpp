#pragma once
// Tiện ích dùng chung cho test: chỉnh cỡ bộ thử.
//   PIP_EXHAUSTIVE=<k>  nhân số mẫu với k (kiểm tra lớn ngoài CI).
//   PIP_TEST_QUICK=1    chia số mẫu cho 50 (tối thiểu 200): chạy dưới Intel SDE, vốn chậm hơn 20-100 lần.
#include <algorithm>
#include <cstdlib>

namespace pip_test {

inline int exhaustive_factor() {
  const char* e = std::getenv("PIP_EXHAUSTIVE");
  return e ? std::max(1, std::atoi(e)) : 1;
}

inline bool quick_mode() {
  const char* e = std::getenv("PIP_TEST_QUICK");
  return e != nullptr && std::atoi(e) != 0;
}

// Số mẫu thực tế cho một bộ thử có cỡ gốc `base`.
inline int scaled(int base) {
  if (quick_mode()) return std::max(200, base / 50);
  return base * exhaustive_factor();
}

}  // namespace pip_test
