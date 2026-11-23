#pragma once
// Lấy mẫu một cạnh đa giác (đoạn thẳng trong lon/lat) cho bước raster của bộ dựng Tri-State (spec §30).

#include <algorithm>
#include <cmath>

#include "pip/core/types.hpp"

namespace pip {

// Số đoạn n để chia đều cạnh (a, b) theo tham số t sao cho hai mẫu liên tiếp cách nhau ≤ step_km TRÊN MẶT CẦU. Trên đoạn thẳng lon/lat,
// tốc độ theo t là k·sqrt((cos φ(t)·Δλ)² + Δφ²) với k = 111.32 km/độ (≥ 111.195 km/độ của bán kính Trái Đất trong H3, nên là chặn trên);
// cos φ lớn nhất tại điểm gần xích đạo nhất của đoạn (= 1 nếu đoạn cắt xích đạo). Trước §30 dùng cos(vĩ độ giữa): ở cạnh dài vĩ độ cao,
// khoảng cách thật giữa hai mẫu ở đầu gần xích đạo tới ~1.9 lần bước danh nghĩa — vẫn trong biên dư của lập luận vòng 1, nay bảo đảm đúng.
inline int edge_sample_segments(Point a, Point b, double step_km) {
  constexpr double kDeg2Rad = 3.14159265358979323846 / 180.0;
  const double cmax = (a.y <= 0.0) != (b.y <= 0.0) ? 1.0 : std::max(std::cos(a.y * kDeg2Rad), std::cos(b.y * kDeg2Rad));
  const double len_km = 111.32 * std::hypot((b.x - a.x) * cmax, b.y - a.y);
  return std::max(1, static_cast<int>(std::ceil(len_km / std::max(step_km, 1e-9))));
}

}  // namespace pip
