#include "pip/engine/slab_baseline.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace pip {

SlabBaseline::SlabBaseline(const Polygon& poly, s2::SimdLevel level, std::size_t n_slabs)
    : level_(s2::resolve(level)), scan_(s2::scan_fn(level_)) {
  std::vector<Edge> edges;
  for_each_edge(poly, [&](const Edge& e) { edges.push_back(e); });
  if (edges.empty()) {
    start_.allocate(2);
    x0_.allocate(s2::kSimdSlack);
    y0_.allocate(s2::kSimdSlack);
    x1_.allocate(s2::kSimdSlack);
    y1_.allocate(s2::kSimdSlack);
    return;
  }
  xmin_ = 1e300;
  xmax_ = -1e300;
  for (const Edge& e : edges) {
    xmin_ = std::min(xmin_, e.x0);
    xmax_ = std::max(xmax_, e.x1);
  }
  nb_ = n_slabs != 0 ? n_slabs : std::clamp<std::size_t>(static_cast<std::size_t>(std::sqrt(static_cast<double>(edges.size()))), 16, 4096);
  inv_w_ = xmax_ > xmin_ ? static_cast<double>(nb_) / (xmax_ - xmin_) : 0.0;

  // Đếm rồi điền: cạnh thuộc mọi phiến từ bucket_of(x0) đến bucket_of(x1). bucket_of đơn điệu nên không bao giờ sót cạnh.
  start_.allocate(nb_ + 1);
  std::vector<std::uint32_t> cnt(nb_ + 1, 0);
  for (const Edge& e : edges)
    for (std::uint32_t b = bucket_of(e.x0), b1 = bucket_of(e.x1); b <= b1; ++b) ++cnt[b + 1];
  for (std::size_t b = 0; b < nb_; ++b) cnt[b + 1] += cnt[b];
  n_items_ = cnt[nb_];
  for (std::size_t b = 0; b <= nb_; ++b) start_[b] = cnt[b];
  x0_.allocate(n_items_ + s2::kSimdSlack);
  y0_.allocate(n_items_ + s2::kSimdSlack);
  x1_.allocate(n_items_ + s2::kSimdSlack);
  y1_.allocate(n_items_ + s2::kSimdSlack);
  std::vector<std::uint32_t> fill(cnt.begin(), cnt.end() - 1);
  for (const Edge& e : edges)
    for (std::uint32_t b = bucket_of(e.x0), b1 = bucket_of(e.x1); b <= b1; ++b) {
      const std::uint32_t k = fill[b]++;
      x0_[k] = e.x0;
      y0_[k] = e.y0;
      x1_[k] = e.x1;
      y1_[k] = e.y1;
    }
}

bool SlabBaseline::contains(Point p) const {
  if (n_items_ == 0 || p.x < xmin_ || p.x > xmax_) return false;  // ngoài khoảng x của mọi cạnh: không thể trong/trên biên
  const std::uint32_t b = bucket_of(p.x), o = start_[b];
  return scan_(x0_.data() + o, y0_.data() + o, x1_.data() + o, y1_.data() + o, start_[b + 1] - o, p.x, p.y, false);
}

void SlabBaseline::contains_batch(const double* lon, const double* lat, std::size_t n, std::uint8_t* out) const {
  for (std::size_t i = 0; i < n; ++i) out[i] = contains({lon[i], lat[i]}) ? 1 : 0;
}

std::size_t SlabBaseline::bytes() const { return start_.bytes() + x0_.bytes() + y0_.bytes() + x1_.bytes() + y1_.bytes(); }

}  // namespace pip
