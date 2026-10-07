#pragma once
#include <algorithm>
#include <cstdint>
#include <vector>

#include "pip/core/types.hpp"

namespace pip {

// Chỉ mục xô (bucket) theo trục x cho các cạnh đa giác: truy vấn "mọi cạnh có
// khoảng x giao [qx0,qx1]" trong ~O(số cạnh trong lát cắt), thay cho quét O(n).
// Dùng cho (a) ground truth tăng tốc, (b) dựng BBoxEdgeSet theo từng ô ở Build.
// Gán xô là hàm đơn điệu của x nên không bao giờ sót cạnh dù có làm tròn.
class EdgeXIndex {
 public:
  explicit EdgeXIndex(const Polygon& poly, std::size_t target_per_bucket = 8) {
    for_each_edge(poly, [&](const Edge& e) { edges_.push_back(e); });
    if (edges_.empty()) {
      nb_ = 1;
      start_.assign(2, 0);
      return;
    }
    double xmax = -1e300;
    x_min_ = 1e300;
    for (const Edge& e : edges_) {
      x_min_ = std::min(x_min_, e.x0);
      xmax = std::max(xmax, e.x1);
    }
    std::size_t nb = std::clamp<std::size_t>(edges_.size() / target_per_bucket, 1, std::size_t{1} << 22);
    nb_ = static_cast<std::uint32_t>(nb);
    inv_w_ = xmax > x_min_ ? static_cast<double>(nb_) / (xmax - x_min_) : 0.0;
    start_.assign(nb_ + 1, 0);
    for (const Edge& e : edges_)
      for (std::uint32_t b = bucket_of(e.x0), b1 = bucket_of(e.x1); b <= b1; ++b) ++start_[b + 1];
    for (std::uint32_t b = 0; b < nb_; ++b) start_[b + 1] += start_[b];
    items_.resize(start_[nb_]);
    std::vector<std::uint32_t> fill(start_.begin(), start_.end() - 1);
    for (std::uint32_t id = 0; id < edges_.size(); ++id)
      for (std::uint32_t b = bucket_of(edges_[id].x0), b1 = bucket_of(edges_[id].x1); b <= b1; ++b)
        items_[fill[b]++] = id;
  }

  // Gọi f(const Edge&) đúng một lần cho mỗi cạnh có x0 ≤ qx1 và x1 ≥ qx0.
  template <class F>
  void query(double qx0, double qx1, F&& f) const {
    if (edges_.empty()) return;
    const std::uint32_t b0 = bucket_of(qx0), b1 = bucket_of(qx1);
    for (std::uint32_t b = b0; b <= b1; ++b) {
      for (std::uint32_t i = start_[b]; i < start_[b + 1]; ++i) {
        const Edge& e = edges_[items_[i]];
        if (e.x1 < qx0 || e.x0 > qx1) continue;
        if (std::max(bucket_of(e.x0), b0) != b) continue;  // chỉ báo ở xô đầu tiên trong dải truy vấn
        f(e);
      }
    }
  }

  std::size_t num_edges() const { return edges_.size(); }
  std::size_t bytes() const {
    return edges_.size() * sizeof(Edge) + start_.size() * 4 + items_.size() * 4;
  }

 private:
  std::uint32_t bucket_of(double x) const {
    if (!(x > x_min_)) return 0;
    const double b = (x - x_min_) * inv_w_;
    if (b >= static_cast<double>(nb_)) return nb_ - 1;
    return static_cast<std::uint32_t>(b);
  }

  std::vector<Edge> edges_;
  std::vector<std::uint32_t> start_;
  std::vector<std::uint32_t> items_;
  double x_min_ = 0.0, inv_w_ = 0.0;
  std::uint32_t nb_ = 1;
};

}  // namespace pip
