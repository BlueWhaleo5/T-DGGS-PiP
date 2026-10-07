#include "pip/engine/rtree_baseline.hpp"

#include <algorithm>
#include <cmath>

#include "pip/index/stage2_kernel.hpp"

namespace pip {

EdgeRTree::EdgeRTree(const Polygon& poly, unsigned fanout) {
  fanout = std::max(fanout, 4U);
  for_each_edge(poly, [&](const Edge& e) { edges_.push_back(e); });
  if (edges_.empty()) return;

  // ---- Mức lá: STR. Sắp theo tâm x, cắt thành ~sqrt(P) lát, trong mỗi lát sắp theo tâm y, rồi gói `fanout` cạnh/lá. ----
  const std::size_t n = edges_.size();
  const std::size_t n_leaves = (n + fanout - 1) / fanout;
  const std::size_t n_slices = static_cast<std::size_t>(std::ceil(std::sqrt(static_cast<double>(n_leaves))));
  const std::size_t slice_size = n_slices * fanout;
  std::sort(edges_.begin(), edges_.end(), [](const Edge& a, const Edge& b) { return a.x0 + a.x1 < b.x0 + b.x1; });
  for (std::size_t s = 0; s < n; s += slice_size) {
    const std::size_t e = std::min(n, s + slice_size);
    std::sort(edges_.begin() + static_cast<std::ptrdiff_t>(s), edges_.begin() + static_cast<std::ptrdiff_t>(e),
              [](const Edge& a, const Edge& b) { return a.y0 + a.y1 < b.y0 + b.y1; });
  }
  std::vector<Node> level;
  level.reserve(n_leaves);
  for (std::size_t i = 0; i < n; i += fanout) {
    const std::size_t e = std::min<std::size_t>(n, i + fanout);
    Node nd{1e300, 1e300, -1e300, -1e300, static_cast<std::uint32_t>(i), static_cast<std::uint32_t>(e - i)};
    for (std::size_t k = i; k < e; ++k) {
      nd.xmin = std::min(nd.xmin, edges_[k].x0);
      nd.xmax = std::max(nd.xmax, edges_[k].x1);
      nd.ymin = std::min({nd.ymin, edges_[k].y0, edges_[k].y1});
      nd.ymax = std::max({nd.ymax, edges_[k].y0, edges_[k].y1});
    }
    level.push_back(nd);
  }
  levels_.push_back(std::move(level));

  // ---- Các mức trên: gộp tuần tự `fanout` nút liền kề (thứ tự lá của STR đã có tính cục bộ không gian). ----
  while (levels_.back().size() > 1) {
    const std::vector<Node>& below = levels_.back();
    std::vector<Node> up;
    up.reserve((below.size() + fanout - 1) / fanout);
    for (std::size_t i = 0; i < below.size(); i += fanout) {
      const std::size_t e = std::min<std::size_t>(below.size(), i + fanout);
      Node nd{1e300, 1e300, -1e300, -1e300, static_cast<std::uint32_t>(i), static_cast<std::uint32_t>(e - i)};
      for (std::size_t k = i; k < e; ++k) {
        nd.xmin = std::min(nd.xmin, below[k].xmin);
        nd.xmax = std::max(nd.xmax, below[k].xmax);
        nd.ymin = std::min(nd.ymin, below[k].ymin);
        nd.ymax = std::max(nd.ymax, below[k].ymax);
      }
      up.push_back(nd);
    }
    levels_.push_back(std::move(up));
  }
}

bool EdgeRTree::contains(Point p) const {
  if (levels_.empty()) return false;
  struct Frame {
    std::uint32_t level, idx;
  };
  Frame stack[256];  // độ cao <= ~9 và fanout <= 16 (hoặc lớn hơn nhưng độ cao nhỏ hơn): đủ dư
  int sp = 0;
  stack[sp++] = {static_cast<std::uint32_t>(levels_.size() - 1), 0};
  bool parity = false;
  const double px = p.x, py = p.y;
  while (sp > 0) {
    const Frame f = stack[--sp];
    const Node& nd = levels_[f.level][f.idx];
    if (!(nd.xmin <= px && px <= nd.xmax && nd.ymax >= py)) continue;  // hộp không giao nửa đường thẳng {px} × [py, +∞)
    if (f.level == 0) {
      for (std::uint32_t k = nd.first; k < nd.first + nd.count; ++k) {
        const Edge& e = edges_[k];
        if (s2::edge_filtered(e.x0, e.y0, e.x1, e.y1, px, py, &parity)) return true;  // p nằm trên cạnh
      }
    } else {
      for (std::uint32_t c = nd.first; c < nd.first + nd.count; ++c) stack[sp++] = {f.level - 1, c};
    }
  }
  return parity;
}

void EdgeRTree::contains_batch(const double* lon, const double* lat, std::size_t n, std::uint8_t* out) const {
  for (std::size_t i = 0; i < n; ++i) out[i] = contains({lon[i], lat[i]}) ? 1 : 0;
}

std::size_t EdgeRTree::bytes() const {
  std::size_t b = edges_.capacity() * sizeof(Edge);
  for (const auto& l : levels_) b += l.capacity() * sizeof(Node);
  return b;
}

}  // namespace pip
