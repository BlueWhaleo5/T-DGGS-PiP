#include "pip/index/boundary_store.hpp"

#include <algorithm>
#include <limits>

namespace pip {

BoundaryStore BoundaryStore::build(const std::vector<BoundaryCell>& cells, const Options& opt) {
  BoundaryStore s;
  s.opt_ = opt;
  s.opt_.slot_pad = std::max(1U, opt.slot_pad);
  s.level_ = s2::resolve(opt.simd);
  s.scan_ = s2::scan_fn(s.level_);
  const unsigned pad = s.opt_.slot_pad;
  const std::size_t n = cells.size();

  std::vector<std::uint32_t> slots_per_cell(n), bp_per_cell(n);
  std::size_t slots = 0, nbp = 0;
  for (std::size_t k = 0; k < n; ++k) {
    const std::size_t kk = cells[k].set.edges.size();
    const std::size_t padded = (kk + pad - 1) / pad * pad;
    slots_per_cell[k] = static_cast<std::uint32_t>(padded);
    bp_per_cell[k] = static_cast<std::uint32_t>(cells[k].set.breakpoints.size());
    slots += padded;
    nbp += cells[k].set.breakpoints.size();
    s.real_edges_ += kk;
  }
  s.bp_count_ = nbp;
  s.slots_ = slots;

  s.recs_.resize(n);
  s.recs_.shrink_to_fit();
  // + kSimdSlack: lane cuối của kernel có thể tải quá cạnh cuối (được che mặt nạ) mà không ra ngoài vùng cấp phát.
  s.x0_.allocate(slots + s2::kSimdSlack);
  s.y0_.allocate(slots + s2::kSimdSlack);
  s.x1_.allocate(slots + s2::kSimdSlack);
  s.y1_.allocate(slots + s2::kSimdSlack);
  s.bp_.allocate(nbp);

  constexpr double kInf = std::numeric_limits<double>::infinity();
  std::size_t eo = 0, bo = 0;
  for (std::size_t k = 0; k < n; ++k) {
    const BoundaryCell& c = cells[k];
    BoundaryRec& r = s.recs_[k];
    r = BoundaryRec{};
    r.xmin = c.set.box.xmin;
    r.ymin = c.set.box.ymin;
    r.xmax = c.set.box.xmax;
    r.ymax = c.set.box.ymax;
    r.m_in = c.m_in;
    r.m_out = c.m_out;
    r.n_edges = static_cast<std::uint32_t>(c.set.edges.size());
    r.n_bp = static_cast<std::uint32_t>(c.set.breakpoints.size());
    r.u0 = c.set.u0 ? 1 : 0;
    r.center_in = c.center_in ? 1 : 0;

    std::size_t i = 0;
    for (; i < c.set.edges.size(); ++i) {
      const Edge& e = c.set.edges[i];
      s.x0_[eo + i] = e.x0;
      s.y0_[eo + i] = e.y0;
      s.x1_[eo + i] = e.x1;
      s.y1_[eo + i] = e.y1;
    }
    for (; i < slots_per_cell[k]; ++i) {  // khe đệm: mặt nạ hợp lệ [x0 <= px <= x1] không bao giờ đúng
      s.x0_[eo + i] = kInf;
      s.x1_[eo + i] = -kInf;
    }
    for (std::size_t j = 0; j < c.set.breakpoints.size(); ++j) s.bp_[bo + j] = c.set.breakpoints[j];
    eo += slots_per_cell[k];
    bo += c.set.breakpoints.size();
  }

  s.edge_off_ = RunOffsets(slots_per_cell, opt.scheme);
  s.bp_off_ = RunOffsets(bp_per_cell, opt.scheme);
  return s;
}

bool BoundaryStore::stage2(std::size_t k, Point p) const {
  const BoundaryRec& r = recs_[k];
  bool parity = r.u0 != 0;
  if (r.n_bp != 0) {  // hầu hết ô không có breakpoint: bỏ qua cả phép select thứ hai
    const double* bp = bp_.data() + bp_offset(k);
    const auto cnt = static_cast<std::size_t>(std::upper_bound(bp, bp + r.n_bp, p.x) - bp);
    parity ^= (cnt & 1U) != 0U;
  }
  const std::size_t off = edge_offset(k);
  const double *ex0 = x0_.data() + off, *ey0 = y0_.data() + off, *ex1 = x1_.data() + off, *ey1 = y1_.data() + off;
  if (r.n_edges <= 2) {  // ca phổ biến nhất (≈85–90% ô): quét nội tuyến, không gọi kernel qua con trỏ hàm
    for (std::uint32_t i = 0; i < r.n_edges; ++i)
      if (s2::edge_filtered(ex0[i], ey0[i], ex1[i], ey1[i], p.x, p.y, &parity)) return true;
    return parity;
  }
  return scan_(ex0, ey0, ex1, ey1, r.n_edges, p.x, p.y, parity);
}

BoundaryStore::Memory BoundaryStore::memory() const {
  Memory m;
  m.recs = recs_.capacity() * sizeof(BoundaryRec);
  m.edges = x0_.bytes() + y0_.bytes() + x1_.bytes() + y1_.bytes();
  m.breakpoints = bp_.bytes();
  m.offsets = edge_off_.bytes() + bp_off_.bytes();
  if (opt_.scheme == Scheme::Succinct) {
    m.offsets_data = edge_off_.bitvector().data_bytes() + bp_off_.bitvector().data_bytes();
    m.offsets_directory = edge_off_.bitvector().directory_bytes() + bp_off_.bitvector().directory_bytes();
  }
  m.cells = recs_.size();
  m.slots = slots_;
  m.real_edges = real_edges_;
  m.bp_count = bp_count_;
  return m;
}

}  // namespace pip
