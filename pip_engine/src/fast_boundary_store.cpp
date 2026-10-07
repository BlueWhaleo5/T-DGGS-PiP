#include "pip/index/fast_boundary_store.hpp"

#include <limits>
#include <stdexcept>

namespace pip {

FastBoundaryStore FastBoundaryStore::build(const std::vector<BoundaryCell>& cells, const Options& opt) {
  if (opt.subgrid != 0 && opt.subgrid != 2 && opt.subgrid != kMaxSubgrid)
    throw std::invalid_argument("FastBoundaryStore: subgrid phải là 0 (tắt), 2 hoặc 4");
  FastBoundaryStore s;
  s.opt_ = opt;
  s.level_ = s2::resolve(opt.simd);
  s.scan_ = s2::scan_fn(s.level_, opt.scan);
  const std::size_t n = cells.size();
  s.n_ = n;
  const int G = opt.subgrid;

  // Đếm: ô có > kInline cạnh (gồm cạnh giả) đặt toàn bộ cạnh vào SoA; ô có > subgrid_min_edges cạnh THAY danh sách đầy đủ bằng G×G
  // danh sách ô con (tập cạnh của ô con dựng trước ở đây để đếm khe; rỗng = ô không có lưới con).
  std::vector<std::vector<BBoxEdgeSet>> subs(n);
  std::size_t ext_slots = 0;
  for (std::size_t k = 0; k < n; ++k) {
    const BBoxEdgeSet& set = cells[k].set;
    const std::size_t total = set.edges.size() + set.breakpoints.size();
    if (total <= kInline) continue;
    if (G != 0 && total > opt.subgrid_min_edges) {
      std::vector<BBoxEdgeSet> v;
      v.reserve(static_cast<std::size_t>(G * G));
      std::size_t slots = 0;
      for (int V = 0; V < G; ++V)
        for (int U = 0; U < G; ++U) {
          v.push_back(set.restrict(subgrid_box(set.box, G, U, V)));
          slots += v.back().edges.size() + v.back().breakpoints.size();
        }
      if (slots <= std::numeric_limits<std::uint16_t>::max()) {  // thư mục uint16 không đủ: ô này giữ danh sách đầy đủ
        ext_slots += slots;
        subs[k] = std::move(v);
        continue;
      }
    }
    ext_slots += total;
  }
  if (ext_slots > std::numeric_limits<std::uint32_t>::max())
    throw std::length_error("FastBoundaryStore: quá nhiều cạnh cho chỉ số 32 bit");

  s.recs_.allocate(n);
  // + kSimdSlack: lane cuối của kernel có thể tải quá cạnh cuối (được che mặt nạ) mà không ra ngoài vùng cấp phát.
  s.x0_.allocate(ext_slots + s2::kSimdSlack);
  s.y0_.allocate(ext_slots + s2::kSimdSlack);
  s.x1_.allocate(ext_slots + s2::kSimdSlack);
  s.y1_.allocate(ext_slots + s2::kSimdSlack);
  auto put_soa = [&](std::size_t pos, double ax, double ay, double bx, double by) {
    s.x0_[pos] = ax;
    s.y0_[pos] = ay;
    s.x1_[pos] = bx;
    s.y1_[pos] = by;
  };

  Memory& m = s.mem_;
  std::size_t eo = 0;
  for (std::size_t k = 0; k < n; ++k) {
    const BoundaryCell& c = cells[k];
    Rec& r = s.recs_[k];
    r = Rec{};
    // Khe nhúng thừa = cạnh lính canh (x0 = +inf, x1 = -inf): không bao giờ x-active => tính không rẽ nhánh luôn đúng.
    for (std::uint32_t i = 0; i < kInline; ++i) {
      r.inl[4 * i + 0] = std::numeric_limits<double>::infinity();
      r.inl[4 * i + 2] = -std::numeric_limits<double>::infinity();
    }
    r.xmin = c.set.box.xmin;
    r.ymin = c.set.box.ymin;
    r.xmax = c.set.box.xmax;
    r.ymax = c.set.box.ymax;
    r.m_in = c.m_in;
    r.m_out = c.m_out;
    r.u0 = c.set.u0 ? 1 : 0;
    r.center_in = c.center_in ? 1 : 0;

    const std::size_t n_real = c.set.edges.size(), n_pseudo = c.set.breakpoints.size(), total = n_real + n_pseudo;
    r.n_edges = static_cast<std::uint32_t>(total);
    const bool ext = total > kInline, has_sub = !subs[k].empty();
    if (ext) {
      r.ext_off = static_cast<std::uint32_t>(eo);  // ô có lưới con: không có danh sách đầy đủ, ext_off = đầu danh sách ô con
      // Vùng cạnh nhúng không dùng: nghịch đảo cho chỉ số u, v của đường gọn (§12.4) và thư mục lưới con (nếu có, ghi bên dưới).
      r.many = ManyDir{};
      r.many.inv_w = 8.0 / (r.xmax - r.xmin);
      r.many.inv_h = 8.0 / (r.ymax - r.ymin);
    }

    // Cạnh giả của breakpoint b: (b, ymax+1) – (xmax+1, ymax+1), nằm ngang trên đỉnh hộp (xem header).
    const double ytop = r.ymax + 1.0, xend = r.xmax + 1.0;
    auto put = [&](std::size_t idx, double ax, double ay, double bx, double by) {
      if (ext) {
        put_soa(eo + idx, ax, ay, bx, by);
      } else {
        double* e = r.inl + 4 * idx;
        e[0] = ax;
        e[1] = ay;
        e[2] = bx;
        e[3] = by;
      }
    };
    if (!has_sub) {
      for (std::size_t i = 0; i < n_real; ++i) {
        const Edge& e = c.set.edges[i];
        put(i, e.x0, e.y0, e.x1, e.y1);
      }
      for (std::size_t j = 0; j < n_pseudo; ++j) put(n_real + j, c.set.breakpoints[j], ytop, xend, ytop);
    }

    if (ext) {
      if (!has_sub) eo += total;
      ++m.ext_cells;
    } else {
      ++m.inline_cells;
    }
    m.real_edges += n_real;
    m.pseudo_edges += n_pseudo;

    // Lưới con: danh sách của ô con j = V·G + U nằm liền nhau (thay cho danh sách đầy đủ); cạnh giả của ô con nằm trên đỉnh HỘP CON.
    if (has_sub) {
      r.sub_g = static_cast<std::uint8_t>(G);
      SubDir& d = r.many.sub;
      d.base = static_cast<std::uint32_t>(eo);
      d.par = 0;
      std::size_t o = 0;
      for (int j = 0; j < G * G; ++j) {
        const BBoxEdgeSet& ss = subs[k][static_cast<std::size_t>(j)];
        d.off[j] = static_cast<std::uint16_t>(o);
        if (ss.u0) d.par = static_cast<std::uint16_t>(d.par | (1U << j));
        const double sy = ss.box.ymax + 1.0, sx = ss.box.xmax + 1.0;
        for (const Edge& e : ss.edges) put_soa(eo + o++, e.x0, e.y0, e.x1, e.y1);
        for (double b : ss.breakpoints) put_soa(eo + o++, b, sy, sx, sy);
      }
      d.off[G * G] = static_cast<std::uint16_t>(o);
      eo += o;
      ++m.sub_cells;
      m.sub_slots += o;
      std::vector<BBoxEdgeSet>().swap(subs[k]);
    }
  }
  m.cells = n;
  m.ext_slots = ext_slots;
  m.recs = s.recs_.bytes();
  m.edges = s.x0_.bytes() + s.y0_.bytes() + s.x1_.bytes() + s.y1_.bytes();
  return s;
}

}  // namespace pip
