#include "pip/index/succinct_boundary_store.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

namespace pip {
namespace {

// float nhỏ nhất w ≥ 0 thỏa lo + double(w) ≥ hi (phép cộng double, cùng phép tính với truy vấn).
float up_width(double lo, double hi) {
  float w = static_cast<float>(hi - lo);
  if (!(w >= 0.0F)) w = 0.0F;
  while (w > 0.0F && lo + static_cast<double>(std::nextafter(w, 0.0F)) >= hi) w = std::nextafter(w, 0.0F);
  while (lo + static_cast<double>(w) < hi) w = std::nextafter(w, std::numeric_limits<float>::infinity());
  return w;
}

// Khóa của một phần tử bảng cạnh: mẫu bit của 4 double (0.0 và -0.0 là hai phần tử khác nhau — giữ nguyên từng bit như bản sao của Fast).
struct Key {
  std::array<std::uint64_t, 4> b;
  bool operator==(const Key& o) const { return b == o.b; }
};
std::uint64_t hash_key(const Key& k) {
  std::uint64_t h = 0x9E3779B97F4A7C15ULL;
  for (std::uint64_t v : k.b) {
    h ^= v + 0x9E3779B97F4A7C15ULL + (h << 6) + (h >> 2);
    h *= 0xBF58476D1CE4E5B9ULL;
  }
  return h ^ (h >> 31);
}

// §27 (2B): bảng băm phẳng (open addressing, dò tuyến tính, tải ≤ 1/2) Key → chỉ số trong bảng cạnh; thay std::unordered_map (một nút heap mỗi
// phần tử). Khe lưu chỉ số + 1 (0 = trống); khóa của chỉ số i nằm ở keys[i].
class FlatEdgeMap {
 public:
  explicit FlatEdgeMap(std::size_t expected) { grow(std::bit_ceil(std::max<std::size_t>(expected * 2, 64))); }
  // Chỉ số của k; chưa có thì gán `fresh_id`, đặt fresh = true.
  std::uint32_t find_or_insert(const Key& k, std::uint32_t fresh_id, bool& fresh) {
    if ((keys_.size() + 1) * 2 > slots_.size()) grow(slots_.size() * 2);
    for (std::size_t i = hash_key(k) & mask_;; i = (i + 1) & mask_) {
      const std::uint32_t s = slots_[i];
      if (s == 0) {
        slots_[i] = static_cast<std::uint32_t>(keys_.size()) + 1;
        keys_.push_back(k);
        ids_.push_back(fresh_id);
        fresh = true;
        return fresh_id;
      }
      if (keys_[s - 1] == k) {
        fresh = false;
        return ids_[s - 1];
      }
    }
  }

 private:
  void grow(std::size_t cap) {
    slots_.assign(cap, 0);
    mask_ = cap - 1;
    for (std::size_t j = 0; j < keys_.size(); ++j) {
      std::size_t i = hash_key(keys_[j]) & mask_;
      while (slots_[i] != 0) i = (i + 1) & mask_;
      slots_[i] = static_cast<std::uint32_t>(j) + 1;
    }
  }
  std::vector<std::uint32_t> slots_;
  std::vector<Key> keys_;
  std::vector<std::uint32_t> ids_;
  std::size_t mask_ = 0;
};

}  // namespace

BBox SuccinctBoundaryStore::representable(const BBox& b) {
  const float w = up_width(b.xmin, b.xmax), h = up_width(b.ymin, b.ymax);
  return {b.xmin, b.ymin, b.xmin + static_cast<double>(w), b.ymin + static_cast<double>(h)};
}

SuccinctBoundaryStore SuccinctBoundaryStore::build(const std::vector<BoundaryCell>& cells, const Options& opt) {
  if (opt.subgrid != 0 && opt.subgrid != 2 && opt.subgrid != FastBoundaryStore::kMaxSubgrid)
    throw std::invalid_argument("SuccinctBoundaryStore: subgrid phải là 0 (tắt), 2 hoặc 4");
  SuccinctBoundaryStore s;
  s.opt_ = opt;
  s.level_ = s2::resolve(opt.simd);
  s.scan_ = s2::ids_scan_fn(s.level_);
  const std::size_t n = cells.size();
  s.n_ = n;
  Memory& m = s.mem_;

  // ---- bảng cạnh dùng chung: phần tử 0 = lính canh; mỗi cạnh / breakpoint khác nhau một phần tử
  constexpr double kInf = std::numeric_limits<double>::infinity();
  std::vector<EdgeRec> table{EdgeRec{{kInf, 0.0, -kInf, 0.0}}};
  FlatEdgeMap ids(n * 2 + 16);
  auto id_of = [&](double x0, double y0, double x1, double y1, bool pseudo) -> std::uint32_t {
    const Key k{{std::bit_cast<std::uint64_t>(x0), std::bit_cast<std::uint64_t>(y0), std::bit_cast<std::uint64_t>(x1),
                 std::bit_cast<std::uint64_t>(y1)}};
    bool fresh = false;
    const std::uint32_t id = ids.find_or_insert(k, static_cast<std::uint32_t>(table.size()), fresh);
    if (fresh) {
      if (table.size() >= kIdx) throw std::length_error("SuccinctBoundaryStore: bảng cạnh vượt 2^31 phần tử");
      table.push_back(EdgeRec{{x0, y0, x1, y1}});
      ++(pseudo ? m.pseudo_entries : m.edge_entries);
    }
    return id;
  };
  auto edge_id = [&](const Edge& e) { return id_of(e.x0, e.y0, e.x1, e.y1, false); };
  auto bp_id = [&](double b) { return id_of(b, kPseudoY, kPseudoY, kPseudoY, true); };
  // Danh sách chỉ số của một tập: cạnh thật rồi breakpoint, đệm tới số chẵn bằng lính canh. Trả số khe (đã đệm).
  auto append = [&](const BBoxEdgeSet& set) -> std::uint32_t {
    const std::size_t o = s.slots_.size();
    for (const Edge& e : set.edges) s.slots_.push_back(edge_id(e));
    for (double b : set.breakpoints) s.slots_.push_back(bp_id(b));
    if ((s.slots_.size() - o) % 2 != 0) s.slots_.push_back(0);
    return static_cast<std::uint32_t>(s.slots_.size() - o);
  };

  s.recs_.allocate(n);
  s.center_.assign((n + 63) / 64, 0);
  std::vector<Many> many;
  const int G = opt.subgrid;
  for (std::size_t k = 0; k < n; ++k) {
    const BoundaryCell& c = cells[k];
    const BBoxEdgeSet& set = c.set;
    Rec& r = s.recs_[k];
    r.xmin = set.box.xmin;
    r.ymin = set.box.ymin;
    r.w = up_width(set.box.xmin, set.box.xmax);
    r.h = up_width(set.box.ymin, set.box.ymax);
    if (box_of(r).xmax != set.box.xmax || box_of(r).ymax != set.box.ymax)
      throw std::logic_error("SuccinctBoundaryStore: hộp ô chưa qua SuccinctBoundaryStore::representable");
    if (c.center_in) s.center_[k >> 6] |= std::uint64_t{1} << (k & 63);
    const std::uint32_t u0 = set.u0 ? kTop : 0U;
    const std::size_t n_real = set.edges.size(), n_bp = set.breakpoints.size(), total = n_real + n_bp;
    m.real_refs += n_real;
    m.pseudo_refs += n_bp;
    if (total <= 2) {
      std::uint32_t id[2] = {0, 0};
      std::size_t j = 0;
      for (const Edge& e : set.edges) id[j++] = edge_id(e);
      for (double b : set.breakpoints) id[j++] = bp_id(b);
      r.s0 = u0 | id[0];
      r.s1 = id[1];
      ++m.inline_cells;
      continue;
    }
    Many mm{};
    mm.m_in = c.m_in;
    mm.m_out = c.m_out;
    mm.inv_w = 8.0 / (set.box.xmax - set.box.xmin);
    mm.inv_h = 8.0 / (set.box.ymax - set.box.ymin);
    bool has_sub = false;
    if (G != 0 && total > opt.subgrid_min_edges) {
      std::vector<BBoxEdgeSet> subs;
      subs.reserve(static_cast<std::size_t>(G * G));
      std::size_t slots = 0;
      for (int V = 0; V < G; ++V)
        for (int U = 0; U < G; ++U) {
          subs.push_back(set.restrict(subgrid_box(set.box, G, U, V)));
          const std::size_t t = subs.back().edges.size() + subs.back().breakpoints.size();
          slots += t + (t % 2);
        }
      if (slots <= std::numeric_limits<std::uint16_t>::max()) {  // thư mục u16 không đủ: ô này giữ danh sách đầy đủ
        SubDir d{};
        d.base = static_cast<std::uint32_t>(s.slots_.size());
        std::uint32_t o = 0;
        for (int j = 0; j < G * G; ++j) {
          d.off[j] = static_cast<std::uint16_t>(o);
          if (subs[static_cast<std::size_t>(j)].u0) d.par = static_cast<std::uint16_t>(d.par | (1U << j));
          o += append(subs[static_cast<std::size_t>(j)]);
        }
        d.off[G * G] = static_cast<std::uint16_t>(o);
        mm.off = static_cast<std::uint32_t>(s.subs_.size());
        mm.sub_g = static_cast<std::uint32_t>(G) & 0xFU;
        s.subs_.push_back(d);
        has_sub = true;
        ++m.sub_cells;
      }
    }
    if (!has_sub) {  // danh sách ngắn nằm ngay trong bản ghi phụ, dài thì ở slots
      const std::size_t o = s.slots_.size();
      const std::uint32_t cnt = append(set);
      if (cnt >= (1U << 28)) throw std::length_error("SuccinctBoundaryStore: danh sách khe của một ô quá dài");
      mm.n = cnt & 0x0FFFFFFFU;
      if (cnt <= kManyInline) {
        for (std::uint32_t j = 0; j < cnt; ++j) mm.ids[j] = s.slots_[o + j];
        s.slots_.resize(o);
        ++m.many_inline;
      } else {
        mm.off = static_cast<std::uint32_t>(o);
      }
    }
    if (many.size() >= kIdx) throw std::length_error("SuccinctBoundaryStore: quá nhiều ô nhiều khe");
    r.s0 = u0 | static_cast<std::uint32_t>(many.size());
    r.s1 = kTop;
    many.push_back(mm);
    ++m.many_cells;
  }
  if (s.slots_.size() > kIdx) throw std::length_error("SuccinctBoundaryStore: quá nhiều khe chỉ số");
  s.slots_.shrink_to_fit();
  s.subs_.shrink_to_fit();

  s.edges_.allocate(table.size());
  for (std::size_t i = 0; i < table.size(); ++i) s.edges_[i] = table[i];
  s.many_.allocate(many.size());
  for (std::size_t i = 0; i < many.size(); ++i) s.many_[i] = many[i];

  m.cells = n;
  m.slot_count = s.slots_.size();
  m.recs = s.recs_.bytes();
  m.edges = s.edges_.bytes();
  m.slots = s.slots_.capacity() * sizeof(std::uint32_t);
  m.many = s.many_.bytes();
  m.subs = s.subs_.capacity() * sizeof(SubDir);
  m.center = s.center_.capacity() * sizeof(std::uint64_t);
  return s;
}

SuccinctBoundaryStore::Result SuccinctBoundaryStore::query(std::size_t k, Point p, QueryPath* path) const {
  auto set_path = [&](QueryPath q) {
    if (path) *path = q;
  };
  Scan sc;
  Step st = head(k, p, &sc);
  if (st == Step::NeedMany) {
    const Rec& r = recs_[k];
    const Many& mm = many_[r.s0 & kIdx];
    const int u = clamp7(static_cast<int>((p.x - r.xmin) * mm.inv_w)), v = clamp7(static_cast<int>((p.y - r.ymin) * mm.inv_h));
    const std::uint64_t bit = std::uint64_t{1} << (v * 8 + u);
    st = head_many(k, p, &sc);
    if (opt_.stage1 && ((mm.m_in | mm.m_out) & bit) != 0) {
      set_path(st == Step::In ? QueryPath::Stage1In : QueryPath::Stage1Out);
      return st == Step::In ? Result::In : Result::Out;
    }
  }
  switch (st) {
    case Step::BoxViolation: set_path(QueryPath::BoxViolation); return Result::BoxViolation;
    case Step::Out: set_path(QueryPath::Stage2); return Result::Out;
    case Step::In: set_path(QueryPath::Stage2); return Result::In;
    case Step::NeedPair: set_path(QueryPath::Stage2); return pair(sc, p) ? Result::In : Result::Out;
    case Step::NeedScan: set_path(QueryPath::Stage2); return scan(sc, p) ? Result::In : Result::Out;
    case Step::NeedMany: break;  // không xảy ra
  }
  return Result::BoxViolation;
}

bool SuccinctBoundaryStore::stage2(std::size_t k, Point p) const {
  const Rec& r = recs_[k];
  if ((r.s1 & kTop) == 0) return pair({r.s0 & kIdx, r.s1, nullptr, static_cast<std::uint8_t>(r.s0 >> 31), 0}, p);
  return scan(slice_of(k, p), p);
}

SuccinctBoundaryStore::Scan SuccinctBoundaryStore::slice_of(std::size_t k, Point p) const {
  const Rec& r = recs_[k];
  const Many& mm = many_[r.s0 & kIdx];
  if (mm.sub_g == 0) return list_of(r, mm);
  const int G = static_cast<int>(mm.sub_g), sh = G == 4 ? 1 : 2;
  const int u = clamp7(static_cast<int>((p.x - r.xmin) * mm.inv_w)), v = clamp7(static_cast<int>((p.y - r.ymin) * mm.inv_h));
  const int U = u >> sh, V = v >> sh, j = V * G + U;
  const BBox sb = subgrid_box(box_of(r), G, U, V);
  if (!sb.contains(p)) throw std::logic_error("SuccinctBoundaryStore: điểm nằm ngoài hộp con");
  const SubDir& d = subs_[mm.off];
  Scan sc;
  sc.b = static_cast<std::uint32_t>(d.off[j + 1] - d.off[j]);
  sc.ids = slots_.data() + d.base + d.off[j];
  sc.parity0 = static_cast<std::uint8_t>((d.par >> j) & 1U);
  return sc;
}

}  // namespace pip
