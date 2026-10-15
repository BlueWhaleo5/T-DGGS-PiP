// Bố cục Succinct (§21): bản ghi 32 byte trỏ vào bảng cạnh dùng chung. Từng ô phải mã hóa đúng BBoxEdgeSet (hộp, u0, cạnh, breakpoint,
// mặt nạ, lưới con) và trả lời giống BBoxEdgeSet::contains; toàn chỉ mục phải bằng ground truth và bằng bố cục Fast ở mọi đường truy vấn.
#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdio>
#include <random>
#include <set>
#include <vector>

#include "data_generator.hpp"
#include "pip/core/accelerated_pip.hpp"
#include "pip/dggs/tri_state_grid.hpp"
#include "pip/index/stage2_kernel.hpp"
#include "test_util.hpp"

using namespace pip;
using pip_test::scaled;
using SBS = SuccinctBoundaryStore;

namespace {

bool same_bits(double a, double b) { return std::bit_cast<std::uint64_t>(a) == std::bit_cast<std::uint64_t>(b); }

// Danh sách chỉ số `ids` (đã đệm) phải đúng là cạnh thật rồi breakpoint của `set`, đệm lính canh tới số chẵn.
void expect_list(const SBS& st, const std::uint32_t* ids, std::size_t n, const BBoxEdgeSet& set) {
  const std::size_t want = set.edges.size() + set.breakpoints.size();
  ASSERT_EQ(n, want + want % 2);
  for (std::size_t i = 0; i < set.edges.size(); ++i) {
    const double* e = st.edge(ids[i]).v;
    ASSERT_TRUE(same_bits(e[0], set.edges[i].x0) && same_bits(e[1], set.edges[i].y0) && same_bits(e[2], set.edges[i].x1) &&
                same_bits(e[3], set.edges[i].y1));
  }
  for (std::size_t j = 0; j < set.breakpoints.size(); ++j) {
    const double* e = st.edge(ids[set.edges.size() + j]).v;
    ASSERT_TRUE(same_bits(e[0], set.breakpoints[j]));
    ASSERT_EQ(e[1], SBS::kPseudoY);
    ASSERT_EQ(e[2], SBS::kPseudoY);
    ASSERT_EQ(e[3], SBS::kPseudoY);
  }
  if (want % 2 != 0) {
    ASSERT_EQ(ids[want], 0u);
  }
}

// Điểm thử trong hộp B: ngẫu nhiên, đúng trên biên các tiểu ô 8×8 (± 1 ulp, ± biên an toàn m), góc, đỉnh, hoành độ breakpoint, góc hộp.
std::vector<Point> probe_points(const BBoxEdgeSet& set, std::mt19937_64& rng) {
  const BBox& B = set.box;
  std::uniform_real_distribution<double> ux(B.xmin, B.xmax), uy(B.ymin, B.ymax);
  const double w = (B.xmax - B.xmin) / 8.0, h = (B.ymax - B.ymin) / 8.0;
  const double m = std::max(1e-9 * std::max(B.xmax - B.xmin, B.ymax - B.ymin), 1e-12);
  std::vector<Point> pts;
  for (int i = 0; i < 8; ++i) pts.push_back({ux(rng), uy(rng)});
  for (int t = 1; t < 8; ++t) {
    const double xb = B.xmin + t * w, yb = B.ymin + t * h;
    for (double x : {xb, std::nextafter(xb, -1e9), std::nextafter(xb, 1e9), xb - m, xb + m}) pts.push_back({x, uy(rng)});
    for (double y : {yb, std::nextafter(yb, -1e9), std::nextafter(yb, 1e9), yb - m, yb + m}) pts.push_back({ux(rng), y});
    pts.push_back({xb, yb});
  }
  for (std::size_t i = 0; i < std::min<std::size_t>(set.edges.size(), 6); ++i) {
    pts.push_back({set.edges[i].x0, set.edges[i].y0});
    pts.push_back({set.edges[i].x1, set.edges[i].y1});
    pts.push_back({0.5 * (set.edges[i].x0 + set.edges[i].x1), 0.5 * (set.edges[i].y0 + set.edges[i].y1)});
  }
  for (std::size_t i = 0; i < std::min<std::size_t>(set.breakpoints.size(), 4); ++i) pts.push_back({set.breakpoints[i], uy(rng)});
  for (Point c : {Point{B.xmin, B.ymin}, Point{B.xmax, B.ymax}, Point{B.xmin, B.ymax}, Point{B.xmax, B.ymin}}) pts.push_back(c);
  return pts;
}

std::vector<Point> make_points(const Polygon& poly, std::size_t n_uniform, std::size_t n_hard, std::uint64_t seed) {
  std::vector<Point> pts = gen::make_uniform_points(poly.bbox(), n_uniform, seed);
  const auto hard = gen::make_boundary_points(poly, n_hard, seed + 1);
  pts.insert(pts.end(), hard.begin(), hard.end());
  for (const auto& ring : poly.rings)
    for (std::size_t i = 0; i < ring.size(); i += std::max<std::size_t>(1, ring.size() / 50)) pts.push_back(ring[i]);
  return pts;
}

}  // namespace

// Hộp biểu diễn được: chứa hộp vào, nới ≤ 1 ulp float của bề rộng, cố định qua lần áp thứ hai, và xmin + w tái lập đúng xmax.
TEST(SuccinctStore, RepresentableBox) {
  std::mt19937_64 rng(3);
  std::uniform_real_distribution<double> ux(-180.0, 179.0), uy(-89.0, 88.0), ul(-12.0, 0.5);
  for (int i = 0; i < 200000; ++i) {
    const double x = ux(rng), y = uy(rng), wx = std::pow(10.0, ul(rng)), wy = std::pow(10.0, ul(rng));
    const BBox b{x, y, x + wx, y + wy};
    const BBox r = SBS::representable(b);
    ASSERT_EQ(r.xmin, b.xmin);
    ASSERT_EQ(r.ymin, b.ymin);
    ASSERT_GE(r.xmax, b.xmax);
    ASSERT_GE(r.ymax, b.ymax);
    const BBox rr = SBS::representable(r);
    ASSERT_TRUE(same_bits(rr.xmax, r.xmax) && same_bits(rr.ymax, r.ymax)) << "không cố định";
    const float fw = static_cast<float>(r.xmax - r.xmin);
    ASSERT_LE(r.xmax - b.xmax, 2.0 * (std::nextafter(fw, 1e30F) - fw) + 4.0 * std::numeric_limits<double>::epsilon() * std::fabs(b.xmax))
        << "nới quá 1 ulp float";
  }
}

// Cạnh giả (b, 1000, 1000, 1000) của breakpoint: chắc chắn (không bao giờ «không chắc») và đảo parity đúng khi b ≤ px, kể cả ở rìa
// miền tọa độ (lon ±180, lat ±90) — điều kiện để dùng chung một cạnh giả cho mọi ô.
TEST(SuccinctStore, PseudoEdgeSemantics) {
  std::mt19937_64 rng(4);
  std::uniform_real_distribution<double> ux(-180.0, 180.0), uy(-90.0, 90.0);
  const double edge_x[] = {-180.0, -179.99999999, -1e-300, 0.0, 1e-300, 45.0, 179.9999999999, 180.0};
  for (int i = 0; i < 400000; ++i) {
    const double b = i < 64 ? edge_x[i % 8] : ux(rng);
    double px = ux(rng), py = uy(rng);
    if (i % 5 == 0) px = b;
    if (i % 7 == 0) px = std::nextafter(b, i % 2 ? 1e9 : -1e9);
    if (i % 11 == 0) py = i % 2 ? 90.0 : -90.0;
    if (i % 13 == 0) px = i % 2 ? 180.0 : -180.0;
    if (!(px >= -180.0 && px <= 180.0)) continue;
    alignas(16) const double e[4] = {b, SBS::kPseudoY, SBS::kPseudoY, SBS::kPseudoY};
    const unsigned f = s2::edge_flags(e, px, py);
    ASSERT_EQ(f & 2U, 0u) << "cạnh giả không chắc chắn: b=" << b << " p=(" << px << "," << py << ")";
    ASSERT_EQ((f & 1U) != 0, b <= px) << "b=" << b << " px=" << px;
    bool parity = false;
    ASSERT_FALSE(s2::edge_filtered(e[0], e[1], e[2], e[3], px, py, &parity));
    ASSERT_EQ(parity, b <= px);
  }
}

// Từng ô: bản ghi, bảng cạnh, bản ghi phụ, lưới con đúng như BBoxEdgeSet; query / stage2 / đường pipeline (head → head_many → pair /
// scan) bằng BBoxEdgeSet::contains, với mọi lưới con và Stage 1. Bảng cạnh không có phần tử trùng.
TEST(SuccinctStore, PerCellMatchesReference) {
  const Polygon poly = gen::make_star_polygon(6000, 43, 105.8, 21.0, 0.25, 0.45, 2);
  const std::size_t stride = pip_test::quick_mode() ? 29 : 3;
  std::mt19937_64 rng(10);
  std::size_t checked = 0, many_seen = 0, sub_seen = 0, inline_seen = 0;
  for (int res : {7, 9}) {
    TriStateOptions opt;
    opt.retain_reference = true;
    TriStateIndex idx = TriStateIndex::build(poly, res, opt);
    const auto& ref = idx.boundary_cells();
    const std::pair<int, std::uint32_t> grids[] = {{0, 0}, {2, 2}, {4, 2}, {4, 64}};
    std::vector<s2::SimdLevel> levels{s2::SimdLevel::Scalar};
    if (s2::avx2_supported()) levels.push_back(s2::SimdLevel::Avx2);
    for (const auto& [G, min_edges] : grids)
      for (bool stage1 : {true, false})
        for (s2::SimdLevel lvl : levels) {
        SBS::Options so;
        so.subgrid = G;
        so.subgrid_min_edges = min_edges;
        so.stage1 = stage1;
        so.simd = lvl;
        idx.reflatten(so);
        ASSERT_EQ(idx.layout(), StoreLayout::Succinct);
        const SBS& st = idx.succinct_store();
        ASSERT_EQ(st.simd_level(), lvl);
        ASSERT_EQ(st.size(), ref.size());
        const auto mem = st.memory();
        {  // bảng cạnh: phần tử 0 là lính canh, không phần tử nào trùng
          std::set<std::array<std::uint64_t, 4>> seen;
          const std::size_t n_table = mem.edge_entries + mem.pseudo_entries + 1;
          ASSERT_EQ(st.edge(0).v[0], std::numeric_limits<double>::infinity());
          for (std::size_t i = 1; i < n_table; ++i) {
            const double* e = st.edge(static_cast<std::uint32_t>(i)).v;
            ASSERT_TRUE(seen.insert({std::bit_cast<std::uint64_t>(e[0]), std::bit_cast<std::uint64_t>(e[1]), std::bit_cast<std::uint64_t>(e[2]),
                                     std::bit_cast<std::uint64_t>(e[3])})
                            .second);
          }
          ASSERT_LE(mem.edge_entries, poly.num_vertices()) << "mỗi cạnh của đa giác lưu nhiều nhất một lần";
        }
        std::size_t n_inline = 0, n_many = 0, n_sub = 0, n_many_inline = 0;
        for (std::size_t k = 0; k < ref.size(); ++k) {
          const SBS::Rec& r = st.rec(k);
          const BBoxEdgeSet& set = ref[k].set;
          ASSERT_EQ(reinterpret_cast<std::uintptr_t>(&r) % 32, 0u);
          const BBox b = SBS::box_of(r);
          ASSERT_TRUE(same_bits(b.xmin, set.box.xmin) && same_bits(b.ymin, set.box.ymin) && same_bits(b.xmax, set.box.xmax) &&
                      same_bits(b.ymax, set.box.ymax));
          ASSERT_EQ(st.center_in(k), ref[k].center_in);
          ASSERT_EQ((r.s0 >> 31) != 0, set.u0);
          const std::size_t total = set.edges.size() + set.breakpoints.size();
          if (total <= 2) {
            ASSERT_EQ(r.s1 & SBS::kTop, 0u);
            const std::uint32_t ids[2] = {r.s0 & SBS::kIdx, r.s1};
            expect_list(st, ids, total + total % 2, set);  // khe thừa = lính canh 0
            if (total == 0) {
              ASSERT_TRUE(ids[0] == 0 && ids[1] == 0);
            }
            ++n_inline;
          } else {
            ASSERT_NE(r.s1 & SBS::kTop, 0u);
            const SBS::Many& mm = st.many(r.s0 & SBS::kIdx);
            ASSERT_EQ(mm.m_in, ref[k].m_in);
            ASSERT_EQ(mm.m_out, ref[k].m_out);
            const bool want_sub = G != 0 && total > min_edges;
            if (mm.sub_g != 0) {
              ASSERT_TRUE(want_sub);
              ASSERT_EQ(static_cast<int>(mm.sub_g), G);
              ASSERT_EQ(mm.n, 0u);
              const SBS::SubDir& d = st.sub(mm.off);
              for (int j = 0; j < G * G; ++j) {
                const BBoxEdgeSet ss = set.restrict(subgrid_box(set.box, G, j % G, j / G));
                ASSERT_EQ(((d.par >> j) & 1U) != 0, ss.u0);
                expect_list(st, st.slots() + d.base + d.off[j], static_cast<std::size_t>(d.off[j + 1] - d.off[j]), ss);
              }
              ++n_sub;
            } else {
              ASSERT_FALSE(want_sub) << "ô " << k << ": thiếu lưới con";
              const SBS::Scan l = st.list_of(r, mm);
              ASSERT_EQ(l.in_many != 0, mm.n <= SBS::kManyInline);  // danh sách ngắn nằm trong bản ghi phụ
              ASSERT_EQ(l.ids, l.in_many ? mm.ids : st.slots() + mm.off);
              expect_list(st, l.ids, mm.n, set);
              n_many_inline += l.in_many;
            }
            ++n_many;
          }
          if (k % stride != 0) continue;
          for (const Point& p : probe_points(set, rng)) {
            if (!set.box.contains(p)) continue;
            const bool want = set.contains(p);
            ASSERT_EQ(st.stage2(k, p), want) << "ô " << k << " (stage2)";
            QueryPath path;
            const auto res_q = st.query(k, p, &path);
            ASSERT_NE(res_q, BoundaryStore::Result::BoxViolation) << "ô " << k;
            ASSERT_EQ(res_q == BoundaryStore::Result::In, want) << "ô " << k << " G=" << G << " min=" << min_edges << " stage1=" << stage1
                                                                << " p=(" << p.x << "," << p.y << ")";
            SBS::Scan sc{};  // đường của pipeline
            SBS::Step s = st.head(k, p, &sc);
            if (s == SBS::Step::NeedMany) s = st.head_many(k, p, &sc);
            ASSERT_NE(s, SBS::Step::BoxViolation);
            const bool got = s == SBS::Step::NeedPair ? st.pair(sc, p) : (s == SBS::Step::NeedScan ? st.scan(sc, p) : s == SBS::Step::In);
            ASSERT_EQ(got, want) << "ô " << k << " (pipeline)";
            ++checked;
          }
        }
        ASSERT_EQ(mem.inline_cells, n_inline);
        ASSERT_EQ(mem.many_cells, n_many);
        ASSERT_EQ(mem.sub_cells, n_sub);
        ASSERT_EQ(mem.many_inline, n_many_inline);
        ASSERT_EQ(mem.recs, ((ref.size() * 32 + 63) / 64) * 64);
        inline_seen += n_inline;
        many_seen += n_many;
        sub_seen += n_sub;
      }
  }
  std::printf("[succinct-store] %zu phép so khớp == BBoxEdgeSet; ô nhúng / nhiều khe / có lưới con (cộng mọi cấu hình): %zu / %zu / %zu\n",
              checked, inline_seen, many_seen, sub_seen);
  EXPECT_GT(sub_seen, 0u);
  EXPECT_GT(many_seen, 0u);
}

// Toàn chỉ mục: Succinct bằng ground truth và bằng Fast ở mọi đường (lô Staged có / không lưới thô, Simple, có thống kê, encoder libh3, cell
// id cho sẵn, đa luồng, một điểm), trên đa giác thưa / dày / fractal có lỗ / gần cực, ở cả hai chế độ đường chính xác; bộ nhớ nhỏ hơn Fast.
TEST(SuccinctIndex, MatchesGroundTruthAndFast) {
  struct Restore {
    ~Restore() { s2::set_exact_fallback(s2::ExactFallback::Adaptive); }
  } restore;
  struct Case {
    const char* name;
    Polygon poly;
    int res;
  };
  const std::vector<Case> cases = {
      {"thưa", gen::make_star_polygon(400, 29, 105.8, 21.0, 0.2, 0.4, 2), 10},
      {"dày", gen::make_star_polygon(static_cast<std::size_t>(scaled(6000)), 77, 105.8, 21.0, 0.3, 0.45, 2), 7},
      {"fractal", gen::make_fractal_polygon(static_cast<std::size_t>(scaled(20000)), 21, 105.85, 21.03, 0.05, 0.12, 2, 200), 10},
      {"gần cực", gen::make_star_polygon(500, 5, 30.0, 80.0, 3.0, 0.3, 1), 6},
  };
  for (const Case& c : cases) {
    const std::vector<Point> pts = make_points(c.poly, static_cast<std::size_t>(scaled(20000)), static_cast<std::size_t>(scaled(30000)), 61);
    const std::size_t n = pts.size();
    std::vector<double> lon(n), lat(n);
    for (std::size_t i = 0; i < n; ++i) {
      lon[i] = pts[i].x;
      lat[i] = pts[i].y;
    }
    std::vector<std::uint8_t> truth(n);
    const AcceleratedPip exact(c.poly);
    for (std::size_t i = 0; i < n; ++i) truth[i] = exact.contains(pts[i]) ? 1 : 0;
    TriStateOptions of, os;
    of.layout = StoreLayout::Fast;
    os.layout = StoreLayout::Succinct;
    const TriStateIndex fast = TriStateIndex::build(c.poly, c.res, of);
    TriStateIndex succ = TriStateIndex::build(c.poly, c.res, os);
    ASSERT_EQ(succ.stats().n_boundary, fast.stats().n_boundary);
    std::vector<CellId> cells(n);
    succ.encoder().encode(lon.data(), lat.data(), n, cells.data());
    std::size_t runs = 0;
    for (s2::ExactFallback mode : {s2::ExactFallback::Adaptive, s2::ExactFallback::Expansion}) {
      s2::set_exact_fallback(mode);
      auto check = [&](const std::vector<std::uint8_t>& out, const char* what) {
        std::size_t bad = 0;
        for (std::size_t i = 0; i < n; ++i) bad += out[i] != truth[i];
        ASSERT_EQ(bad, 0u) << c.name << ": " << what;
        ++runs;
      };
      std::vector<std::uint8_t> out(n, 7);
      for (BatchMode bm : {BatchMode::Staged, BatchMode::Simple}) {
        succ.set_batch_mode(bm);
        for (bool coarse : {true, false}) {
          succ.set_coarse(coarse);
          succ.contains_batch(lon.data(), lat.data(), n, out.data());
          check(out, coarse ? "lô" : "lô, không lưới thô");
        }
        std::vector<QueryPath> paths(n, QueryPath::Miss);
        succ.contains_batch(lon.data(), lat.data(), n, out.data(), paths.data());
        check(out, "lô có thống kê");
        ASSERT_EQ(std::count(paths.begin(), paths.end(), QueryPath::BoxViolation), 0) << c.name;
        succ.contains_batch(lon.data(), lat.data(), n, out.data(), nullptr, false);
        check(out, "lô, encoder libh3");
        succ.contains_batch_cells(lon.data(), lat.data(), cells.data(), n, out.data());
        check(out, "cell id cho sẵn");
      }
      succ.set_batch_mode(BatchMode::Staged);
      succ.set_coarse(true);
      succ.contains_batch_mt(lon.data(), lat.data(), n, out.data(), 3, 4096);
      check(out, "đa luồng");
      for (std::size_t i = 0; i < n; i += 7) ASSERT_EQ(succ.contains(pts[i]) ? 1 : 0, truth[i]) << c.name << ": một điểm " << i;
    }
    const auto ms = succ.memory_report(), mf = fast.memory_report();
    std::printf("[succinct-index] %-8s res %2d: %zu lượt × %zu điểm bằng ground truth; bộ nhớ Succinct %.2f MB, Fast %.2f MB (×%.2f)\n", c.name,
                c.res, runs, n, ms.total() / 1e6, mf.total() / 1e6, static_cast<double>(mf.total()) / static_cast<double>(ms.total()));
    EXPECT_LT(ms.total(), mf.total()) << c.name;
  }
}
