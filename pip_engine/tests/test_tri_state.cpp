#include <gtest/gtest.h>

#include <h3api.h>

#include <cmath>
#include <limits>
#include <random>

#include "data_generator.hpp"
#include "pip/core/accelerated_pip.hpp"
#include "pip/engine/juhasz_baseline.hpp"

using namespace pip;

namespace {
constexpr double kDeg2Rad = 3.14159265358979323846 / 180.0;

CellId cell_of(Point p, int res) {
  LatLng ll{p.y * kDeg2Rad, p.x * kDeg2Rad};
  H3Index c = 0;
  latLngToCell(&ll, res, &c);
  return c;
}

// So Tri-State với ground truth brute force trên điểm đều + điểm bám biên.
void expect_exact(const Polygon& poly, int res, std::size_t n_uniform, std::size_t n_hard, std::uint64_t seed) {
  const TriStateIndex idx = TriStateIndex::build(poly, res);
  std::size_t viol = 0, mismatches = 0, stage1 = 0, bound = 0;
  auto check = [&](const std::vector<Point>& pts) {
    for (const Point& p : pts) {
      QueryPath path;
      const bool got = idx.contains(p, &path);
      if (path == QueryPath::BoxViolation) ++viol;
      if (path == QueryPath::Stage1In || path == QueryPath::Stage1Out) ++stage1;
      if (path == QueryPath::Stage1In || path == QueryPath::Stage1Out || path == QueryPath::Stage2) ++bound;
      if (got != point_in_polygon_exact(poly, p)) {
        if (mismatches++ < 5) ADD_FAILURE() << "p=(" << p.x << "," << p.y << ") res=" << res << " path=" << static_cast<int>(path);
      }
    }
  };
  check(gen::make_uniform_points(poly.bbox(), n_uniform, seed));
  check(gen::make_boundary_points(poly, n_hard, seed + 1));
  EXPECT_EQ(mismatches, 0u);
  EXPECT_EQ(viol, 0u);
  std::printf("[tri] res=%d Cin=%zu Cbound=%zu Fallback=%zu | Stage1 resolves %.1f%% of boundary-cell queries\n", res,
              idx.stats().n_interior, idx.stats().n_boundary, idx.stats().n_fallback,
              bound ? 100.0 * static_cast<double>(stage1) / static_cast<double>(bound) : 0.0);
}
}  // namespace

TEST(TriState, ExactOnStarPolygonWithHoles) {
  const Polygon poly = gen::make_star_polygon(1500, 11, 105.8, 21.0, 0.25, 0.35, 3);
  for (int res : {6, 7, 8, 9}) expect_exact(poly, res, 60000, 40000, 100 + res);
}

TEST(TriState, ExactAtHighResolution) {
  const Polygon poly = gen::make_star_polygon(400, 5, 2.35, 48.85, 0.02, 0.3, 2);
  expect_exact(poly, 11, 30000, 30000, 7);
}

TEST(TriState, EveryEdgeSampleLandsInBoundaryCell) {
  // Thuộc tính cốt lõi của rasterization bảo toàn: mẫu dày dọc mọi cạnh phải rơi vào ô Boundary/Fallback.
  const Polygon poly = gen::make_star_polygon(800, 3, 10.0, 50.0, 0.2, 0.4, 2);
  for (int res : {6, 8, 9}) {
    const TriStateIndex idx = TriStateIndex::build(poly, res);
    std::size_t bad = 0, total = 0;
    for_each_edge(poly, [&](const Edge& e) {
      for (int i = 0; i <= 64; ++i) {
        const double t = i / 64.0;
        const Point s{e.x0 + t * (e.x1 - e.x0), e.y0 + t * (e.y1 - e.y0)};
        const CellState st = idx.state_of(cell_of(s, res));
        ++total;
        if (st != CellState::Boundary && st != CellState::Fallback) ++bad;
      }
    });
    EXPECT_EQ(bad, 0u) << "res=" << res << " total=" << total;
  }
}

TEST(TriState, InteriorCellsAreInside) {
  const Polygon poly = gen::make_star_polygon(600, 9, 0.0, 0.0, 0.3, 0.3, 2);
  const TriStateIndex idx = TriStateIndex::build(poly, 8);
  AcceleratedPip pip(poly);
  std::size_t checked = 0, bad = 0;
  idx.for_each_interior_cell([&](CellId c) {
    LatLng ll;
    cellToLatLng(c, &ll);
    ++checked;
    if (!pip.contains({ll.lng / kDeg2Rad, ll.lat / kDeg2Rad})) ++bad;
  });
  EXPECT_GT(checked, 100u);
  EXPECT_EQ(bad, 0u);
}

TEST(TriState, AntimeridianCellsFallBackAndStayExact) {
  // Hình chữ nhật sát kinh tuyến 180: các ô cắt antimeridian phải đi đường Fallback nhưng vẫn đúng.
  Polygon poly{{{{179.4, -0.6}, {180.0, -0.6}, {180.0, 0.6}, {179.4, 0.6}}}};
  const TriStateIndex idx = TriStateIndex::build(poly, 6);
  EXPECT_GT(idx.stats().n_fallback, 0u);
  std::size_t mism = 0;
  for (const Point& p : gen::make_uniform_points({179.3, -0.7, 180.0, 0.7}, 40000, 21))
    if (idx.contains(p) != point_in_polygon_exact(poly, p)) ++mism;
  EXPECT_EQ(mism, 0u);
}

TEST(TriState, JuhaszBaselineHasBoundaryErrorsTriStateDoesNot) {
  const Polygon poly = gen::make_star_polygon(1500, 11, 105.8, 21.0, 0.25, 0.35, 3);
  const int res = 8;
  const TriStateIndex idx = TriStateIndex::build(poly, res);
  const JuhaszBaseline juh(idx, res);
  const auto pts = gen::make_uniform_points(poly.bbox(), 200000, 77);
  std::size_t tri_err = 0, juh_err = 0;
  for (const Point& p : pts) {
    const bool truth = point_in_polygon_exact(poly, p);
    tri_err += (idx.contains(p) != truth);
    juh_err += (juh.contains(p) != truth);
  }
  std::printf("[juhasz] errors=%zu / %zu points (%.3f%%), tri-state errors=%zu\n", juh_err, pts.size(),
              100.0 * static_cast<double>(juh_err) / static_cast<double>(pts.size()), tri_err);
  EXPECT_EQ(tri_err, 0u);
  EXPECT_GT(juh_err, 0u);
}

TEST(TriState, BatchApiMatchesGroundTruthWithBothEncoders) {
  const Polygon poly = gen::make_star_polygon(1200, 21, 105.8, 21.0, 0.25, 0.35, 3);
  for (int res : {7, 9}) {
    const TriStateIndex idx = TriStateIndex::build(poly, res);
    const JuhaszBaseline juh(idx, res);
    auto uniform = gen::make_uniform_points(poly.bbox(), 50000, 3);
    auto hard = gen::make_boundary_points(poly, 50000, 4);
    uniform.insert(uniform.end(), hard.begin(), hard.end());
    std::vector<std::uint8_t> a(uniform.size()), b(uniform.size()), j1(uniform.size()), j2(uniform.size());
    EncodeStats st;
    idx.contains_batch(uniform.data(), uniform.size(), a.data(), nullptr, true, &st);
    idx.contains_batch(uniform.data(), uniform.size(), b.data(), nullptr, false);
    std::vector<double> lon(uniform.size()), lat(uniform.size());
    for (std::size_t i = 0; i < uniform.size(); ++i) { lon[i] = uniform[i].x; lat[i] = uniform[i].y; }
    juh.contains_batch(lon.data(), lat.data(), lon.size(), j1.data(), true);
    juh.contains_batch(lon.data(), lat.data(), lon.size(), j2.data(), false);
    std::size_t bad_truth = 0, bad_enc = 0, bad_juh = 0;
    for (std::size_t i = 0; i < uniform.size(); ++i) {
      bad_truth += (a[i] != static_cast<std::uint8_t>(point_in_polygon_exact(poly, uniform[i])));
      bad_enc += (a[i] != b[i]);
      bad_juh += (j1[i] != j2[i]) + (j1[i] != static_cast<std::uint8_t>(juh.contains(uniform[i])));
    }
    EXPECT_EQ(bad_truth, 0u) << "res " << res;
    EXPECT_EQ(bad_enc, 0u) << "res " << res;
    EXPECT_EQ(bad_juh, 0u) << "res " << res;
    EXPECT_EQ(st.n, uniform.size());
  }
}

// §27 (2A): bộ lọc hộp bao của truy vấn lô không đổi đáp án ở mọi đường (lon/lat thô có / không lưới thô, cell id cho sẵn, đa luồng) với dãy
// điểm đổi qua lại thưa (Fibonacci toàn cầu: bộ lọc nén khúc) ↔ dày (đều trong hộp bao: bộ lọc tự tắt rồi bật lại), có NaN / ngoài miền / điểm
// đúng trên cạnh hộp bao, và số điểm không chia hết cho khúc.
TEST(TriState, BBoxFilterKeepsAnswersOnSparseAndDensePoints) {
  const Polygon poly = gen::make_star_polygon(1200, 21, 105.8, 21.0, 0.25, 0.35, 3);
  const BBox bb = poly.bbox();
  std::vector<double> lon, lat;
  auto add_fib = [&](std::size_t n) {
    std::vector<double> x(n), y(n);
    gen::fill_fibonacci_soa(n, x.data(), y.data());
    lon.insert(lon.end(), x.begin(), x.end());
    lat.insert(lat.end(), y.begin(), y.end());
  };
  auto add_pts = [&](const std::vector<Point>& v) {
    for (const Point& q : v) {
      lon.push_back(q.x);
      lat.push_back(q.y);
    }
  };
  add_fib(150001);
  add_pts(gen::make_uniform_points(bb, 120000, 5));  // dày: ≥ 75% trong hộp bao
  add_pts(gen::make_boundary_points(poly, 30000, 6));
  add_fib(90007);
  const double nan = std::numeric_limits<double>::quiet_NaN();
  add_pts({{nan, 21.0}, {105.8, nan}, {200.0, 21.0}, {105.8, 95.0}, {bb.xmin, 21.0}, {bb.xmax, 21.0}, {105.8, bb.ymin}, {105.8, bb.ymax},
           {bb.xmin, bb.ymin}, {bb.xmax, bb.ymax}});
  const std::size_t n = lon.size();
  for (int res : {6, 9}) {
    TriStateIndex idx = TriStateIndex::build(poly, res);
    ASSERT_TRUE(idx.bbox_filter_enabled());
    std::vector<CellId> cells(n);
    idx.encoder().encode(lon.data(), lat.data(), n, cells.data());
    std::vector<std::uint8_t> truth(n);
    for (std::size_t i = 0; i < n; ++i) truth[i] = idx.exact().contains({lon[i], lat[i]}) ? 1 : 0;
    for (bool coarse : {true, false}) {
      idx.set_coarse(coarse);
      for (bool filter : {true, false}) {
        idx.set_bbox_filter(filter);
        std::vector<std::uint8_t> a(n, 7), b(n, 7), c(n, 7);
        idx.contains_batch(lon.data(), lat.data(), n, a.data());
        idx.contains_batch_cells(lon.data(), lat.data(), cells.data(), n, b.data());
        idx.contains_batch_mt(lon.data(), lat.data(), n, c.data(), 4, 4096);
        EXPECT_EQ(a, truth) << "res " << res << " coarse " << coarse << " filter " << filter;
        EXPECT_EQ(b, truth) << "res " << res << " coarse " << coarse << " filter " << filter << " (cell id cho sẵn)";
        EXPECT_EQ(c, truth) << "res " << res << " coarse " << coarse << " filter " << filter << " (đa luồng)";
      }
    }
  }
  TriStateOptions off;
  off.bbox_filter = false;
  EXPECT_FALSE(TriStateIndex::build(poly, 6, off).bbox_filter_enabled());
}

// §27 (2B): bộ dựng bỏ mặt nạ Stage 1 mà bố cục đích không đọc. Chỉ mục dựng thường phải trả lời giống hệt chỉ mục dựng kèm bản tham chiếu
// (mặt nạ đầy đủ) ở cả ba bố cục, và giống ground truth.
TEST(TriState, SkippedStage1MasksDoNotChangeAnswers) {
  const Polygon poly = gen::make_star_polygon(1500, 11, 105.8, 21.0, 0.25, 0.35, 3);
  auto pts = gen::make_uniform_points(poly.bbox(), 40000, 8);
  const auto hard = gen::make_boundary_points(poly, 40000, 9);
  pts.insert(pts.end(), hard.begin(), hard.end());
  for (StoreLayout layout : {StoreLayout::Succinct, StoreLayout::Fast, StoreLayout::Compact}) {
    TriStateOptions o;
    o.layout = layout;
    const TriStateIndex lean = TriStateIndex::build(poly, 8, o);
    o.retain_reference = true;
    const TriStateIndex full = TriStateIndex::build(poly, 8, o);
    std::vector<std::uint8_t> a(pts.size()), b(pts.size());
    std::vector<QueryPath> pa(pts.size()), pb(pts.size());
    lean.contains_batch(pts.data(), pts.size(), a.data(), pa.data());
    full.contains_batch(pts.data(), pts.size(), b.data(), pb.data());
    std::size_t bad = 0;
    for (std::size_t i = 0; i < pts.size(); ++i) bad += a[i] != static_cast<std::uint8_t>(point_in_polygon_exact(poly, pts[i]));
    EXPECT_EQ(a, b) << "layout " << static_cast<int>(layout);
    EXPECT_EQ(pa, pb) << "layout " << static_cast<int>(layout) << ": đường đi (kể cả Stage 1) phải giống hệt";
    EXPECT_EQ(bad, 0U) << "layout " << static_cast<int>(layout);
    EXPECT_EQ(lean.memory_report().total(), full.memory_report().total());
  }
}

// §15: tập phủ của Juhász lấy từ polygonToCells (libh3) phải TRÙNG tập Cin + ô biên có tâm trong đa giác của Tri-State (cùng quy tắc
// tâm ô), kể cả với lỗ và nhiều phần; join với cell id mã hóa sẵn (pre-indexed) phải cho đúng kết quả của đường mã hóa + join.
TEST(TriState, JuhaszH3CoverEqualsCenterInSetAndPreIndexedJoinAgrees) {
  Polygon poly = gen::make_star_polygon(1500, 11, 105.8, 21.0, 0.25, 0.35, 3);
  const Polygon island = gen::make_star_polygon(300, 12, 106.4, 21.4, 0.08, 0.3);
  poly.rings.insert(poly.rings.end(), island.rings.begin(), island.rings.end());
  for (int res : {7, 8}) {
    const TriStateIndex idx = TriStateIndex::build(poly, res);
    const std::vector<CellId> cover = JuhaszBaseline::h3_cover(poly, res);
    CellHash center_in(cover.size() + 16);
    idx.for_each_interior_cell([&](CellId c) { center_in.insert(c, 1); });
    idx.for_each_boundary_cell([&](CellId c, std::size_t k) {
      if (idx.boundary_center_in(k)) center_in.insert(c, 1);
    });
    std::size_t only_h3 = 0;
    for (CellId c : cover) only_h3 += !center_in.contains(c);
    EXPECT_EQ(cover.size(), center_in.size()) << "res " << res;
    EXPECT_EQ(only_h3, 0u) << "res " << res;

    const JuhaszBaseline from_idx(idx, res), from_h3(res, cover);
    auto pts = gen::make_uniform_points(poly.bbox(), 60000, 5);
    const auto hard = gen::make_boundary_points(poly, 20000, 6);
    pts.insert(pts.end(), hard.begin(), hard.end());
    std::vector<double> lon(pts.size()), lat(pts.size());
    std::vector<CellId> cells(pts.size());
    for (std::size_t i = 0; i < pts.size(); ++i) {
      lon[i] = pts[i].x;
      lat[i] = pts[i].y;
      cells[i] = cell_of(pts[i], res);
    }
    std::vector<std::uint8_t> a(pts.size()), b(pts.size()), c(pts.size()), t(pts.size()), u(pts.size());
    from_idx.contains_batch(lon.data(), lat.data(), pts.size(), a.data());
    from_h3.contains_batch(lon.data(), lat.data(), pts.size(), b.data());
    from_h3.contains_batch_cells(cells.data(), pts.size(), c.data());
    idx.contains_batch(lon.data(), lat.data(), pts.size(), t.data());
    idx.contains_batch_cells(lon.data(), lat.data(), cells.data(), pts.size(), u.data());
    std::size_t bad_juh = 0, bad_tri = 0;
    for (std::size_t i = 0; i < pts.size(); ++i) {
      bad_juh += (a[i] != b[i]) + (b[i] != c[i]);
      bad_tri += (t[i] != u[i]) + (t[i] != static_cast<std::uint8_t>(point_in_polygon_exact(poly, pts[i])));
    }
    EXPECT_EQ(bad_juh, 0u) << "res " << res;
    EXPECT_EQ(bad_tri, 0u) << "res " << res;
  }
}

// §22: CellSet (chỉ khóa, tra theo lô có prefetch) trả lời giống hệt CellHash, kể cả khóa 0 (= mã hóa lỗi ⇒ không thuộc tập) và khi
// bảng phải rehash nhiều lần; lô dài hơn một khối nội bộ và lô lẻ.
TEST(CellSet, MatchesCellHashIncludingZeroKeyAndBatches) {
  std::mt19937_64 rng(5);
  CellHash ref(16);
  CellSet set(16);
  std::vector<CellId> keys;
  for (int i = 0; i < 50000; ++i) {
    const CellId k = rng() | 1;  // khóa khác 0
    keys.push_back(k);
    EXPECT_EQ(set.insert(k), ref.insert(k, 1));
  }
  for (int i = 0; i < 1000; ++i) EXPECT_FALSE(set.insert(keys[static_cast<std::size_t>(i) * 37]));  // khóa trùng
  EXPECT_EQ(set.size(), ref.size());
  EXPECT_LT(set.bytes(), ref.bytes());
  std::vector<CellId> q;
  for (int i = 0; i < 70001; ++i) q.push_back(i % 3 == 0 ? keys[static_cast<std::size_t>(rng() % keys.size())] : (i % 97 == 0 ? CellId{0} : rng()));
  std::vector<std::uint8_t> out(q.size());
  set.contains_batch(q.data(), q.size(), out.data());
  std::size_t bad = 0, hits = 0;
  for (std::size_t i = 0; i < q.size(); ++i) {
    const bool want = q[i] != 0 && ref.contains(q[i]);
    bad += (out[i] != want) + (set.contains(q[i]) != want);
    hits += want;
  }
  EXPECT_EQ(bad, 0u);
  EXPECT_GT(hits, q.size() / 4);
  EXPECT_FALSE(set.contains(0));
}

// §22: baseline Juhász với bảng tối ưu (JuhaszTable::Tuned) cho kết quả giống hệt bảng của bài ở mọi đường (một điểm, lô với hai
// encoder, lô cell id có cả ô 0), từ cả hai cách dựng (tập ô của TriStateIndex và phủ libh3), và nhỏ hơn.
TEST(TriState, JuhaszTunedTableMatchesPaperTable) {
  const Polygon poly = gen::make_star_polygon(1500, 11, 105.8, 21.0, 0.25, 0.35, 3);
  for (int res : {7, 9}) {
    const TriStateIndex idx = TriStateIndex::build(poly, res);
    const std::vector<CellId> cover = JuhaszBaseline::h3_cover(poly, res);
    const JuhaszBaseline paper(idx, res), tuned(idx, res, JuhaszTable::Tuned), tuned_h3(res, cover, JuhaszTable::Tuned);
    EXPECT_EQ(tuned.num_cells(), paper.num_cells());
    EXPECT_EQ(tuned_h3.num_cells(), paper.num_cells());
    EXPECT_LT(tuned.bytes(), paper.bytes());
    auto pts = gen::make_uniform_points(poly.bbox(), 60000, 8);
    const auto hard = gen::make_boundary_points(poly, 30000, 9);
    pts.insert(pts.end(), hard.begin(), hard.end());
    std::vector<double> lon(pts.size()), lat(pts.size());
    std::vector<CellId> cells(pts.size());
    for (std::size_t i = 0; i < pts.size(); ++i) {
      lon[i] = pts[i].x;
      lat[i] = pts[i].y;
      cells[i] = i % 50 == 0 ? CellId{0} : cell_of(pts[i], res);
    }
    const std::size_t n = pts.size();
    std::vector<std::uint8_t> p1(n), p2(n), p3(n), t1(n), t2(n), t3(n), h1(n);
    paper.contains_batch(lon.data(), lat.data(), n, p1.data(), true);
    paper.contains_batch(lon.data(), lat.data(), n, p2.data(), false);
    paper.contains_batch_cells(cells.data(), n, p3.data());
    tuned.contains_batch(lon.data(), lat.data(), n, t1.data(), true);
    tuned.contains_batch(lon.data(), lat.data(), n, t2.data(), false);
    tuned.contains_batch_cells(cells.data(), n, t3.data());
    tuned_h3.contains_batch(lon.data(), lat.data(), n, h1.data());
    std::size_t bad = 0;
    for (std::size_t i = 0; i < n; ++i)
      bad += (p1[i] != t1[i]) + (p2[i] != t2[i]) + (p3[i] != t3[i]) + (p1[i] != h1[i]) +
             (i % 7 == 0 && static_cast<std::uint8_t>(tuned.contains(pts[i])) != p2[i]);
    EXPECT_EQ(bad, 0u) << "res " << res;
  }
}

// §22: khối lượng «điểm đều trong đa giác»: mọi điểm nằm trong (vị từ exact), đủ n, tất định, và đều theo diện tích (tỉ lệ điểm rơi vào
// nửa trái hộp bao khớp tỉ lệ diện tích ước lượng bằng điểm đều trong hộp).
TEST(DataGenerator, UniformInsidePointsAreInsideDeterministicAndUniform) {
  const Polygon poly = gen::make_star_polygon(900, 41, 10.0, 45.0, 0.4, 0.4, 2);
  const AcceleratedPip exact(poly);
  auto keep = [&](const double* x, const double* y, std::size_t m, std::uint8_t* k) {
    for (std::size_t i = 0; i < m; ++i) k[i] = exact.contains({x[i], y[i]});
  };
  constexpr std::size_t n = 300000;
  std::vector<double> lon(n), lat(n), lon2(n), lat2(n);
  gen::fill_uniform_inside_soa(poly.bbox(), n, 105, keep, lon.data(), lat.data());
  gen::fill_uniform_inside_soa(poly.bbox(), n, 105, keep, lon2.data(), lat2.data());
  const BBox b = poly.bbox();
  const double xmid = 0.5 * (b.xmin + b.xmax);
  std::size_t out = 0, diff = 0, left = 0;
  for (std::size_t i = 0; i < n; ++i) {
    out += !exact.contains({lon[i], lat[i]});
    diff += lon[i] != lon2[i] || lat[i] != lat2[i];
    left += lon[i] < xmid;
  }
  EXPECT_EQ(out, 0u);
  EXPECT_EQ(diff, 0u);
  std::size_t in_all = 0, in_left = 0;
  for (const Point& p : gen::make_uniform_points(b, 400000, 3))
    if (exact.contains(p)) {
      ++in_all;
      in_left += p.x < xmid;
    }
  EXPECT_NEAR(static_cast<double>(left) / n, static_cast<double>(in_left) / static_cast<double>(in_all), 0.01);
}

TEST(DataGenerator, FibonacciLatticeIsGlobalAndEqualArea) {
  constexpr std::size_t n = 100000;
  std::vector<double> lon(n), lat(n);
  gen::fill_fibonacci_soa(n, lon.data(), lat.data());
  std::size_t north = 0, tropics = 0, bad = 0;
  for (std::size_t i = 0; i < n; ++i) {
    bad += !(lon[i] >= -180.0 && lon[i] < 180.0 && lat[i] > -90.0 && lat[i] < 90.0);
    north += lat[i] > 0.0;
    tropics += std::fabs(lat[i]) < 30.0;  // diện tích dải |vĩ độ| < 30° = sin(30°) = một nửa mặt cầu
  }
  EXPECT_EQ(bad, 0u);
  EXPECT_EQ(north, n / 2);
  EXPECT_NEAR(static_cast<double>(tropics) / n, 0.5, 1e-3);
}

TEST(DataGenerator, UrbanPointsAreDeterministicClustersAroundInteriorCenters) {
  const Polygon poly = gen::make_star_polygon(800, 31, -0.12, 51.5, 0.3, 0.3);
  const AcceleratedPip exact(poly);
  auto inside = [&](Point p) { return exact.contains(p); };
  const auto a = gen::make_urban_points(poly, 50000, 7, inside);
  const auto b = gen::make_urban_points(poly, 50000, 7, inside);
  ASSERT_EQ(a.size(), 50000u);
  std::size_t in = 0, same = 0;
  for (std::size_t i = 0; i < a.size(); ++i) {
    in += exact.contains(a[i]);
    same += a[i].x == b[i].x && a[i].y == b[i].y;
  }
  EXPECT_EQ(same, a.size());
  EXPECT_GT(in, a.size() / 2);   // tâm cụm nằm trong đa giác
  EXPECT_LT(in, a.size());       // cụm «rộng» tràn qua biên
}
