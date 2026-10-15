// Lưới thô (§17), phần chỉ mục:
//   CoarseRaster : raster dựng từ bảng khối == tính vét cạn từ chính bảng khối (đường suy dẫn độc lập: (mặt, I, J) -> ô res-2 -> con giữa).
//   CoarseQuery  : truy vấn qua lưới thô == truy vấn phẳng == exact, trên điểm đều, sát biên (lệch 1e-9..1e-2°), xa, qua biên mặt, ở cực / antimeridian.
//   CoarseEncoder: encode_coarse cho đúng cell id của điểm chưa giải quyết và đúng trạng thái của điểm đã giải quyết.
#include <gtest/gtest.h>

#include <h3api.h>

#include <cmath>
#include <cstdio>
#include <random>
#include <unordered_map>
#include <vector>

#include "coarse_util.hpp"
#include "data_generator.hpp"
#include "pip/dggs/h3_coarse_kernel.hpp"
#include "pip/dggs/h3_encoder.hpp"
#include "pip/dggs/h3_encoder_testing.hpp"
#include "pip/dggs/tri_state_grid.hpp"
#include "test_util.hpp"

using namespace pip;
using namespace coarse_test;

namespace {

// Ô thô (mặt, I, J) có thể đối chiếu được không: tâm ô (libh3) -> front end thô -> phải quay lại đúng ô đó và có cờ tra được.
bool probe_cell(const H3VecEncoder& enc, int res, int face, int I, int J) {
  const H3Index cb = enc::cell_from_face_ij(res - 2, face, I, J);
  if (cb == 0) return false;
  LatLng ll;
  if (cellToLatLng(cb, &ll) != E_SUCCESS) return false;
  const double lon = ll.lng * 180.0 / kPi, lat = ll.lat * 180.0 / kPi;
  std::int32_t f = 0, ib = 0, jb = 0;
  std::uint8_t ok = 0;
  enc.front_end_coarse(&lon, &lat, 1, &f, &ib, &jb, &ok);
  return ok != 0 && f == face && ib == I && jb == J;
}

void expect_raster_matches_bruteforce(const Polygon& poly, int res, const char* what) {
  const TriStateIndex idx = TriStateIndex::build(poly, res);
  if (!idx.encoder().coarse_supported()) GTEST_SKIP() << "CPU không có AVX2";
  ASSERT_FALSE(idx.coarse().empty()) << what;
  std::unordered_map<CellId, bool> full;  // khóa khối -> đầy
  idx.for_each_block([&](const CellBlockTable::Entry& e) { full[e.key] = e.in_mask == CellBlockTable::kLocalMask; });
  const H3VecEncoder enc(res);
  const CoarseView v = idx.coarse().view();
  std::size_t compared = 0, bad = 0, n_in = 0, n_mixed = 0, n_out = 0;
  for (int face = 0; face < 20; ++face) {
    const CoarseView::Win& W = v.win[face];
    if (W.w * W.h <= 1) continue;
    for (std::uint32_t y = 0; y < W.h; ++y)
      for (std::uint32_t x = 0; x < W.w; ++x) {
        const std::int32_t I = W.i0 + static_cast<std::int32_t>(x), J = W.j0 + static_cast<std::int32_t>(y);
        if (!probe_cell(enc, res, face, I, J)) continue;
        unsigned n_absent = 0, n_full = 0;
        bool valid = true;
        for (const auto& o : kRing) {
          const H3Index cb = enc::cell_from_face_ij(res - 2, face, I + o[0], J + o[1]);
          H3Index key = 0;
          if (cb == 0 || cellToCenterChild(cb, res, &key) != E_SUCCESS) {
            valid = false;
            break;
          }
          const auto it = full.find(key);
          n_absent += it == full.end();
          n_full += it != full.end() && it->second;
        }
        if (!valid) continue;
        const unsigned want = n_absent == 7 ? CoarseView::kOut : (n_full == 7 ? CoarseView::kIn : CoarseView::kMixed);
        const unsigned got = v.state(face, I, J);
        ++compared;
        bad += got != want;
        (got == CoarseView::kIn ? n_in : got == CoarseView::kMixed ? n_mixed : n_out) += 1;
      }
  }
  EXPECT_EQ(bad, 0u) << what << " res " << res;
  EXPECT_GT(compared, 0u) << what;
  std::printf("[coarse] %-22s res %2d: %7zu ô đối chiếu vét cạn (%zu trong, %zu lẫn, %zu ngoài), %zu sai; raster %zu ô, %.1f KiB, %zu khối\n", what, res,
              compared, n_in, n_mixed, n_out, bad, idx.coarse().stats().cells, static_cast<double>(idx.coarse().bytes()) / 1024.0,
              idx.coarse().stats().blocks);
}

struct Queries {
  std::vector<double> lon, lat;
};

Queries make_queries(const Polygon& poly, std::mt19937_64& rng, std::size_t n_uniform, std::size_t n_boundary, std::size_t n_far) {
  std::uniform_real_distribution<double> u(0.0, 1.0);
  const BBox b = poly.bbox();
  const double w = b.xmax - b.xmin, h = b.ymax - b.ymin;
  Queries q;
  for (std::size_t i = 0; i < n_uniform; ++i) {  // đều trong hộp bao nới 10%
    q.lon.push_back(b.xmin - 0.1 * w + 1.2 * w * u(rng));
    q.lat.push_back(b.ymin - 0.1 * h + 1.2 * h * u(rng));
  }
  std::vector<Edge> edges;
  for_each_edge(poly, [&](const Edge& e) { edges.push_back(e); });
  for (std::size_t i = 0; i < n_boundary && !edges.empty(); ++i) {  // sát biên đa giác
    const Edge& e = edges[rng() % edges.size()];
    const double t = u(rng), d = std::pow(10.0, -(2.0 + 7.0 * u(rng))) * (u(rng) < 0.5 ? -1.0 : 1.0);
    q.lon.push_back(e.x0 + t * (e.x1 - e.x0) + d * (u(rng) - 0.5) * 2.0);
    q.lat.push_back(e.y0 + t * (e.y1 - e.y0) + d * (u(rng) - 0.5) * 2.0);
  }
  for (std::size_t i = 0; i < n_far; ++i) {  // xa: toàn cầu
    q.lon.push_back(360.0 * u(rng) - 180.0);
    q.lat.push_back(std::asin(2.0 * u(rng) - 1.0) * (180.0 / kPi));
  }
  return q;
}

// Bộ điểm đều nới 10% quanh hộp bao nên có điểm ngoài miền kinh độ (vd. đa giác 84°: tới ±204°); từ §19 mọi đường đưa chúng về exact trên
// tọa độ gốc, nên mọi cấu hình đều phải bằng exact (trước §19 đa giác 84° lệch 37 điểm vì H3 quấn kinh độ — không phải do δ).
void expect_query_equal(const Polygon& poly, int res, const char* what, StoreLayout layout = StoreLayout::Compact) {
  std::mt19937_64 rng(static_cast<std::uint64_t>(res) * 7919 + 1);
  TriStateOptions opt;
  opt.layout = layout;
  TriStateIndex idx = TriStateIndex::build(poly, res, opt);
  if (!idx.encoder().coarse_supported()) GTEST_SKIP() << "CPU không có AVX2";
  ASSERT_TRUE(idx.coarse_enabled()) << what << " res " << res;
  const std::size_t n_unif = static_cast<std::size_t>(pip_test::scaled(200000)), n_bnd = static_cast<std::size_t>(pip_test::scaled(100000)),
                    n_far = static_cast<std::size_t>(pip_test::scaled(50000));
  const Queries q = make_queries(poly, rng, n_unif, n_bnd, n_far);
  const std::size_t n = q.lon.size();
  std::vector<std::uint8_t> on(n), off(n), mt(n);
  idx.set_coarse(true);
  idx.contains_batch(q.lon.data(), q.lat.data(), n, on.data());
  idx.contains_batch_mt(q.lon.data(), q.lat.data(), n, mt.data(), 4, 1000);
  idx.set_coarse(false);
  idx.contains_batch(q.lon.data(), q.lat.data(), n, off.data());
  std::size_t diff_flat = 0, diff_mt = 0, diff_exact = 0, diff_single = 0, inside = 0, checked_exact = 0;
  for (std::size_t i = 0; i < n; ++i) {
    diff_flat += on[i] != off[i];
    diff_mt += on[i] != mt[i];
    inside += on[i];
    if (i % 7 == 0 || i >= n_unif + n_bnd) {  // exact trên 1/7 số điểm và mọi điểm xa
      ++checked_exact;
      diff_exact += (on[i] != 0) != idx.exact().contains({q.lon[i], q.lat[i]});
      diff_single += (on[i] != 0) != idx.contains({q.lon[i], q.lat[i]});  // libh3 một điểm: không qua encoder vector / lưới thô
    }
  }
  // số điểm thực sự được giải quyết bởi lưới thô (đường encode_coarse)
  std::vector<std::uint8_t> res_buf(n);
  std::vector<std::uint32_t> sel(n);
  std::vector<CellId> cells(n);
  const std::size_t unresolved =
      idx.encoder().encode_coarse(q.lon.data(), q.lat.data(), n, idx.coarse().view(), res_buf.data(), sel.data(), cells.data());
  EXPECT_EQ(diff_flat, 0u) << what << " res " << res << ": lưới thô khác truy vấn phẳng";
  EXPECT_EQ(diff_mt, 0u) << what << " res " << res << ": đa luồng khác một luồng";
  EXPECT_EQ(diff_single, 0u) << what << " res " << res << ": khác đường libh3 một điểm";
  EXPECT_EQ(diff_exact, 0u) << what << " res " << res << ": khác exact";
  EXPECT_GT(n - unresolved, n / 20) << what << " res " << res << ": lưới thô gần như không giải quyết điểm nào (test mất tác dụng)";
  std::printf("[coarse] %-22s res %2d: %zu điểm (%zu trong), lưới thô giải quyết %.1f%%; khác phẳng %zu, 1 luồng %zu, libh3 %zu, exact %zu / %zu\n", what,
              res, n, inside, 100.0 * static_cast<double>(n - unresolved) / static_cast<double>(n), diff_flat, diff_mt, diff_single, diff_exact,
              checked_exact);
}

}  // namespace

TEST(CoarseRaster, MatchesBruteForceOnStarWithHoles) {
  const Polygon poly = gen::make_star_polygon(800, 11, 105.8, 21.0, 0.6, 0.35, 3);
  for (int res : {6, 7, 8, 9}) expect_raster_matches_bruteforce(poly, res, "sao + 3 lỗ");
}

TEST(CoarseRaster, MatchesBruteForceOnFractalCoast) {
  const Polygon poly = gen::make_fractal_polygon(pip_test::quick_mode() ? 800 : 3000, 7, 105.85, 21.03, 1.0, 0.12, 2, 200);
  for (int res : {7, 8, 9}) expect_raster_matches_bruteforce(poly, res, "bờ biển fractal");
}

// Đa giác nằm ngang qua biên giữa hai mặt icosahedron: lưới thô phải đúng ở hai phía và tắt sát biên.
TEST(CoarseRaster, MatchesBruteForceAcrossFaceSeam) {
  std::mt19937_64 rng(21);
  const Pts s = seam_points(rng, 1);
  const Polygon poly = gen::make_star_polygon(600, 5, s.lon[0], s.lat[0], 2.5, 0.3, 2);
  ASSERT_GT(poly.bbox().xmin, -179.0);
  ASSERT_LT(poly.bbox().xmax, 179.0);
  for (int res : {5, 6, 7, 8}) expect_raster_matches_bruteforce(poly, res, "qua biên mặt");
}

TEST(CoarseQuery, StarWithHoles) {
  const Polygon poly = gen::make_star_polygon(1500, 11, 105.8, 21.0, 0.6, 0.35, 3);
  for (int res : {6, 7, 8, 9, 10}) expect_query_equal(poly, res, "sao + 3 lỗ");
  expect_query_equal(poly, 8, "sao + 3 lỗ (Fast)", StoreLayout::Fast);
}

TEST(CoarseQuery, FractalCoast) {
  const Polygon poly = gen::make_fractal_polygon(pip_test::quick_mode() ? 800 : 4000, 7, 105.85, 21.03, 1.0, 0.12, 2, 200);
  for (int res : {7, 8, 9}) expect_query_equal(poly, res, "bờ biển fractal");
}

TEST(CoarseQuery, AcrossFaceSeam) {
  std::mt19937_64 rng(22);
  for (int k = 0; k < 3; ++k) {
    const Pts s = seam_points(rng, 1);
    const Polygon poly = gen::make_star_polygon(600, 5 + k, s.lon[0], s.lat[0], 2.0, 0.3, 1);
    if (poly.bbox().xmin < -179.0 || poly.bbox().xmax > 179.0) continue;
    for (int res : {5, 6, 8}) expect_query_equal(poly, res, "qua biên mặt");
  }
}

TEST(CoarseQuery, LargeAreaAndHighLatitudeAndAntimeridian) {
  expect_query_equal(gen::make_star_polygon(600, 3, 10.0, 40.0, 12.0, 0.3, 2), 5, "rộng 24° + lỗ");
  expect_query_equal(Polygon{{{{-60.0, 80.0}, {60.0, 80.0}, {170.0, 84.0}, {-170.0, 84.0}}}}, 5, "vĩ độ cao");
  expect_query_equal(Polygon{{{{178.0, -2.0}, {180.0, -2.0}, {180.0, 2.0}, {178.0, 2.0}}}}, 6, "sát antimeridian");
  expect_query_equal(Polygon{{{{2.30, 48.85}, {2.31, 48.85}, {2.31, 48.86}, {2.30, 48.86}}}}, 9, "bé hơn một khối");
}

// encode_coarse: chỉ số điểm chưa giải quyết tăng dần, cell id == encode(), điểm đã giải quyết cho đúng trạng thái ô mịn trong bảng khối.
TEST(CoarseEncoder, UnresolvedCellsEqualPlainEncode) {
  const Polygon poly = gen::make_star_polygon(800, 11, 105.8, 21.0, 0.6, 0.35, 2);
  std::mt19937_64 rng(32);
  for (int res : {7, 9}) {
    const TriStateIndex idx = TriStateIndex::build(poly, res);
    if (!idx.encoder().coarse_supported()) GTEST_SKIP() << "CPU không có AVX2";
    const Queries q = make_queries(poly, rng, 60000, 30000, 10000);
    const std::size_t n = q.lon.size();
    std::vector<std::uint8_t> resolved(n);
    std::vector<std::uint32_t> sel(n);
    std::vector<CellId> cells(n), plain(n);
    const std::size_t u =
        idx.encoder().encode_coarse(q.lon.data(), q.lat.data(), n, idx.coarse().view(), resolved.data(), sel.data(), cells.data());
    idx.encoder().encode(q.lon.data(), q.lat.data(), n, plain.data());
    std::size_t bad = 0, unordered = 0;
    for (std::size_t j = 0; j < u; ++j) {
      bad += cells[j] != plain[sel[j]];
      unordered += j > 0 && sel[j] <= sel[j - 1];
    }
    EXPECT_EQ(bad, 0u) << "res " << res;
    EXPECT_EQ(unordered, 0u) << "res " << res;
    std::vector<std::uint8_t> is_unres(n, 0);
    for (std::size_t j = 0; j < u; ++j) is_unres[sel[j]] = 1;
    std::size_t wrong = 0, boundary_or_fallback = 0;
    for (std::size_t k = 0; k < n; ++k) {
      if (is_unres[k]) continue;
      const CellState st = idx.state_of(plain[k]);
      boundary_or_fallback += st == CellState::Boundary || st == CellState::Fallback;
      wrong += (st == CellState::In) != (resolved[k] != 0);
    }
    EXPECT_EQ(wrong, 0u) << "res " << res;
    EXPECT_EQ(boundary_or_fallback, 0u) << "res " << res;
  }
}
