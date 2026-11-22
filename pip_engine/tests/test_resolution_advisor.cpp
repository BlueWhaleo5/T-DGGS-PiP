// §27 (2D): mô hình chi phí chọn res, res = -1 (tự chọn) của TriStateIndex / PolygonJoin, và truy vấn một lần contains_oneshot.
#include <gtest/gtest.h>

#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

#include "data_generator.hpp"
#include "pip/core/accelerated_pip.hpp"
#include "pip/dggs/resolution_advisor.hpp"
#include "pip/dggs/tri_state_grid.hpp"
#include "pip/engine/polygon_join.hpp"

using namespace pip;

TEST(ResolutionAdvisor, ShapeOfRectangleAtEquator) {
  const Polygon sq{{{{10.0, -0.5}, {11.0, -0.5}, {11.0, 0.5}, {10.0, 0.5}}}};
  const PolygonShape s = measure_shape(sq);
  EXPECT_EQ(s.vertices, 4U);
  EXPECT_NEAR(s.perimeter_km, 4 * 111.32, 0.5);
  EXPECT_NEAR(s.area_km2, 111.32 * 111.32, 5.0);
  EXPECT_NEAR(s.bbox_area_km2, 111.32 * 111.32, 1.0);
}

TEST(ResolutionAdvisor, MorePointsNeverPickCoarserResAndBudgetIsRespected) {
  const Polygon poly = gen::make_star_polygon(2000, 3, 105.8, 21.0, 2.0, 0.3, 2);
  const PolygonShape s = measure_shape(poly);
  int prev = -1;
  for (double n : {1e2, 1e4, 1e6, 1e8, 1e10}) {
    AdvisorOptions o;
    o.expected_points = n;
    const ResolutionEstimate e = advise_resolution(s, o);
    EXPECT_GE(e.res, o.min_res);
    EXPECT_LE(e.res, o.max_res);
    EXPECT_GE(e.res, prev) << n << " điểm";
    prev = e.res;
    for (int r = o.min_res; r <= o.max_res; ++r) EXPECT_LE(e.total_seconds(), estimate_resolution(s, r, o).total_seconds() + 1e-15);
  }
  AdvisorOptions o;
  o.expected_points = 1e10;
  const ResolutionEstimate big = advise_resolution(s, o);
  o.ram_budget_bytes = static_cast<std::size_t>(estimate_resolution(s, big.res - 2, o).ram_bytes) + 1;
  const ResolutionEstimate capped = advise_resolution(s, o);
  EXPECT_LE(capped.ram_bytes, static_cast<double>(o.ram_budget_bytes));
  EXPECT_LT(capped.res, big.res);
  o.ram_budget_bytes = 1;  // không res nào vừa: vẫn trả res thô nhất
  EXPECT_EQ(advise_resolution(s, o).res, o.min_res);
}

TEST(ResolutionAdvisor, AutoResIndexAndJoinAreExact) {
  const Polygon poly = gen::make_star_polygon(1500, 11, 105.8, 21.0, 0.25, 0.35, 3);
  TriStateOptions o;
  o.auto_expected_points = 5e4;
  const TriStateIndex idx = TriStateIndex::build(poly, -1, o);
  AdvisorOptions ao;
  ao.expected_points = 5e4;
  EXPECT_EQ(idx.res(), suggest_resolution(poly, ao));
  auto pts = gen::make_uniform_points(poly.bbox(), 30000, 4);
  const auto hard = gen::make_boundary_points(poly, 30000, 5);
  pts.insert(pts.end(), hard.begin(), hard.end());
  std::vector<std::uint8_t> out(pts.size());
  idx.contains_batch(pts.data(), pts.size(), out.data());
  std::size_t bad = 0;
  for (std::size_t i = 0; i < pts.size(); ++i) bad += out[i] != static_cast<std::uint8_t>(point_in_polygon_exact(poly, pts[i]));
  EXPECT_EQ(bad, 0U);
  EXPECT_THROW(TriStateIndex::build(poly, -2, o), std::invalid_argument);
  EXPECT_THROW(TriStateIndex::build(poly, 16, o), std::invalid_argument);

  const PolygonJoin j({poly, gen::make_star_polygon(500, 12, 106.6, 21.3, 0.1, 0.3, 0)}, -1);
  EXPECT_GE(j.res(), 2);
  EXPECT_LE(j.res(), 12);
  std::vector<double> lon(pts.size()), lat(pts.size());
  for (std::size_t i = 0; i < pts.size(); ++i) {
    lon[i] = pts[i].x;
    lat[i] = pts[i].y;
  }
  PolygonJoin::Pairs pr;
  j.join(lon.data(), lat.data(), lon.size(), pr);
  std::size_t in0 = 0, want0 = 0;
  for (std::size_t k = 0; k < pr.point.size(); ++k) in0 += pr.poly[k] == 0;
  for (const Point& p : pts) want0 += point_in_polygon_exact(poly, p);
  EXPECT_EQ(in0, want0);
}

// contains_oneshot phải giống hệt AcceleratedPip ở cả hai đường («pip» và «index»), thưa / dày, một / nhiều luồng, có NaN và n = 0.
TEST(ContainsOneshot, ExactOnBothPathsSparseAndDense) {
  const Polygon poly = gen::make_star_polygon(1500, 11, 105.8, 21.0, 0.25, 0.35, 3);
  const AcceleratedPip exact(poly);
  auto check = [&](const std::vector<double>& lon, const std::vector<double>& lat, unsigned T, const char* what) {
    std::vector<std::uint8_t> out(lon.size(), 9);
    OneshotStats st;
    contains_oneshot(poly, lon.data(), lat.data(), lon.size(), out.data(), T, &st);
    std::size_t bad = 0;
    for (std::size_t i = 0; i < lon.size(); ++i) bad += out[i] != (exact.contains({lon[i], lat[i]}) ? 1 : 0);
    EXPECT_EQ(bad, 0U) << what << " T=" << T;
    return st;
  };
  std::vector<double> flon(300000), flat(300000);
  gen::fill_fibonacci_soa(flon.size(), flon.data(), flat.data());
  flon[17] = std::numeric_limits<double>::quiet_NaN();
  std::vector<double> dlon, dlat;
  for (const Point& p : gen::make_uniform_points(poly.bbox(), 400000, 6)) {
    dlon.push_back(p.x);
    dlat.push_back(p.y);
  }
  for (const Point& p : gen::make_boundary_points(poly, 50000, 7)) {
    dlon.push_back(p.x);
    dlat.push_back(p.y);
  }
  bool saw_pip = false, saw_index = false;
  for (unsigned T : {1U, 4U}) {
    const OneshotStats a = check(flon, flat, T, "thưa (Fibonacci toàn cầu)");
    const OneshotStats b = check(dlon, dlat, T, "dày (trong hộp bao)");
    EXPECT_LT(a.in_bbox, flon.size() / 100);
    EXPECT_GT(b.in_bbox, dlon.size() * 3 / 4);  // điểm bám biên có thể lệch ra ngoài hộp bao một chút
    for (const OneshotStats& s : {a, b}) (s.used_index ? saw_index : saw_pip) = true;
  }
  EXPECT_TRUE(saw_pip) << "vài trăm điểm trong hộp bao: kiểm exact trực tiếp phải rẻ hơn dựng lưới";
  EXPECT_TRUE(saw_index) << "450K điểm trong hộp bao: dựng lưới phải rẻ hơn";
  std::vector<double> none;
  EXPECT_EQ(check(none, none, 1, "rỗng").in_bbox, 0U);
}
