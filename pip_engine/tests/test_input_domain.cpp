// Miền tọa độ (§19): điểm ngoài lon [-180, 180] × lat [-90, 90] (và NaN / vô cực) được mọi đường truy vấn trả lời bằng vị từ exact trên tọa độ
// GỐC — đúng như ground truth phẳng, GEOS và PolygonJoin. Trước §19, đường ô để H3 quấn kinh độ (196° thành -164°) nên trả lời cho một điểm
// khác (lỗi 37 / 92 858 điểm của CoarseQuery ở đa giác 84°, từng bị quy nhầm cho δ). Kiểm: contains, contains_cell, contains_batch (Fast /
// Compact, lưới thô bật / tắt, Simple, encoder libh3, có QueryPath), contains_batch_mt, contains_batch_cells.
#include <gtest/gtest.h>

#include <h3api.h>

#include <cmath>
#include <limits>
#include <random>
#include <string>
#include <vector>

#include "pip/dggs/tri_state_grid.hpp"
#include "test_util.hpp"

using namespace pip;

namespace {

constexpr double kPi = 3.14159265358979323846;

struct Pts {
  std::vector<double> lon, lat;
};

// Trộn điểm hợp lệ quanh đa giác với điểm ngoài miền: kinh độ dịch ±360° (cùng điểm địa lý), kinh độ tới ±540°, vĩ độ tới ±100°, NaN, vô cực.
Pts mixed_points(const Polygon& poly, std::size_t n, std::uint64_t seed) {
  std::mt19937_64 rng(seed);
  std::uniform_real_distribution<double> u(0.0, 1.0);
  const BBox b = poly.bbox();
  Pts p;
  const double inf = std::numeric_limits<double>::infinity(), nan = std::numeric_limits<double>::quiet_NaN();
  for (std::size_t i = 0; i < n; ++i) {
    double x = b.xmin + (b.xmax - b.xmin) * u(rng), y = b.ymin + (b.ymax - b.ymin) * u(rng);
    switch (rng() % 8) {
      case 0: x += (u(rng) < 0.5 ? 360.0 : -360.0); break;  // cùng điểm địa lý, tọa độ phẳng khác
      case 1: x = 1080.0 * u(rng) - 540.0; break;
      case 2: y = 200.0 * u(rng) - 100.0; break;
      case 3: x = (u(rng) < 0.5 ? 180.0 : -180.0); break;  // biên miền: vẫn hợp lệ
      case 4:
        if (rng() % 4 == 0) x = (rng() % 2) ? nan : inf;
        else if (rng() % 3 == 0) y = (rng() % 2) ? nan : -inf;
        break;
      default: break;  // hợp lệ
    }
    p.lon.push_back(x);
    p.lat.push_back(y);
  }
  return p;
}

void expect_all_paths_exact(const Polygon& poly, int res, const char* what) {
  const std::size_t n = static_cast<std::size_t>(pip_test::scaled(40000));
  const Pts q = mixed_points(poly, n, static_cast<std::uint64_t>(res) * 101 + 7);
  for (StoreLayout layout : {StoreLayout::Fast, StoreLayout::Compact}) {
    TriStateOptions opt;
    opt.layout = layout;
    TriStateIndex idx = TriStateIndex::build(poly, res, opt);
    std::vector<std::uint8_t> want(n);
    std::size_t n_invalid = 0;
    for (std::size_t i = 0; i < n; ++i) {
      want[i] = idx.exact().contains({q.lon[i], q.lat[i]}) ? 1 : 0;
      n_invalid += !(q.lon[i] >= -180.0 && q.lon[i] <= 180.0 && q.lat[i] >= -90.0 && q.lat[i] <= 90.0);
    }
    const std::string tag = std::string(what) + " res " + std::to_string(res) + (layout == StoreLayout::Fast ? " Fast" : " Compact");
    auto check = [&](const std::vector<std::uint8_t>& got, const char* path) {
      std::size_t diff = 0;
      for (std::size_t i = 0; i < n; ++i) diff += got[i] != want[i];
      EXPECT_EQ(diff, 0u) << tag << ": đường " << path << " khác exact trên tọa độ gốc";
    };
    std::vector<std::uint8_t> got(n);
    for (bool coarse : {true, false}) {
      idx.set_coarse(coarse);
      idx.contains_batch(q.lon.data(), q.lat.data(), n, got.data());
      check(got, coarse ? "batch (lưới thô)" : "batch (phẳng)");
      idx.contains_batch_mt(q.lon.data(), q.lat.data(), n, got.data(), 3, 1000);
      check(got, "batch_mt");
    }
    idx.contains_batch(q.lon.data(), q.lat.data(), n, got.data(), nullptr, false);
    check(got, "batch (encoder libh3)");
    std::vector<QueryPath> paths(n);
    idx.contains_batch(q.lon.data(), q.lat.data(), n, got.data(), paths.data());
    check(got, "batch (QueryPath)");
    for (std::size_t i = 0; i < n; ++i) got[i] = idx.contains({q.lon[i], q.lat[i]}) ? 1 : 0;
    check(got, "contains");
    // cell id cho sẵn: ô của điểm địa lý (libh3 tự quấn kinh độ) — với điểm ngoài miền, ô đó KHÔNG được dùng
    std::vector<CellId> cells(n, 0);
    for (std::size_t i = 0; i < n; ++i) {
      LatLng ll{q.lat[i] * kPi / 180.0, q.lon[i] * kPi / 180.0};
      if (latLngToCell(&ll, res, &cells[i]) != E_SUCCESS) cells[i] = 0;
    }
    idx.contains_batch_cells(q.lon.data(), q.lat.data(), cells.data(), n, got.data());
    check(got, "batch_cells");
    for (std::size_t i = 0; i < n; ++i) got[i] = idx.contains_cell({q.lon[i], q.lat[i]}, cells[i]) ? 1 : 0;
    check(got, "contains_cell");
    idx.set_batch_mode(BatchMode::Simple);
    idx.contains_batch(q.lon.data(), q.lat.data(), n, got.data());
    check(got, "batch Simple");
    idx.set_batch_mode(BatchMode::Staged);
    EXPECT_GT(n_invalid, n / 5) << tag << ": bộ điểm thiếu điểm ngoài miền (test mất tác dụng)";
  }
}

}  // namespace

TEST(InputDomain, OutOfRangeCoordinatesFollowExactOnRawCoordinates) {
  // đa giác của lỗi cũ: vĩ độ cao, cạnh dài 340° kinh độ
  expect_all_paths_exact(Polygon{{{{-60.0, 80.0}, {60.0, 80.0}, {170.0, 84.0}, {-170.0, 84.0}}}}, 5, "vĩ độ cao");
  // sát antimeridian (điểm dịch 360° rơi đúng vào ô bên kia)
  expect_all_paths_exact(Polygon{{{{170.0, -5.0}, {180.0, -5.0}, {180.0, 5.0}, {170.0, 5.0}}}}, 6, "sát antimeridian");
  // đa giác thường nhiều cạnh có lỗ
  Polygon star;
  for (int k = 0; k < 400; ++k) {
    const double a = 2.0 * kPi * k / 400, r = 0.6 + 0.3 * std::sin(11 * a);
    star.rings.resize(1);
    star.rings[0].push_back({105.8 + r * std::cos(a), 21.0 + r * std::sin(a)});
  }
  expect_all_paths_exact(star, 8, "sao");
}
