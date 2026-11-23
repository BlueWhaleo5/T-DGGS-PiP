// Pha 6: join nhiều đa giác (lõi của module Python). Mọi cặp phải trùng ground truth chính xác, kể cả đa giác chồng nhau,
// đa giác có lỗ, ranh giới khúc, điểm NaN / ngoài miền, và khi gọi song song từ nhiều luồng.
#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <thread>
#include <utility>
#include <vector>

#include "data_generator.hpp"
#include "pip/core/accelerated_pip.hpp"
#include "pip/engine/polygon_join.hpp"
#include "test_util.hpp"

using namespace pip;
using namespace pip::gen;
using pip_test::scaled;

namespace {

// Năm đa giác: hai đa giác fractal có lỗ chồng lên nhau, một đa giác sao có lỗ, một hình vuông nhỏ nằm trong lỗ của đa giác
// khác và một đa giác sát kinh tuyến 180°.
std::vector<Polygon> sample_polygons() {
  std::vector<Polygon> v;
  v.push_back(make_fractal_polygon(2000, 11, 106.0, 16.0, 3.0, 0.12, 2, 40));
  v.push_back(make_fractal_polygon(1500, 12, 108.0, 17.0, 2.5, 0.15, 1, 30));
  v.push_back(make_star_polygon(500, 13, 103.0, 13.0, 1.5, 0.3, 2, 16));
  v.push_back(Polygon{{{{105.9, 15.9}, {106.1, 15.9}, {106.1, 16.1}, {105.9, 16.1}}}});
  v.push_back(Polygon{{{{178.5, -17.5}, {180.0, -17.5}, {180.0, -16.0}, {178.5, -16.0}}}});
  return v;
}

struct Pts {
  std::vector<double> lon, lat;
};

Pts sample_points(const std::vector<Polygon>& polys, std::size_t n_uniform, std::size_t n_boundary) {
  Pts p;
  auto add = [&](const std::vector<Point>& v) {
    for (const Point& q : v) {
      p.lon.push_back(q.x);
      p.lat.push_back(q.y);
    }
  };
  add(make_uniform_points({100.0, 10.0, 112.0, 21.0}, n_uniform, 21));
  add(make_uniform_points({178.0, -18.0, 180.0, -15.5}, n_uniform / 8, 22));
  for (std::size_t i = 0; i < polys.size(); ++i) add(make_boundary_points(polys[i], n_boundary, 30 + i));
  for (const Polygon& poly : polys)  // đỉnh chính xác (điểm nằm trên biên)
    for (std::size_t k = 0; k < poly.rings[0].size(); k += 97) add({poly.rings[0][k]});
  const double nan = std::numeric_limits<double>::quiet_NaN(), inf = std::numeric_limits<double>::infinity();
  add({{nan, 16.0}, {106.0, nan}, {inf, 16.0}, {200.0, 16.0}, {-200.0, -17.0}, {106.0, 95.0}, {106.0, -95.0}});
  return p;
}

using PairVec = std::vector<std::pair<std::int64_t, std::int32_t>>;

PairVec sorted_pairs(const PolygonJoin::Pairs& pr) {
  PairVec v;
  for (std::size_t i = 0; i < pr.point.size(); ++i) v.emplace_back(pr.point[i], pr.poly[i]);
  std::sort(v.begin(), v.end());
  return v;
}

PairVec ground_truth(const std::vector<Polygon>& polys, const Pts& p) {
  PairVec v;
  for (std::size_t j = 0; j < polys.size(); ++j) {
    const AcceleratedPip gt(polys[j]);
    for (std::size_t i = 0; i < p.lon.size(); ++i) {
      const double x = p.lon[i], y = p.lat[i];
      if (!(x >= -180.0 && x <= 180.0 && y >= -90.0 && y <= 90.0)) continue;
      if (gt.contains({x, y})) v.emplace_back(static_cast<std::int64_t>(i), static_cast<std::int32_t>(j));
    }
  }
  std::sort(v.begin(), v.end());
  return v;
}

}  // namespace

TEST(PolygonJoin, MatchesExactGroundTruthAcrossChunksAndLayouts) {
  const std::vector<Polygon> polys = sample_polygons();
  const Pts p = sample_points(polys, static_cast<std::size_t>(scaled(200000)), static_cast<std::size_t>(scaled(20000)));
  const PairVec expect = ground_truth(polys, p);
  ASSERT_GT(expect.size(), 1000U);
  struct Cfg {
    StoreLayout layout;
    bool shared;  // §28: bảng ô dùng chung (chỉ Succinct)
  };
  for (const Cfg cfg : {Cfg{StoreLayout::Succinct, true}, Cfg{StoreLayout::Succinct, false}, Cfg{StoreLayout::Fast, false},
                        Cfg{StoreLayout::Compact, false}})
    for (int res : {7, 9}) {
      const StoreLayout layout = cfg.layout;
      PolygonJoin::Options opt;
      opt.layout = layout;
      opt.shared = cfg.shared;
      opt.chunk = 4099;             // khúc nhỏ, không chia hết số điểm: kiểm tra ranh giới khúc
      opt.stats_sample_every = 1;   // thống kê mọi truy vấn: đường có QueryPath phải khớp đường nhanh ở mọi điểm
      const PolygonJoin j(polys, res, opt);
      EXPECT_EQ(j.shared_enabled(), cfg.shared);
      PolygonJoin::Pairs got;
      JoinMetrics m;
      j.join(p.lon.data(), p.lat.data(), p.lon.size(), got, &m);
      EXPECT_EQ(sorted_pairs(got), expect) << "layout=" << static_cast<int>(layout) << " shared=" << cfg.shared << " res=" << res;
      if (cfg.shared) {  // cell id cho sẵn (pre-indexed Level 1) qua bảng chung cũng phải đúng
        std::vector<CellId> cells(p.lon.size());
        H3VecEncoder(res).encode(p.lon.data(), p.lat.data(), p.lon.size(), cells.data());
        PolygonJoin::Pairs pre;
        j.join(p.lon.data(), p.lat.data(), p.lon.size(), pre, nullptr, std::nullopt, cells.data());
        EXPECT_EQ(sorted_pairs(pre), expect) << "res=" << res << " (cell id cho sẵn)";
      }
      EXPECT_EQ(m.pairs, expect.size());
      EXPECT_EQ(m.points, p.lon.size());
      EXPECT_EQ(m.points_invalid, 7U);
      EXPECT_EQ(m.sample_mismatch, 0U);
      EXPECT_EQ(m.sampled, m.candidates);
      EXPECT_EQ(m.path_count(QueryPath::BoxViolation), 0U);
      EXPECT_LE(m.encoded, m.points - m.points_invalid);
    }
}

// §29: với prefix_cells, mã ô của điểm cho ở res mịn hơn chỉ mục (res 15 như dữ liệu lưu sẵn, hoặc res + 3) vẫn cho đúng ground truth, ở cả
// bảng chung lẫn đường cũ; join theo tọa độ cũng vẫn đúng (hộp tiền tố chứa vùng ô hình học).
TEST(PolygonJoin, PrefixCellsExactWithFineCellIds) {
  const std::vector<Polygon> polys = sample_polygons();
  const Pts p = sample_points(polys, static_cast<std::size_t>(scaled(100000)), static_cast<std::size_t>(scaled(20000)));
  const PairVec expect = ground_truth(polys, p);
  for (bool shared : {true, false})
    for (int res : {7, 9}) {
      PolygonJoin::Options opt;
      opt.shared = shared;
      opt.prefix_cells = true;
      opt.stats_sample_every = 1;
      const PolygonJoin j(polys, res, opt);
      PolygonJoin::Pairs got;
      j.join(p.lon.data(), p.lat.data(), p.lon.size(), got);
      EXPECT_EQ(sorted_pairs(got), expect) << "shared=" << shared << " res=" << res << " (tọa độ)";
      for (int fine : {15, res + 3}) {
        std::vector<CellId> cells(p.lon.size(), 0);
        H3VecEncoder(fine).encode(p.lon.data(), p.lat.data(), p.lon.size(), cells.data());
        PolygonJoin::Pairs pre;
        JoinMetrics m;
        j.join(p.lon.data(), p.lat.data(), p.lon.size(), pre, &m, std::nullopt, cells.data());
        EXPECT_EQ(sorted_pairs(pre), expect) << "shared=" << shared << " res=" << res << " mã ô res " << fine;
        EXPECT_EQ(m.sample_mismatch, 0U);
      }
    }
}

TEST(PolygonJoin, ParallelBuildAndConcurrentJoinsAgree) {
  const std::vector<Polygon> polys = sample_polygons();
  const Pts p = sample_points(polys, static_cast<std::size_t>(scaled(100000)), static_cast<std::size_t>(scaled(5000)));
  PolygonJoin::Options seq;
  seq.build_threads = 1;
  PolygonJoin::Options par;
  par.build_threads = 4;
  const PolygonJoin a(polys, 8, seq), b(polys, 8, par);
  for (std::size_t i = 0; i < polys.size(); ++i) {
    EXPECT_EQ(a.stats(i).n_interior, b.stats(i).n_interior);
    EXPECT_EQ(a.stats(i).n_boundary, b.stats(i).n_boundary);
  }
  PolygonJoin::Pairs ref;
  a.join(p.lon.data(), p.lat.data(), p.lon.size(), ref);
  const PairVec expect = sorted_pairs(ref);
  // Bốn luồng cùng join trên MỘT đối tượng (như Python nhả GIL): kết quả từng luồng phải giống hệt.
  std::vector<PolygonJoin::Pairs> res(4);
  std::vector<std::thread> th;
  for (auto& r : res) th.emplace_back([&] { b.join(p.lon.data(), p.lat.data(), p.lon.size(), r); });
  for (auto& t : th) t.join();
  for (const auto& r : res) EXPECT_EQ(sorted_pairs(r), expect);
}

// §14: join chia khúc cho nhiều luồng rồi ghép theo thứ tự khúc => cặp, THỨ TỰ cặp và mọi bộ đếm (trừ thời gian) giống hệt bản một luồng.
TEST(PolygonJoin, MultiThreadedJoinIsIdenticalIncludingOrder) {
  const std::vector<Polygon> polys = sample_polygons();
  const Pts p = sample_points(polys, static_cast<std::size_t>(scaled(200000)), static_cast<std::size_t>(scaled(5000)));
  PolygonJoin::Options opt;
  opt.chunk = 1000;  // nhiều khúc để có việc chia cho các luồng
  const PolygonJoin j(polys, 8, opt);
  PolygonJoin::Pairs ref;
  JoinMetrics mref;
  j.join(p.lon.data(), p.lat.data(), p.lon.size(), ref, &mref, 1U);
  EXPECT_EQ(sorted_pairs(ref), ground_truth(polys, p));
  for (unsigned t : {0U, 2U, 5U, 16U}) {
    PolygonJoin::Pairs got;
    got.point.push_back(-7);  // join chỉ THÊM vào out
    got.poly.push_back(-7);
    JoinMetrics m;
    j.join(p.lon.data(), p.lat.data(), p.lon.size(), got, &m, t);
    ASSERT_EQ(got.point.size(), ref.point.size() + 1) << "threads=" << t;
    EXPECT_EQ(got.point[0], -7);
    EXPECT_TRUE(std::equal(ref.point.begin(), ref.point.end(), got.point.begin() + 1)) << "threads=" << t;
    EXPECT_TRUE(std::equal(ref.poly.begin(), ref.poly.end(), got.poly.begin() + 1)) << "threads=" << t;
    EXPECT_EQ(m.calls, 1U);
    EXPECT_EQ(m.points, mref.points);
    EXPECT_EQ(m.points_invalid, mref.points_invalid);
    EXPECT_EQ(m.candidates, mref.candidates);
    EXPECT_EQ(m.pairs, mref.pairs);
    EXPECT_EQ(m.encoded, mref.encoded);
    EXPECT_EQ(m.encode_fallback, mref.encode_fallback);
    EXPECT_EQ(m.sampled, mref.sampled);
    EXPECT_EQ(m.sample_mismatch, 0U);
    EXPECT_EQ(m.path, mref.path);
  }
  // Số luồng mặc định lấy từ Options::query_threads (0 = mọi luồng phần cứng); contains đa luồng cho mọi phương pháp.
  PolygonJoin::Options all = opt;
  all.query_threads = 0;
  const PolygonJoin ja(polys, 8, all);
  PolygonJoin::Pairs ga;
  ja.join(p.lon.data(), p.lat.data(), p.lon.size(), ga);
  EXPECT_EQ(ga.point, ref.point);
  EXPECT_EQ(ga.poly, ref.poly);
  const std::size_t n = p.lon.size();
  std::vector<std::uint8_t> a(n), b(n);
  for (std::size_t k = 0; k < j.size(); ++k)
    for (PolygonJoin::Method meth : {PolygonJoin::Method::TriState, PolygonJoin::Method::Exact, PolygonJoin::Method::Juhasz}) {
      j.contains(k, p.lon.data(), p.lat.data(), n, a.data(), meth, 1U);
      j.contains(k, p.lon.data(), p.lat.data(), n, b.data(), meth, 0U);
      EXPECT_EQ(a, b) << "đa giác " << k << ", phương pháp " << static_cast<int>(meth);
    }
}

TEST(PolygonJoin, ContainsMethodsAndInvalidPoints) {
  const std::vector<Polygon> polys = sample_polygons();
  const Pts p = sample_points(polys, static_cast<std::size_t>(scaled(50000)), static_cast<std::size_t>(scaled(5000)));
  const PolygonJoin j(polys, 9);
  const std::size_t n = p.lon.size();
  std::vector<std::uint8_t> tri(n), ex(n), juh(n);
  std::size_t juh_diff = 0;
  for (std::size_t k = 0; k < j.size(); ++k) {
    j.contains(k, p.lon.data(), p.lat.data(), n, tri.data(), PolygonJoin::Method::TriState);
    j.contains(k, p.lon.data(), p.lat.data(), n, ex.data(), PolygonJoin::Method::Exact);
    j.contains(k, p.lon.data(), p.lat.data(), n, juh.data(), PolygonJoin::Method::Juhasz);
    EXPECT_EQ(tri, ex) << "đa giác " << k;
    for (std::size_t i = n - 7; i < n; ++i) EXPECT_EQ(juh[i], 0) << "điểm không hợp lệ không được thuộc đa giác (Juhász)";
    for (std::size_t i = 0; i < n; ++i) juh_diff += juh[i] != ex[i];
  }
  EXPECT_GT(juh_diff, 0U) << "điểm bám biên phải làm lộ sai số của quy tắc tâm ô";
  EXPECT_THROW(j.contains(j.size(), p.lon.data(), p.lat.data(), n, tri.data()), std::out_of_range);
}

// §27 (2C): lưới lọc chỉ phủ hộp bao hợp của các đa giác. Với vùng hẹp (cỡ NYC) và grid_deg = 0.02° lưới phải nhỏ (trước đây phủ 360° × 180°:
// 648 MB), và join vẫn đúng với điểm ngoài hộp hợp, đúng trên cạnh hộp hợp, NaN / ngoài miền.
TEST(PolygonJoin, UnionBBoxGridKeepsMemorySmallForFineGrid) {
  std::vector<Polygon> polys;
  polys.push_back(make_star_polygon(400, 41, -73.95, 40.70, 0.12, 0.3, 1));
  polys.push_back(make_star_polygon(300, 42, -73.80, 40.75, 0.10, 0.3, 0));
  polys.push_back(Polygon{{{{-74.25, 40.50}, {-74.05, 40.50}, {-74.05, 40.62}, {-74.25, 40.62}}}});
  PolygonJoin::Options o;
  o.grid_deg = 0.02;
  o.shared = false;  // đo riêng lưới lọc (memory_bytes của đường §28 có thêm bảng ô chung)
  const PolygonJoin j(polys, 9, o);
  std::size_t idx_bytes = 0;
  for (std::size_t k = 0; k < j.size(); ++k) idx_bytes += j.index_bytes(k);
  const std::size_t grid_bytes = j.memory_bytes() - idx_bytes;
  EXPECT_LT(grid_bytes, std::size_t{64} << 10) << "lưới lọc phải chỉ phủ hộp bao hợp";
  const BBox u = j.union_bbox();
  EXPECT_EQ(u.xmin, -74.25);
  EXPECT_EQ(u.ymin, 40.50);
  Pts p;
  auto add = [&](const std::vector<Point>& v) {
    for (const Point& q : v) {
      p.lon.push_back(q.x);
      p.lat.push_back(q.y);
    }
  };
  add(make_uniform_points({-74.4, 40.4, -73.6, 41.0}, static_cast<std::size_t>(scaled(60000)), 51));
  for (std::size_t i = 0; i < polys.size(); ++i) add(make_boundary_points(polys[i], static_cast<std::size_t>(scaled(5000)), 60 + i));
  add({{u.xmin, u.ymin}, {u.xmax, u.ymax}, {u.xmin, 40.55}, {-74.05, 40.62}, {-74.25, 40.62}, {10.0, 10.0}, {-180.0, -90.0}, {180.0, 90.0}});
  const double nan = std::numeric_limits<double>::quiet_NaN();
  add({{nan, 40.6}, {-74.1, nan}, {-200.0, 40.6}});
  PolygonJoin::Pairs out;
  j.join(p.lon.data(), p.lat.data(), p.lon.size(), out);
  EXPECT_EQ(sorted_pairs(out), ground_truth(polys, p));
}

// §28: với bảng ô chung, chỉ mục riêng của từng đa giác đã gộp rồi hủy (index(i) ném lỗi; stats(i) / exact(i) còn); các ô của từng đa giác đọc
// lại từ bảng chung phải đúng bằng các ô của chỉ mục riêng (đường cũ), và thống kê dựng giống hệt.
TEST(PolygonJoin, SharedTableKeepsPerPolygonCellsAndFreesLookupTables) {
  const std::vector<Polygon> polys = sample_polygons();
  PolygonJoin::Options on, off;
  off.shared = false;
  const PolygonJoin js(polys, 8, on), jo(polys, 8, off);
  ASSERT_TRUE(js.shared_enabled());
  ASSERT_FALSE(jo.shared_enabled());
  EXPECT_THROW((void)js.index(0), std::logic_error);
  EXPECT_NO_THROW((void)jo.index(0));
  for (std::size_t k = 0; k < polys.size(); ++k) {
    std::vector<std::pair<CellId, std::uint8_t>> a, b;
    js.for_each_cell_of(k, [&](CellId c, std::uint8_t st) { a.emplace_back(c, st); });
    jo.for_each_cell_of(k, [&](CellId c, std::uint8_t st) { b.emplace_back(c, st); });
    std::sort(a.begin(), a.end());
    std::sort(b.begin(), b.end());
    EXPECT_EQ(a, b) << "đa giác " << k;
    EXPECT_EQ(std::count_if(b.begin(), b.end(), [](const auto& x) { return x.second == 2; }),
              static_cast<std::ptrdiff_t>(jo.index(k).stats().n_boundary));
    EXPECT_EQ(js.stats(k).n_boundary, jo.stats(k).n_boundary);
    EXPECT_EQ(js.stats(k).n_interior, jo.stats(k).n_interior);
    EXPECT_EQ(js.index_bytes(k), jo.index(k).succinct_store().memory().total());
  }
  // Vài đa giác lớn chồng nhau: bảng chung tốn hơn (từ ô 4 byte cho khối không đồng nhất, danh sách ở vùng chồng) — ở đây ~×2; với nhiều đa
  // giác nhỏ thì nhỏ hơn đường cũ (NYC census ×0.5–0.7, §28.7). Chặn trên để phát hiện hồi quy bộ nhớ.
  EXPECT_LT(js.memory_bytes(), 3 * jo.memory_bytes());
}

TEST(PolygonJoin, EmptyInputAndInvalidPolygons) {
  const PolygonJoin j(sample_polygons(), 7);
  PolygonJoin::Pairs out;
  JoinMetrics m;
  j.join(nullptr, nullptr, 0, out, &m);
  EXPECT_TRUE(out.point.empty());
  EXPECT_EQ(m.calls, 1U);
  EXPECT_EQ(m.points, 0U);
  const double nan = std::numeric_limits<double>::quiet_NaN();
  EXPECT_THROW(PolygonJoin({Polygon{}}, 7), std::invalid_argument);
  EXPECT_THROW(PolygonJoin({Polygon{{{{0, 0}, {1, 0}}}}}, 7), std::invalid_argument);
  EXPECT_THROW(PolygonJoin({Polygon{{{{0, 0}, {1, 0}, {nan, 1}}}}}, 7), std::invalid_argument);
  EXPECT_THROW(PolygonJoin({Polygon{{{{0, 0}, {181, 0}, {0, 1}}}}}, 7), std::invalid_argument);
  EXPECT_THROW(PolygonJoin(sample_polygons(), 16), std::invalid_argument);
}
