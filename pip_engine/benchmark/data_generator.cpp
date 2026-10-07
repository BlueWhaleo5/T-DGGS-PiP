#include "data_generator.hpp"

#include <algorithm>
#include <cmath>
#include <random>

namespace pip::gen {
namespace {
constexpr double kTwoPi = 6.28318530717958647692;

std::vector<Point> star_ring(std::size_t n, std::mt19937_64& rng, double cx, double cy, double r, double jitter) {
  std::uniform_real_distribution<double> ang(0.0, kTwoPi), j(-1.0, 1.0);
  std::vector<double> a(n);
  for (auto& v : a) v = ang(rng);
  std::sort(a.begin(), a.end());
  // loại góc trùng để giữ đa giác đơn
  a.erase(std::unique(a.begin(), a.end()), a.end());
  std::vector<Point> ring;
  ring.reserve(a.size());
  for (double t : a) {
    const double rad = r * (1.0 + jitter * j(rng));
    ring.push_back({cx + rad * std::cos(t), cy + rad * std::sin(t)});
  }
  return ring;
}
// Vòng "bờ biển fractal" đúng n đỉnh, ĐƠN THEO XÂY DỰNG: đa giác hình sao quanh (cx, cy) với bán kính R(θ) là chuỗi fractal
// (dịch chuyển điểm giữa 1 chiều, độ trơn Hurst H = 0.75 nên đồ thị R(θ) có chiều fractal 1.25). Các góc θ tăng nghiêm ngặt
// và mọi bước góc < π, bán kính > 0 => đa giác hình sao => luôn là đa giác đơn (dịch chuyển điểm giữa theo pháp tuyến với biên
// độ ∝ độ dài thì KHÔNG đảm bảo: góc tại đỉnh trôi ngẫu nhiên qua các cấp và cạnh tự cắt, đã gặp ở bản thử đầu).
// s0 = biên độ tương đối ở cấp thô; biên độ giảm 2^-H mỗi cấp. R(θ) kẹp trong [rmin_frac·r, 1.7·r].
std::vector<Point> fractal_ring(std::size_t n, std::mt19937_64& rng, double cx, double cy, double r, double s0, double rmin_frac) {
  constexpr double kHurst = 0.75;
  std::normal_distribution<double> nd(0.0, 1.0);
  struct P {
    double th, rad;
  };
  auto clampr = [&](double v) { return std::clamp(v, rmin_frac * r, 1.7 * r); };
  n = std::max<std::size_t>(n, 3);
  const std::size_t n0 = std::min<std::size_t>(n, 8);
  std::vector<P> pts;
  pts.reserve(n);
  for (std::size_t i = 0; i < n0; ++i)
    pts.push_back({kTwoPi * static_cast<double>(i) / static_cast<double>(n0), clampr(r * (1.0 + s0 * nd(rng)))});
  for (int level = 1; pts.size() < n; ++level) {
    const std::size_t m = pts.size(), need = n - m;
    const double amp = s0 * r * std::pow(2.0, -kHurst * level);
    std::vector<P> next;
    next.reserve(m + std::min(need, m));
    for (std::size_t i = 0; i < m; ++i) {
      const P a = pts[i], b = pts[(i + 1) % m];
      next.push_back(a);
      const bool split = need >= m || ((i + 1) * need / m > i * need / m);  // đúng min(need, m) cạnh được chia, rải đều
      if (!split) continue;
      const double thb = (i + 1 == m) ? kTwoPi : b.th;  // cạnh khép vòng: góc đích là 2π
      next.push_back({0.5 * (a.th + thb), clampr(0.5 * (a.rad + b.rad) + amp * nd(rng))});
    }
    pts.swap(next);
  }
  std::vector<Point> ring;
  ring.reserve(pts.size());
  for (const P& p : pts) ring.push_back({cx + p.rad * std::cos(p.th), cy + p.rad * std::sin(p.th)});
  return ring;
}
}  // namespace

Polygon make_fractal_polygon(std::size_t n_vertices, std::uint64_t seed, double cx, double cy, double r, double roughness,
                             std::size_t n_holes, std::size_t hole_vertices) {
  std::mt19937_64 rng(seed);
  Polygon poly;
  const bool holes = n_holes > 0 && hole_vertices >= 3;
  poly.rings.push_back(fractal_ring(n_vertices, rng, cx, cy, r, roughness, holes ? 0.7 : 0.3));  // có lỗ: giữ vòng ngoài >= 0.7·r
  for (std::size_t h = 0; h < n_holes && hole_vertices >= 3; ++h) {
    const double ang = kTwoPi * (static_cast<double>(h) + 0.5) / static_cast<double>(n_holes);
    poly.rings.push_back(
        fractal_ring(hole_vertices, rng, cx + 0.45 * r * std::cos(ang), cy + 0.45 * r * std::sin(ang), 0.08 * r, roughness, 0.3));
  }
  return poly;
}

Polygon make_star_polygon(std::size_t n_vertices, std::uint64_t seed, double cx, double cy, double r, double jitter,
                          std::size_t n_holes, std::size_t hole_vertices) {
  std::mt19937_64 rng(seed);
  Polygon poly;
  poly.rings.push_back(star_ring(std::max<std::size_t>(n_vertices, 3), rng, cx, cy, r, jitter));
  // Lỗ đặt trên các vòng tròn đồng tâm không chồng nhau: tâm ở bán kính 0.5·r·(1-jitter),
  // bán kính lỗ tối đa 0.1·r·(1-jitter)·(1+0.3) — các lỗ cách đều theo góc.
  const double rin = r * (1.0 - jitter);
  for (std::size_t h = 0; h < n_holes; ++h) {
    const double ang = kTwoPi * static_cast<double>(h) / static_cast<double>(std::max<std::size_t>(n_holes, 1));
    const double hr = 0.1 * rin / std::max(1.0, static_cast<double>(n_holes) / 4.0);
    const double hx = cx + 0.5 * rin * std::cos(ang), hy = cy + 0.5 * rin * std::sin(ang);
    poly.rings.push_back(star_ring(std::max<std::size_t>(hole_vertices, 3), rng, hx, hy, hr, 0.3));
  }
  return poly;
}

std::vector<Point> make_uniform_points(const BBox& box, std::size_t n, std::uint64_t seed) {
  std::mt19937_64 rng(seed);
  std::uniform_real_distribution<double> ux(box.xmin, box.xmax), uy(box.ymin, box.ymax);
  std::vector<Point> pts(n);
  for (auto& p : pts) p = {ux(rng), uy(rng)};
  return pts;
}

std::vector<Point> make_boundary_points(const Polygon& poly, std::size_t n, std::uint64_t seed) {
  return make_boundary_points_k(poly, n, seed, 1, 14);
}

// Miền lon/lat hợp lệ. H3 gập kinh độ theo chu kỳ và vĩ độ qua cực, còn ground truth là PHẲNG ⇒ một điểm ngoài miền (vd. lon = -180.37) có
// thể bị DGGS coi là «trong» (nó trùng 179.63) trong khi đa giác phẳng nói «ngoài». Đầu vào như vậy nằm ngoài hợp đồng của engine nên
// bộ sinh điểm KHÔNG ĐƯỢC tạo ra (lần chạy Pha 5 đầu tiên gặp đúng 1 điểm như thế trong 2M điểm cụm quanh USA, hộp bao rộng ~360°).
static inline bool in_domain(double x, double y) { return x >= -180.0 && x <= 180.0 && y >= -90.0 && y <= 90.0; }

std::vector<Point> make_cluster_points(const Polygon& poly, std::size_t n, std::uint64_t seed, std::size_t n_clusters,
                                       double sigma_frac) {
  std::vector<Point> verts;
  for (const auto& ring : poly.rings) verts.insert(verts.end(), ring.begin(), ring.end());
  std::vector<Point> pts;
  if (verts.empty() || n_clusters == 0) return pts;
  const BBox box = poly.bbox();
  const double sigma = sigma_frac * std::max(box.xmax - box.xmin, box.ymax - box.ymin);
  std::mt19937_64 rng(seed);
  std::uniform_int_distribution<std::size_t> pick_vertex(0, verts.size() - 1), pick_cluster(0, n_clusters - 1);
  std::uniform_real_distribution<double> u01(0.0, 1.0), ux(box.xmin, box.xmax), uy(box.ymin, box.ymax);
  std::normal_distribution<double> nd(0.0, 1.0);
  std::vector<Point> centers(n_clusters);
  for (auto& c : centers) c = verts[pick_vertex(rng)];
  pts.reserve(n);
  for (std::size_t i = 0; i < n; ++i) {
    if (u01(rng) < 0.1) {
      pts.push_back({ux(rng), uy(rng)});
    } else {
      const Point& c = centers[pick_cluster(rng)];
      Point q{c.x + sigma * nd(rng), c.y + sigma * nd(rng)};
      for (int tries = 0; tries < 64 && !in_domain(q.x, q.y); ++tries) q = {c.x + sigma * nd(rng), c.y + sigma * nd(rng)};  // bốc lại phần đuôi tràn miền
      if (!in_domain(q.x, q.y)) q = {std::clamp(q.x, -180.0, 180.0), std::clamp(q.y, -90.0, 90.0)};
      pts.push_back(q);
    }
  }
  return pts;
}

void fill_fibonacci_soa(std::size_t n, double* lon, double* lat) {
  constexpr double kRad2Deg = 180.0 / 3.14159265358979323846;
  const double golden = 180.0 * (3.0 - std::sqrt(5.0));  // góc vàng, độ (~137.508°)
  for (std::size_t i = 0; i < n; ++i) {
    const double z = 1.0 - (2.0 * static_cast<double>(i) + 1.0) / static_cast<double>(n);
    lat[i] = std::asin(z) * kRad2Deg;
    lon[i] = std::fmod(static_cast<double>(i) * golden, 360.0) - 180.0;
  }
}

std::vector<Point> pick_inside(const BBox& box, std::size_t k, std::uint64_t seed, bool (*inside)(const void*, Point), const void* ctx) {
  std::mt19937_64 rng(seed);
  std::uniform_real_distribution<double> ux(box.xmin, box.xmax), uy(box.ymin, box.ymax);
  std::vector<Point> c;
  for (std::size_t tries = 0; c.size() < k && tries < 1'000'000; ++tries) {
    const Point p{ux(rng), uy(rng)};
    if (inside(ctx, p)) c.push_back(p);
  }
  return c;
}

std::vector<Point> make_urban_points_impl(const BBox& box, const std::vector<Point>& centers, std::size_t n, std::uint64_t seed,
                                          double sigma_frac) {
  constexpr double kDeg2Rad = 3.14159265358979323846 / 180.0;
  std::vector<Point> pts;
  if (centers.empty()) return pts;
  const double ymid = 0.5 * (box.ymin + box.ymax), cosy = std::max(0.05, std::cos(ymid * kDeg2Rad));
  // đường chéo hộp bao theo «độ vĩ tuyến» (kinh độ quy đổi bằng cos(vĩ độ giữa)), nên sigma đẳng hướng theo km
  const double diag = std::hypot((box.xmax - box.xmin) * cosy, box.ymax - box.ymin);
  const double sy = sigma_frac * diag, sx = sy / cosy;
  std::mt19937_64 rng(seed);
  std::uniform_int_distribution<std::size_t> pick(0, centers.size() - 1);
  std::normal_distribution<double> nd(0.0, 1.0);
  pts.reserve(n);
  for (std::size_t i = 0; i < n; ++i) {
    const Point& c = centers[pick(rng)];
    Point q{c.x + sx * nd(rng), c.y + sy * nd(rng)};
    for (int tries = 0; tries < 64 && !in_domain(q.x, q.y); ++tries) q = {c.x + sx * nd(rng), c.y + sy * nd(rng)};
    if (!in_domain(q.x, q.y)) q = {std::clamp(q.x, -180.0, 180.0), std::clamp(q.y, -90.0, 90.0)};
    pts.push_back(q);
  }
  return pts;
}

void fill_uniform_soa(const BBox& box, std::size_t n, std::uint64_t seed, double* lon, double* lat) {
  std::mt19937_64 rng(seed);
  std::uniform_real_distribution<double> ux(box.xmin, box.xmax), uy(box.ymin, box.ymax);
  for (std::size_t i = 0; i < n; ++i) {
    lon[i] = ux(rng);
    lat[i] = uy(rng);
  }
}

void fill_soa_from_points(const std::vector<Point>& pts, double* lon, double* lat) {
  for (std::size_t i = 0; i < pts.size(); ++i) {
    lon[i] = pts[i].x;
    lat[i] = pts[i].y;
  }
}

std::vector<Point> make_boundary_points_k(const Polygon& poly, std::size_t n, std::uint64_t seed, int kmin, int kmax,
                                          std::vector<std::uint8_t>* kinds) {
  std::vector<Edge> edges;
  for_each_edge(poly, [&](const Edge& e) { edges.push_back(e); });
  std::vector<Point> pts;
  if (edges.empty()) return pts;
  pts.reserve(n);
  if (kinds != nullptr) kinds->clear();
  std::mt19937_64 rng(seed);
  std::uniform_real_distribution<double> u01(0.0, 1.0);
  std::uniform_int_distribution<std::size_t> pick(0, edges.size() - 1);
  std::uniform_int_distribution<int> kdist(kmin, kmax);
  for (std::size_t i = 0; i < n; ++i) {
    const Edge& e = edges[pick(rng)];
    const double mode = u01(rng);
    if (mode < 0.1) {  // đúng đỉnh
      pts.push_back(u01(rng) < 0.5 ? Point{e.x0, e.y0} : Point{e.x1, e.y1});
      if (kinds != nullptr) kinds->push_back(kOnVertex);
      continue;
    }
    const double t = u01(rng);
    Point q{e.x0 + t * (e.x1 - e.x0), e.y0 + t * (e.y1 - e.y0)};
    if (mode >= 0.2) {  // lệch pháp tuyến ±10^-k
      const double dx = e.x1 - e.x0, dy = e.y1 - e.y0;
      const double len = std::hypot(dx, dy);
      const double off = std::pow(10.0, -kdist(rng)) * (u01(rng) < 0.5 ? -1.0 : 1.0);
      Point o{q.x + (-dy / len * off), q.y + dx / len * off};
      if (!in_domain(o.x, o.y)) o = {q.x - (-dy / len * off), q.y - dx / len * off};  // cạnh nằm trên ±180° / ±90°: lật sang phía còn trong miền
      q = o;
    }
    pts.push_back(q);
    if (kinds != nullptr) kinds->push_back(mode >= 0.2 ? kOffset : kOnEdge);
  }
  return pts;
}

}  // namespace pip::gen
