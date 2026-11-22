#include "pip/dggs/resolution_advisor.hpp"

#include <h3api.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstring>
#include <limits>
#include <vector>

#include "pip/core/accelerated_pip.hpp"
#include "pip/core/parallel.hpp"
#include "pip/dggs/tri_state_grid.hpp"

namespace pip {
namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kDeg2Rad = kPi / 180.0;
constexpr double kKmPerDeg = 111.32;

// ---- Hằng số hiệu chỉnh (spec §27.4; laptop AVX2, một luồng, bố cục Succinct + lưới thô, như mặc định của TriStateOptions) -------------
// β(r) = N_bnd · e(r) / L và ι(r) = N_in · a(r) / A: trung vị trên 11 đa giác Natural Earth (res 13–15 lấy như res 12).
constexpr double kBeta[16] = {0.21, 0.24, 0.31, 0.43, 0.45, 0.57, 0.74, 0.87, 0.90, 0.91, 0.95, 0.97, 0.95, 0.95, 0.95, 0.95};
constexpr double kIota[16] = {0.0, 0.0, 0.0, 0.23, 0.51, 0.79, 0.90, 0.93, 0.94, 0.97, 1.07, 1.08, 1.09, 1.09, 1.09, 1.09};
// Dựng (giây): bình phương tối thiểu không âm, trọng số sai số tương đối.
constexpr double kBuildPerVertex = 6.985e-7, kBuildPerBoundary = 3.288e-6, kBuildPerInterior = 2.55e-8, kBuildPerBoundarySqrtK = 2.921e-6;
// Truy vấn (giây / điểm trong hộp bao).
constexpr double kQueryBase = 11.03e-9, kQueryCoarseMiss = 27.24e-9, kQueryBoundarySqrtK = 3.641e-9;
// Bộ nhớ (byte).
constexpr double kRamBase = 13620.0, kRamPerVertex = 35.26, kRamPerBoundary = 63.88, kRamPerInterior = 0.7992;
// Tăng tốc theo số luồng (§14, §18: 12 luồng truy vấn ×5–6, dựng ×3.2–4.8): T^0.7 và T^0.6. Nhiều đa giác dựng song song theo đa giác: T^0.8.
constexpr double kQueryThreadExp = 0.7, kBuildThreadExp = 0.6, kMultiBuildThreadExp = 0.8;

double edge_km(int r) {
  double e = 0.0;
  getHexagonEdgeLengthAvgKm(r, &e);
  return e;
}
double cell_area_km2(int r) {
  double a = 0.0;
  getHexagonAreaAvgKm2(r, &a);
  return a;
}
double boundary_cells(const PolygonShape& s, int r) { return std::max(1.0, kBeta[r] * s.perimeter_km / edge_km(r)); }
double boundary_share(const PolygonShape& s, int r) {
  return std::min(1.0, boundary_cells(s, r) * cell_area_km2(r) / std::max(s.bbox_area_km2, 1e-12));
}
double speedup(unsigned threads, double exponent) { return std::pow(static_cast<double>(resolve_threads(threads)), exponent); }
double now_s() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

}  // namespace

PolygonShape measure_shape(const Polygon& poly) {
  PolygonShape s;
  for (const auto& ring : poly.rings) {
    const std::size_t n = ring.size();
    s.vertices += n;
    double twice = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
      const Point a = ring[i], b = ring[(i + 1) % n];
      const double mid = 0.5 * (a.y + b.y) * kDeg2Rad;
      s.perimeter_km += std::hypot((b.x - a.x) * std::cos(mid) * kKmPerDeg, (b.y - a.y) * kKmPerDeg);
      const double ax = a.x * std::cos(a.y * kDeg2Rad), bx = b.x * std::cos(b.y * kDeg2Rad);  // sinusoidal (độ quy đổi)
      twice += ax * b.y - bx * a.y;
    }
    s.area_km2 += 0.5 * std::fabs(twice) * kKmPerDeg * kKmPerDeg;
  }
  s.bbox = poly.bbox();
  if (s.vertices != 0) {
    const double mid = 0.5 * (s.bbox.ymin + s.bbox.ymax) * kDeg2Rad;
    s.bbox_area_km2 = (s.bbox.xmax - s.bbox.xmin) * kKmPerDeg * (s.bbox.ymax - s.bbox.ymin) * kKmPerDeg * std::cos(mid);
  }
  return s;
}

ResolutionEstimate estimate_resolution(const PolygonShape& s, int res, const AdvisorOptions& o) {
  ResolutionEstimate e;
  res = std::clamp(res, 0, 15);
  e.res = res;
  e.n_boundary = boundary_cells(s, res);
  e.n_interior = kIota[res] * s.area_km2 / cell_area_km2(res);
  e.p_boundary = boundary_share(s, res);
  e.edges_per_cell = std::max(1.0, static_cast<double>(s.vertices) / e.n_boundary);
  const double sk = std::sqrt(e.edges_per_cell);
  const double coarse_miss = res >= 2 ? boundary_share(s, res - 2) : 1.0;
  e.build_seconds = (kBuildPerVertex * static_cast<double>(s.vertices) + kBuildPerBoundary * e.n_boundary + kBuildPerInterior * e.n_interior +
                     kBuildPerBoundarySqrtK * e.n_boundary * sk) /
                    speedup(o.build_threads, kBuildThreadExp);
  e.query_seconds = std::max(0.0, o.expected_points) * (kQueryBase + kQueryCoarseMiss * coarse_miss + kQueryBoundarySqrtK * e.p_boundary * sk) /
                    speedup(o.query_threads, kQueryThreadExp);
  e.ram_bytes = kRamBase + kRamPerVertex * static_cast<double>(s.vertices) + kRamPerBoundary * e.n_boundary + kRamPerInterior * e.n_interior;
  return e;
}

namespace {
template <class Est>
ResolutionEstimate pick(const AdvisorOptions& o, Est&& est) {
  const int lo = std::clamp(o.min_res, 0, 15), hi = std::clamp(std::max(o.max_res, lo), 0, 15);
  ResolutionEstimate best = est(lo);  // res thô nhất: phương án cuối nếu mọi res vượt ngân sách bộ nhớ
  bool fits = o.ram_budget_bytes == 0 || best.ram_bytes <= static_cast<double>(o.ram_budget_bytes);
  for (int r = lo + 1; r <= hi; ++r) {
    const ResolutionEstimate e = est(r);
    if (o.ram_budget_bytes != 0 && e.ram_bytes > static_cast<double>(o.ram_budget_bytes)) continue;
    if (!fits || e.total_seconds() < best.total_seconds()) {
      best = e;
      fits = true;
    }
  }
  return best;
}
}  // namespace

ResolutionEstimate advise_resolution(const PolygonShape& s, const AdvisorOptions& o) {
  return pick(o, [&](int r) { return estimate_resolution(s, r, o); });
}

ResolutionEstimate advise_resolution(const std::vector<PolygonShape>& shapes, const AdvisorOptions& o) {
  BBox u{1e300, 1e300, -1e300, -1e300};
  for (const PolygonShape& s : shapes) {
    u.xmin = std::min(u.xmin, s.bbox.xmin);
    u.ymin = std::min(u.ymin, s.bbox.ymin);
    u.xmax = std::max(u.xmax, s.bbox.xmax);
    u.ymax = std::max(u.ymax, s.bbox.ymax);
  }
  const double u_area = shapes.empty() ? 1.0
                                       : std::max(1e-12, (u.xmax - u.xmin) * kKmPerDeg * (u.ymax - u.ymin) * kKmPerDeg *
                                                             std::cos(0.5 * (u.ymin + u.ymax) * kDeg2Rad));
  const double build_scale =
      std::pow(static_cast<double>(std::min<std::size_t>(resolve_threads(o.build_threads), std::max<std::size_t>(shapes.size(), 1))),
               kMultiBuildThreadExp);
  return pick(o, [&](int r) {
    ResolutionEstimate t;
    t.res = r;
    for (const PolygonShape& s : shapes) {
      AdvisorOptions oi = o;
      oi.build_threads = 1;
      oi.expected_points = o.expected_points * std::min(1.0, s.bbox_area_km2 / u_area);
      const ResolutionEstimate e = estimate_resolution(s, r, oi);
      t.n_boundary += e.n_boundary;
      t.n_interior += e.n_interior;
      t.build_seconds += e.build_seconds;
      t.query_seconds += e.query_seconds;
      t.ram_bytes += e.ram_bytes;
    }
    t.build_seconds /= build_scale;
    return t;
  });
}

unsigned suggest_build_threads(const PolygonShape& s, int res, unsigned threads) {
  AdvisorOptions one;
  one.build_threads = 1;
  one.expected_points = 0.0;
  return estimate_resolution(s, res, one).build_seconds > 2e-3 ? resolve_threads(threads) : 1U;
}

void contains_oneshot(const Polygon& poly, const double* lon, const double* lat, std::size_t n, std::uint8_t* out, unsigned threads,
                      OneshotStats* stats) {
  OneshotStats st;
  const unsigned T = resolve_threads(threads);
  const BBox bb = poly.bbox();
  // 1. Lọc hộp bao (song song theo khúc khi nhiều điểm): điểm ngoài hộp bao cho 0; giữ chỉ số (trong khúc) của điểm trong hộp bao.
  constexpr std::size_t kChunk = kParallelChunk;
  const std::size_t K = n == 0 ? 0 : (n - 1) / kChunk + 1;
  std::vector<std::vector<std::uint32_t>> parts(K);
  parallel_chunks(n, kChunk, n >= (std::size_t{1} << 17) ? T : 1U, [&](unsigned, std::size_t a, std::size_t e) {
    for (std::size_t c0 = a; c0 < e; c0 += kChunk) {
      const std::size_t c1 = std::min(e, c0 + kChunk);
      std::vector<std::uint32_t>& v = parts[c0 / kChunk];
      std::memset(out + c0, 0, c1 - c0);
      for (std::size_t i = c0; i < c1; ++i)
        if (bb.contains({lon[i], lat[i]})) v.push_back(static_cast<std::uint32_t>(i - c0));
    }
  });
  std::size_t nb = 0;
  for (const auto& v : parts) nb += v.size();
  st.in_bbox = nb;
  if (nb == 0) {
    if (stats != nullptr) *stats = st;
    return;
  }
  const bool dense = nb * 4 >= n * 3;
  std::vector<std::size_t> sel;  // điểm trong hộp bao theo thứ tự (chỉ khi thưa: nén)
  auto for_selected = [&](auto&& f) {  // f(thứ tự j, chỉ số điểm i), dừng khi f trả false
    std::size_t j = 0;
    for (std::size_t c = 0; c < K; ++c)
      for (std::uint32_t off : parts[c])
        if (!f(j++, c * kChunk + off)) return;
  };
  if (!dense) {
    sel.reserve(nb);
    for_selected([&](std::size_t, std::size_t i) {
      sel.push_back(i);
      return true;
    });
    std::vector<std::vector<std::uint32_t>>().swap(parts);
  }

  // 2. Đo thật kiểm exact trên mẫu (đáp án của mẫu được giữ).
  const AcceleratedPip ap(poly);
  const std::size_t ns = std::min<std::size_t>(nb, 512);
  const double t0 = now_s();
  if (dense) {
    for_selected([&](std::size_t j, std::size_t i) {
      if (j >= ns) return false;
      out[i] = ap.contains({lon[i], lat[i]}) ? 1 : 0;
      return true;
    });
  } else {
    for (std::size_t j = 0; j < ns; ++j) out[sel[j]] = ap.contains({lon[sel[j]], lat[sel[j]]}) ? 1 : 0;
  }
  const double t_pip = (now_s() - t0) / static_cast<double>(ns);
  st.pip_ns_per_point = t_pip * 1e9;

  // 3. Mô hình: chỉ mục ở r* hay kiểm exact phần còn lại.
  AdvisorOptions ao;
  ao.expected_points = static_cast<double>(nb);
  ao.build_threads = T;
  ao.query_threads = T;
  const ResolutionEstimate est = advise_resolution(measure_shape(poly), ao);
  st.res = est.res;
  st.model_total_seconds = est.total_seconds();
  const double pip_rest = static_cast<double>(nb - ns) * t_pip / std::pow(static_cast<double>(T), kQueryThreadExp);
  if (pip_rest < 0.9 * est.total_seconds()) {
    if (dense) {
      parallel_chunks(n, kChunk, T, [&](unsigned, std::size_t a, std::size_t e) {
        for (std::size_t i = a; i < e; ++i)
          if (bb.contains({lon[i], lat[i]})) out[i] = ap.contains({lon[i], lat[i]}) ? 1 : 0;
      });
    } else {
      parallel_chunks(nb - ns, kChunk, T, [&](unsigned, std::size_t a, std::size_t e) {
        for (std::size_t j = ns + a; j < ns + e; ++j) out[sel[j]] = ap.contains({lon[sel[j]], lat[sel[j]]}) ? 1 : 0;
      });
    }
    if (stats != nullptr) *stats = st;
    return;
  }

  // 4. Dựng chỉ mục ở r* rồi truy vấn lô.
  st.used_index = true;
  TriStateOptions to;
  to.build_threads = suggest_build_threads(measure_shape(poly), est.res, T);
  to.bbox_filter = dense;  // thưa: phần nén đã nằm trong hộp bao
  const TriStateIndex idx = TriStateIndex::build(poly, est.res, to);
  if (dense) {
    idx.contains_batch_mt(lon, lat, n, out, T);
  } else {
    std::vector<double> glon(nb), glat(nb);
    std::vector<std::uint8_t> gout(nb);
    for (std::size_t j = 0; j < nb; ++j) {
      glon[j] = lon[sel[j]];
      glat[j] = lat[sel[j]];
    }
    idx.contains_batch_mt(glon.data(), glat.data(), nb, gout.data(), T);
    for (std::size_t j = 0; j < nb; ++j) out[sel[j]] = gout[j];
  }
  if (stats != nullptr) *stats = st;
}

}  // namespace pip
