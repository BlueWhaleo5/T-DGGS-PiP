#include "pip/dggs/delta_bound.hpp"

#include <h3api.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <random>

#include "pip/dggs/h3_face_tables.hpp"

namespace pip {
namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kRad2Deg = 180.0 / kPi;

using Vec3 = std::array<double, 3>;

Vec3 to_vec(const LatLng& p) {
  return {std::cos(p.lat) * std::cos(p.lng), std::cos(p.lat) * std::sin(p.lng), std::sin(p.lat)};
}

Vec3 slerp(const Vec3& a, const Vec3& b, double t) {
  const double dot = std::clamp(a[0] * b[0] + a[1] * b[1] + a[2] * b[2], -1.0, 1.0);
  const double omega = std::acos(dot);
  if (omega < 1e-15) return a;
  const double sa = std::sin((1 - t) * omega) / std::sin(omega);
  const double sb = std::sin(t * omega) / std::sin(omega);
  return {sa * a[0] + sb * b[0], sa * a[1] + sb * b[1], sa * a[2] + sb * b[2]};
}

// khoảng cách từ q tới đoạn [a,b] trong mặt phẳng
// Góc (rad) từ điểm đơn vị v tới tâm mặt icosahedron gần nó nhất. Tính qua dây cung (hiệu tọa độ) chứ không qua acos của tích vô hướng,
// vì chính phép acos đó mất chính xác khi góc nhỏ.
double angle_to_nearest_face_centre(const Vec3& v) {
  double best = 1e300;
  for (int f = 0; f < 20; ++f) {
    const double dx = v[0] - h3tab::kTab[0][0][f], dy = v[1] - h3tab::kTab[0][1][f], dz = v[2] - h3tab::kTab[0][2][f];
    best = std::min(best, dx * dx + dy * dy + dz * dz);
  }
  return 2.0 * std::asin(std::min(1.0, 0.5 * std::sqrt(best)));
}

// §25. Độ nới (rad) cho sai số của latLngToCell quanh tâm mặt: libh3 tính góc r từ điểm tới tâm mặt bằng acos(1 − sqd/2) (_geoToHex2d), và
// phép trừ 1 − sqd/2 làm tròn tới u/2, nên r sai tới ~u / sin r theo phương bán kính — latLngToCell có thể gán cho ô c một điểm nằm NGOÀI
// vùng cellToBoundary(c) chừng đó (đo ở tools/exactness_probe: hằng số ≤ 1; ở res 15 sát tâm mặt là ~6e-8°, gấp 50 lần kCellBoxMarginDeg).
// Nới thêm kCellBoxAcosK · u / sin(r_min), r_min = cận dưới của góc từ một điểm bất kỳ trên biên ô tới tâm mặt gần nó nhất:
//   - rẻ: r(đỉnh 0) − nửa chu vi (mọi điểm trên biên cách đỉnh 0 không quá nửa chu vi; r(đỉnh 0) là min trên cả 20 tâm mặt);
//   - ô ở gần một tâm mặt (cận rẻ < kNearCentreRad): min theo đỉnh − nửa cạnh dài nhất (điểm trên cạnh cách một đầu mút ≤ nửa cạnh).
// Trả −1 nếu không có cận dương (không xảy ra với ô H3: ô chứa tâm mặt có r_min ≈ nửa bán kính ngoại tiếp) → ô đi đường Fallback.
double acos_pad_rad(const CellBoundary& cb, const double* theta) {
  constexpr double kUnitRoundoff = 1.1102230246251565e-16;  // u = 2^-53
  constexpr double kNearCentreRad = 1e-3;
  double perimeter = 0.0, longest = 0.0;
  for (int i = 0; i < cb.numVerts; ++i) perimeter += theta[i], longest = std::max(longest, theta[i]);
  double r_min = angle_to_nearest_face_centre(to_vec(cb.verts[0])) - 0.5 * perimeter;
  if (r_min < kNearCentreRad) {
    r_min = 1e300;
    for (int i = 0; i < cb.numVerts; ++i) r_min = std::min(r_min, angle_to_nearest_face_centre(to_vec(cb.verts[i])));
    r_min -= 0.5 * longest;
    if (!(r_min > 0.0)) return -1.0;
  }
  return kCellBoxAcosK * kUnitRoundoff / std::sin(std::min(r_min, 1.5));
}

double dist_to_segment(double qx, double qy, double ax, double ay, double bx, double by) {
  const double dx = bx - ax, dy = by - ay;
  const double len2 = dx * dx + dy * dy;
  double t = len2 > 0 ? ((qx - ax) * dx + (qy - ay) * dy) / len2 : 0.0;
  t = std::clamp(t, 0.0, 1.0);
  return std::hypot(qx - (ax + t * dx), qy - (ay + t * dy));
}

}  // namespace

double estimate_delta_deg(int res, std::size_t n_cells, std::uint64_t seed, double safety_factor) {
  std::mt19937_64 rng(seed);
  std::uniform_real_distribution<double> u01(0.0, 1.0);
  double max_dev = 0.0;
  constexpr int kSamples = 16;

  for (std::size_t i = 0; i < n_cells; ++i) {
    // điểm ngẫu nhiên đều trên cầu
    LatLng ll{std::asin(2.0 * u01(rng) - 1.0), (2.0 * u01(rng) - 1.0) * kPi};
    H3Index cell;
    if (latLngToCell(&ll, res, &cell) != E_SUCCESS) continue;
    CellBoundary cb;
    if (cellToBoundary(cell, &cb) != E_SUCCESS || cb.numVerts < 3) continue;

    // bỏ ô cắt antimeridian (độ rộng lon > 180°) — xử lý riêng ngoài phạm vi engine
    double lmin = 1e9, lmax = -1e9;
    for (int k = 0; k < cb.numVerts; ++k) {
      lmin = std::min(lmin, cb.verts[k].lng);
      lmax = std::max(lmax, cb.verts[k].lng);
    }
    if ((lmax - lmin) * kRad2Deg > 180.0) continue;

    for (int k = 0; k < cb.numVerts; ++k) {
      const LatLng& a = cb.verts[k];
      const LatLng& b = cb.verts[(k + 1) % cb.numVerts];
      const double ax = a.lng * kRad2Deg, ay = a.lat * kRad2Deg;
      const double bx = b.lng * kRad2Deg, by = b.lat * kRad2Deg;
      const Vec3 va = to_vec(a), vb = to_vec(b);
      for (int s = 1; s < kSamples; ++s) {
        const Vec3 v = slerp(va, vb, static_cast<double>(s) / kSamples);
        const double qy = std::asin(std::clamp(v[2], -1.0, 1.0)) * kRad2Deg;
        const double qx = std::atan2(v[1], v[0]) * kRad2Deg;
        max_dev = std::max(max_dev, dist_to_segment(qx, qy, ax, ay, bx, by));
      }
    }
  }
  return max_dev * safety_factor;
}

bool cell_box_deg(CellId c, BBox& out, double* pad_deg) {
  CellBoundary cb;
  if (cellToBoundary(c, &cb) != E_SUCCESS || cb.numVerts < 3) return false;
  const int nv = cb.numVerts;
  double lng_min = 1e300, lng_max = -1e300, lat_min = 1e300, lat_max = -1e300, abs_min = 1e300;
  for (int i = 0; i < nv; ++i) {
    const double x = cb.verts[i].lng, y = cb.verts[i].lat;
    lng_min = std::min(lng_min, x);
    lng_max = std::max(lng_max, x);
    lat_min = std::min(lat_min, y);
    lat_max = std::max(lat_max, y);
    abs_min = std::min(abs_min, std::fabs(y));
  }
  if ((lng_max - lng_min) * kRad2Deg > 180.0) return false;  // cắt antimeridian: hộp phẳng vô nghĩa
  // Độ dài cung θ_e ≤ |Δφ| + cos(φ_min)·|Δλ| (đi dọc kinh tuyến rồi dọc vĩ tuyến xa xích đạo hơn: không ngắn hơn cung tròn lớn; mọi đỉnh của ô
  // có |φ| ≥ abs_min nên cos của chúng ≤ cos(abs_min)). Mọi điểm trên cung cách một đầu mút ≤ θ_e / 2 nên |φ| ≤ max(|φ1|, |φ2|) + θ_e / 2.
  const double cos_min = std::cos(abs_min);
  double theta[MAX_CELL_BNDRY_VERTS];
  double reach = 0.0;  // chặn trên của |φ| trên mọi cạnh của ô (radian)
  for (int i = 0; i < nv; ++i) {
    const LatLng& a = cb.verts[i];
    const LatLng& e = cb.verts[(i + 1) % nv];
    theta[i] = std::fabs(e.lat - a.lat) + cos_min * std::fabs(e.lng - a.lng);
    reach = std::max(reach, std::max(std::fabs(a.lat), std::fabs(e.lat)) + 0.5 * theta[i]);
  }
  if (reach * kRad2Deg >= 89.0) return false;  // cạnh có thể chạm quá 89°: như §1–§18, đi đường Fallback
  // Dọc cung tròn lớn tham số theo độ dài cung, φ'' = −sin²α · tan φ (α: phương vị), nên |φ''| ≤ K = tan(reach); một hàm có |f''| ≤ K lệch
  // khỏi đoạn thẳng nối hai đầu mút tối đa K θ² / 8. Kinh độ đơn điệu dọc cung (không qua cực) nên khoảng kinh độ = khoảng của các đỉnh.
  const double k8 = std::tan(reach) / 8.0;
  for (int i = 0; i < nv; ++i) {
    const double ya = cb.verts[i].lat, ye = cb.verts[(i + 1) % nv].lat;
    const double bulge = k8 * theta[i] * theta[i];
    lat_min = std::min(lat_min, std::min(ya, ye) - bulge);
    lat_max = std::max(lat_max, std::max(ya, ye) + bulge);
  }
  const double x0 = lng_min * kRad2Deg, x1 = lng_max * kRad2Deg, y0 = lat_min * kRad2Deg, y1 = lat_max * kRad2Deg;
  const double acos_pad = acos_pad_rad(cb, theta);
  if (acos_pad < 0.0) return false;
  // Số hạng acos là độ dịch theo cung; một cung δ ở vĩ độ φ là δ / cos φ độ kinh. Dùng chung một độ nới cho cả hai trục (thừa cho vĩ độ).
  const double pad = kCellBoxMarginDeg + kCellBoxMarginRel * std::max(x1 - x0, y1 - y0) + acos_pad * kRad2Deg / std::cos(reach);
  out = {x0 - pad, y0 - pad, x1 + pad, y1 + pad};
  if (pad_deg) *pad_deg = pad;
  return true;
}

}  // namespace pip
