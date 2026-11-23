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
double acos_pad_rad(const LatLng* verts, int nv, const double* theta) {
  constexpr double kUnitRoundoff = 1.1102230246251565e-16;  // u = 2^-53
  constexpr double kNearCentreRad = 1e-3;
  double perimeter = 0.0, longest = 0.0;
  for (int i = 0; i < nv; ++i) perimeter += theta[i], longest = std::max(longest, theta[i]);
  double r_min = angle_to_nearest_face_centre(to_vec(verts[0])) - 0.5 * perimeter;
  if (r_min < kNearCentreRad) {
    r_min = 1e300;
    for (int i = 0; i < nv; ++i) r_min = std::min(r_min, angle_to_nearest_face_centre(to_vec(verts[i])));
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

// Hộp (đã nới) của một đa giác cầu có cạnh là cung tròn lớn giữa các đỉnh liên tiếp (rad). Dùng cho vùng ô (cell_box_deg) và cho đa giác
// 12 cạnh bao vùng tiền tố (prefix_box_deg). false: cắt antimeridian / cạnh có thể chạm quá 89° / không có cận acos.
static bool arc_polygon_box_deg(const LatLng* verts, int nv, BBox& out, double* pad_deg) {
  if (nv < 3 || nv > 16) return false;
  double lng_min = 1e300, lng_max = -1e300, lat_min = 1e300, lat_max = -1e300, abs_min = 1e300;
  for (int i = 0; i < nv; ++i) {
    const double x = verts[i].lng, y = verts[i].lat;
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
  double theta[16];
  double reach = 0.0;  // chặn trên của |φ| trên mọi cạnh của ô (radian)
  for (int i = 0; i < nv; ++i) {
    const LatLng& a = verts[i];
    const LatLng& e = verts[(i + 1) % nv];
    theta[i] = std::fabs(e.lat - a.lat) + cos_min * std::fabs(e.lng - a.lng);
    reach = std::max(reach, std::max(std::fabs(a.lat), std::fabs(e.lat)) + 0.5 * theta[i]);
  }
  if (reach * kRad2Deg >= 89.0) return false;  // cạnh có thể chạm quá 89°: như §1–§18, đi đường Fallback
  // Dọc cung tròn lớn tham số theo độ dài cung, φ'' = −sin²α · tan φ (α: phương vị), nên |φ''| ≤ K = tan(reach); một hàm có |f''| ≤ K lệch
  // khỏi đoạn thẳng nối hai đầu mút tối đa K θ² / 8. Kinh độ đơn điệu dọc cung (không qua cực) nên khoảng kinh độ = khoảng của các đỉnh.
  const double k8 = std::tan(reach) / 8.0;
  for (int i = 0; i < nv; ++i) {
    const double ya = verts[i].lat, ye = verts[(i + 1) % nv].lat;
    const double bulge = k8 * theta[i] * theta[i];
    lat_min = std::min(lat_min, std::min(ya, ye) - bulge);
    lat_max = std::max(lat_max, std::max(ya, ye) + bulge);
  }
  const double x0 = lng_min * kRad2Deg, x1 = lng_max * kRad2Deg, y0 = lat_min * kRad2Deg, y1 = lat_max * kRad2Deg;
  const double acos_pad = acos_pad_rad(verts, nv, theta);
  if (acos_pad < 0.0) return false;
  // Số hạng acos là độ dịch theo cung; một cung δ ở vĩ độ φ là δ / cos φ độ kinh. Dùng chung một độ nới cho cả hai trục (thừa cho vĩ độ).
  const double pad = kCellBoxMarginDeg + kCellBoxMarginRel * std::max(x1 - x0, y1 - y0) + acos_pad * kRad2Deg / std::cos(reach);
  out = {x0 - pad, y0 - pad, x1 + pad, y1 + pad};
  if (pad_deg) *pad_deg = pad;
  return true;
}

bool cell_box_deg(CellId c, BBox& out, double* pad_deg) {
  CellBoundary cb;
  if (cellToBoundary(c, &cb) != E_SUCCESS || cb.numVerts < 3) return false;
  return arc_polygon_box_deg(cb.verts, cb.numVerts, out, pad_deg);
}

bool prefix_box_deg(CellId c, BBox& out, double* pad_deg) {
  if (isPentagon(c)) return false;
  CellBoundary cb;
  if (cellToBoundary(c, &cb) != E_SUCCESS || cb.numVerts != 6) return false;  // ô cắt cạnh mặt (lớp III có đỉnh méo): Fallback
  LatLng ctr;
  if (cellToLatLng(c, &ctr) != E_SUCCESS) return false;
  auto dot = [](const Vec3& a, const Vec3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; };
  auto face = [](int g) { return Vec3{h3tab::kTab[0][0][g], h3tab::kTab[0][1][g], h3tab::kTab[0][2][g]}; };
  const Vec3 C = to_vec(ctr);
  int f = 0;
  for (int g = 1; g < 20; ++g)
    if (dot(C, face(g)) > dot(C, face(f))) f = g;
  const Vec3 F = face(f);
  // Mặt phẳng gnomonic của mặt f (tiếp xúc tại tâm mặt): x = v / (v·F). Lưới H3 ở mọi res là lưới lục giác đều trong mặt phẳng này (sai khác
  // một phép đồng dạng), và đường thẳng của nó là đường tròn lớn trên cầu.
  auto proj = [&](const Vec3& v) {
    const double d = dot(v, F);
    return Vec3{v[0] / d, v[1] / d, v[2] / d};
  };
  const Vec3 pc = proj(C);
  double R = 0.0;
  Vec3 u{};
  for (int i = 0; i < 6; ++i) {
    const Vec3 pv = proj(to_vec(cb.verts[i]));
    const Vec3 d{pv[0] - pc[0], pv[1] - pc[1], pv[2] - pc[2]};
    const double len = std::sqrt(dot(d, d));
    if (i == 0) u = {d[0] / len, d[1] / len, d[2] / len};
    R = std::max(R, len);
  }
  // Bổ đề (spec §29): mọi điểm có ô res ≥ r nhận c làm tổ tiên theo mã đều cách tâm c không quá ρ·R trong mặt phẳng của mặt chứa điểm, với
  // ρ = √3 / (√7 − 1). Lập luận chỉ dùng một mặt phẳng, nên chỉ áp dụng khi không điểm nào của mặt khác có thể nhận c làm tổ tiên: đòi tâm cách
  // mọi đường phân giác (tâm f, tâm g) quá 2.5·ρ·R. Dải ô sát cạnh mặt → Fallback (exact).
  const double rho = std::sqrt(3.0) / (std::sqrt(7.0) - 1.0);
  for (int g = 0; g < 20; ++g) {
    if (g == f) continue;
    const Vec3 G = face(g);
    const Vec3 a{F[0] - G[0], F[1] - G[1], F[2] - G[2]};
    const double af = dot(a, F);
    const Vec3 n{a[0] - af * F[0], a[1] - af * F[1], a[2] - af * F[2]};
    if (!(dot(pc, a) / std::sqrt(dot(n, n)) > 2.5 * rho * R)) return false;
  }
  // Đa giác 12 cạnh ngoại tiếp đĩa bán kính ρR (bán kính đỉnh ρR / cos 15°), ảnh trên cầu có cạnh là cung tròn lớn.
  const Vec3 w{F[1] * u[2] - F[2] * u[1], F[2] * u[0] - F[0] * u[2], F[0] * u[1] - F[1] * u[0]};
  const double Rp = rho * R / std::cos(kPi / 12.0) * (1.0 + 1e-9);
  LatLng v12[12];
  for (int k = 0; k < 12; ++k) {
    const double t = 2.0 * kPi * k / 12.0, cu = Rp * std::cos(t), sw = Rp * std::sin(t);
    const Vec3 x{pc[0] + cu * u[0] + sw * w[0], pc[1] + cu * u[1] + sw * w[1], pc[2] + cu * u[2] + sw * w[2]};
    const double len = std::sqrt(dot(x, x));
    v12[k] = {std::asin(std::clamp(x[2] / len, -1.0, 1.0)), std::atan2(x[1], x[0])};
  }
  BBox b12, bc;
  double p12 = 0.0, pcell = 0.0;
  if (!arc_polygon_box_deg(v12, 12, b12, &p12) || !arc_polygon_box_deg(cb.verts, 6, bc, &pcell)) return false;
  out = {std::min(b12.xmin, bc.xmin), std::min(b12.ymin, bc.ymin), std::max(b12.xmax, bc.xmax), std::max(b12.ymax, bc.ymax)};
  if (pad_deg) *pad_deg = std::max(p12, pcell);
  return true;
}

}  // namespace pip
