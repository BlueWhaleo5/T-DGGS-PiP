#include "pip/dggs/delta_bound.hpp"

#include <h3api.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <random>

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

}  // namespace pip
