#pragma once
// Tiện ích dùng chung của test lưới thô (§17): bộ điểm toàn cầu, sát biên mặt icosahedron, sát đỉnh icosahedron.
#include <h3api.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <random>
#include <vector>

#include "pip/dggs/h3_face_tables.hpp"

namespace coarse_test {

inline constexpr double kPi = 3.14159265358979323846;
// Ô thô và 6 láng giềng trên lưới ij của libh3 (I = i - k, J = j - k).
inline constexpr int kRing[7][2] = {{0, 0}, {1, 0}, {-1, 0}, {0, 1}, {0, -1}, {1, 1}, {-1, -1}};

struct V3 {
  double x, y, z;
};
inline V3 operator*(V3 a, double s) { return {a.x * s, a.y * s, a.z * s}; }
inline V3 operator+(V3 a, V3 b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
inline V3 operator-(V3 a, V3 b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
inline double dot(V3 a, V3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline V3 normalize(V3 a) { return a * (1.0 / std::sqrt(dot(a, a))); }
inline void to_deg(V3 v, double& lon, double& lat) {
  v = normalize(v);
  lat = std::asin(std::clamp(v.z, -1.0, 1.0)) * (180.0 / kPi);
  lon = std::atan2(v.y, v.x) * (180.0 / kPi);
}
inline V3 face_center(int f) { return {pip::h3tab::kTab[0][0][f], pip::h3tab::kTab[0][1][f], pip::h3tab::kTab[0][2][f]}; }

struct Pts {
  std::vector<double> lon, lat;
  void add(double lo, double la) {
    lon.push_back(lo);
    lat.push_back(la);
  }
  void add_v(V3 v) {
    double lo, la;
    to_deg(v, lo, la);
    add(lo, la);
  }
  std::size_t size() const { return lon.size(); }
};

// Hai mặt kề nhau (khoảng cách tâm = dây cung 0.7136).
inline std::vector<std::array<int, 2>> adjacent_faces() {
  std::vector<std::array<int, 2>> out;
  for (int a = 0; a < 20; ++a)
    for (int b = a + 1; b < 20; ++b) {
      const V3 d = face_center(a) - face_center(b);
      if (std::fabs(std::sqrt(dot(d, d)) - 0.7136) < 0.01) out.push_back({a, b});
    }
  return out;
}

inline Pts global_points(std::mt19937_64& rng, int n) {
  std::uniform_real_distribution<double> u(0.0, 1.0);
  Pts p;
  for (int i = 0; i < n; ++i) p.add(360.0 * u(rng) - 180.0, std::asin(2.0 * u(rng) - 1.0) * (180.0 / kPi));
  return p;
}

// Điểm sát biên giữa hai mặt kề: nằm cách đường giao một khoảng 10^-U(1.5, 7) rad, về cả hai phía.
inline Pts seam_points(std::mt19937_64& rng, int n) {
  const auto pairs = adjacent_faces();
  std::uniform_real_distribution<double> u(0.0, 1.0), g(-1.0, 1.0);
  Pts p;
  while (static_cast<int>(p.size()) < n) {
    const auto& pr = pairs[rng() % pairs.size()];
    const V3 ca = face_center(pr[0]), cb = face_center(pr[1]);
    const V3 nrm = normalize(ca - cb);
    const V3 w = normalize(V3{g(rng), g(rng), g(rng)});
    const V3 t = normalize(w - nrm * dot(w, nrm));  // trên đường tròn lớn của mặt phẳng giao
    const double delta = std::pow(10.0, -(1.5 + 5.5 * u(rng))) * (u(rng) < 0.5 ? -1.0 : 1.0);
    const V3 v = normalize(t + nrm * delta);
    // giữ điểm thật sự nằm ở biên giữa đúng hai mặt này (không ở phần đường tròn lớn nằm sâu trong mặt khác)
    double best = -2.0, second = -2.0;
    int fb = -1, fs = -1;
    for (int f = 0; f < 20; ++f) {
      const double d = dot(v, face_center(f));
      if (d > best) {
        second = best;
        fs = fb;
        best = d;
        fb = f;
      } else if (d > second) {
        second = d;
        fs = f;
      }
    }
    if ((fb == pr[0] && fs == pr[1]) || (fb == pr[1] && fs == pr[0])) p.add_v(v);
  }
  return p;
}

// Điểm quanh 12 đỉnh icosahedron (tâm ô ngũ giác res 0): bán kính 10^-U(1.5, 7) rad.
inline Pts vertex_points(std::mt19937_64& rng, int n) {
  H3Index pent[12];
  getPentagons(0, pent);
  std::uniform_real_distribution<double> u(0.0, 1.0), g(-1.0, 1.0);
  Pts p;
  for (int i = 0; i < n; ++i) {
    LatLng ll;
    cellToLatLng(pent[rng() % 12], &ll);
    const V3 c{std::cos(ll.lat) * std::cos(ll.lng), std::cos(ll.lat) * std::sin(ll.lng), std::sin(ll.lat)};
    const V3 w = normalize(V3{g(rng), g(rng), g(rng)});
    const V3 t = normalize(w - c * dot(w, c));
    p.add_v(normalize(c + t * std::pow(10.0, -(1.5 + 5.5 * u(rng)))));
  }
  return p;
}

}  // namespace coarse_test
