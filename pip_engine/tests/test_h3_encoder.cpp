#include <gtest/gtest.h>

#include <h3api.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <vector>

#include "pip/dggs/h3_encoder.hpp"
#include "pip/dggs/h3_encoder_kernel.hpp"
#include "pip/dggs/h3_encoder_testing.hpp"
#include "test_util.hpp"

extern "C" {
#include "coordijk.h"
#include "faceijk.h"
#include "h3Index.h"
}

using namespace pip;

namespace {
constexpr double kPi = 3.14159265358979323846;
constexpr double kU = 1.1102230246251565e-16;  // 2^-53

// PIP_EXHAUSTIVE=<k> nhân số điểm thử với k; PIP_TEST_QUICK=1 chia cho 50 (chạy dưới SDE). Xem test_util.hpp.
using pip_test::scaled;

struct V3 {
  double x, y, z;
};
V3 operator+(V3 a, V3 b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
V3 operator-(V3 a, V3 b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
V3 operator*(V3 a, double s) { return {a.x * s, a.y * s, a.z * s}; }
double dot(V3 a, V3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
V3 cross(V3 a, V3 b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
V3 normalize(V3 a) {
  const double n = std::sqrt(dot(a, a));
  return {a.x / n, a.y / n, a.z / n};
}
V3 from_latlng(const LatLng& p) { return {std::cos(p.lat) * std::cos(p.lng), std::cos(p.lat) * std::sin(p.lng), std::sin(p.lat)}; }
void to_deg(V3 v, double& lon, double& lat) {
  v = normalize(v);
  lat = std::asin(std::clamp(v.z, -1.0, 1.0)) * (180.0 / kPi);
  lon = std::atan2(v.y, v.x) * (180.0 / kPi);
}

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

V3 random_unit(std::mt19937_64& rng) {
  std::normal_distribution<double> g;
  return normalize({g(rng), g(rng), g(rng)});
}
// Vector đơn vị bất kỳ vuông góc với u.
V3 random_perp(std::mt19937_64& rng, V3 u) {
  const V3 g = random_unit(rng);
  return normalize(g - u * dot(g, u));
}
double log_uniform(std::mt19937_64& rng, double lo, double hi) {
  std::uniform_real_distribution<double> d(std::log(lo), std::log(hi));
  return std::exp(d(rng));
}
double rand_sign(std::mt19937_64& rng) { return (rng() & 1U) ? 1.0 : -1.0; }

// Tâm mặt icosahedron theo bảng của libh3 (h3tab::kTab[lop][0..2][mặt]).
V3 face_center(int f) { return {pip::h3tab::kTab[0][0][f], pip::h3tab::kTab[0][1][f], pip::h3tab::kTab[0][2][f]}; }

CellId libh3_cell(double lon, double lat, int res) {
  LatLng ll{lat * enc::kDeg2Rad, lon * enc::kDeg2Rad};
  H3Index h = 0;
  if (latLngToCell(&ll, res, &h) != E_SUCCESS) return 0;
  return h;
}

// So cell id của encoder với libh3 trên mọi điểm; in tối đa vài ca lệch.
std::size_t count_mismatches(const H3VecEncoder& e, const Pts& p, const char* label, EncodeStats* st_out = nullptr) {
  std::vector<CellId> out(p.size());
  EncodeStats st;
  e.encode(p.lon.data(), p.lat.data(), p.size(), out.data(), &st);
  std::size_t bad = 0;
  for (std::size_t i = 0; i < p.size(); ++i) {
    const CellId ref = libh3_cell(p.lon[i], p.lat[i], e.res());
    if (out[i] != ref) {
      if (bad < 5) {
        H3VecEncoder::Probe pr;
        e.probe(&p.lon[i], &p.lat[i], 1, &pr);
        ADD_FAILURE() << label << " res=" << e.res() << " lon=" << p.lon[i] << " lat=" << p.lat[i] << " mine=" << std::hex
                      << out[i] << " libh3=" << ref << std::dec << " face=" << pr.face << " x=" << pr.x << " y=" << pr.y
                      << " eps=" << pr.eps << " flags=" << int(pr.flags);
      }
      ++bad;
    }
  }
  if (st_out) st_out->merge(st);
  return bad;
}
}  // namespace

TEST(Encoder, DegToRadConstantMatchesEngineConvention) {
  // Cùng biểu thức với tri_state_grid.cpp / juhasz_baseline.cpp: nếu lệch, cell id lệch ở biên.
  EXPECT_EQ(enc::kDeg2Rad, 3.14159265358979323846 / 180.0);
}

// §16.4: kernel tìm mặt gần nhất trên 10 cặp đối cực; phải đúng là một phân hoạch 0..19 thành (f, kAntipode[f]) với tâm đối nhau.
TEST(Encoder, FaceCentersAreAntipodalPairs) {
  bool seen[20] = {};
  for (int f = 0; f < 10; ++f) {
    const int g = enc::kAntipode[f];
    ASSERT_GE(g, 10);
    ASSERT_LT(g, 20);
    EXPECT_FALSE(seen[f]);
    EXPECT_FALSE(seen[g]);
    seen[f] = seen[g] = true;
    for (int k = 0; k < 3; ++k) EXPECT_NEAR(h3tab::kTab[0][k][f], -h3tab::kTab[0][k][g], 1e-12) << "face " << f << " vs " << g;
  }
  for (bool b : seen) EXPECT_TRUE(b);
}

TEST(SinCos, AccuracyAndBackendsAgree) {
  std::mt19937_64 rng(99);
  std::uniform_real_distribution<double> u(-enc::kAngleLimit, enc::kAngleLimit);
  std::vector<double> x;
  const int n = scaled(3000000);
  for (int i = 0; i < n; ++i) x.push_back(u(rng));
  // Điểm cấu trúc: sát bội của π/2 (nơi k đổi) và sát ±π/4 ranh giới làm tròn, giá trị rất nhỏ.
  for (int k = -5; k <= 5; ++k) {
    for (double off : {0.0, 1e-17, 1e-16, 1e-15, 1e-12, 1e-9, 1e-6, 1e-3, 0.3926990816987241, 0.39269908169872414}) {
      const double base = static_cast<double>(k) * 1.5707963267948966;
      x.push_back(base + off);
      x.push_back(base - off);
      x.push_back(std::nextafter(base, 100.0));
      x.push_back(std::nextafter(base, -100.0));
    }
  }
  for (double t : {0.0, -0.0, 1e-300, -1e-300, 5e-324, 1e-20, 1.0, -1.0, 3.141592653589793, -3.141592653589793, 8.0, -8.0})
    x.push_back(t);
  while (x.size() % 8) x.push_back(0.5);  // bội của 8: đủ cho cả AVX-512

  std::vector<double> s0(x.size()), c0(x.size()), s1(x.size()), c1(x.size()), s2(x.size()), c2(x.size()), s3(x.size()), c3(x.size());
  enc::sincos_scalar(x.data(), s0.data(), c0.data(), x.size());
  const bool have_avx2 = enc::sincos_avx2(x.data(), s1.data(), c1.data(), x.size());
  const bool have_avx512 = enc::sincos_avx512(x.data(), s2.data(), c2.data(), x.size());
  const bool have_fma = enc::sincos_scalar_fma(x.data(), s3.data(), c3.data(), x.size());

  double worst = 0;
  for (std::size_t i = 0; i < x.size(); ++i) {
    const long double xl = x[i];
    worst = std::max(worst, static_cast<double>(std::fabs(static_cast<long double>(s0[i]) - std::sin(xl))));
    worst = std::max(worst, static_cast<double>(std::fabs(static_cast<long double>(c0[i]) - std::cos(xl))));
    if (have_avx2) {
      ASSERT_EQ(std::memcmp(&s0[i], &s1[i], 8), 0) << "x=" << x[i];
      ASSERT_EQ(std::memcmp(&c0[i], &c1[i], 8), 0) << "x=" << x[i];
    }
    if (have_avx512) {
      ASSERT_EQ(std::memcmp(&s0[i], &s2[i], 8), 0) << "avx512 x=" << x[i];
      ASSERT_EQ(std::memcmp(&c0[i], &c2[i], 8), 0) << "avx512 x=" << x[i];
    }
    if (have_fma) {
      ASSERT_EQ(std::memcmp(&s0[i], &s3[i], 8), 0) << "scalar_fma x=" << x[i];
      ASSERT_EQ(std::memcmp(&c0[i], &c3[i], 8), 0) << "scalar_fma x=" << x[i];
    }
  }
  std::printf("[sincos] %zu giá trị, max|err| = %.3e = %.2f u (u=2^-53), scalar == %s%s bit-for-bit\n", x.size(), worst,
              worst / kU, have_avx2 ? "avx2 " : "", have_avx512 ? "avx512" : (have_avx2 ? "" : "(không có SIMD)"));
  EXPECT_LE(worst, 3.0 * kU);  // ≤ 3 ulp của 1 — đủ cho cận Ka = 256
}

// Front end (mặt, I, J, cờ, x, y, eps) phải GIỐNG HỆT từng bit giữa scalar và mọi backend SIMD khả dụng.
TEST(Encoder, ScalarAndSimdBackendsAreBitIdentical) {
  std::vector<EncoderBackend> simd;
  if (H3VecEncoder::scalar_fma_available()) simd.push_back(EncoderBackend::ScalarFma);
  if (H3VecEncoder::avx2_available()) simd.push_back(EncoderBackend::Avx2);
  if (H3VecEncoder::avx512_available()) simd.push_back(EncoderBackend::Avx512);
  if (simd.empty()) GTEST_SKIP() << "không có backend SIMD";
  std::mt19937_64 rng(5);
  Pts p;
  for (int i = 0; i < scaled(400000); ++i) p.add_v(random_unit(rng));
  p.add(0, 90); p.add(0, -90); p.add(180, 0); p.add(-180, 0); p.add(0, 0);
  for (int res : {0, 5, 9, 15}) {
    H3VecEncoder a(res, EncoderBackend::Scalar);
    std::vector<H3VecEncoder::Probe> pa(p.size()), pb(p.size());
    a.probe(p.lon.data(), p.lat.data(), p.size(), pa.data());
    for (EncoderBackend be : simd) {
      H3VecEncoder b(res, be);
      b.probe(p.lon.data(), p.lat.data(), p.size(), pb.data());
      for (std::size_t i = 0; i < p.size(); ++i) {
        ASSERT_EQ(pa[i].face, pb[i].face) << "backend " << static_cast<int>(be);
        ASSERT_EQ(pa[i].I, pb[i].I);
        ASSERT_EQ(pa[i].J, pb[i].J);
        ASSERT_EQ(pa[i].flags, pb[i].flags);
        ASSERT_EQ(std::memcmp(&pa[i].x, &pb[i].x, 8), 0);
        ASSERT_EQ(std::memcmp(&pa[i].y, &pb[i].y, 8), 0);
        ASSERT_EQ(std::memcmp(&pa[i].eps, &pb[i].eps, 8), 0);
      }
    }
  }
}

// Mô hình sai số: |hex2d của ta - hex2d của libh3| phải nhỏ hơn nhiều so với eps (biên bảo vệ).
TEST(Encoder, Hex2dAgreesWithLibh3WithinGuardBand) {
  std::mt19937_64 rng(2024);
  for (int res : {0, 1, 2, 5, 6, 8, 9, 12, 14, 15}) {
    H3VecEncoder e(res);
    Pts p;
    for (int i = 0; i < scaled(150000); ++i) p.add_v(random_unit(rng));
    // gần tâm mặt: nơi libh3 tự mất chính xác (acos)
    for (int i = 0; i < scaled(40000); ++i) {
      const int f = static_cast<int>(rng() % 20);
      const V3 c = face_center(f);
      p.add_v(normalize(c + random_perp(rng, c) * log_uniform(rng, 1e-13, 1e-1)));
    }
    std::vector<H3VecEncoder::Probe> pr(p.size());
    e.probe(p.lon.data(), p.lat.data(), p.size(), pr.data());
    double worst_ratio = 0, worst_ratio_unflagged = 0, worst_ratio_far = 0;
    const double eps_a = enc::make_kernel_params(res).eps_a;
    std::size_t face_diff = 0, face_diff_unflagged = 0;
    for (std::size_t i = 0; i < p.size(); ++i) {
      LatLng ll{p.lat[i] * enc::kDeg2Rad, p.lon[i] * enc::kDeg2Rad};
      int lf = 0;
      Vec2d lv;
      _geoToHex2d(&ll, res, &lf, &lv);
      if (lf != pr[i].face) {
        ++face_diff;
        if ((pr[i].flags & enc::kFlagFaceTie) == 0) ++face_diff_unflagged;
        continue;
      }
      const double dev = std::max(std::fabs(lv.x - pr[i].x), std::fabs(lv.y - pr[i].y));
      const double ratio = dev / pr[i].eps;
      worst_ratio = std::max(worst_ratio, ratio);
      if ((pr[i].flags & enc::kFlagFallbackMask) == 0) worst_ratio_unflagged = std::max(worst_ratio_unflagged, ratio);
      // vùng xa tâm mặt (số hạng Kb/sin r không đáng kể): đo riêng biên an toàn của hằng số Ka
      if (pr[i].eps <= 1.25 * eps_a) worst_ratio_far = std::max(worst_ratio_far, dev / eps_a);
    }
    std::printf("[hex2d] res=%2d n=%zu | max |d|/eps = %.3e (an toàn %.0fx) | vùng xa tâm: max |d|/eps_a = %.3e = %.1f u*S (an toàn %.0fx) | khác mặt: %zu (chưa cờ: %zu)\n",
                res, p.size(), worst_ratio, worst_ratio > 0 ? 1.0 / worst_ratio : 0.0, worst_ratio_far,
                worst_ratio_far * enc::kGuardKa, worst_ratio_far > 0 ? 1.0 / worst_ratio_far : 0.0, face_diff,
                face_diff_unflagged);
    EXPECT_LT(worst_ratio_far, 0.25) << "res " << res << ": hằng số Ka thiếu biên an toàn";
    EXPECT_EQ(face_diff_unflagged, 0u) << "res " << res;
    EXPECT_LT(worst_ratio, 0.25) << "res " << res << ": sai số hex2d tiến gần biên bảo vệ";
  }
}

TEST(Encoder, IJKMatchesLibh3WhenUnflagged) {
  std::mt19937_64 rng(77);
  for (int res : {1, 4, 7, 10, 13, 15}) {
    H3VecEncoder e(res);
    Pts p;
    for (int i = 0; i < scaled(200000); ++i) p.add_v(random_unit(rng));
    std::vector<H3VecEncoder::Probe> pr(p.size());
    e.probe(p.lon.data(), p.lat.data(), p.size(), pr.data());
    std::size_t checked = 0;
    for (std::size_t i = 0; i < p.size(); ++i) {
      if (pr[i].flags & enc::kFlagFallbackMask) continue;
      LatLng ll{p.lat[i] * enc::kDeg2Rad, p.lon[i] * enc::kDeg2Rad};
      FaceIJK f;
      _geoToFaceIjk(&ll, res, &f);
      const int mn = std::min({pr[i].I, pr[i].J, 0});
      ASSERT_EQ(f.face, pr[i].face);
      ASSERT_EQ(f.coord.i, pr[i].I - mn) << "res " << res << " i=" << i;
      ASSERT_EQ(f.coord.j, pr[i].J - mn);
      ASSERT_EQ(f.coord.k, -mn);
      ++checked;
    }
    EXPECT_GT(checked, p.size() * 99 / 100);
  }
}

TEST(Encoder, CellIdsMatchLibh3OnRandomPoints) {
  std::mt19937_64 rng(1);
  for (int res = 0; res <= 15; ++res) {
    Pts p;
    for (int i = 0; i < scaled(300000); ++i) p.add_v(random_unit(rng));
    EncodeStats st;
    std::vector<EncoderBackend> backends{EncoderBackend::Scalar};
    if (H3VecEncoder::scalar_fma_available()) backends.push_back(EncoderBackend::ScalarFma);
    if (H3VecEncoder::avx2_available()) backends.push_back(EncoderBackend::Avx2);
    if (H3VecEncoder::avx512_available()) backends.push_back(EncoderBackend::Avx512);
    for (EncoderBackend b : backends) {
      H3VecEncoder e(res, b);
      EXPECT_EQ(count_mismatches(e, p, "random", b == backends.back() ? &st : nullptr), 0u) << "backend " << static_cast<int>(b);
    }
    std::printf("[cells] res=%2d random n=%zu | fallback %.2e (domain %llu, face-tie %llu, hex-boundary %llu)\n", res,
                p.size(), st.fallback_rate(), (unsigned long long)st.fb_domain, (unsigned long long)st.fb_face_tie,
                (unsigned long long)st.fb_hex_boundary);
  }
}

// Điểm cố ý đặt sát biên: cạnh ô (cung tròn lớn) ± δ, đỉnh ô, biên mặt, tâm mặt, cực, antimeridian.
TEST(Encoder, CellIdsMatchLibh3OnAdversarialPoints) {
  std::mt19937_64 rng(31337);
  for (int res = 0; res <= 15; ++res) {
    H3VecEncoder e(res);
    Pts p;

    // (a) cạnh/đỉnh của ô H3 ngẫu nhiên và của 12 ô ngũ giác
    std::vector<H3Index> cells;
    for (int i = 0; i < scaled(1500); ++i) {
      LatLng ll{std::asin(2.0 * std::uniform_real_distribution<double>(0, 1)(rng) - 1.0),
                (std::uniform_real_distribution<double>(0, 1)(rng) * 2 - 1) * kPi};
      H3Index h;
      if (latLngToCell(&ll, res, &h) == E_SUCCESS) cells.push_back(h);
    }
    H3Index pent[12];
    if (getPentagons(res, pent) == E_SUCCESS)
      for (H3Index h : pent) for (int rep = 0; rep < 40; ++rep) cells.push_back(h);
    for (H3Index h : cells) {
      CellBoundary cb;
      if (cellToBoundary(h, &cb) != E_SUCCESS) continue;
      for (int k = 0; k < cb.numVerts; ++k) {
        const V3 a = from_latlng(cb.verts[k]), b = from_latlng(cb.verts[(k + 1) % cb.numVerts]);
        const V3 nrm = cross(a, b);
        if (dot(nrm, nrm) < 1e-40) continue;
        const V3 nn = normalize(nrm);
        for (int rep = 0; rep < 6; ++rep) {
          const double t = std::uniform_real_distribution<double>(0, 1)(rng);
          const V3 w = normalize(a * (1 - t) + b * t);
          p.add_v(w + nn * (rand_sign(rng) * log_uniform(rng, 1e-18, 1e-9)));
        }
        p.add_v(a + nn * (rand_sign(rng) * log_uniform(rng, 1e-18, 1e-9)));
        p.add_v(a);
      }
    }

    // (b) biên mặt icosahedron: mặt phẳng trung trực của hai tâm mặt, lệch ± δ
    for (int i = 0; i < scaled(4000); ++i) {
      const int fa = static_cast<int>(rng() % 20), fb = static_cast<int>(rng() % 20);
      if (fa == fb) continue;
      const V3 u = normalize(face_center(fa) - face_center(fb));
      p.add_v(random_perp(rng, u) + u * (rand_sign(rng) * log_uniform(rng, 1e-18, 1e-9)));
    }

    // (c) quanh tâm mặt
    for (int i = 0; i < scaled(4000); ++i) {
      const V3 c = face_center(static_cast<int>(rng() % 20));
      p.add_v(c + random_perp(rng, c) * log_uniform(rng, 1e-17, 1e-2));
    }
    for (int f = 0; f < 20; ++f) p.add_v(face_center(f));

    // (d) giá trị đặc biệt: cực, antimeridian, 0, rất nhỏ, lưới độ nguyên
    const double lats[] = {-90, -89.9999999999, -89, -60, -45, -1e-12, -0.0, 0, 1e-12, 45, 60, 89, 89.9999999999, 90};
    const double lons[] = {-180, -179.9999999999, -90, -1e-12, -0.0, 0, 1e-12, 90, 179.9999999999, 180};
    for (double la : lats) for (double lo : lons) p.add(lo, la);
    for (int la = -90; la <= 90; la += 3) for (int lo = -180; lo <= 180; lo += 3) p.add(lo, la);

    EncodeStats st;
    EXPECT_EQ(count_mismatches(e, p, "adversarial", &st), 0u);
    std::printf("[adversarial] res=%2d n=%zu | fallback %.2f%% (hex-boundary %llu, face-tie %llu, domain %llu)\n", res,
                p.size(), 100.0 * st.fallback_rate(), (unsigned long long)st.fb_hex_boundary,
                (unsigned long long)st.fb_face_tie, (unsigned long long)st.fb_domain);
  }
}

// §19: ngoài miền lon [-180, 180] × lat [-90, 90] (và NaN / Inf) encoder trả 0. (Trước §19 nó đi theo libh3, tức quấn kinh độ: 200° thành
// -160°, là ô của một điểm khác với điểm phẳng mà engine xét.) Trong miền vẫn trùng libh3 — các test trên và InputDomain.*.
TEST(Encoder, InvalidInputsReturnZero) {
  H3VecEncoder e(9);
  const double nan = std::nan(""), inf = HUGE_VAL;
  Pts p;
  p.add(nan, 10); p.add(10, nan); p.add(inf, 0); p.add(0, -inf); p.add(1e9, 0); p.add(0, 1e9);
  p.add(200, 10); p.add(-400, -20); p.add(10, 95); p.add(10, -123);
  while (p.size() % 8 != 0) p.add(-500, 0);
  std::vector<CellId> out(p.size(), 1);
  e.encode(p.lon.data(), p.lat.data(), p.size(), out.data());
  for (std::size_t i = 0; i < p.size(); ++i) EXPECT_EQ(out[i], 0u) << "lon=" << p.lon[i] << " lat=" << p.lat[i];
  CellId one = 1;  // lô một điểm (đường đuôi / vô hướng)
  e.encode(&p.lon[6], &p.lat[6], 1, &one);
  EXPECT_EQ(one, 0u);
}

TEST(Encoder, BatchTailsAndEncodeOne) {
  std::mt19937_64 rng(8);
  H3VecEncoder e(10);
  for (std::size_t n : {0u, 1u, 2u, 3u, 4u, 5u, 7u, 8u, 9u, 511u, 512u, 513u, 1025u}) {
    Pts p;
    for (std::size_t i = 0; i < n; ++i) p.add_v(random_unit(rng));
    EXPECT_EQ(count_mismatches(e, p, "tail"), 0u) << "n=" << n;
    for (std::size_t i = 0; i < std::min<std::size_t>(n, 50); ++i)
      EXPECT_EQ(e.encode_one({p.lon[i], p.lat[i]}), libh3_cell(p.lon[i], p.lat[i], 10));
  }
}

// Bản ghép chữ số số nguyên thuần phải giống _faceIjkToH3 của libh3 trên mọi (mặt, ijk) hợp lệ,
// kể cả 12 ô gốc ngũ giác (đường xoay "k-axes bị xóa") và đầu vào ngoài miền (cả hai cùng trả 0).
TEST(FastDigits, MatchesLibh3FaceIjkToH3) {
  std::mt19937_64 rng(404);
  std::uniform_real_distribution<double> u01(0.0, 1.0);
  std::uint64_t total = 0;
  for (int res = 0; res <= 15; ++res) {
    Pts p;
    for (int i = 0; i < scaled(250000); ++i) p.add_v(random_unit(rng));
    // quanh 12 ô ngũ giác (res hiện tại) và tâm mặt: nơi các nhánh đặc biệt của libh3 hoạt động
    H3Index pent[12];
    if (getPentagons(res, pent) == E_SUCCESS)
      for (H3Index h : pent) {
        LatLng c;
        cellToLatLng(h, &c);
        for (int rep = 0; rep < 2000; ++rep)
          p.add_v(normalize(from_latlng(c) + random_perp(rng, from_latlng(c)) * log_uniform(rng, 1e-9, 2e-1)));
      }
    for (int rep = 0; rep < 4000; ++rep) {
      const V3 c = face_center(static_cast<int>(rng() % 20));
      p.add_v(normalize(c + random_perp(rng, c) * log_uniform(rng, 1e-9, 0.7)));
    }
    std::size_t bad = 0;
    for (std::size_t i = 0; i < p.size(); ++i) {
      LatLng ll{p.lat[i] * enc::kDeg2Rad, p.lon[i] * enc::kDeg2Rad};
      FaceIJK f;
      _geoToFaceIjk(&ll, res, &f);
      const H3Index ref = _faceIjkToH3(&f, res);
      const std::uint64_t got = enc::fast_face_ijk_to_h3(f.face, f.coord.i, f.coord.j, f.coord.k, res);
      if (got != ref && bad++ < 5)
        ADD_FAILURE() << "res=" << res << " face=" << f.face << " ijk=(" << f.coord.i << "," << f.coord.j << ","
                      << f.coord.k << ") fast=" << std::hex << got << " libh3=" << ref << std::dec;
      ++total;
    }
    // đầu vào tổng hợp, gồm cả ngoài miền
    const double R = 3.0 * std::pow(std::sqrt(7.0), res) + 2.0;
    for (int i = 0; i < scaled(100000); ++i) {
      FaceIJK f;
      f.face = static_cast<int>(rng() % 20);
      const int a = static_cast<int>(u01(rng) * R), b = static_cast<int>(u01(rng) * R), c = static_cast<int>(u01(rng) * R * 0.3);
      const int mn = std::min({a, b, c});
      f.coord = {a - mn, b - mn, c - mn};
      const H3Index ref = _faceIjkToH3(&f, res);
      const std::uint64_t got = enc::fast_face_ijk_to_h3(f.face, f.coord.i, f.coord.j, f.coord.k, res);
      if (got != ref && bad++ < 5)
        ADD_FAILURE() << "synthetic res=" << res << " face=" << f.face << " ijk=(" << f.coord.i << "," << f.coord.j << ","
                      << f.coord.k << ") fast=" << std::hex << got << " libh3=" << ref << std::dec;
      ++total;
    }
    EXPECT_EQ(bad, 0u) << "res " << res;
  }
  std::printf("[fast-digits] %llu phép ghép chữ số, giống hệt libh3\n", (unsigned long long)total);
}
