// Lưới thô (§17), phần cấu trúc H3: các giả định mà phép giải quyết sớm dựa vào, kiểm với libh3 trên hàng triệu điểm (gồm sát biên mặt
// icosahedron và sát 12 đỉnh):
//   - khối của ô mịn (ô cha res-2 của ô mịn) luôn nằm trong vòng-1 của ô thô (ô res-2 gần nhất của điểm trên lưới của cùng mặt);
//   - (mặt, I, J) của khối suy từ id (cell_face_ij) khớp với ô thô khi điểm đủ xa biên mặt;
//   - mặt tốt thứ hai của mọi điểm luôn kề mặt tốt nhất (cơ sở của ngưỡng biên mặt theo best - second);
//   - pass float32 của lưới thô khớp tham chiếu double (cùng mặt, ô thô khớp hoặc lệch đúng một láng giềng, cờ chỉ khác sát ngưỡng).
// Raster và truy vấn: test_coarse_index.cpp.
#include <gtest/gtest.h>

#include <h3api.h>

#include <cmath>
#include <cstdio>
#include <random>
#include <vector>

#include "coarse_util.hpp"
#include "pip/dggs/h3_coarse_kernel.hpp"
#include "pip/dggs/h3_encoder.hpp"
#include "pip/dggs/h3_encoder_kernel.hpp"
#include "pip/dggs/h3_encoder_testing.hpp"
#include "test_util.hpp"

using namespace pip;
using namespace coarse_test;

namespace {

struct RelationResult {
  std::size_t n = 0, ok = 0, bad = 0, invalid = 0, rep_bad = 0;
};

// Khối của ô mịn (libh3) phải nằm trong 7 khối quanh ô thô của điểm: (mặt, Ib, Jb) ± vòng-1 -> ô res-2 -> con giữa res.
// seam_units > 0: đổi biên an toàn giữa điểm và biên mặt (mặc định: enc::kCoarseSeamUnits).
RelationResult check_relation(int res, const Pts& pts, double seam_units = 0.0) {
  H3VecEncoder enc(res);
  RelationResult r;
  r.n = pts.size();
  if (!enc.coarse_supported()) return r;
  if (seam_units > 0.0) enc.set_coarse_seam_units(seam_units);
  const std::size_t n = pts.size();
  std::vector<std::int32_t> face(n), Ib(n), Jb(n);
  std::vector<std::uint8_t> ok(n);
  enc.front_end_coarse(pts.lon.data(), pts.lat.data(), n, face.data(), Ib.data(), Jb.data(), ok.data());
  for (std::size_t k = 0; k < n; ++k) {
    if (ok[k] == 0) continue;
    ++r.ok;
    const LatLng ll{pts.lat[k] * kPi / 180.0, pts.lon[k] * kPi / 180.0};
    H3Index f = 0, parent = 0, key = 0;
    if (latLngToCell(&ll, res, &f) != E_SUCCESS || cellToParent(f, res - 2, &parent) != E_SUCCESS ||
        cellToCenterChild(parent, res, &key) != E_SUCCESS)
      continue;
    bool found = false;
    for (const auto& o : kRing) {
      const H3Index cb = enc::cell_from_face_ij(res - 2, face[k], Ib[k] + o[0], Jb[k] + o[1]);
      if (cb == 0) {
        ++r.invalid;
        continue;
      }
      H3Index kk = 0;
      cellToCenterChild(cb, res, &kk);
      found |= kk == key;
    }
    if (!found) ++r.bad;
    // (mặt, I, J) của khối tính từ id (cell_face_ij) phải là 7·(một trong 7 ô thô quanh điểm) trên lưới mịn
    int bf = -1;
    std::int32_t bi = 0, bj = 0;
    if (!cell_face_ij(key, bf, bi, bj) || bi % 7 != 0 || bj % 7 != 0) {
      ++r.rep_bad;
      continue;
    }
    bool rep_found = false;
    for (const auto& o : kRing) rep_found |= bf == face[k] && bi / 7 == Ib[k] + o[0] && bj / 7 == Jb[k] + o[1];
    if (!rep_found) ++r.rep_bad;
  }
  return r;
}

void expect_relation(int res, const Pts& pts, const char* what, double min_ok_fraction) {
  if (!H3VecEncoder(res).coarse_supported()) GTEST_SKIP() << "CPU không có AVX2 hoặc res ngoài [2, kCoarseMaxRes]";
  const RelationResult r = check_relation(res, pts);
  EXPECT_EQ(r.bad, 0u) << what << " res " << res;
  EXPECT_EQ(r.rep_bad, 0u) << what << " res " << res;
  EXPECT_EQ(r.invalid, 0u) << what << " res " << res;
  EXPECT_GE(static_cast<double>(r.ok), min_ok_fraction * static_cast<double>(r.n)) << what << " res " << res;
  std::printf("[coarse] %-14s res %2d: %7zu điểm, %7zu tra được lưới thô (%.1f%%), %zu vi phạm vòng-1, %zu sai biểu diễn khối\n", what, res, r.n,
              r.ok, 100.0 * static_cast<double>(r.ok) / static_cast<double>(r.n), r.bad, r.rep_bad);
}

}  // namespace

TEST(CoarseCells, BlockLiesInRing1OfCoarseCellGlobal) {
  std::mt19937_64 rng(11);
  const int n = pip_test::scaled(300000);
  for (int res : {5, 6, 7, 8, 9, 10, 11, 12}) expect_relation(res, global_points(rng, n), "toàn cầu", 0.8);
}

TEST(CoarseCells, BlockLiesInRing1NearFaceSeams) {
  std::mt19937_64 rng(12);
  const int n = pip_test::scaled(200000);
  for (int res : {4, 5, 6, 7, 8, 9, 10, 12}) expect_relation(res, seam_points(rng, n), "sát biên mặt", 0.0);
}

TEST(CoarseCells, BlockLiesInRing1NearIcosahedronVertices) {
  std::mt19937_64 rng(13);
  const int n = pip_test::scaled(200000);
  for (int res : {4, 5, 6, 7, 8, 9, 10, 12}) expect_relation(res, vertex_points(rng, n), "sát đỉnh", 0.0);
}

TEST(CoarseCells, ResolutionTwoAndThreeAreSafe) {  // res thấp: lưới thô gần như luôn tắt nhưng không bao giờ sai
  std::mt19937_64 rng(14);
  for (int res : {2, 3}) expect_relation(res, global_points(rng, pip_test::scaled(100000)), "toàn cầu", 0.0);
}

// Mặt tốt thứ hai của điểm luôn kề mặt tốt nhất (chord = 0.7136), nên best - second = chord·sin(khoảng cách tới biên mặt) đúng với chord này.
TEST(CoarseCells, SecondBestFaceIsAlwaysAdjacent) {
  std::mt19937_64 rng(15);
  const int n = pip_test::scaled(300000);
  std::size_t checked = 0, bad = 0;
  for (const Pts& p : {global_points(rng, n), seam_points(rng, n), vertex_points(rng, n)})
    for (std::size_t k = 0; k < p.size(); ++k) {
      const double lo = p.lon[k] * kPi / 180.0, la = p.lat[k] * kPi / 180.0;
      const V3 v{std::cos(la) * std::cos(lo), std::cos(la) * std::sin(lo), std::sin(la)};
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
      const V3 dc = face_center(fb) - face_center(fs);
      ++checked;
      if (std::fabs(std::sqrt(dot(dc, dc)) - 0.7136) > 0.01) ++bad;
    }
  EXPECT_EQ(bad, 0u);
  std::printf("[coarse] %zu điểm: mặt thứ hai không kề mặt tốt nhất: %zu\n", checked, bad);
}

// Chẩn đoán biên an toàn (đơn vị hex2d của res) giữa điểm và biên mặt: quan hệ vòng-1 đúng ở mọi biên; biểu diễn khối (cell_face_ij) chỉ sai khi điểm
// cách biên mặt ≤ 2 đơn vị. Mặc định kCoarseSeamUnits = 8 nên phải sạch lỗi.
TEST(CoarseCells, SeamMarginSweep) {
  std::mt19937_64 rng(16);
  const int n = pip_test::scaled(120000);
  for (int res : {6, 9, 12}) {
    if (!H3VecEncoder(res).coarse_supported()) continue;
    const Pts seam = seam_points(rng, n), vert = vertex_points(rng, n);
    std::printf("[coarse] res %d: biên an toàn (đơn vị) -> vi phạm / tra được (sát biên | sát đỉnh); sai biểu diễn khối\n", res);
    for (double u : {1.0, 2.0, 3.0, 4.0, 6.0, 8.0, 12.0}) {
      const RelationResult a = check_relation(res, seam, u), b = check_relation(res, vert, u);
      std::printf("[coarse]   %5.1f: %6zu / %6zu | %6zu / %6zu   (rep sai %zu | %zu)\n", u, a.bad, a.ok, b.bad, b.ok, a.rep_bad, b.rep_bad);
      EXPECT_EQ(a.bad + b.bad, 0u) << "res " << res << " biên " << u;
      if (u >= enc::kCoarseSeamUnits) {
        EXPECT_EQ(a.rep_bad + b.rep_bad, 0u) << "res " << res << " biên " << u;
      }
    }
  }
}

// Pass float32 khớp tham chiếu double: cùng mặt; ô thô khớp, hoặc lệch đúng một láng giềng (điểm sát biên ô thô: sai số float ≲ 0.3 đơn vị mịn ở res 12);
// cờ ok chỉ khác ở điểm nằm sát ngưỡng best - second.
TEST(CoarseEncoder, FloatPassMatchesDoubleReference) {
  std::mt19937_64 rng(31);
  const int n = pip_test::scaled(100000);
  Pts p = global_points(rng, n);
  const Pts s = seam_points(rng, n / 2);
  p.lon.insert(p.lon.end(), s.lon.begin(), s.lon.end());
  p.lat.insert(p.lat.end(), s.lat.begin(), s.lat.end());
  const std::size_t m = p.size();
  for (int res : {5, 8, 9, 10, 12}) {
    const H3VecEncoder enc(res);
    if (!enc.coarse_supported()) GTEST_SKIP() << "CPU không có AVX2";
    std::vector<std::int32_t> face(m), Ib(m), Jb(m);
    std::vector<std::uint8_t> ok(m);
    enc.front_end_coarse(p.lon.data(), p.lat.data(), m, face.data(), Ib.data(), Jb.data(), ok.data());
    std::vector<H3VecEncoder::Probe> pr(m);
    enc.probe(p.lon.data(), p.lat.data(), m, pr.data());  // (x, y) hex2d mịn bằng double
    const double gap_threshold = enc::kCoarseChord * enc::kCoarseSeamUnits / h3tab::kScale[res];
    std::size_t both_ok = 0, face_bad = 0, exact = 0, neighbor = 0, far_bad = 0, flag_bad = 0;
    for (std::size_t k = 0; k < m; ++k) {
      // tham chiếu double: ô thô = làm tròn lục giác của (x, y)/7 (cùng công thức cube_round)
      const double xb = pr[k].x / 7.0, yb = pr[k].y / 7.0;
      const double q = xb + yb * enc::kInvSqrt3, jj = yb * enc::kTwoOverSqrt3, r = -jj, sx = jj - q;
      double rq = std::nearbyint(q), rr = std::nearbyint(r);
      const double rs = std::nearbyint(sx);
      const double dq = std::fabs(rq - q), dr = std::fabs(rr - r), ds = std::fabs(rs - sx);
      if (dq > dr && dq > ds) rq = -(rr + rs);
      else if (dr > ds) rr = -(rq + rs);
      // tham chiếu double của best - second
      const double lo = p.lon[k] * kPi / 180.0, la = p.lat[k] * kPi / 180.0;
      const V3 v{std::cos(la) * std::cos(lo), std::cos(la) * std::sin(lo), std::sin(la)};
      double best = -2.0, second = -2.0;
      for (int f = 0; f < 20; ++f) {
        const double d = dot(v, face_center(f));
        if (d > best) {
          second = best;
          best = d;
        } else if (d > second) second = d;
      }
      const bool ok_ref = (best - second) > gap_threshold;
      if ((ok[k] != 0) != ok_ref) flag_bad += std::fabs((best - second) - gap_threshold) > 3e-6;  // chỉ được khác sát ngưỡng
      if (ok[k] == 0 || !ok_ref) continue;
      ++both_ok;
      if (face[k] != pr[k].face) {
        ++face_bad;
        continue;
      }
      const int di = Ib[k] - static_cast<int>(rq), dj = Jb[k] - static_cast<int>(-rr);
      if (di == 0 && dj == 0) ++exact;
      else {
        bool ring = false;
        for (const auto& o : kRing) ring |= di == o[0] && dj == o[1];
        ring ? ++neighbor : ++far_bad;
      }
    }
    EXPECT_EQ(face_bad, 0u) << "res " << res;
    EXPECT_EQ(far_bad, 0u) << "res " << res << ": ô thô lệch quá một láng giềng";
    EXPECT_EQ(flag_bad, 0u) << "res " << res;
    EXPECT_GT(both_ok, m / 3) << "res " << res;
    EXPECT_LT(static_cast<double>(neighbor), (res <= 9 ? 0.01 : 0.15) * static_cast<double>(both_ok)) << "res " << res;
    std::printf("[coarse] float vs double res %2d: %zu điểm tra được, ô thô khớp %zu, lệch một láng giềng %zu (%.3f%%), lệch xa %zu, mặt sai %zu\n", res, both_ok,
                exact, neighbor, 100.0 * static_cast<double>(neighbor) / static_cast<double>(std::max<std::size_t>(both_ok, 1)), far_bad, face_bad);
  }
}
