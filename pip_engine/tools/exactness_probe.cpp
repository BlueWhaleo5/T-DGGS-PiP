// Kiểm phản chứng chuỗi lập luận về tính chính xác (§25): cố tìm điểm làm sai một trong ba mệnh đề, ở đúng chỗ dễ sai nhất — sát cạnh và
// đỉnh của ô H3, lệch từng bước cỡ ulp.
//
//   exactness_probe [encoder] [index] [--data ~/pip_data] [--out DIR] [--cells-scale 1.0] [--threads 0] [--seed 25] [--res 2,3]
//
//   encoder  (H1) Encoder vector trả đúng ô của latLngToCell, và dải bảo vệ (eps = u·S·(Ka + Kb / sin r), khe hòa mặt 1e-12) được dùng tới
//            đâu: với mỗi điểm lấy quyết định THÔ của kernel (mặt, I, J, bỏ qua cờ) rồi so với libh3. Điểm mà hai bên khác nhau phải nằm
//            trong dải (g = khoảng cách tới biên lục giác / eps < 1) hoặc trong khe hòa mặt; max g trên các điểm đó là phần dải thực sự
//            cần, 1 / max g là hệ số an toàn đo được.
//            (H2) Mọi điểm libh3 gán cho ô c nằm trong cell_box_deg(c), và độ nới của hộp được dùng tới đâu: phần điểm vượt ra ngoài
//            hộp cung CHƯA nới, và hằng số K của luật sai số u / sin r quanh tâm mặt (box_vs_radius.csv).
//            Tập ô, mỗi res trong 0..15 (bỏ 11, 13, 14): ngẫu nhiên toàn cầu, vắt qua biên mặt icosahedron, 12 ngũ giác và hai vòng quanh
//            chúng, hai vòng quanh 20 tâm mặt và ô ở bán kính 1e-9 … 3e-3 rad quanh tâm mặt (nơi acos của libh3 mất chính xác), dải
//            vĩ độ 80–88.9°.
//   index    (H3) Chỉ mục thật của 7 quốc gia (res như benchmark chuẩn): contains_batch (có lưới thô) và đường phẳng có thống kê QueryPath
//            đều bằng vị từ exact, trên điểm sát cạnh của ô biên, ô kề ô biên, ô ngẫu nhiên trong hộp bao, và ô ở chỗ lưới thô đổi trạng
//            thái (khối đầy cạnh khối không đầy, khối kIn ở rìa, khối vắng cạnh khối có mặt). Đếm cả BoxViolation (mong đợi 0).
//            --res 2,3 (§27): thay res của bảng bằng các res cho trước, cho 7 nước + BRA, ZAF, LON_URBAN; ghi index_res.csv.
//
// Điểm của một ô: trên mỗi cạnh (cung tròn lớn giữa hai đỉnh liên tiếp của cellToBoundary, nội suy bằng long double) lấy 6 vị trí, đỉnh
// đầu cạnh là một trong số đó; từ mỗi vị trí lệch theo 8 hướng la bàn 34 bước k × 2^-46° (k Fibonacci 1 … 121 393 rồi cấp số nhân tới
// 7e8: từ 1.4e-14° tới 1e-5°, phủ cả dải bảo vệ ≈ 1.6e-12° lẫn độ nới 1e-9°). Một lục giác cho 9 828 điểm.
// Mốc tham chiếu «ref»: cùng phép chiếu đại số của kernel (không acos) tính bằng long double 80 bit — cho biết khi kernel và libh3 khác
// nhau thì bên nào đặt điểm đúng ô.
// Ghi <DIR>/encoder_box.csv, <DIR>/box_vs_radius.csv (độ vượt hộp theo khoảng cách tới tâm mặt gần nhất), <DIR>/index.csv, <DIR>/env.txt.
// Mã thoát 1 nếu có bất kỳ phản ví dụ nào.
#include <h3api.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <random>
#include <sstream>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "pip/core/accelerated_pip.hpp"
#include "pip/core/parallel.hpp"
#include "pip/dggs/delta_bound.hpp"
#include "pip/dggs/h3_encoder_kernel.hpp"
#include "pip/dggs/h3_encoder_testing.hpp"
#include "pip/dggs/tri_state_grid.hpp"
#include "polygon_io.hpp"

extern "C" {
#include "faceijk.h"
}

using namespace pip;

namespace {

constexpr long double kPiL = 3.14159265358979323846264338327950288L;
constexpr double kR2D = 180.0 / 3.14159265358979323846;
constexpr double kStepDeg = 0x1p-46;  // 1.42e-14°: ulp của tọa độ trong [64°, 128°)
constexpr double kMul[] = {1,      2,     3,   5,     8,   13,  21,  34,  55,  89,  144, 233,
                           377,    610,   987, 1597,  2584, 4181, 6765, 10946, 17711, 28657, 46368, 75025,
                           121393, 2.5e5, 6e5, 1.5e6, 4e6, 1e7, 3e7, 1e8, 3e8, 7e8};
constexpr double kEdgeT[] = {0.0, 1.0 / 64, 0.25, 0.5, 0.75, 63.0 / 64};

double now_s() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

struct V3 {
  long double x, y, z;
};
V3 to_v3(const LatLng& g) { return {cosl(g.lat) * cosl(g.lng), cosl(g.lat) * sinl(g.lng), sinl(g.lat)}; }

struct Pts {
  std::vector<double> lon, lat;
  void clear() { lon.clear(), lat.clear(); }
  std::size_t size() const { return lon.size(); }
};

// Điểm sát cạnh và đỉnh của ô c (xem đầu tệp). in_domain_only: bỏ điểm ngoài lon [-180, 180] × lat [-90, 90].
void cell_points(H3Index c, bool in_domain_only, Pts& p) {
  CellBoundary cb;
  if (cellToBoundary(c, &cb) != E_SUCCESS) return;
  auto push = [&](double x, double y) {
    if (in_domain_only && !(std::fabs(x) <= 180.0 && std::fabs(y) <= 90.0)) return;
    p.lon.push_back(x), p.lat.push_back(y);
  };
  for (int k = 0; k < cb.numVerts; ++k) {
    const V3 a = to_v3(cb.verts[k]), e = to_v3(cb.verts[(k + 1) % cb.numVerts]);
    for (double t : kEdgeT) {
      const long double tl = t;
      V3 v{a.x * (1 - tl) + e.x * tl, a.y * (1 - tl) + e.y * tl, a.z * (1 - tl) + e.z * tl};
      const long double len = sqrtl(v.x * v.x + v.y * v.y + v.z * v.z);
      const double y = static_cast<double>(asinl(v.z / len) * 180.0L / kPiL);
      const double x = static_cast<double>(atan2l(v.y, v.x) * 180.0L / kPiL);
      push(x, y);
      for (int dx = -1; dx <= 1; ++dx)
        for (int dy = -1; dy <= 1; ++dy) {
          if (dx == 0 && dy == 0) continue;
          for (double m : kMul) push(x + dx * m * kStepDeg, y + dy * m * kStepDeg);
        }
    }
  }
}

H3Index cell_of(double lon_deg, double lat_deg, int res) {
  LatLng ll{lat_deg * enc::kDeg2Rad, lon_deg * enc::kDeg2Rad};
  H3Index h = 0;
  return latLngToCell(&ll, res, &h) == E_SUCCESS ? h : 0;
}

void add_disk(H3Index c, int k, std::vector<H3Index>& out) {
  std::int64_t sz = 0;
  if (c == 0 || maxGridDiskSize(k, &sz) != E_SUCCESS) return;
  std::vector<H3Index> d(static_cast<std::size_t>(sz));
  if (gridDisk(c, k, d.data()) != E_SUCCESS) return;
  for (H3Index h : d)
    if (h != 0) out.push_back(h);
}

// ---------------------------------------------------------------------------------------------- H1 + H2: encoder và hộp ô
struct EncStats {
  std::uint64_t cells = 0, points = 0, final_mismatch = 0, raw_flip = 0, raw_flip_unflagged = 0, flip_same_face = 0, flip_other_face = 0,
                backend_zero = 0, flagged = 0, face_diff = 0, box_fallback = 0, box_outside = 0, box_need_margin = 0;
  double max_g_flip = 0.0;         // phần dải bảo vệ cần tới: max g trên điểm cùng mặt mà quyết định thô khác libh3 (phải < 1)
  double max_gap_flip = 0.0;       // phần khe hòa mặt cần tới: max (best − second) / kFaceGap trên điểm khác mặt mà ô thô khác libh3
  double min_g = 1e300;            // điểm thử gần biên lục giác nhất (đơn vị eps): cho biết tập điểm có chạm tới dải không
  double max_excess = -1e300;      // điểm vượt ra ngoài hộp cung chưa nới nhiều nhất (độ; âm = chưa điểm nào chạm biên hộp)
  double max_excess_over_pad = 0;  // như trên, chia cho độ nới của chính ô đó (phải < 1)
  std::uint64_t lib_ne_ref = 0, raw_ne_ref = 0;  // ô của libh3 / ô thô của kernel khác mốc long double
  // Theo khoảng cách r tới tâm mặt gần nhất, ngăn b = ⌊log10 r⌋ + 10 (r tính bằng rad; b = 0: r < 1e-9): số điểm, số điểm vượt hộp chưa
  // nới, số điểm ngoài hộp đã nới, độ vượt lớn nhất, và K = độ vượt theo cung (rad) × sin r / u — hằng số của luật sai số u / sin r.
  static constexpr int kBins = 10;
  std::uint64_t bin_points[kBins] = {}, bin_need[kBins] = {}, bin_outside[kBins] = {}, bin_lib_ne_ref[kBins] = {};
  double bin_excess[kBins] = {}, bin_k[kBins] = {};
  void merge(const EncStats& o) {
    lib_ne_ref += o.lib_ne_ref, raw_ne_ref += o.raw_ne_ref;
    for (int b = 0; b < kBins; ++b) {
      bin_points[b] += o.bin_points[b], bin_need[b] += o.bin_need[b], bin_outside[b] += o.bin_outside[b];
      bin_lib_ne_ref[b] += o.bin_lib_ne_ref[b];
      bin_excess[b] = std::max(bin_excess[b], o.bin_excess[b]), bin_k[b] = std::max(bin_k[b], o.bin_k[b]);
    }
    cells += o.cells, points += o.points, final_mismatch += o.final_mismatch, raw_flip += o.raw_flip;
    raw_flip_unflagged += o.raw_flip_unflagged, flip_same_face += o.flip_same_face, flip_other_face += o.flip_other_face;
    backend_zero += o.backend_zero, flagged += o.flagged, face_diff += o.face_diff, box_fallback += o.box_fallback;
    box_outside += o.box_outside, box_need_margin += o.box_need_margin;
    max_g_flip = std::max(max_g_flip, o.max_g_flip), max_gap_flip = std::max(max_gap_flip, o.max_gap_flip);
    min_g = std::min(min_g, o.min_g), max_excess = std::max(max_excess, o.max_excess);
    max_excess_over_pad = std::max(max_excess_over_pad, o.max_excess_over_pad);
  }
};

// g = (khoảng cách của hex2d (x, y) tới biên lục giác) / eps, đúng công thức của kernel (h3_encoder_kernel.hpp).
double guard_usage(double x, double y, double eps) {
  const double q = std::fma(y, enc::kInvSqrt3, x), jj = y * enc::kTwoOverSqrt3, r = -jj, s = jj - q;
  double rq = std::nearbyint(q), rr = std::nearbyint(r);
  const double rs = std::nearbyint(s);
  const double dq = std::fabs(rq - q), dr = std::fabs(rr - r), ds = std::fabs(rs - s);
  const bool fix_q = dq > dr && dq > ds, fix_r = !fix_q && dr > ds;
  if (fix_q) rq = -(rr + rs);
  else if (fix_r) rr = -(rq + rs);
  const double dqq = q - rq, drr = r - rr;
  const double um = std::max({std::fabs(dqq - drr), std::fabs(dqq + 2 * drr), std::fabs(2 * dqq + drr)});
  return (1.0 - um) / (2.0 * eps);
}

// (best − second) của v·c_f trên 20 mặt, tính bằng long double từ cùng radian mà kernel dùng.
double face_gap(double lon_deg, double lat_deg, int res) {
  const long double la = lat_deg * enc::kDeg2Rad, lo = lon_deg * enc::kDeg2Rad;
  const long double vx = cosl(la) * cosl(lo), vy = cosl(la) * sinl(lo), vz = sinl(la);
  long double best = -2, second = -2;
  for (int f = 0; f < 20; ++f) {
    const long double d = vx * h3tab::kTab[res & 1][0][f] + vy * h3tab::kTab[res & 1][1][f] + vz * h3tab::kTab[res & 1][2][f];
    if (d > best) second = best, best = d;
    else if (d > second) second = d;
  }
  return static_cast<double>(best - second);
}

// Ô của điểm theo phép chiếu đại số của kernel (x = S·(v·P)/(v·c), y = S·(v·Q)/(v·c), làm tròn lục giác) tính bằng long double.
std::uint64_t ref_cell(double lon_deg, double lat_deg, int res) {
  const long double la = lat_deg * enc::kDeg2Rad, lo = lon_deg * enc::kDeg2Rad;  // radian đã làm tròn về double, như kernel và libh3
  const long double v[3] = {cosl(la) * cosl(lo), cosl(la) * sinl(lo), sinl(la)};
  const auto& T = h3tab::kTab[res & 1];
  int face = 0;
  long double best = -2;
  for (int f = 0; f < 20; ++f) {
    const long double d = v[0] * T[0][f] + v[1] * T[1][f] + v[2] * T[2][f];
    if (d > best) best = d, face = f;
  }
  const long double a = v[0] * T[3][face] + v[1] * T[4][face] + v[2] * T[5][face];
  const long double b = v[0] * T[6][face] + v[1] * T[7][face] + v[2] * T[8][face];
  const long double x = h3tab::kScale[res] * a / best, y = h3tab::kScale[res] * b / best, s3 = sqrtl(3.0L);
  const long double q = x + y / s3, jj = 2 * y / s3, r = -jj, s = jj - q;
  long double rq = roundl(q), rr = roundl(r);
  const long double rs = roundl(s), dq = fabsl(rq - q), dr = fabsl(rr - r), ds = fabsl(rs - s);
  if (dq > dr && dq > ds) rq = -(rr + rs);
  else if (dr > ds) rr = -(rq + rs);
  if (fabsl(rq) > 1e9L || fabsl(rr) > 1e9L) return 0;
  return enc::cell_from_face_ij(res, face, static_cast<int>(rq), static_cast<int>(-rr));
}

struct BoxInfo {
  bool ok;
  BBox padded, raw;
  double pad;
};

BoxInfo box_info(H3Index c) {
  BoxInfo b{};
  b.ok = cell_box_deg(c, b.padded, &b.pad);
  if (!b.ok) return b;
  b.raw = {b.padded.xmin + b.pad, b.padded.ymin + b.pad, b.padded.xmax - b.pad, b.padded.ymax - b.pad};
  return b;
}

void probe_cell(const H3VecEncoder& encv, int res, H3Index c, EncStats& st) {
  Pts p;
  cell_points(c, true, p);
  const std::size_t n = p.size();
  if (n == 0) return;
  ++st.cells;
  std::vector<CellId> got(n);
  std::vector<H3VecEncoder::Probe> pr(n);
  encv.encode(p.lon.data(), p.lat.data(), n, got.data());
  encv.probe(p.lon.data(), p.lat.data(), n, pr.data());
  std::unordered_map<H3Index, BoxInfo> boxes;
  for (std::size_t i = 0; i < n; ++i) {
    const H3Index lib = cell_of(p.lon[i], p.lat[i], res);
    if (lib == 0) continue;
    ++st.points;
    st.final_mismatch += got[i] != lib;
    const std::uint8_t fl = pr[i].flags;
    const bool flagged = (fl & enc::kFlagFallbackMask) != 0;
    st.flagged += flagged;
    const double g = guard_usage(pr[i].x, pr[i].y, pr[i].eps);
    if (!(fl & enc::kFlagDomain)) st.min_g = std::min(st.min_g, g);
    LatLng ll{p.lat[i] * enc::kDeg2Rad, p.lon[i] * enc::kDeg2Rad};
    int lib_face = -1;
    double sqd = 0;
    _geoToClosestFace(&ll, &lib_face, &sqd);
    const bool other_face = lib_face != pr[i].face;
    st.face_diff += other_face;
    const std::uint64_t raw = enc::cell_from_face_ij(res, pr[i].face, pr[i].I, pr[i].J);
    const std::uint64_t ref = ref_cell(p.lon[i], p.lat[i], res);
    const double rad = 2.0 * std::asin(std::min(1.0, 0.5 * std::sqrt(sqd)));  // góc tới tâm mặt gần nhất (sqd: bình phương dây cung)
    const int bin = std::clamp(static_cast<int>(std::floor(std::log10(std::max(rad, 1e-300)))) + 10, 0, EncStats::kBins - 1);
    ++st.bin_points[bin];
    if (ref != 0) {
      st.lib_ne_ref += lib != ref, st.bin_lib_ne_ref[bin] += lib != ref;
      st.raw_ne_ref += raw != 0 && raw != ref;
    }
    if (raw == 0) {
      ++st.backend_zero;
    } else if (raw != lib) {
      ++st.raw_flip;
      st.raw_flip_unflagged += !flagged;
      if (other_face) {
        ++st.flip_other_face;
        st.max_gap_flip = std::max(st.max_gap_flip, face_gap(p.lon[i], p.lat[i], res) / enc::kFaceGap);
      } else {
        ++st.flip_same_face;
        st.max_g_flip = std::max(st.max_g_flip, g);
      }
    }
    auto it = boxes.find(lib);
    if (it == boxes.end()) it = boxes.emplace(lib, box_info(lib)).first;
    const BoxInfo& b = it->second;
    if (!b.ok) {
      ++st.box_fallback;
      continue;
    }
    const double x = p.lon[i], y = p.lat[i];
    const bool outside = !b.padded.contains(Point{x, y});
    st.box_outside += outside, st.bin_outside[bin] += outside;
    const double ex = std::max({b.raw.xmin - x, x - b.raw.xmax, b.raw.ymin - y, y - b.raw.ymax});
    st.max_excess = std::max(st.max_excess, ex);
    if (ex > 0) {
      ++st.box_need_margin, ++st.bin_need[bin];
      st.max_excess_over_pad = std::max(st.max_excess_over_pad, ex / b.pad);
      st.bin_excess[bin] = std::max(st.bin_excess[bin], ex);
      // theo cung: độ vượt trên trục kinh độ nhân cos(vĩ độ)
      const double cl = std::cos(y * enc::kDeg2Rad);
      const double arc = std::max({(b.raw.xmin - x) * cl, (x - b.raw.xmax) * cl, b.raw.ymin - y, y - b.raw.ymax});
      st.bin_k[bin] = std::max(st.bin_k[bin], arc / kR2D * std::sin(rad) / enc::kUnitRoundoff);
    }
  }
}

struct CellSet {
  std::string name;
  std::vector<H3Index> cells;
};

std::vector<CellSet> global_sets(int res, double scale, std::mt19937_64& rng) {
  std::uniform_real_distribution<double> u(0.0, 1.0);
  std::vector<CellSet> sets;
  const auto count = [&](int base) { return std::max(8, static_cast<int>(base * scale)); };
  CellSet rnd{"global", {}};
  for (int i = 0; i < count(1500); ++i) rnd.cells.push_back(cell_of(360.0 * u(rng) - 180.0, std::asin(2.0 * u(rng) - 1.0) * kR2D, res));
  sets.push_back(rnd);
  CellSet seam{"face_seam", {}};  // điểm chiếu lên mặt phẳng trung trực của hai tâm mặt tốt nhất: nằm trên biên chung của hai mặt
  for (int i = 0; i < count(1500); ++i) {
    const double z = 2.0 * u(rng) - 1.0, ph = 6.283185307179586 * u(rng), rr = std::sqrt(1.0 - z * z);
    double v[3] = {rr * std::cos(ph), rr * std::sin(ph), z};
    int bf = 0, sf = 0;
    double best = -2, second = -2;
    for (int f = 0; f < 20; ++f) {
      const double d = v[0] * h3tab::kTab[0][0][f] + v[1] * h3tab::kTab[0][1][f] + v[2] * h3tab::kTab[0][2][f];
      if (d > best) second = best, sf = bf, best = d, bf = f;
      else if (d > second) second = d, sf = f;
    }
    double nrm[3], nl = 0, dot = 0;
    for (int k = 0; k < 3; ++k) nrm[k] = h3tab::kTab[0][k][bf] - h3tab::kTab[0][k][sf], nl += nrm[k] * nrm[k];
    for (int k = 0; k < 3; ++k) nrm[k] /= std::sqrt(nl), dot += v[k] * nrm[k];
    double w[3], wl = 0;
    for (int k = 0; k < 3; ++k) w[k] = v[k] - dot * nrm[k], wl += w[k] * w[k];
    wl = std::sqrt(wl);
    seam.cells.push_back(cell_of(std::atan2(w[1], w[0]) * kR2D, std::asin(w[2] / wl) * kR2D, res));
  }
  sets.push_back(seam);
  CellSet pent{"pentagon", {}};
  H3Index pg[12] = {};
  if (getPentagons(res, pg) == E_SUCCESS)
    for (H3Index h : pg) add_disk(h, 2, pent.cells);
  sets.push_back(pent);
  CellSet centre{"face_centre", {}};
  for (int f = 0; f < 20; ++f) {
    const double cx = h3tab::kTab[0][0][f], cy = h3tab::kTab[0][1][f], cz = h3tab::kTab[0][2][f];
    add_disk(cell_of(std::atan2(cy, cx) * kR2D, std::asin(cz) * kR2D, res), 2, centre.cells);
  }
  sets.push_back(centre);
  CellSet radial{"face_centre_radial", {}};  // điểm ở góc r quanh tâm mặt, r = 1e-9 … 3e-3 rad, 12 phương vị (P, Q: cơ sở tiếp tuyến của mặt)
  for (int f = 0; f < 20; f += scale >= 1.0 ? 1 : 5)
    for (int ex = -9; ex <= -3; ++ex)
      for (double mant : {1.0, 3.0})
        for (int az = 0; az < 12; ++az) {
          const double r = mant * std::pow(10.0, ex), a = az * 0.5235987755982988;
          const auto& T = h3tab::kTab[res & 1];
          double w[3];
          for (int k = 0; k < 3; ++k) w[k] = std::cos(r) * T[k][f] + std::sin(r) * (std::cos(a) * T[3 + k][f] + std::sin(a) * T[6 + k][f]);
          radial.cells.push_back(cell_of(std::atan2(w[1], w[0]) * kR2D, std::asin(w[2]) * kR2D, res));
        }
  sets.push_back(radial);
  CellSet polar{"lat_80_89", {}};
  for (int i = 0; i < count(1000); ++i)
    polar.cells.push_back(cell_of(360.0 * u(rng) - 180.0, (u(rng) < 0.5 ? 1.0 : -1.0) * (80.0 + 8.9 * u(rng)), res));
  sets.push_back(polar);
  for (auto& s : sets) s.cells.erase(std::remove(s.cells.begin(), s.cells.end(), H3Index{0}), s.cells.end());
  return sets;
}

std::uint64_t run_encoder(const std::string& out_dir, double scale, unsigned threads, std::uint64_t seed) {
  std::ofstream f(out_dir + "/encoder_box.csv");
  f << "res,set,cells,points,final_mismatch,raw_flip,raw_flip_unflagged,flip_same_face,flip_other_face,backend_zero,flagged,face_diff,"
       "max_g_flip,max_gap_flip,min_g,box_fallback_points,box_outside,box_need_margin,max_excess_deg,max_excess_over_pad,lib_ne_ref,"
       "raw_ne_ref\n";
  std::ofstream fr(out_dir + "/box_vs_radius.csv");
  fr << "res,log10_r_low,points,lib_ne_ref,box_need_margin,box_outside,max_excess_deg,max_k\n";
  std::uint64_t bad = 0;
  std::mt19937_64 rng(seed);
  for (int res : {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 15}) {
    const H3VecEncoder encv(res);
    EncStats all;
    for (const CellSet& set : global_sets(res, scale, rng)) {
      const double t0 = now_s();
      std::vector<EncStats> per(resolve_threads(threads));
      parallel_chunks(set.cells.size(), 4, threads, [&](unsigned tid, std::size_t b, std::size_t e) {
        for (std::size_t i = b; i < e; ++i) probe_cell(encv, res, set.cells[i], per[tid]);
      });
      EncStats st;
      for (const EncStats& s : per) st.merge(s);
      all.merge(st);
      bad += st.final_mismatch + st.raw_flip_unflagged + st.box_outside;
      f << res << ',' << set.name << ',' << st.cells << ',' << st.points << ',' << st.final_mismatch << ',' << st.raw_flip << ','
        << st.raw_flip_unflagged << ',' << st.flip_same_face << ',' << st.flip_other_face << ',' << st.backend_zero << ',' << st.flagged
        << ',' << st.face_diff << ',' << st.max_g_flip << ',' << st.max_gap_flip << ',' << st.min_g << ',' << st.box_fallback << ','
        << st.box_outside << ',' << st.box_need_margin << ',' << st.max_excess << ',' << st.max_excess_over_pad << ',' << st.lib_ne_ref
        << ',' << st.raw_ne_ref << '\n';
      f.flush();
      std::printf("[encoder] res %2d %-18s %6llu ô %10llu điểm | lệch libh3 %llu | thô khác %llu (không cờ %llu), dải cần %.4f, khe mặt cần "
                  "%.3g | ngoài hộp %llu, cần nới %llu, vượt %.3g° (%.3g độ nới) | khác mốc: libh3 %llu, kernel %llu | %.1f s\n",
                  res, set.name.c_str(), static_cast<unsigned long long>(st.cells), static_cast<unsigned long long>(st.points),
                  static_cast<unsigned long long>(st.final_mismatch), static_cast<unsigned long long>(st.raw_flip),
                  static_cast<unsigned long long>(st.raw_flip_unflagged), st.max_g_flip, st.max_gap_flip,
                  static_cast<unsigned long long>(st.box_outside), static_cast<unsigned long long>(st.box_need_margin), st.max_excess,
                  st.max_excess_over_pad, static_cast<unsigned long long>(st.lib_ne_ref), static_cast<unsigned long long>(st.raw_ne_ref),
                  now_s() - t0);
      std::fflush(stdout);
    }
    for (int b = 0; b < EncStats::kBins; ++b)
      if (all.bin_points[b])
        fr << res << ',' << b - 10 << ',' << all.bin_points[b] << ',' << all.bin_lib_ne_ref[b] << ',' << all.bin_need[b] << ','
           << all.bin_outside[b] << ',' << all.bin_excess[b] << ',' << all.bin_k[b] << '\n';
    fr.flush();
  }
  return bad;
}

// ---------------------------------------------------------------------------------------------- H3: chỉ mục thật
struct IdxStats {
  std::uint64_t cells = 0, points = 0, out_of_domain = 0, inside = 0, mismatch_coarse = 0, mismatch_flat = 0, path[7] = {};
  void merge(const IdxStats& o) {
    cells += o.cells, points += o.points, out_of_domain += o.out_of_domain, inside += o.inside;
    mismatch_coarse += o.mismatch_coarse, mismatch_flat += o.mismatch_flat;
    for (int k = 0; k < 7; ++k) path[k] += o.path[k];
  }
};

void probe_index_cell(const TriStateIndex& idx, const AcceleratedPip& exact, H3Index c, std::uint64_t seed, IdxStats& st) {
  Pts p;
  cell_points(c, false, p);
  const std::size_t n = p.size();
  if (n == 0) return;
  ++st.cells;
  // xáo trộn để mỗi khúc 256 điểm có đủ loại điểm của ô (bộ điều khiển thích nghi của lưới thô xét theo khúc)
  std::vector<std::uint32_t> perm(n);
  for (std::size_t i = 0; i < n; ++i) perm[i] = static_cast<std::uint32_t>(i);
  std::mt19937_64 rng(seed ^ c);
  std::shuffle(perm.begin(), perm.end(), rng);
  Pts q;
  q.lon.resize(n), q.lat.resize(n);
  for (std::size_t i = 0; i < n; ++i) q.lon[i] = p.lon[perm[i]], q.lat[i] = p.lat[perm[i]];
  std::vector<std::uint8_t> a(n), b(n);
  std::vector<QueryPath> paths(n);
  idx.contains_batch(q.lon.data(), q.lat.data(), n, a.data());                // pipeline mặc định (có lưới thô)
  idx.contains_batch(q.lon.data(), q.lat.data(), n, b.data(), paths.data());  // đường phẳng có thống kê
  for (std::size_t i = 0; i < n; ++i) {
    const bool truth = exact.contains(Point{q.lon[i], q.lat[i]});
    ++st.points;
    st.out_of_domain += !(std::fabs(q.lon[i]) <= 180.0 && std::fabs(q.lat[i]) <= 90.0);
    st.inside += truth;
    st.mismatch_coarse += (a[i] != 0) != truth;
    st.mismatch_flat += (b[i] != 0) != truth;
    ++st.path[static_cast<int>(paths[i])];
  }
}

std::vector<CellSet> index_sets(const TriStateIndex& idx, const Polygon& poly, int res, double scale, std::mt19937_64& rng) {
  const auto cap = [&](std::size_t base) { return std::max<std::size_t>(8, static_cast<std::size_t>(base * scale)); };
  std::vector<CellSet> sets;
  std::vector<H3Index> bnd;
  std::unordered_set<H3Index> bset;
  idx.for_each_boundary_cell([&](CellId c, std::size_t) { bnd.push_back(c), bset.insert(c); });
  std::sort(bnd.begin(), bnd.end());  // thứ tự duyệt bảng băm không ổn định giữa các lần dựng
  std::shuffle(bnd.begin(), bnd.end(), rng);
  if (bnd.size() > cap(3000)) bnd.resize(cap(3000));
  sets.push_back({"boundary", bnd});
  CellSet ring{"ring1", {}};  // ô kề ô biên mà không phải ô biên: Cin hoặc Cout ngay sát đường biên
  {
    std::unordered_set<H3Index> seen;
    for (H3Index c : bnd) {
      std::vector<H3Index> d;
      add_disk(c, 1, d);
      for (H3Index h : d)
        if (!bset.count(h) && seen.insert(h).second) ring.cells.push_back(h);
    }
    std::sort(ring.cells.begin(), ring.cells.end());
    std::shuffle(ring.cells.begin(), ring.cells.end(), rng);
    if (ring.cells.size() > cap(3000)) ring.cells.resize(cap(3000));
  }
  sets.push_back(ring);
  BBox bb{1e300, 1e300, -1e300, -1e300};
  for (const auto& r : poly.rings)
    for (const Point& v : r) bb = {std::min(bb.xmin, v.x), std::min(bb.ymin, v.y), std::max(bb.xmax, v.x), std::max(bb.ymax, v.y)};
  CellSet rnd{"bbox_random", {}};
  std::uniform_real_distribution<double> u(0.0, 1.0);
  for (std::size_t i = 0; i < cap(1500); ++i)
    rnd.cells.push_back(cell_of(bb.xmin + u(rng) * (bb.xmax - bb.xmin), bb.ymin + u(rng) * (bb.ymax - bb.ymin), res));
  sets.push_back(rnd);
  if (res >= 2) {
    // Khối = ô res−2. «đầy» = mọi ô con đều là Cin. Lưới thô: kIn nếu cả khối và 6 khối kề đều đầy, kOut nếu cả 7 đều vắng (§17.2).
    std::unordered_map<H3Index, std::uint32_t> cin;  // khối -> số ô con Cin
    std::unordered_set<H3Index> present;
    idx.for_each_interior_cell([&](CellId c) {
      H3Index par = 0;
      if (cellToParent(c, res - 2, &par) == E_SUCCESS) ++cin[par], present.insert(par);
    });
    idx.for_each_boundary_cell([&](CellId c, std::size_t) {
      H3Index par = 0;
      if (cellToParent(c, res - 2, &par) == E_SUCCESS) present.insert(par);
    });
    const auto full = [&](H3Index b) {
      const auto it = cin.find(b);
      std::int64_t kids = 0;
      return it != cin.end() && cellToChildrenSize(b, res, &kids) == E_SUCCESS && it->second == static_cast<std::uint32_t>(kids);
    };
    std::vector<H3Index> blocks(present.begin(), present.end());
    std::sort(blocks.begin(), blocks.end());
    std::shuffle(blocks.begin(), blocks.end(), rng);
    std::vector<H3Index> full_edge, kin_rim, absent_edge;
    std::unordered_set<H3Index> seen_absent;
    for (H3Index b : blocks) {
      if (full_edge.size() >= cap(250) && kin_rim.size() >= cap(250) && absent_edge.size() >= cap(250)) break;
      std::vector<H3Index> r1, r2;
      add_disk(b, 1, r1), add_disk(b, 2, r2);
      bool all1 = true, all2 = true;
      for (H3Index h : r1) {
        all1 = all1 && full(h);
        if (!present.count(h) && absent_edge.size() < cap(250) && seen_absent.insert(h).second) absent_edge.push_back(h);
      }
      for (H3Index h : r2) all2 = all2 && full(h);
      if (!full(b)) continue;
      if (!all1 && full_edge.size() < cap(250)) full_edge.push_back(b);
      if (all1 && !all2 && kin_rim.size() < cap(250)) kin_rim.push_back(b);
    }
    const auto kids_of = [&](const std::vector<H3Index>& bl, const char* name) {
      CellSet s{name, {}};
      for (H3Index b : bl) {
        std::int64_t nk = 0;
        if (cellToChildrenSize(b, res, &nk) != E_SUCCESS) continue;
        std::vector<H3Index> kids(static_cast<std::size_t>(nk));
        if (cellToChildren(b, res, kids.data()) != E_SUCCESS) continue;
        kids.erase(std::remove(kids.begin(), kids.end(), H3Index{0}), kids.end());
        std::shuffle(kids.begin(), kids.end(), rng);
        for (std::size_t k = 0; k < std::min<std::size_t>(4, kids.size()); ++k) s.cells.push_back(kids[k]);
      }
      sets.push_back(s);
    };
    kids_of(full_edge, "coarse_full_edge");
    kids_of(kin_rim, "coarse_kin_rim");
    kids_of(absent_edge, "coarse_absent_edge");
  }
  for (auto& s : sets) s.cells.erase(std::remove(s.cells.begin(), s.cells.end(), H3Index{0}), s.cells.end());
  return sets;
}

std::uint64_t run_index(const std::string& data, const std::string& out_dir, double scale, unsigned threads, std::uint64_t seed,
                        const std::vector<int>& res_list) {
  struct Cfg {
    const char* name;
    int res;
  };
  std::vector<Cfg> cfgs = {{"VNM", 9}, {"NOR", 9}, {"IDN", 8}, {"CHL", 8}, {"USA", 6}, {"RUS", 6}, {"CAN", 8}};
  if (!res_list.empty()) {  // §27: res do người dùng chọn (vd. res thô mà mô hình chi phí hay chọn), thêm ba đa giác của juhasz_bench
    cfgs.clear();
    for (const char* name : {"VNM", "NOR", "IDN", "CHL", "USA", "RUS", "CAN", "BRA", "ZAF", "LON_URBAN"})
      for (int r : res_list) cfgs.push_back({name, r});
  }
  std::ofstream f(out_dir + (res_list.empty() ? "/index.csv" : "/index_res.csv"));
  f << "polygon,res,set,cells,points,out_of_domain,inside,mismatch_coarse,mismatch_flat,path_miss,path_interior,path_stage1_in,"
       "path_stage1_out,path_stage2,path_fallback,path_box_violation\n";
  std::uint64_t bad = 0;
  std::mt19937_64 rng(seed + 1);
  for (const Cfg& cfg : cfgs) {
    const Polygon poly = load_polygon_txt(data + "/" + cfg.name + ".txt");
    TriStateOptions opt;
    opt.build_threads = threads;
    const TriStateIndex idx = TriStateIndex::build(poly, cfg.res, opt);
    const AcceleratedPip exact(poly);
    for (const CellSet& set : index_sets(idx, poly, cfg.res, scale, rng)) {
      const double t0 = now_s();
      std::vector<IdxStats> per(resolve_threads(threads));
      parallel_chunks(set.cells.size(), 4, threads, [&](unsigned tid, std::size_t b, std::size_t e) {
        for (std::size_t i = b; i < e; ++i) probe_index_cell(idx, exact, set.cells[i], seed, per[tid]);
      });
      IdxStats st;
      for (const IdxStats& s : per) st.merge(s);
      bad += st.mismatch_coarse + st.mismatch_flat + st.path[static_cast<int>(QueryPath::BoxViolation)];
      f << cfg.name << ',' << cfg.res << ',' << set.name << ',' << st.cells << ',' << st.points << ',' << st.out_of_domain << ','
        << st.inside << ',' << st.mismatch_coarse << ',' << st.mismatch_flat;
      for (int k = 0; k < 7; ++k) f << ',' << st.path[k];
      f << '\n';
      f.flush();
      std::printf("[index] %s res %d %-18s %6llu ô %10llu điểm (%.1f%% trong) | sai: lưới thô %llu, phẳng %llu | vi phạm hộp %llu | %.1f s\n",
                  cfg.name, cfg.res, set.name.c_str(), static_cast<unsigned long long>(st.cells),
                  static_cast<unsigned long long>(st.points), st.points ? 100.0 * st.inside / st.points : 0.0,
                  static_cast<unsigned long long>(st.mismatch_coarse), static_cast<unsigned long long>(st.mismatch_flat),
                  static_cast<unsigned long long>(st.path[static_cast<int>(QueryPath::BoxViolation)]), now_s() - t0);
      std::fflush(stdout);
    }
  }
  return bad;
}

}  // namespace

int main(int argc, char** argv) {
  std::string data = std::string(std::getenv("HOME") ? std::getenv("HOME") : ".") + "/pip_data", out_dir = ".";
  double scale = 1.0;
  unsigned threads = 0;
  std::uint64_t seed = 25;
  bool do_enc = false, do_idx = false;
  std::vector<int> res_list;
  for (int i = 1; i < argc; ++i) {
    const std::string a = argv[i];
    if (a == "encoder") do_enc = true;
    else if (a == "index") do_idx = true;
    else if (a == "--data" && i + 1 < argc) data = argv[++i];
    else if (a == "--out" && i + 1 < argc) out_dir = argv[++i];
    else if (a == "--cells-scale" && i + 1 < argc) scale = std::stod(argv[++i]);
    else if (a == "--threads" && i + 1 < argc) threads = static_cast<unsigned>(std::stoul(argv[++i]));
    else if (a == "--seed" && i + 1 < argc) seed = std::stoull(argv[++i]);
    else if (a == "--res" && i + 1 < argc) {  // danh sách res cách nhau bởi dấu phẩy, vd. 2,3,4
      std::stringstream ss(argv[++i]);
      for (std::string t; std::getline(ss, t, ',');) res_list.push_back(std::stoi(t));
    }
    else {
      std::fprintf(stderr, "tham số lạ: %s\n", a.c_str());
      return 2;
    }
  }
  if (!do_enc && !do_idx) do_enc = do_idx = true;
  {
    std::ofstream env(out_dir + "/env.txt");
    env << "exactness_probe (spec §25)\nseed=" << seed << " cells_scale=" << scale << " threads=" << resolve_threads(threads)
        << "\nbước lệch: k × 2^-46° (" << kStepDeg << "°), k = 1 … 7e8 (34 bước); 6 vị trí mỗi cạnh; 8 hướng\n"
        << "dải bảo vệ: Ka=" << enc::kGuardKa << " Kb=" << enc::kGuardKb << " khe hòa mặt=" << enc::kFaceGap
        << "\nđộ nới hộp ô: " << kCellBoxMarginDeg << "° + " << kCellBoxMarginRel << " × cạnh lớn của hộp + " << kCellBoxAcosK
        << " · u / (sin(r_min) · cos φ)\n"
        << "encoder: avx2=" << H3VecEncoder::avx2_available() << " avx512=" << H3VecEncoder::avx512_available() << "\n";
  }
  const double t0 = now_s();
  std::uint64_t bad = 0;
  if (do_enc) bad += run_encoder(out_dir, scale, threads, seed);
  if (do_idx) bad += run_index(data, out_dir, scale, threads, seed, res_list);
  std::printf("%s: %llu phản ví dụ (%.0f s)\n", bad == 0 ? "KHÔNG TÌM THẤY PHẢN VÍ DỤ" : "CÓ PHẢN VÍ DỤ", static_cast<unsigned long long>(bad),
              now_s() - t0);
  return bad == 0 ? 0 : 1;
}
