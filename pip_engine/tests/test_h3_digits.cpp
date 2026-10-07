// Kiểm thử vòng chữ số H3 vector hóa (Pha 4): phép chia 7, công thức bảng tra, kernel mọi backend so với
// (1) fast_face_ijk_to_h3 của Pha 2 và (2) _faceIjkToH3 của libh3, cùng đường encode đầu-cuối.
#include <gtest/gtest.h>

#include <h3api.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>
#include <string>
#include <vector>

#include "pip/core/simd_scalar.hpp"
#include "pip/dggs/h3_digits_kernel.hpp"
#include "pip/dggs/h3_encoder.hpp"
#include "pip/dggs/h3_encoder_internal.hpp"
#include "pip/dggs/h3_encoder_testing.hpp"
#include "test_util.hpp"

extern "C" {
#include "coordijk.h"
#include "faceijk.h"
#include "h3Index.h"
}

using namespace pip;
using pip_test::scaled;

namespace {

const char* name_of(EncoderBackend b) {
  switch (b) {
    case EncoderBackend::Scalar: return "scalar";
    case EncoderBackend::ScalarFma: return "scalar_fma";
    case EncoderBackend::Avx2: return "avx2";
    case EncoderBackend::Avx512: return "avx512";
    default: return "auto";
  }
}

std::vector<EncoderBackend> available_backends() {
  std::vector<EncoderBackend> v{EncoderBackend::Scalar};
  if (H3VecEncoder::scalar_fma_available()) v.push_back(EncoderBackend::ScalarFma);
  if (H3VecEncoder::avx2_available()) v.push_back(EncoderBackend::Avx2);
  if (H3VecEncoder::avx512_available()) v.push_back(EncoderBackend::Avx512);
  return v;
}

// ---- tham chiếu một cấp, đúng công thức gốc (Pha 2 / libh3) ------------------------------------------------------
int ref_round7(int x) {
  const int y = x + 3;
  int q = y / 7;
  q -= (y - q * 7) < 0;
  return q;
}

// (a, b) của cấp con `lvl` -> chữ số và (a, b) của cấp cha, theo đúng thứ tự phép tính của fast_face_ijk_to_h3.
int ref_level(int a, int b, int lvl, int& na, int& nb) {
  const int m0 = std::min({a, b, 0});
  const int li = a - m0, lj = b - m0, lk = -m0;  // ijk chuẩn hóa của ô con
  const bool class3 = (lvl & 1) != 0;
  int ni, nj;
  if (class3) {
    ni = ref_round7(3 * a - b);
    nj = ref_round7(a + 2 * b);
  } else {
    ni = ref_round7(2 * a + b);
    nj = ref_round7(3 * b - a);
  }
  const int m = std::min({ni, nj, 0});
  const int i = ni - m, j = nj - m, k = -m;
  int ci, cj, ck;
  if (class3) {
    ci = 3 * i + j; cj = 3 * j + k; ck = i + 3 * k;
  } else {
    ci = 3 * i + k; cj = i + 3 * j; ck = j + 3 * k;
  }
  const int mc = std::min({ci, cj, ck});
  int di = li - (ci - mc), dj = lj - (cj - mc), dk = lk - (ck - mc);
  const int md = std::min({di, dj, dk});
  di -= md; dj -= md; dk -= md;
  na = ni;
  nb = nj;
  if ((di | dj | dk) > 1) return -1;
  return 4 * di + 2 * dj + dk;
}

// Cùng một cấp theo công thức rút gọn của h3_digits_kernel.hpp, bằng số nguyên thường (không bias, không SIMD).
int table_level(int a, int b, int lvl, int& na, int& nb) {
  const bool class3 = (lvl & 1) != 0;
  const int u = class3 ? a + 2 * b : 2 * a + b;
  const int y = u + 3;
  int q = y / 7;
  if (y - q * 7 < 0) --q;
  const int t = y - q * 7;
  const int corr[7] = {-1, -1, 0, 0, 0, 1, 1};
  if (class3) {
    na = 3 * q - b + corr[t];
    nb = q;
    return enc::kDigitTabIII[t];
  }
  na = q;
  nb = 3 * q - a + corr[t];
  return enc::kDigitTabII[t];
}

}  // namespace

// Phép chia 7 bằng nhân với ceil(2^32/7): vét cạn [0, 6e7) (miền dùng thật ~5.5e7) và mẫu ngẫu nhiên tới 1.3e9.
TEST(Div7, ExhaustiveAllBackends) {
  const std::int64_t limit = pip_test::quick_mode() ? 2000000 : 60000000;
  for (EncoderBackend be : available_backends()) {
    std::int64_t bad = -1;
    ASSERT_TRUE(enc::div7_check(be, limit, bad));
    EXPECT_EQ(bad, 0) << name_of(be);
  }
}

// Công thức rút gọn (một phép chia + tra bảng theo dư) phải trùng công thức gốc trên mọi (a, b) trong lưới lớn,
// ở cả hai lớp. Đây là kiểm chứng của phép suy ra trong h3_digits_kernel.hpp, độc lập với SIMD.
TEST(DigitTables, MatchOriginalFormulasExhaustively) {
  const int R = pip_test::quick_mode() ? 60 : 400;
  std::int64_t checked = 0;
  for (int lvl : {1, 2}) {
    for (int a = -R; a <= R; ++a)
      for (int b = -R; b <= R; ++b) {
        int ra, rb, ta, tb;
        const int rd = ref_level(a, b, lvl, ra, rb);
        const int td = table_level(a, b, lvl, ta, tb);
        ASSERT_GE(rd, 0) << "ref không phải vector đơn vị a=" << a << " b=" << b;
        ASSERT_EQ(rd, td) << "chữ số lệch lvl=" << lvl << " a=" << a << " b=" << b;
        ASSERT_EQ(ra, ta) << "a lệch lvl=" << lvl << " a=" << a << " b=" << b;
        ASSERT_EQ(rb, tb) << "b lệch lvl=" << lvl << " a=" << a << " b=" << b;
        ++checked;
      }
  }
  std::printf("[digit-tables] %lld cặp (a,b) × lớp, công thức rút gọn == công thức gốc\n", static_cast<long long>(checked));
}

namespace {

struct Sample {
  int face, a, b;
};

// So kernel của `backend` với tham chiếu trên một danh sách mẫu; trả số ca lệch.
std::size_t compare_kernel(EncoderBackend backend, int res, const std::vector<Sample>& s, bool vs_libh3) {
  const std::size_t n = s.size();
  const std::size_t np = (n + 15) / 16 * 16;
  std::vector<std::int32_t> A(np, 0), B(np, 0), a0(np), b0(np);
  std::vector<std::uint32_t> lo(np), hi(np);
  for (std::size_t i = 0; i < n; ++i) {
    A[i] = s[i].a;
    B[i] = s[i].b;
  }
  EXPECT_TRUE(enc::digits_backend(backend, res, A.data(), B.data(), np, lo.data(), hi.data(), a0.data(), b0.data()));
  std::size_t bad = 0;
  for (std::size_t i = 0; i < n; ++i) {
    const int m = std::min({s[i].a, s[i].b, 0});
    const int ci = s[i].a - m, cj = s[i].b - m, ck = -m;  // ijk chuẩn hóa
    const std::uint64_t ref = enc::fast_face_ijk_to_h3(s[i].face, ci, cj, ck, res);
    const std::uint64_t got = enc::finish_cell(s[i].face, a0[i], b0[i], lo[i], hi[i], res);
    std::uint64_t lib = ref;
    if (vs_libh3) {
      FaceIJK f;
      f.face = s[i].face;
      f.coord = {ci, cj, ck};
      lib = _faceIjkToH3(&f, res);
    }
    if ((got != ref || got != lib) && bad++ < 5)
      ADD_FAILURE() << name_of(backend) << " res=" << res << " face=" << s[i].face << " a=" << s[i].a << " b=" << s[i].b
                    << " kernel=" << std::hex << got << " fast=" << ref << " libh3=" << lib << std::dec;
  }
  return bad;
}

}  // namespace

// Vét cạn mọi (mặt, a, b) trong miền hợp lệ cho các res nhỏ (gồm cả điểm ngoài miền mặt: cả hai cùng trả 0).
TEST(DigitKernel, ExhaustiveSmallResolutions) {
  const int max_res = pip_test::quick_mode() ? 2 : 4;
  std::uint64_t total = 0;
  for (int res = 0; res <= max_res; ++res) {
    const int R = static_cast<int>(3.0 * std::pow(std::sqrt(7.0), res)) + 3;
    std::vector<Sample> s;
    for (int f = 0; f < 20; ++f)
      for (int a = -R; a <= R; ++a)
        for (int b = -R; b <= R; ++b) s.push_back({f, a, b});
    for (EncoderBackend be : available_backends()) {
      EXPECT_EQ(compare_kernel(be, res, s, true), 0u) << name_of(be) << " res=" << res;
      total += s.size();
    }
  }
  std::printf("[digit-kernel] vét cạn res 0..%d: %llu phép ghép giống tham chiếu và libh3\n", max_res,
              static_cast<unsigned long long>(total));
}

TEST(DigitKernel, RandomAllResolutions) {
  std::mt19937_64 rng(2026);
  std::uint64_t total = 0;
  for (int res = 0; res <= 15; ++res) {
    const double R = 3.0 * std::pow(std::sqrt(7.0), res) + 2.0;
    std::uniform_real_distribution<double> u(-R, R);
    std::vector<Sample> s;
    for (int i = 0; i < scaled(120000); ++i) s.push_back({static_cast<int>(rng() % 20), static_cast<int>(u(rng)), static_cast<int>(u(rng))});
    // thêm mẫu sát gốc mặt và gần 12 tâm ô ngũ giác (các (a, b) nhỏ ở res thấp đi qua mọi ô gốc)
    for (int i = 0; i < scaled(20000); ++i) s.push_back({static_cast<int>(rng() % 20), static_cast<int>(rng() % 9) - 4, static_cast<int>(rng() % 9) - 4});
    for (EncoderBackend be : available_backends()) {
      EXPECT_EQ(compare_kernel(be, res, s, true), 0u) << name_of(be) << " res=" << res;
      total += s.size();
    }
  }
  std::printf("[digit-kernel] ngẫu nhiên res 0..15: %llu phép ghép giống tham chiếu và libh3\n", static_cast<unsigned long long>(total));
}

// Mọi cách ghép chữ số × mọi backend cho cùng cell id trên điểm thực (gồm ô ngũ giác, phần dư lô).
TEST(DigitKernel, EncodeAgreesAcrossModesAndBackends) {
  std::mt19937_64 rng(31);
  std::normal_distribution<double> g;
  for (int res : {0, 1, 2, 5, 8, 9, 12, 15}) {
    std::vector<double> lon, lat;
    for (int i = 0; i < scaled(60000) + 7; ++i) {  // +7: phần dư lô
      double x = g(rng), y = g(rng), z = g(rng);
      const double n = std::sqrt(x * x + y * y + z * z);
      lat.push_back(std::asin(z / n) * 180.0 / 3.14159265358979323846);
      lon.push_back(std::atan2(y, x) * 180.0 / 3.14159265358979323846);
    }
    std::vector<CellId> ref(lon.size());
    H3VecEncoder lib(res, EncoderBackend::Scalar, DigitAssembly::Libh3);
    lib.encode(lon.data(), lat.data(), lon.size(), ref.data());
    for (EncoderBackend be : available_backends())
      for (DigitAssembly d : {DigitAssembly::Fast, DigitAssembly::Vector}) {
        H3VecEncoder e(res, be, d);
        std::vector<CellId> out(lon.size());
        EncodeStats st;
        e.encode(lon.data(), lat.data(), lon.size(), out.data(), &st);
        std::size_t bad = 0;
        for (std::size_t i = 0; i < out.size(); ++i)
          if (out[i] != ref[i] && bad++ < 3)
            ADD_FAILURE() << name_of(be) << (d == DigitAssembly::Vector ? " vector" : " fast") << " res=" << res << " lon=" << lon[i]
                          << " lat=" << lat[i] << " got=" << std::hex << out[i] << " ref=" << ref[i] << std::dec;
        EXPECT_EQ(bad, 0u);
      }
  }
}
