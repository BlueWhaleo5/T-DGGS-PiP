#include <gtest/gtest.h>

#include <cstdio>
#include <random>
#include <vector>

#include "pip/index/succinct_bitvec.hpp"

using pip::RunOffsets;
using pip::SuccinctBitVector;

namespace {
int select_naive(std::uint64_t w, unsigned r) {
  for (int i = 0; i < 64; ++i)
    if ((w >> i) & 1U) {
      if (r == 0) return i;
      --r;
    }
  return -1;
}

struct Naive {
  std::vector<std::uint64_t> words;
  std::size_t n = 0;
  std::vector<std::size_t> pos;  // vị trí các bit 1
  std::vector<std::size_t> pre;  // pre[i] = số bit 1 trong [0,i)
};

Naive make_random(std::size_t n, double density, std::mt19937_64& rng) {
  Naive v;
  v.n = n;
  v.words.assign((n >> 6) + 1, 0);
  std::bernoulli_distribution bit(density);
  v.pre.assign(n + 1, 0);
  for (std::size_t i = 0; i < n; ++i) {
    const bool b = bit(rng);
    if (b) {
      v.words[i >> 6] |= std::uint64_t{1} << (i & 63);
      v.pos.push_back(i);
    }
    v.pre[i + 1] = v.pre[i] + (b ? 1 : 0);
  }
  return v;
}
}  // namespace

TEST(SelectInWord, AllImplementationsAgreeWithNaive) {
  std::mt19937_64 rng(1);
  std::vector<std::uint64_t> words = {0ULL, ~0ULL, 1ULL, 1ULL << 63, 0x8000000000000001ULL, 0xAAAAAAAAAAAAAAAAULL,
                                      0x5555555555555555ULL, 0xFF00FF00FF00FF00ULL, 0x00000000FFFFFFFFULL};
  for (int d = 1; d <= 63; ++d) {  // mật độ khác nhau
    for (int rep = 0; rep < 2000; ++rep) {
      std::uint64_t w = rng();
      for (int k = 0; k < d / 8; ++k) w &= rng();
      words.push_back(w);
    }
  }
  const bool has_bmi2 = pip::detail::g_has_bmi2;
  std::size_t checked = 0;
  for (std::uint64_t w : words) {
    const unsigned pc = static_cast<unsigned>(__builtin_popcountll(w));
    for (unsigned r = 0; r < pc; ++r) {
      const int ref = select_naive(w, r);
      ASSERT_EQ(pip::select_in_word_portable(w, r), static_cast<std::uint32_t>(ref)) << std::hex << w << " r=" << r;
      if (has_bmi2) {
        ASSERT_EQ(pip::select_in_word_bmi2(w, r), static_cast<std::uint32_t>(ref)) << std::hex << w;
      }
      ASSERT_EQ(pip::select_in_word(w, r), static_cast<std::uint32_t>(ref));
      ++checked;
    }
  }
  std::printf("[select_in_word] %zu phép chọn bit, BMI2=%s\n", checked, has_bmi2 ? "có" : "không");
}

TEST(SuccinctBitVector, RankSelectMatchNaiveExhaustively) {
  std::mt19937_64 rng(2);
  const std::size_t sizes[] = {0, 1, 2, 63, 64, 65, 1023, 1024, 1025, 2047, 2048, 8191, 8192, 8193, 16385, 100003};
  const double densities[] = {0.0, 1e-3, 0.05, 0.3, 0.5, 0.9, 1.0};
  for (std::size_t n : sizes)
    for (double d : densities) {
      const Naive v = make_random(n, d, rng);
      const SuccinctBitVector bv(v.words, n);
      ASSERT_EQ(bv.size(), n);
      ASSERT_EQ(bv.ones(), v.pos.size()) << "n=" << n << " d=" << d;
      for (std::size_t i = 0; i <= n; ++i) ASSERT_EQ(bv.rank1(i), v.pre[i]) << "rank n=" << n << " d=" << d << " i=" << i;
      for (std::size_t k = 0; k < v.pos.size(); ++k) ASSERT_EQ(bv.select1(k), v.pos[k]) << "select n=" << n << " d=" << d << " k=" << k;
      for (std::size_t i = 0; i < n; i += 37) ASSERT_EQ(bv.get(i), ((v.words[i >> 6] >> (i & 63)) & 1U) != 0);
    }
}

TEST(SuccinctBitVector, SparseRegionsAndClusteredOnes) {
  // Bit 1 co cụm xen các vùng rất thưa: kiểm tra tìm nhị phân giữa hai mẫu select.
  std::mt19937_64 rng(3);
  const std::size_t n = 3000000;
  std::vector<std::uint64_t> words((n >> 6) + 1, 0);
  std::vector<std::size_t> pos;
  std::size_t i = 0;
  while (i < n) {
    const std::size_t burst = 1 + rng() % 5000;  // cụm đặc
    for (std::size_t j = 0; j < burst && i < n; ++j, ++i)
      if (rng() % 3 != 0) {
        words[i >> 6] |= std::uint64_t{1} << (i & 63);
        pos.push_back(i);
      }
    i += rng() % 300000;  // khoảng trống dài
  }
  const SuccinctBitVector bv(words, n);
  ASSERT_EQ(bv.ones(), pos.size());
  for (std::size_t k = 0; k < pos.size(); k += 7) ASSERT_EQ(bv.select1(k), pos[k]);
  ASSERT_EQ(bv.select1(pos.size() - 1), pos.back());
  std::size_t cnt = 0, next = 0;
  for (std::size_t p = 0; p <= n; p += 997) {
    while (next < pos.size() && pos[next] < p) ++next;
    cnt = next;
    ASSERT_EQ(bv.rank1(p), cnt) << "p=" << p;
  }
}

TEST(RunOffsets, PrefixSumsMatchForBothSchemes) {
  std::mt19937_64 rng(4);
  for (int it = 0; it < 60; ++it) {
    const std::size_t n = rng() % 20000;
    std::vector<std::uint32_t> z(n);
    std::uint64_t acc = 0;
    std::vector<std::uint64_t> pre(n + 1, 0);
    for (std::size_t i = 0; i < n; ++i) {
      const unsigned kind = static_cast<unsigned>(rng() % 10);
      z[i] = kind < 6 ? static_cast<std::uint32_t>(rng() % 3) : (kind < 9 ? static_cast<std::uint32_t>(rng() % 40) : static_cast<std::uint32_t>(rng() % 5000));
      acc += z[i];
      pre[i + 1] = acc;
    }
    const RunOffsets a(z, RunOffsets::Scheme::Succinct), b(z, RunOffsets::Scheme::Csr);
    for (std::size_t k = 0; k <= n; ++k) {
      ASSERT_EQ(a.offset(k), pre[k]) << "n=" << n << " k=" << k;
      ASSERT_EQ(b.offset(k), pre[k]);
    }
  }
}

// Phụ trợ ≤ 5% độ dài (bài báo hứa o(L) ≤ 0.05L). In ra số đo thực cho nhiều mật độ.
TEST(SuccinctBitVector, DirectoryOverheadBelowFivePercent) {
  std::mt19937_64 rng(5);
  const std::size_t n = 8000000;
  for (double d : {1.0 / 9.0, 1.0 / 3.5, 0.5, 1.0}) {
    const Naive v = make_random(n, d, rng);
    const SuccinctBitVector bv(v.words, n);
    std::printf("[overhead] mật độ bit 1 = %.3f: phụ trợ = %.3f%% của L (rank %.2f%% + select <= %.2f%%)\n", d,
                100.0 * bv.overhead_ratio(), 100.0 * (16.0 / 1024 + 32.0 / 8192),
                100.0 * 32.0 * d / SuccinctBitVector::kSelectSample);
    EXPECT_LT(bv.overhead_ratio(), 0.05);
  }
}
