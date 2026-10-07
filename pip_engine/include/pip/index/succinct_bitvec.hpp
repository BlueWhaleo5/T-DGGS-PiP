#pragma once
// Bitvector tinh gọn với Rank/Select (Pha 3).
//
//  * Rank1: thư mục hai cấp kiểu Jacobson — u32 cộng dồn mỗi siêu khối 8192 bit, u16 tương đối mỗi khối
//    1024 bit, rồi popcount tối đa 16 từ 64 bit: thời gian O(1), phụ trợ 32/8192 + 16/1024 = 1.95% bit.
//  * Select1: mẫu mỗi 2048 bit 1 (lưu chỉ số khối chứa bit đó, u32) + tìm nhị phân trên đoạn khối giữa hai
//    mẫu + chọn bit trong từ (pdep nếu có BMI2, ngược lại SWAR+bảng). Phụ trợ ≤ 32/2048 = 1.56% bit.
//    Lưu ý: Jacobson chỉ cho Rank; Select cần cấu trúc riêng. Thời gian là O(log số khối giữa hai mẫu)
//    — nhỏ khi mật độ bit 1 không quá thưa (đúng với chỉ mục biên của ta: ≥ 1 bit 1 trên vài chục bit).
//  Tổng phụ trợ ≤ 3.5% độ dài (< 0.05·L như bài báo hứa), đo thực trong test và phase3_report.
#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

#if defined(__x86_64__)
#include <immintrin.h>
#endif

namespace pip {

namespace detail {
constexpr std::array<std::array<std::uint8_t, 8>, 256> make_select_lut() {
  std::array<std::array<std::uint8_t, 8>, 256> t{};
  for (int b = 0; b < 256; ++b) {
    int c = 0;
    for (int i = 0; i < 8; ++i)
      if ((b >> i) & 1) t[static_cast<std::size_t>(b)][static_cast<std::size_t>(c++)] = static_cast<std::uint8_t>(i);
  }
  return t;
}
inline constexpr auto kSelectLut = make_select_lut();

#if defined(__x86_64__)
inline const bool g_has_bmi2 = [] {
  __builtin_cpu_init();
  return __builtin_cpu_supports("bmi2") != 0;
}();
#else
inline const bool g_has_bmi2 = false;
#endif
}  // namespace detail

// Vị trí (0..63) của bit 1 thứ r (r tính từ 0) trong w; yêu cầu r < popcount(w). SWAR + bảng tra, không rẽ nhánh.
inline std::uint32_t select_in_word_portable(std::uint64_t x, unsigned k) {
  constexpr std::uint64_t L8 = 0x0101010101010101ULL, H8 = 0x8080808080808080ULL;
  std::uint64_t s = x - ((x >> 1) & 0x5555555555555555ULL);
  s = (s & 0x3333333333333333ULL) + ((s >> 2) & 0x3333333333333333ULL);
  s = (s + (s >> 4)) & 0x0F0F0F0F0F0F0F0FULL;          // popcount từng byte
  const std::uint64_t ps = s * L8;                      // tổng tiền tố theo byte (≤ 64 nên vừa 7 bit)
  const std::uint64_t u = ((static_cast<std::uint64_t>(k) * L8) | H8) - ps;  // MSB byte j bật khi k >= ps_j
  const unsigned i = static_cast<unsigned>(__builtin_popcountll(u & H8));    // byte chứa bit 1 thứ k
  const unsigned before = i == 0 ? 0U : static_cast<unsigned>((ps >> (8 * (i - 1))) & 0xFF);
  const unsigned byte = static_cast<unsigned>((x >> (8 * i)) & 0xFF);
  return 8 * i + detail::kSelectLut[byte][k - before];
}

#if defined(__x86_64__)
__attribute__((target("bmi2"))) inline std::uint32_t select_in_word_bmi2(std::uint64_t w, unsigned r) {
  return static_cast<std::uint32_t>(__builtin_ctzll(_pdep_u64(std::uint64_t{1} << r, w)));
}
#else
inline std::uint32_t select_in_word_bmi2(std::uint64_t w, unsigned r) { return select_in_word_portable(w, r); }
#endif

inline std::uint32_t select_in_word(std::uint64_t w, unsigned r) {
  return detail::g_has_bmi2 ? select_in_word_bmi2(w, r) : select_in_word_portable(w, r);
}

class SuccinctBitVector {
 public:
  static constexpr unsigned kBlockWords = 16;            // 1024 bit mỗi khối
  static constexpr unsigned kBlockBits = kBlockWords * 64;
  static constexpr unsigned kBlocksPerSuper = 8;         // 8192 bit mỗi siêu khối
  static constexpr unsigned kSelectSample = 2048;        // một mẫu cho mỗi 2048 bit 1

  SuccinctBitVector() = default;
  // words: bit LSB-first trong từng từ; nbits: số bit hợp lệ (các bit ≥ nbits sẽ bị xóa về 0).
  SuccinctBitVector(std::vector<std::uint64_t> words, std::size_t nbits);
  // Dãy nhóm: với mỗi i: một bit 1 rồi zeros[i] bit 0; cuối cùng thêm một bit 1 kết thúc (n+1 bit 1).
  // Khi đó offset(k) = Σ_{i<k} zeros[i] = select1(k) - k, với k ∈ [0, n].
  static SuccinctBitVector from_runs(const std::vector<std::uint32_t>& zeros);

  std::size_t size() const { return nbits_; }
  std::size_t ones() const { return nones_; }
  bool get(std::size_t i) const { return (words_[i >> 6] >> (i & 63)) & 1U; }

  // Số bit 1 trong [0, i), i ∈ [0, size()].
  std::size_t rank1(std::size_t i) const {
    const std::size_t b = i >> 10;
    std::size_t r = super_[b >> 3] + block_[b];
    const std::size_t wi = i >> 6;
    for (std::size_t w = b << 4; w < wi; ++w) r += static_cast<std::size_t>(__builtin_popcountll(words_[w]));
    r += static_cast<std::size_t>(__builtin_popcountll(words_[wi] & ((std::uint64_t{1} << (i & 63)) - 1)));
    return r;
  }

  // Vị trí bit 1 thứ k (k tính từ 0), yêu cầu k < ones().
  std::size_t select1(std::size_t k) const {
    const std::size_t j = k / kSelectSample;
    std::size_t lo = sel_[j], hi = sel_[j + 1];
    while (lo < hi) {  // khối lớn nhất có rank_trước(khối) ≤ k
      const std::size_t mid = (lo + hi + 1) >> 1;
      if (rank_before_block(mid) <= k) lo = mid;
      else hi = mid - 1;
    }
    std::size_t rem = k - rank_before_block(lo);
    std::size_t w = lo << 4;
    for (;; ++w) {
      const unsigned c = static_cast<unsigned>(__builtin_popcountll(words_[w]));
      if (rem < c) break;
      rem -= c;
    }
    return (w << 6) + select_in_word(words_[w], static_cast<unsigned>(rem));
  }

  // Bộ nhớ.
  std::size_t data_bytes() const { return words_.capacity() * sizeof(std::uint64_t); }
  std::size_t directory_bytes() const {
    return super_.capacity() * sizeof(std::uint32_t) + block_.capacity() * sizeof(std::uint16_t) +
           sel_.capacity() * sizeof(std::uint32_t);
  }
  std::size_t total_bytes() const { return data_bytes() + directory_bytes(); }
  // Phụ trợ / độ dài (bit phụ trợ trên mỗi bit dữ liệu); 0 nếu rỗng.
  double overhead_ratio() const { return nbits_ ? 8.0 * static_cast<double>(directory_bytes()) / static_cast<double>(nbits_) : 0.0; }

 private:
  std::size_t rank_before_block(std::size_t b) const { return super_[b >> 3] + block_[b]; }

  std::vector<std::uint64_t> words_;  // đệm thành bội của khối, có thêm một khối để rank1(size()) hợp lệ
  std::vector<std::uint32_t> super_;  // số bit 1 trước mỗi siêu khối
  std::vector<std::uint16_t> block_;  // số bit 1 trước mỗi khối, tính trong siêu khối
  std::vector<std::uint32_t> sel_;    // sel_[j] = khối chứa bit 1 thứ j*kSelectSample; phần tử cuối = khối cuối
  std::size_t nbits_ = 0;
  std::size_t nones_ = 0;
};

// Tổng tiền tố các số nguyên không âm bằng bitvector (Rank/Select) hoặc mảng CSR thuần — để so sánh (ablation).
class RunOffsets {
 public:
  enum class Scheme { Succinct, Csr };
  RunOffsets() = default;
  RunOffsets(const std::vector<std::uint32_t>& counts, Scheme scheme);

  // Σ_{i<k} counts[i], k ∈ [0, n].
  std::size_t offset(std::size_t k) const { return scheme_ == Scheme::Csr ? csr_[k] : bv_.select1(k) - k; }
  std::size_t size() const { return n_; }
  Scheme scheme() const { return scheme_; }
  std::size_t bytes() const { return scheme_ == Scheme::Csr ? csr_.capacity() * sizeof(std::uint32_t) : bv_.total_bytes(); }
  const SuccinctBitVector& bitvector() const { return bv_; }

 private:
  Scheme scheme_ = Scheme::Succinct;
  std::size_t n_ = 0;
  SuccinctBitVector bv_;
  std::vector<std::uint32_t> csr_;
};

}  // namespace pip
