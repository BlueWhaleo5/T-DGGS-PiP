#include "pip/index/succinct_bitvec.hpp"

#include <algorithm>
#include <stdexcept>

namespace pip {

SuccinctBitVector::SuccinctBitVector(std::vector<std::uint64_t> words, std::size_t nbits) : nbits_(nbits) {
  // Đệm: nblocks khối, luôn có ít nhất một khối chứa vị trí nbits (để rank1(nbits) hợp lệ).
  const std::size_t nblocks = nbits / kBlockBits + 1;
  words.resize(nblocks * kBlockWords, 0);
  // Xóa các bit ≥ nbits để popcount/rank không đếm nhầm.
  const std::size_t last_word = nbits >> 6;
  if ((nbits & 63) != 0) words[last_word] &= (std::uint64_t{1} << (nbits & 63)) - 1;
  for (std::size_t w = last_word + ((nbits & 63) != 0 ? 1 : 0); w < words.size(); ++w) words[w] = 0;
  words_ = std::move(words);
  words_.shrink_to_fit();

  const std::size_t nsuper = (nblocks + kBlocksPerSuper - 1) / kBlocksPerSuper;
  super_.assign(nsuper, 0);
  block_.assign(nblocks, 0);
  std::uint64_t cum = 0;
  for (std::size_t b = 0; b < nblocks; ++b) {
    if (b % kBlocksPerSuper == 0) super_[b / kBlocksPerSuper] = static_cast<std::uint32_t>(cum);
    block_[b] = static_cast<std::uint16_t>(cum - super_[b / kBlocksPerSuper]);
    for (unsigned w = 0; w < kBlockWords; ++w) cum += static_cast<std::uint64_t>(__builtin_popcountll(words_[b * kBlockWords + w]));
  }
  if (cum > 0xFFFFFFFFULL) throw std::length_error("SuccinctBitVector: quá 2^32 bit 1");
  nones_ = static_cast<std::size_t>(cum);

  // Mẫu select: khối chứa bit 1 thứ j*kSelectSample.
  const std::size_t nsamples = nones_ == 0 ? 0 : (nones_ - 1) / kSelectSample + 1;
  sel_.assign(nsamples + 1, static_cast<std::uint32_t>(nblocks - 1));
  std::size_t next = 0;  // chỉ số mẫu kế tiếp cần ghi
  std::uint64_t before = 0;
  for (std::size_t b = 0; b < nblocks && next < nsamples; ++b) {
    std::uint64_t cnt = 0;
    for (unsigned w = 0; w < kBlockWords; ++w) cnt += static_cast<std::uint64_t>(__builtin_popcountll(words_[b * kBlockWords + w]));
    while (next < nsamples && next * kSelectSample < before + cnt) sel_[next++] = static_cast<std::uint32_t>(b);
    before += cnt;
  }
  super_.shrink_to_fit();
  block_.shrink_to_fit();
  sel_.shrink_to_fit();
}

SuccinctBitVector SuccinctBitVector::from_runs(const std::vector<std::uint32_t>& zeros) {
  std::size_t total = zeros.size() + 1;
  for (std::uint32_t z : zeros) total += z;
  std::vector<std::uint64_t> words((total >> 6) + 1, 0);
  std::size_t pos = 0;
  for (std::uint32_t z : zeros) {
    words[pos >> 6] |= std::uint64_t{1} << (pos & 63);
    pos += 1 + static_cast<std::size_t>(z);
  }
  words[pos >> 6] |= std::uint64_t{1} << (pos & 63);  // bit 1 kết thúc
  return SuccinctBitVector(std::move(words), total);
}

RunOffsets::RunOffsets(const std::vector<std::uint32_t>& counts, Scheme scheme) : scheme_(scheme), n_(counts.size()) {
  if (scheme == Scheme::Csr) {
    csr_.resize(counts.size() + 1);
    std::uint64_t acc = 0;
    for (std::size_t i = 0; i < counts.size(); ++i) {
      csr_[i] = static_cast<std::uint32_t>(acc);
      acc += counts[i];
      if (acc > 0xFFFFFFFFULL) throw std::length_error("RunOffsets CSR: quá 2^32 phần tử");
    }
    csr_[counts.size()] = static_cast<std::uint32_t>(acc);
  } else {
    bv_ = SuccinctBitVector::from_runs(counts);
  }
}

}  // namespace pip
