#pragma once
#include <cstdint>
#include <vector>

#include "pip/core/types.hpp"

namespace pip {

// Bảng băm phẳng (open addressing, linear probing) CellId -> uint32.
// Khóa 0 dành cho ô trống (H3 index hợp lệ luôn khác 0).
class CellHash {
 public:
  explicit CellHash(std::size_t expected = 16) { rehash(capacity_for(expected)); }

  // Chèn/ghi đè. Trả true nếu là khóa mới.
  bool insert(CellId key, std::uint32_t value) {
    if ((size_ + 1) * 10 > keys_.size() * 7) rehash(keys_.size() * 2);
    std::size_t i = slot(key);
    while (keys_[i] != 0) {
      if (keys_[i] == key) {
        vals_[i] = value;
        return false;
      }
      i = (i + 1) & mask_;
    }
    keys_[i] = key;
    vals_[i] = value;
    ++size_;
    return true;
  }

  const std::uint32_t* find(CellId key) const {
    std::size_t i = slot(key);
    while (keys_[i] != 0) {
      if (keys_[i] == key) return &vals_[i];
      i = (i + 1) & mask_;
    }
    return nullptr;
  }

  bool contains(CellId key) const { return find(key) != nullptr; }
  std::size_t size() const { return size_; }
  std::size_t bytes() const { return keys_.size() * sizeof(CellId) + vals_.size() * sizeof(std::uint32_t); }

  template <class F>
  void for_each(F&& f) const {
    for (std::size_t i = 0; i < keys_.size(); ++i)
      if (keys_[i] != 0) f(keys_[i], vals_[i]);
  }

 private:
  static std::size_t capacity_for(std::size_t n) {
    std::size_t c = 16;
    while (c * 7 < n * 10) c *= 2;
    return c;
  }
  static std::uint64_t mix(std::uint64_t x) {  // splitmix64 finalizer
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
  }
  std::size_t slot(CellId key) const { return static_cast<std::size_t>(mix(key)) & mask_; }

  void rehash(std::size_t cap) {
    std::vector<CellId> ok = std::move(keys_);
    std::vector<std::uint32_t> ov = std::move(vals_);
    keys_.assign(cap, 0);
    vals_.assign(cap, 0);
    mask_ = cap - 1;
    size_ = 0;
    for (std::size_t i = 0; i < ok.size(); ++i)
      if (ok[i] != 0) insert(ok[i], ov[i]);
  }

  std::vector<CellId> keys_;
  std::vector<std::uint32_t> vals_;
  std::size_t mask_ = 0;
  std::size_t size_ = 0;

  friend class CellSet;
};

// Tập khóa CellId cho hash-join «tối ưu» (baseline Juhász tối ưu, §22): như CellHash nhưng CHỈ lưu khóa (8 byte/khe thay vì 12, cùng tải
// ≤ 0.7) và tra theo lô có prefetch: tính khe của cả lô trước, nạp sẵn khe của phần tử i + kAhead trong lúc dò phần tử i, nên các lần
// trượt cache của bảng lớn chồng lên nhau thay vì nối tiếp. Cùng hàm băm, cùng dò tuyến tính: kết quả giống hệt CellHash::contains.
class CellSet {
 public:
  explicit CellSet(std::size_t expected = 16) { rehash(CellHash::capacity_for(expected)); }

  bool insert(CellId key) {  // true nếu là khóa mới
    if ((size_ + 1) * 10 > keys_.size() * 7) rehash(keys_.size() * 2);
    std::size_t i = slot(key);
    while (keys_[i] != 0) {
      if (keys_[i] == key) return false;
      i = (i + 1) & mask_;
    }
    keys_[i] = key;
    ++size_;
    return true;
  }

  bool contains(CellId key) const {
    for (std::size_t i = slot(key);; i = (i + 1) & mask_) {
      if (keys_[i] == 0) return false;  // trước phép so: khóa 0 không bao giờ thuộc tập
      if (keys_[i] == key) return true;
    }
  }

  // out[i] = cells[i] != 0 && contains(cells[i]) (khóa 0 = mã hóa lỗi ⇒ không thuộc tập).
  void contains_batch(const CellId* cells, std::size_t n, std::uint8_t* out) const {
    constexpr std::size_t kBlock = 256, kAhead = 16;
    std::size_t s[kBlock];
    const CellId* keys = keys_.data();
    for (std::size_t base = 0; base < n; base += kBlock) {
      const std::size_t m = n - base < kBlock ? n - base : kBlock;
      for (std::size_t k = 0; k < m; ++k) s[k] = slot(cells[base + k]);
      for (std::size_t k = 0; k < m && k < kAhead; ++k) __builtin_prefetch(keys + s[k]);
      for (std::size_t k = 0; k < m; ++k) {
        if (k + kAhead < m) __builtin_prefetch(keys + s[k + kAhead]);
        const CellId c = cells[base + k];
        bool hit = false;
        for (std::size_t i = s[k];; i = (i + 1) & mask_) {
          if (keys[i] == c) {
            hit = true;
            break;
          }
          if (keys[i] == 0) break;
        }
        out[base + k] = c != 0 && hit;
      }
    }
  }

  std::size_t size() const { return size_; }
  std::size_t bytes() const { return keys_.size() * sizeof(CellId); }

 private:
  std::size_t slot(CellId key) const { return static_cast<std::size_t>(CellHash::mix(key)) & mask_; }

  void rehash(std::size_t cap) {
    std::vector<CellId> ok = std::move(keys_);
    keys_.assign(cap, 0);
    mask_ = cap - 1;
    size_ = 0;
    for (CellId k : ok)
      if (k != 0) insert(k);
  }

  std::vector<CellId> keys_;
  std::size_t mask_ = 0;
  std::size_t size_ = 0;
};

}  // namespace pip
