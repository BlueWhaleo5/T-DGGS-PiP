#pragma once
// Bảng khối kiểu Pha 3 (địa chỉ mở, dò tuyến tính, tải 0.55, Entry 32 byte): CHỈ dùng làm đối chứng A/B trong phase4_report
// để đo công bằng bảng "nhóm 16 ô + thẻ 16 bit" của Pha 4 (cell_block_table.hpp) trên đúng cùng tập khóa/điểm truy vấn.
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "pip/index/cell_block_table.hpp"

namespace pip {

class LinearBlockTable {
 public:
  using Entry = CellBlockTable::Entry;

  explicit LinearBlockTable(std::size_t expected = 64) { slots_.resize(capacity_for(expected)); }

  const Entry* find(CellId key) const {
    const std::size_t cap = slots_.size();
    std::size_t i = slot(key);
    while (slots_[i].key != 0) {
      if (slots_[i].key == key) return &slots_[i];
      if (++i == cap) i = 0;
    }
    return nullptr;
  }
  Entry& get_or_insert(CellId key) {
    if ((size_ + 1) * 100 > slots_.size() * 60) rehash(std::max<std::size_t>(slots_.size() * 2, 64));
    const std::size_t cap = slots_.size();
    std::size_t i = slot(key);
    while (slots_[i].key != 0) {
      if (slots_[i].key == key) return slots_[i];
      if (++i == cap) i = 0;
    }
    slots_[i].key = key;
    ++size_;
    return slots_[i];
  }
  void prefetch(CellId key) const { __builtin_prefetch(&slots_[slot(key)], 0, 1); }
  void compact(double load = 0.55) {
    rehash(std::max<std::size_t>(16, static_cast<std::size_t>(static_cast<double>(size_) / load) + 1));
  }
  std::size_t size() const { return size_; }
  std::size_t bytes() const { return slots_.capacity() * sizeof(Entry); }

 private:
  static std::size_t capacity_for(std::size_t expected) {
    return std::max<std::size_t>(16, static_cast<std::size_t>(static_cast<double>(expected) / 0.5) + 1);
  }
  static std::uint64_t mix(std::uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
  }
  std::size_t slot(CellId key) const {
    return static_cast<std::size_t>((static_cast<std::uint64_t>(static_cast<std::uint32_t>(mix(key) >> 32)) * slots_.size()) >> 32);
  }
  void rehash(std::size_t cap) {
    std::vector<Entry> old = std::move(slots_);
    slots_.assign(cap, Entry{});
    slots_.shrink_to_fit();
    for (const Entry& e : old) {
      if (e.key == 0) continue;
      std::size_t i = slot(e.key);
      while (slots_[i].key != 0)
        if (++i == cap) i = 0;
      slots_[i] = e;
    }
  }

  std::vector<Entry> slots_;
  std::size_t size_ = 0;
};

}  // namespace pip
