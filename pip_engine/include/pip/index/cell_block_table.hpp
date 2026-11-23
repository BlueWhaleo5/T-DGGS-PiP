#pragma once
// Bảng "khối chữ số H3" thay cho bảng băm từng ô (Pha 3).
//
// Id H3 có 15 chữ số 3 bit (giá trị hợp lệ 0..6). Hai chữ số cuối của độ phân giải `res` xác định một ô
// trong một khối 7x7 = 49 ô con cùng "ông" ở cấp res-2. Mỗi khối là MỘT bản ghi 32 byte:
//     key       = id với hai chữ số cuối bị xóa
//     in_mask   = bit i bật: ô con i thuộc Cin   (bit 63: khối có ô Fallback)
//     bnd_mask  = bit i bật: ô con i là ô biên
//     rank_base = số ô biên ở các khối trước (theo thứ tự id) => chỉ số ô biên k = rank_base + popcount(bnd_mask thấp hơn i)
// Một lần tra bảng cho cả trạng thái lẫn chỉ số ô biên; vùng trong đặc chiếm ~0.33 byte/ô thay vì ~32 byte/ô
// của bảng băm từng ô (bản ghi 12 byte, hệ số tải ≤ 0.7, kích thước lũy thừa của hai).
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>
#if defined(__SSE2__)
#include <emmintrin.h>
#endif

#include "pip/core/types.hpp"
#include "pip/index/flat_soa.hpp"

namespace pip {

class CellBlockCodec {
 public:
  CellBlockCodec() = default;
  explicit CellBlockCodec(int res) : res_(res) {
    digits_ = std::min(res, 2);
    low_ = static_cast<unsigned>((15 - res) * 3);
    mask_ = digits_ == 0 ? 0 : ((std::uint64_t{1} << (3 * digits_)) - 1) << low_;
  }
  int res() const { return res_; }
  unsigned block_size() const { return digits_ == 2 ? 49U : (digits_ == 1 ? 7U : 1U); }

  CellId key(CellId c) const { return c & ~mask_; }
  // Tổ tiên ở res của codec của một ô H3 hợp lệ ở res ≥ res() (bằng cellToParent): ghi đè trường res, đặt các chữ số mịn hơn thành 7.
  CellId ancestor(CellId c) const {
    constexpr CellId kResField = CellId{0xF} << 52;
    const CellId below = low_ == 0 ? 0 : ((CellId{1} << low_) - 1);
    return (c & ~kResField) | (static_cast<CellId>(res_) << 52) | below;
  }
  // Chỉ số ô con trong khối: 7*chữ_số(res-1) + chữ_số(res) (res >= 2); chữ_số(res) (res = 1); 0 (res = 0).
  unsigned local(CellId c) const {
    if (digits_ == 2) return static_cast<unsigned>((c >> (low_ + 3)) & 7U) * 7U + static_cast<unsigned>((c >> low_) & 7U);
    if (digits_ == 1) return static_cast<unsigned>((c >> low_) & 7U);
    return 0;
  }
  CellId cell(CellId key, unsigned local) const {
    if (digits_ == 2) return key | (static_cast<CellId>(local / 7U) << (low_ + 3)) | (static_cast<CellId>(local % 7U) << low_);
    if (digits_ == 1) return key | (static_cast<CellId>(local) << low_);
    return key;
  }

 private:
  int res_ = 0;
  int digits_ = 0;
  unsigned low_ = 0;
  std::uint64_t mask_ = 0;
};

// Bảng khối: địa chỉ mở theo NHÓM 16 ô với thẻ 16 bit (kiểu Swiss table).
//
// Phát hiện từ Pha 4: với địa chỉ mở tuyến tính (tải 0.55), tra một khóa VẮNG (Cout: ~74% điểm đều) phải dò trung bình ~3 ô
// và thoát vòng lặp ở độ dài khó đoán => dự đoán nhánh sai; đo được 46 ns/lần (khóa có mặt 30 ns) ngay cả khi bảng nằm
// gọn trong L2, và prefetch không cải thiện gì. Bảng này tách một mảng điều khiển nhỏ (16 thẻ u16 = 32 byte/nhóm) khỏi mảng
// Entry (32 byte/ô): một lần tra = băm 1 lần + so 16 thẻ cùng lúc bằng SSE2; khóa vắng gần như luôn được kết luận chỉ từ
// nhóm điều khiển (không chạm Entry), khóa có mặt cần thêm một lần đọc Entry. Đường thường dùng không rẽ nhánh; chỉ khi
// hai khóa trong nhóm trùng thẻ (~0.02%) hoặc nhóm đầy (~0.3% ở tải 0.7) mới rẽ sang đường chậm.
// Bộ nhớ: (32 + 2) byte / ô / tải = 49 byte/khối ở tải 0.7 (bảng cũ: 32/0.55 = 58 byte/khối).
class CellBlockTable {
 public:
  struct alignas(32) Entry {
    CellId key = 0;  // 0 = ô trống (id H3 hợp lệ luôn khác 0)
    std::uint64_t in_mask = 0;
    std::uint64_t bnd_mask = 0;
    std::uint32_t rank_base = 0;
    std::uint32_t reserved = 0;
  };
  static_assert(sizeof(Entry) == 32, "Entry phải đúng 32 byte (hai bản ghi một dòng cache)");

  static constexpr std::uint64_t kFallbackBit = std::uint64_t{1} << 63;
  static constexpr std::uint64_t kLocalMask = (std::uint64_t{1} << 49) - 1;
  static constexpr std::size_t kGroup = 16;

  // Kết quả băm một khóa: băm MỘT lần cho cả prefetch lẫn tra cứu.
  struct Probe {
    std::uint32_t group;
    std::uint16_t tag;  // khác 0
  };

  explicit CellBlockTable(std::size_t expected = 64) { init(groups_for(expected, 0.5)); }

  Probe probe_of(CellId key) const {
    const std::uint64_t h = mix(key);
    const auto tag = static_cast<std::uint16_t>(h >> 48);
    return Probe{static_cast<std::uint32_t>(((h & 0xffffffffULL) * n_groups_) >> 32),
                 static_cast<std::uint16_t>(tag | static_cast<std::uint16_t>(tag == 0))};
  }
  void prefetch(const Probe& p) const { __builtin_prefetch(ctrl_.data() + std::size_t{p.group} * kGroup, 0, 3); }
  void prefetch(CellId key) const { prefetch(probe_of(key)); }

  // Tìm khối theo key; nullptr nếu không có. key phải là id hợp lệ hoặc 0 (không bao giờ có trong bảng). Đường thường dùng
  // không rẽ nhánh theo dữ liệu.
  const Entry* find(const Probe& pr, CellId key) const {
    const std::size_t g = pr.group;
    const std::uint16_t* c = ctrl_.data() + g * kGroup;
    const unsigned m = match(c, pr.tag), empty = match(c, 0);
    const unsigned first = static_cast<unsigned>(__builtin_ctz(m | 0x10000U));  // 16 nếu không có ứng viên
    const Entry* cand = m != 0 ? entries_.data() + g * kGroup + first : &kNoKey;
    const Entry* hit = cand->key == key ? cand : nullptr;
    // Xong ngay nếu tìm thấy, hoặc (không quá một ứng viên và nhóm còn ô trống => khóa chắc chắn vắng).
    if (__builtin_expect(hit != nullptr || ((m & (m - 1)) == 0 && empty != 0), 1)) return hit;
    return find_slow(pr, key);
  }
  const Entry* find(CellId key) const { return find(probe_of(key), key); }
  Entry* find(CellId key) { return const_cast<Entry*>(static_cast<const CellBlockTable*>(this)->find(key)); }

  Entry& get_or_insert(CellId key) {
    if ((size_ + 1) * 10 > n_groups_ * kGroup * 8) rebuild(n_groups_ * 2);  // tải tối đa 0.8
    const Probe pr = probe_of(key);
    std::size_t g = pr.group;
    for (;;) {
      std::uint16_t* c = ctrl_.data() + g * kGroup;
      Entry* base = entries_.data() + g * kGroup;
      for (unsigned m = match(c, pr.tag); m != 0; m &= m - 1) {
        Entry& e = base[__builtin_ctz(m)];
        if (e.key == key) return e;
      }
      if (const unsigned empty = match(c, 0); empty != 0) {
        const unsigned i = static_cast<unsigned>(__builtin_ctz(empty));
        c[i] = pr.tag;
        base[i].key = key;
        ++size_;
        return base[i];
      }
      if (++g == n_groups_) g = 0;
    }
  }

  // Dựng lại với dung lượng vừa đủ (hệ số tải mục tiêu), dùng sau khi dựng xong để thu hồi bộ nhớ.
  void compact(double load = 0.7) { rebuild(groups_for(size_, load)); }

  std::size_t size() const { return size_; }
  std::size_t capacity() const { return n_groups_ * kGroup; }
  std::size_t bytes() const { return ctrl_.bytes() + entries_.bytes(); }

  template <class F>
  void for_each(F&& f) const {
    for (std::size_t i = 0; i < n_groups_ * kGroup; ++i)
      if (ctrl_[i] != 0) f(entries_[i]);
  }

 private:
  static inline const Entry kNoKey{~std::uint64_t{0}, 0, 0, 0, 0};  // đích của lựa chọn "không có ứng viên"

  // Đường chậm (hiếm): nhiều ứng viên trùng thẻ trong nhóm, hoặc nhóm đầy mà chưa thấy khóa. Quét lại từ nhóm đầu.
  const Entry* find_slow(const Probe& pr, CellId key) const {
    std::size_t g = pr.group;
    for (;;) {
      const std::uint16_t* c = ctrl_.data() + g * kGroup;
      const Entry* base = entries_.data() + g * kGroup;
      for (unsigned m = match(c, pr.tag); m != 0; m &= m - 1) {
        const Entry* e = base + __builtin_ctz(m);
        if (e->key == key) return e;
      }
      if (match(c, 0) != 0) return nullptr;
      if (++g == n_groups_) g = 0;
    }
  }

  static std::size_t groups_for(std::size_t n, double load) {
    return std::max<std::size_t>(1, static_cast<std::size_t>(static_cast<double>(n) / (load * kGroup)) + 1);
  }
  static std::uint64_t mix(std::uint64_t x) {  // splitmix64 finalizer
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
  }
  // Mặt nạ 16 bit: bit i bật khi thẻ thứ i của nhóm bằng `tag` (tag = 0: ô trống).
  static unsigned match(const std::uint16_t* c, std::uint16_t tag) {
#if defined(__SSE2__)
    const __m128i v = _mm_set1_epi16(static_cast<short>(tag));
    const __m128i a = _mm_load_si128(reinterpret_cast<const __m128i*>(c));
    const __m128i b = _mm_load_si128(reinterpret_cast<const __m128i*>(c + 8));
    return static_cast<unsigned>(_mm_movemask_epi8(_mm_packs_epi16(_mm_cmpeq_epi16(a, v), _mm_cmpeq_epi16(b, v))));
#else
    unsigned m = 0;
    for (unsigned i = 0; i < kGroup; ++i) m |= static_cast<unsigned>(c[i] == tag) << i;
    return m;
#endif
  }

  void init(std::size_t groups) {
    n_groups_ = groups;
    size_ = 0;
    ctrl_.allocate(groups * kGroup);
    entries_.allocate(groups * kGroup);
  }
  void rebuild(std::size_t groups) {
    AlignedArray<std::uint16_t> old_ctrl = std::move(ctrl_);
    AlignedArray<Entry> old_entries = std::move(entries_);
    const std::size_t old_n = n_groups_ * kGroup;
    init(std::max<std::size_t>(groups, 1));
    for (std::size_t i = 0; i < old_n; ++i) {
      if (old_ctrl[i] == 0) continue;
      const Probe pr = probe_of(old_entries[i].key);
      std::size_t g = pr.group;
      for (;;) {
        std::uint16_t* c = ctrl_.data() + g * kGroup;
        if (const unsigned empty = match(c, 0); empty != 0) {
          const unsigned j = static_cast<unsigned>(__builtin_ctz(empty));
          c[j] = pr.tag;
          entries_[g * kGroup + j] = old_entries[i];
          ++size_;
          break;
        }
        if (++g == n_groups_) g = 0;
      }
    }
  }

  AlignedArray<std::uint16_t> ctrl_;  // kGroup thẻ u16 mỗi nhóm; 0 = ô trống
  AlignedArray<Entry> entries_;       // song song với ctrl_
  std::size_t n_groups_ = 1;
  std::size_t size_ = 0;
};

}  // namespace pip
