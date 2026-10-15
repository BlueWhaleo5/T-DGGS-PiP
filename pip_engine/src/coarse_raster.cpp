#include "pip/index/coarse_raster.hpp"

#include <algorithm>
#include <limits>

namespace pip {
namespace {

// 6 láng giềng của một ô trên lưới ij của libh3 (I, J, I = i - k, J = j - k), cùng ô đó ở đầu.
constexpr int kRing[7][2] = {{0, 0}, {1, 0}, {-1, 0}, {0, 1}, {0, -1}, {1, 1}, {-1, -1}};

enum : std::uint8_t { kAbsent = 0, kFull = 1, kPartial = 2 };  // giá trị lớn hơn = thận trọng hơn (khi hai khối trùng ô, lấy max)

struct Rep {
  std::int32_t i, j;  // tọa độ ô res-2 của khối trên lưới của mặt
  std::uint8_t kind;
};

struct Box {
  std::int32_t i0 = std::numeric_limits<std::int32_t>::max(), i1 = std::numeric_limits<std::int32_t>::min();
  std::int32_t j0 = std::numeric_limits<std::int32_t>::max(), j1 = std::numeric_limits<std::int32_t>::min();
  bool empty() const { return i0 > i1; }
};

}  // namespace

CoarseRaster CoarseRaster::build(const CellBlockTable& T, int res, std::size_t max_cells) {
  CoarseRaster R;
  if (res < 2) return R;

  // ---- 1. biểu diễn (mặt, I, J) của từng khối: khóa khối là ô con GIỮA ở res của ô res-2, nên tọa độ mịn của nó = 7 × tọa độ ô thô -----
  std::array<std::vector<Rep>, 20> reps;
  std::array<Box, 20> box;
  T.for_each([&](const CellBlockTable::Entry& e) {
    int face = 0;
    std::int32_t i = 0, j = 0;
    if (!cell_face_ij(e.key, face, i, j) || i % 7 != 0 || j % 7 != 0) return;  // khối ở sát biên mặt: không bao giờ được tra (§17.2)
    const Rep r{i / 7, j / 7, e.in_mask == CellBlockTable::kLocalMask ? kFull : kPartial};
    reps[static_cast<std::size_t>(face)].push_back(r);
    Box& b = box[static_cast<std::size_t>(face)];
    b.i0 = std::min(b.i0, r.i);
    b.i1 = std::max(b.i1, r.i);
    b.j0 = std::min(b.j0, r.j);
    b.j1 = std::max(b.j1, r.j);
    ++R.stats_.blocks;
  });

  // ---- 2. cửa sổ theo mặt: hộp bao của các khối + 2 ô đệm mỗi phía (ô đệm luôn kOut: cả 7 khối quanh nó vắng mặt) ----------------
  std::array<CoarseView::Win, 20> win{};
  std::size_t total = 1;  // ô 0 = kOut dùng chung cho mặt không có khối nào
  for (std::size_t f = 0; f < 20; ++f) {
    const Box& b = box[f];
    if (b.empty()) {
      win[f] = {0, 0, 1, 1, 0};
      continue;
    }
    win[f].i0 = b.i0 - 2;
    win[f].j0 = b.j0 - 2;
    win[f].w = static_cast<std::uint32_t>(b.i1 - b.i0 + 5);
    win[f].h = static_cast<std::uint32_t>(b.j1 - b.j0 + 5);
    win[f].off = static_cast<std::uint32_t>(total);
    total += static_cast<std::size_t>(win[f].w) * win[f].h;
    ++R.stats_.faces;
    if (total > max_cells + 1) {
      R.stats_.disabled = true;
      return R;
    }
  }
  R.stats_.cells = total - 1;
  R.wins_.assign(win.begin(), win.end());
  R.wtab_.assign(6 * 24, 0.0f);  // hàng: i0, j0, w-1, h-1, w, off; mỗi hàng 24 float (20 mặt + đệm)
  for (std::size_t f = 0; f < 20; ++f) {
    const CoarseView::Win& W = win[f];
    const float v[6] = {static_cast<float>(W.i0), static_cast<float>(W.j0), static_cast<float>(W.w - 1U), static_cast<float>(W.h - 1U),
                        static_cast<float>(W.w), static_cast<float>(W.off)};
    for (std::size_t r = 0; r < 6; ++r) R.wtab_[r * 24 + f] = v[r];
  }
  R.bits_.assign((total + 15) / 16, 0U);

  // ---- 3. trạng thái từng ô thô: đọc 7 ô quanh nó trên raster khối (tạm, 1 byte/ô) của mặt ----------------------------------------
  for (std::size_t f = 0; f < 20; ++f) {
    if (box[f].empty()) continue;
    const CoarseView::Win& W = win[f];
    const std::size_t sw = W.w + 2, sh = W.h + 2;  // raster khối rộng hơn cửa sổ một ô mỗi phía (để đọc láng giềng của ô biên cửa sổ)
    std::vector<std::uint8_t> S(sw * sh, kAbsent);
    for (const Rep& r : reps[f]) {
      std::uint8_t& s = S[static_cast<std::size_t>(r.j - (W.j0 - 1)) * sw + static_cast<std::size_t>(r.i - (W.i0 - 1))];
      s = std::max(s, r.kind);
    }
    for (std::size_t v = 0; v < W.h; ++v)
      for (std::size_t u = 0; u < W.w; ++u) {
        const std::size_t c = (v + 1) * sw + (u + 1);
        unsigned n_full = 0, n_absent = 0;
        for (const auto& o : kRing) {
          const std::uint8_t k = S[c + static_cast<std::size_t>(static_cast<std::ptrdiff_t>(o[1]) * static_cast<std::ptrdiff_t>(sw) + o[0])];
          n_full += k == kFull;
          n_absent += k == kAbsent;
        }
        const unsigned state = n_absent == 7 ? CoarseView::kOut : (n_full == 7 ? CoarseView::kIn : CoarseView::kMixed);
        if (state == CoarseView::kOut) continue;
        const std::size_t idx = W.off + v * W.w + u;
        R.bits_[idx >> 4] |= static_cast<std::uint32_t>(state) << ((idx & 15U) << 1);
        (state == CoarseView::kIn ? R.stats_.n_in : R.stats_.n_mixed) += 1;
      }
  }
  return R;
}

}  // namespace pip
