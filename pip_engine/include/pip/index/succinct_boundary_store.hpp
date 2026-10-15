#pragma once
// Kho ô biên bố cục "Succinct" (§21): giữ ý mã hóa ô biên gọn của bài báo mà vẫn nhanh như bố cục Fast.
//
// Quan sát (§20.4): bộ nhớ của Fast nằm ở bản ghi 128 byte của từng ô biên (hộp 32 B, hai mặt nạ 16 B, hai cạnh nhúng 64 B) và ở các bản
// sao tọa độ cạnh — mỗi cạnh của đa giác bị chép vào mọi ô mà nó chạm. Nhưng mọi thứ một ô biên cần đều là dữ liệu GỐC của đa giác
// (BBoxEdgeSet): cạnh là cạnh gốc đã chuẩn hóa x0 ≤ x1, breakpoint là hoành độ của một đỉnh gốc. Vì vậy:
//   * Bảng cạnh dùng chung `edges`: mỗi cạnh khác nhau và mỗi breakpoint khác nhau lưu ĐÚNG MỘT LẦN, 32 byte [x0, y0, x1, y1] căn 32
//     (một dòng cache). Breakpoint b thành cạnh giả (b, 1000, 1000, 1000): với mọi điểm có lon ≤ 180, lat ≤ 90 nó đảo parity đúng khi
//     b ≤ px (đoạn nằm ngang phía trên mọi điểm, dấu orient2d luôn chắc chắn) — cùng ngữ nghĩa với cạnh giả của Fast nhưng không phụ thuộc
//     ô, nên dùng chung được. Phần tử 0 là cạnh lính canh (x0 = +inf, x1 = -inf: không bao giờ x-active).
//   * Mỗi ô biên chỉ còn bản ghi 32 byte (hai bản ghi một dòng cache): góc (xmin, ymin) dạng double, bề rộng / cao dạng float làm tròn LÊN
//     (xmax = xmin + w tính bằng phép cộng double — builder dùng đúng hộp này, `representable`), và hai từ 32 bit:
//       ô ≤ 2 khe:  s0, s1 = chỉ số trong bảng cạnh (0 = lính canh); bit 31 của s0 = u0.
//       ô > 2 khe:  bit 31 của s1 = 1; s0 = u0 << 31 | chỉ số trong bảng `many`.
//   * Ô nhiều khe (thiểu số ở res mịn; đa số ở res thô như USA / RUS res 6): bản ghi phụ 64 byte `many` (mặt nạ Stage 1, nghịch đảo 8/w,
//     8/h, và danh sách chỉ số: ≤ kManyInline = 6 khe nằm ngay trong bản ghi phụ, dài hơn thì ở mảng `slots` u32; ô > subgrid_min_edges
//     khe: thư mục lưới con như Fast). Danh sách được đệm tới số chẵn bằng lính canh 0.
//   * center_in (chỉ baseline Juhász cần) thành một bitvector riêng.
// Truy vấn: hộp → (ô ≤ 2 khe) hai cạnh từ bảng chung bằng edge_flags2p — đúng phép tính SSE2 của cạnh nhúng Fast; (ô nhiều khe) mặt nạ,
// lưới con, rồi quét danh sách bằng s2::scan_ids_avx2 (4 cạnh một lượt, chuyển vị 4×4) hoặc s2::scan_ids_pairs. Mọi phép so sánh / định
// hướng là cùng dãy phép IEEE với Fast, nên kết quả giống hệt (= ground truth); lane không chắc chắn (điểm suy biến) đi đường chính xác của
// riêng cạnh đó. Đổi lại so với Fast: cạnh nằm ở bảng chung nên mỗi điểm biên có thêm một lần đọc phụ thuộc (bản ghi → cạnh; ô nhiều khe:
// bản ghi → bản ghi phụ → cạnh); pipeline của TriStateIndex prefetch từng bước ở tầng riêng (§21).
#include <cstddef>
#include <cstdint>
#include <vector>

#include "pip/core/types.hpp"
#include "pip/dggs/query_types.hpp"
#include "pip/index/boundary_cell.hpp"
#include "pip/index/boundary_store.hpp"
#include "pip/index/fast_boundary_store.hpp"
#include "pip/index/flat_soa.hpp"
#include "pip/index/stage2_kernel.hpp"

namespace pip {

class SuccinctBoundaryStore {
 public:
  using Result = BoundaryStore::Result;
  static constexpr std::uint32_t kTop = 1U << 31, kIdx = kTop - 1;
  static constexpr double kPseudoY = 1000.0;  // tung độ / hoành độ cuối của cạnh giả (breakpoint): trên mọi điểm hợp lệ

  struct alignas(32) EdgeRec {
    double v[4];  // x0, y0, x1, y1
  };
  struct alignas(32) Rec {
    double xmin, ymin;
    float w, h;              // xmax = xmin + double(w), ymax = ymin + double(h)
    std::uint32_t s0, s1;
  };
  // Bản ghi phụ của ô nhiều khe. Danh sách ≤ kManyInline khe (đa số ô nhiều khe của dữ liệu thật) nằm ngay trong `ids`, nên sau khi đọc
  // bản ghi phụ đã có chỉ số cạnh để prefetch — không thêm lần đọc mảng slots.
  static constexpr std::uint32_t kManyInline = 6;
  struct alignas(64) Many {
    std::uint64_t m_in, m_out;  // mặt nạ Stage 1
    double inv_w, inv_h;        // 8 / (xmax − xmin), 8 / (ymax − ymin)
    std::uint32_t n : 28;       // số khe của danh sách đầy đủ (đã đệm chẵn); ô có lưới con: 0
    std::uint32_t sub_g : 4;    // 0, 2 hoặc 4
    std::uint32_t off;          // n > kManyInline: vị trí trong slots_; ô có lưới con: chỉ số trong subs_
    std::uint32_t ids[kManyInline];  // n ≤ kManyInline: các khe ngay tại đây
  };
  static_assert(sizeof(Rec) == 32, "Rec phải 32 byte");
  static_assert(sizeof(EdgeRec) == 32, "EdgeRec phải 32 byte");
  static_assert(sizeof(Many) == 64, "Many phải đúng một dòng cache");
  using SubDir = FastBoundaryStore::SubDir;  // CSR 17 × u16 + parity khởi đầu của từng ô con; off tính theo khe (đã đệm chẵn)

  struct Options {
    // Lưới con của ô nhiều cạnh (như Fast, §12.2): 0 = tắt; 2 hoặc 4 = chia G×G ô có > subgrid_min_edges khe.
    int subgrid = 4;
    std::uint32_t subgrid_min_edges = 64;
    bool stage1 = true;  // mặt nạ Stage 1 cho ô nhiều khe (như Stage1Mode::Auto của Fast); false = ablation
    s2::SimdLevel simd = s2::SimdLevel::Auto;  // kernel quét danh sách chỉ số của ô nhiều khe (s2::ids_scan_fn)
  };

  struct Memory {
    std::size_t recs = 0, edges = 0, slots = 0, many = 0, subs = 0, center = 0;  // byte
    std::size_t cells = 0, inline_cells = 0, many_cells = 0, many_inline = 0, sub_cells = 0;  // many_inline: danh sách nằm trong bản ghi phụ
    std::size_t edge_entries = 0, pseudo_entries = 0, slot_count = 0;  // phần tử bảng cạnh (cạnh thật / cạnh giả), khe chỉ số
    std::size_t real_refs = 0, pseudo_refs = 0;  // số tham chiếu tới cạnh thật / breakpoint (như real_edges / pseudo_edges của Fast)
    std::size_t total() const { return recs + edges + slots + many + subs + center; }
  };

  // Bước đầu của truy vấn (cho pipeline): Out / In xong; NeedPair: kiểm cặp cạnh `scan` (ô ≤ 2 khe); NeedMany: cần bản ghi phụ;
  // NeedScan: quét danh sách chỉ số `scan`.
  enum class Step : std::uint8_t { Out = 0, In = 1, BoxViolation = 2, NeedPair = 3, NeedMany = 4, NeedScan = 5 };
  struct Scan {
    std::uint32_t a = 0, b = 0;           // NeedPair: hai chỉ số cạnh; NeedScan: b = số khe (chẵn)
    const std::uint32_t* ids = nullptr;   // NeedScan: danh sách chỉ số (trong bản ghi phụ hoặc trong slots)
    std::uint8_t parity0 = 0;
    std::uint8_t in_many = 0;             // NeedScan: danh sách nằm trong bản ghi phụ (đã ở cache)
  };

  SuccinctBoundaryStore() = default;
  static SuccinctBoundaryStore build(const std::vector<BoundaryCell>& cells, const Options& opt);
  static SuccinctBoundaryStore build(const std::vector<BoundaryCell>& cells) { return build(cells, Options{}); }

  // Hộp biểu diễn được ở bản ghi: giữ (xmin, ymin), xmax = xmin + w với w là float nhỏ nhất thỏa xmin + w ≥ xmax (tương tự y). Chứa hộp
  // vào, nới thêm nhiều nhất một ulp float của bề rộng (~6e-8 tương đối). Builder của TriStateIndex dựng mọi ô biên trên hộp này (mọi bố cục).
  static BBox representable(const BBox& b);

  std::size_t size() const { return n_; }
  const Options& options() const { return opt_; }
  const Rec& rec(std::size_t k) const { return recs_[k]; }
  const EdgeRec& edge(std::uint32_t i) const { return edges_[i]; }
  const Many& many(std::uint32_t i) const { return many_[i]; }
  const SubDir& sub(std::uint32_t i) const { return subs_[i]; }
  const std::uint32_t* slots() const { return slots_.data(); }
  bool center_in(std::size_t k) const { return ((center_[k >> 6] >> (k & 63)) & 1U) != 0; }
  static BBox box_of(const Rec& r) { return {r.xmin, r.ymin, r.xmin + static_cast<double>(r.w), r.ymin + static_cast<double>(r.h)}; }

  void prefetch(std::size_t k) const { __builtin_prefetch(&recs_[k], 0, 3); }
  // Sau head: prefetch bản ghi phụ (many = true) hoặc hai cạnh của cặp, không rẽ nhánh.
  void prefetch_next(std::size_t k, const Scan& s, bool many) const {
    const char* a = many ? reinterpret_cast<const char*>(&many_[recs_[k].s0 & kIdx]) : reinterpret_cast<const char*>(&edges_[s.a]);
    __builtin_prefetch(a, 0, 3);
    __builtin_prefetch(&edges_[many ? 0 : s.b], 0, 3);
  }
  // Sau head_many: danh sách trong bản ghi phụ (đã ở cache) thì prefetch luôn các cạnh; danh sách ở slots thì prefetch dòng chỉ số.
  void prefetch_scan(const Scan& s) const {
    if (s.in_many != 0) {
      for (std::uint32_t j = 0; j < s.b; ++j) __builtin_prefetch(&edges_[s.ids[j]], 0, 3);
    } else {
      __builtin_prefetch(s.ids, 0, 3);
    }
  }

  // Bước 1 (tầng C): chỉ đọc bản ghi.
  [[gnu::always_inline]] inline Step head(std::size_t k, Point p, Scan* scan) const {
    const Rec& r = recs_[k];
    const double xmax = r.xmin + static_cast<double>(r.w), ymax = r.ymin + static_cast<double>(r.h);
    const bool in_box = (p.x >= r.xmin) & (p.x <= xmax) & (p.y >= r.ymin) & (p.y <= ymax);
    if (__builtin_expect(!in_box, 0)) return Step::BoxViolation;
    if ((r.s1 & kTop) != 0) return Step::NeedMany;
    *scan = {r.s0 & kIdx, r.s1, nullptr, static_cast<std::uint8_t>(r.s0 >> 31), 0};
    return Step::NeedPair;
  }
  // Bước 2a (ô nhiều khe): mặt nạ Stage 1, lưới con, chọn lát cắt. Trả Out / In / BoxViolation / NeedScan.
  [[gnu::always_inline]] inline Step head_many(std::size_t k, Point p, Scan* scan) const {
    const Rec& r = recs_[k];
    const Many& m = many_[r.s0 & kIdx];
    const int u = clamp7(static_cast<int>((p.x - r.xmin) * m.inv_w));
    const int v = clamp7(static_cast<int>((p.y - r.ymin) * m.inv_h));
    if (opt_.stage1) {
      const std::uint64_t bit = std::uint64_t{1} << (v * 8 + u);
      if ((m.m_in & bit) != 0) return Step::In;
      if ((m.m_out & bit) != 0) return Step::Out;
    }
    if (m.sub_g != 0) {  // như head_lean_mask của Fast: hộp con tính lại bằng đúng phép tính lúc dựng
      const int G = m.sub_g;
      const bool four = G == 4;
      const int U = u >> (four ? 1 : 2), V = v >> (four ? 1 : 2), j = V * G + U;
      const BBox sb = subgrid_box_s(box_of(r), G, four ? 2 : 4, U, V);
      const bool in_sub = (p.x >= sb.xmin) & (p.x <= sb.xmax) & (p.y >= sb.ymin) & (p.y <= sb.ymax);
      if (__builtin_expect(!in_sub, 0)) return Step::BoxViolation;
      const SubDir& d = subs_[m.off];
      const std::uint32_t o0 = d.off[j], o1 = d.off[j + 1];
      *scan = {0, o1 - o0, slots_.data() + d.base + o0, static_cast<std::uint8_t>((d.par >> j) & 1U), 0};
      return o1 == o0 ? static_cast<Step>(scan->parity0) : Step::NeedScan;
    }
    *scan = list_of(r, m);
    return Step::NeedScan;
  }
  // Bước 3: hình học chính xác. pair: hai cạnh từ bảng chung; scan: các cặp của lát cắt slots.
  bool pair(const Scan& s, Point p) const {
    const unsigned f = s2::edge_flags2p(edges_[s.a].v, edges_[s.b].v, p.x, p.y);
    if (__builtin_expect((f & 2U) != 0, 0)) return pair_exact(s.a, s.b, p, s.parity0 != 0);
    return ((s.parity0 ^ f) & 1U) != 0;
  }
  bool scan(const Scan& s, Point p) const { return scan_(edges_[0].v, s.ids, s.b, p.x, p.y, s.parity0 != 0); }
  s2::SimdLevel simd_level() const { return level_; }  // mức đã giải quyết thực sự

  // Truy vấn đầy đủ một điểm (hộp → Stage 1 → lưới con → hình học). p ngoài hộp => BoxViolation.
  Result query(std::size_t k, Point p, QueryPath* path = nullptr) const;
  // Hình học chính xác trong ô, bỏ qua mặt nạ (kiểm thử so với BBoxEdgeSet::contains). Điều kiện: p ∈ hộp ô.
  bool stage2(std::size_t k, Point p) const;
  // Danh sách mà ô nhiều khe k quét cho p (danh sách đầy đủ, hoặc của ô con chứa p), bỏ qua mặt nạ. Điều kiện: p ∈ hộp ô.
  Scan slice_of(std::size_t k, Point p) const;
  // Duyệt các cạnh [x0, y0, x1, y1] mà phần hình học đánh giá cho p trong ô k (gồm khe lính canh), bỏ qua mặt nạ: dùng cho thống kê.
  template <class F>
  void for_each_scanned_edge(std::size_t k, Point p, F&& f) const {
    const Rec& r = recs_[k];
    if ((r.s1 & kTop) == 0) {
      f(edges_[r.s0 & kIdx].v);
      f(edges_[r.s1].v);
      return;
    }
    const Scan s = slice_of(k, p);
    for (std::uint32_t j = 0; j < s.b; ++j) f(edges_[s.ids[j]].v);
  }

  Memory memory() const { return mem_; }

  // Danh sách đầy đủ của ô nhiều khe không có lưới con: trong bản ghi phụ (n ≤ kManyInline) hoặc trong slots. Danh sách trong bản ghi phụ
  // luôn quét đủ kManyInline khe (khe thừa là lính canh 0): số vòng cố định nên vòng lặp không bị đoán sai lúc thoát.
  Scan list_of(const Rec& r, const Many& m) const {
    const bool in_many = m.n <= kManyInline;
    return {0, in_many ? kManyInline : static_cast<std::uint32_t>(m.n), in_many ? m.ids : slots_.data() + m.off,
            static_cast<std::uint8_t>(r.s0 >> 31), static_cast<std::uint8_t>(in_many)};
  }

 private:
  static int clamp7(int v) { return v < 0 ? 0 : (v > 7 ? 7 : v); }
  bool pair_exact(std::uint32_t a, std::uint32_t b, Point p, bool parity) const {
    const double *e = edges_[a].v, *f = edges_[b].v;
    if (s2::edge_filtered(e[0], e[1], e[2], e[3], p.x, p.y, &parity)) return true;
    if (s2::edge_filtered(f[0], f[1], f[2], f[3], p.x, p.y, &parity)) return true;
    return parity;
  }

  Options opt_;
  s2::SimdLevel level_ = s2::SimdLevel::Scalar;
  s2::IdsScanFn scan_ = &s2::scan_ids_pairs;
  std::size_t n_ = 0;
  AlignedArray<Rec> recs_;
  AlignedArray<EdgeRec> edges_;
  AlignedArray<Many> many_;
  std::vector<std::uint32_t> slots_;
  std::vector<SubDir> subs_;
  std::vector<std::uint64_t> center_;
  Memory mem_;
};

}  // namespace pip
