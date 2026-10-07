#pragma once
// Kho ô biên bố cục "Fast" (Pha 4): tối ưu cho TỐC ĐỘ truy vấn (số lần trượt cache), đối lập với BoundaryStore
// "Compact" (Pha 3) tối ưu bộ nhớ và dùng chỉ mục Rank/Select.
//
// Phát hiện từ Pha 3: một truy vấn Stage 2 trên bố cục Compact chạm ~10 dòng cache phụ thuộc nhau (bản ghi ô →
// offset Rank/Select → 4–5 mảng SoA), trong khi trung bình mỗi ô chỉ có 1.2–1.5 cạnh (≈85–90% ô có ≤ 2 cạnh). Bố cục này:
//   * Bản ghi 128 byte = HAI dòng cache liền kề: dòng 0 = hộp, mặt nạ Stage 1, bộ đếm; dòng 1 = tối đa kInline = 2 cạnh
//     NHÚNG (x0,y0,x1,y1)×2. Ô ≤ 2 cạnh xử lý xong chỉ với hai dòng này (đã prefetch trước, xem TriStateIndex).
//   * Ô > 2 cạnh: toàn bộ cạnh nằm trong SoA 4 mảng X0,Y0,X1,Y1 (không còn mảng M: kernel dùng orient2d, xem
//     stage2_kernel.hpp), vị trí đầu lấy THẲNG từ `ext_off` trong bản ghi (không qua Rank/Select), quét bằng kernel
//     SIMD theo cạnh (AVX2 / AVX-512 / scalar).
//   * Breakpoint (hàm bậc thang của các cạnh nằm trên ô, xem spec §2) được mã hóa thành "cạnh giả" nằm ngang trên đỉnh
//     hộp: đoạn (b, Ytop)–(Xend, Ytop), Ytop = ymax+1, Xend = xmax+1. Với p ∈ hộp, p luôn DƯỚI đoạn này nên cạnh giả
//     đảo parity đúng khi b ≤ px, đúng ngữ nghĩa breakpoint, và dấu orient2d luôn chắc chắn (hai tích trái dấu) nên
//     không bao giờ rơi về đường chính xác. Nhờ vậy chỉ còn MỘT loại dữ liệu (cạnh) và không còn mảng breakpoint riêng.
// Đánh đổi: bộ nhớ ~ +10..30% so với Compact (bản ghi 128 byte thay 64 byte + cạnh), đổi lấy ít trượt cache hơn nhiều.
//
// Lưới con (§12.2; mặc định G = 4 cho ô > 64 cạnh, subgrid = 0 = bố cục gốc như bài báo): ô có nhiều cạnh được chia G×G ô con (G = 2 hoặc 4) trên CÙNG lưới chỉ số với mặt nạ Stage 1
// (u, v của lưới 8×8, gộp 8/G tiểu ô mỗi chiều; hộp con nới biên an toàn m như mặt nạ). Mỗi ô con giữ danh sách cạnh riêng
// (BBoxEdgeSet::restrict: chính xác với mọi p trong hộp con) THAY cho danh sách đầy đủ của ô trong SoA (tổng số khe gần bằng danh
// sách đầy đủ, chỉ thêm cạnh vắt qua biên ô con và cạnh giả); thư mục CSR 17 × uint16 và parity khởi đầu của từng ô con nằm trong
// vùng cạnh nhúng của bản ghi (ô nhiều cạnh không dùng vùng này) nên không tốn thêm lần truy cập bộ nhớ nào. Truy vấn kiểm p ∈ hộp
// con (tính lại bằng đúng phép tính lúc dựng); ngoài hộp con (không xảy ra nhờ biên m) thì trả BoxViolation để nơi gọi kiểm chính
// xác trên toàn đa giác — kết quả luôn chính xác.
//
// Hướng 2 (§12.4), chỉ đổi tốc độ: Options::head chọn đường của tầng C trong pipeline Staged — HeadPath::Lean = head_lean (inline, hai cạnh nhúng
// bằng SSE2, chỉ số mặt nạ / lưới con bằng phép nhân với 8/(xmax − xmin), 8/(ymax − ymin) lưu trong vùng cạnh nhúng của ô nhiều cạnh —
// ManyDir); Options::scan chọn kernel quét SoA (Skip như Pha 4, Hybrid: danh sách ≤ 16 khe không rẽ nhánh). Mặc định Lean + Hybrid.
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <vector>

#include "pip/core/types.hpp"
#include "pip/dggs/query_types.hpp"
#include "pip/index/boundary_cell.hpp"
#include "pip/index/boundary_store.hpp"
#include "pip/index/flat_soa.hpp"
#include "pip/index/stage2_kernel.hpp"

namespace pip {

// Hộp con (U, V) của lưới G×G (G ∈ {2, 4}) trên hộp ô B: cùng công thức với mặt nạ Stage 1 (lưới 8×8, w = (xmax − xmin)/8, nới biên
// an toàn m về phía láng giềng, không nới ra ngoài B), gộp s = 8/G tiểu ô mỗi chiều. Dùng chung cho lúc dựng và lúc truy vấn để hai
// bên ra CÙNG số double (mọi phép toán IEEE riêng lẻ, -ffp-contract=off). subgrid_box_s nhận sẵn s = 8/G (đường gọn §12.4 tránh phép
// chia nguyên); cùng s nên cùng số double với subgrid_box.
static inline BBox subgrid_box_s(const BBox& B, int G, int s, int U, int V) {
  const double w = (B.xmax - B.xmin) / 8.0, h = (B.ymax - B.ymin) / 8.0;
  const double m = std::max(1e-9 * std::max(B.xmax - B.xmin, B.ymax - B.ymin), 1e-12);
  BBox r{B.xmin + (U * s) * w, B.ymin + (V * s) * h, B.xmin + ((U + 1) * s) * w, B.ymin + ((V + 1) * s) * h};
  r.xmin = U == 0 ? B.xmin : r.xmin - m;
  r.xmax = U == G - 1 ? B.xmax : r.xmax + m;
  r.ymin = V == 0 ? B.ymin : r.ymin - m;
  r.ymax = V == G - 1 ? B.ymax : r.ymax + m;
  return r;
}
static inline BBox subgrid_box(const BBox& B, int G, int U, int V) { return subgrid_box_s(B, G, 8 / G, U, V); }

// Đường của tầng C (đầu truy vấn ô biên) trong pipeline Staged (§12.4). Chỉ đổi tốc độ, không đổi kết quả.
//   Call   : query_head như một lời gọi hàm thật — đúng mã máy của Pha 4–6 đã đo ở §12.3 (g++-13 khi đó không inline nó); mốc A/B.
//   Inline : query_head, để trình biên dịch tự quyết. Sau một thay đổi nhỏ ở subgrid_box, g++-13 tự inline nó; quyết định heuristic này
//            không ổn định giữa các phiên bản / trình biên dịch, nên được đo riêng.
//   Lean   : head_lean (hướng 2a): luôn inline, hai cạnh nhúng bằng SSE2, chỉ số mặt nạ / lưới con bằng phép nhân.
enum class HeadPath : std::uint8_t { Call, Inline, Lean };
static inline const char* name(HeadPath h) { return h == HeadPath::Call ? "call" : (h == HeadPath::Inline ? "inline" : "lean"); }

class FastBoundaryStore {
 public:
  using Result = BoundaryStore::Result;
  static constexpr std::uint32_t kInline = 2;
  static constexpr int kMaxSubgrid = 4;  // G tối đa để thư mục ô con vừa vùng cạnh nhúng

  // Thư mục lưới con của một ô (ô có lưới con luôn > kInline cạnh nên không dùng cạnh nhúng).
  struct SubDir {
    std::uint32_t base;  // chỉ số cạnh đầu của các danh sách ô con trong SoA
    std::uint16_t par;   // bit j: parity khởi đầu (u0) của ô con j = V·G + U
    std::uint16_t off[kMaxSubgrid * kMaxSubgrid + 1];  // CSR: ô con j quét [base + off[j], base + off[j+1])
  };
  // Vùng cạnh nhúng của ô > kInline cạnh (không có cạnh nhúng): thư mục lưới con (khi sub_g != 0) và nghịch đảo 8 / (xmax − xmin),
  // 8 / (ymax − ymin) để đường gọn §12.4 tính chỉ số u, v của mặt nạ / lưới con bằng phép nhân thay phép chia.
  struct ManyDir {
    SubDir sub;
    double inv_w, inv_h;
  };

  // Bản ghi 128 byte (2 dòng cache).
  struct alignas(128) Rec {
    double xmin, ymin, xmax, ymax;  // hộp (đã nới δ)
    std::uint64_t m_in, m_out;      // mặt nạ Stage 1
    std::uint32_t n_edges;          // số cạnh gồm cả cạnh giả (breakpoint)
    std::uint32_t ext_off;          // chỉ số cạnh đầu trong SoA khi n_edges > kInline
    std::uint8_t u0;                // parity các cạnh nằm trên hộp tại px = xmin
    std::uint8_t center_in;         // tâm ô trong đa giác (baseline Juhász)
    std::uint8_t sub_g;             // lưới con: 0 = không có, 2 hoặc 4 (G×G ô con); chỉ ô > kInline cạnh
    std::uint8_t reserved[5];
    union {
      double inl[8];  // ô <= kInline cạnh: cạnh nhúng [x0,y0,x1,y1] của cạnh 0 rồi cạnh 1; khe thừa = cạnh lính canh
      ManyDir many;   // ô > kInline cạnh
    };
  };
  static_assert(sizeof(ManyDir) <= sizeof(double) * 8, "thư mục ô nhiều cạnh phải vừa vùng cạnh nhúng");
  static_assert(sizeof(Rec) == 128, "Rec phải đúng hai dòng cache");
  static_assert(alignof(Rec) == 128, "Rec phải căn 128 byte để hai dòng liền kề");

  struct Options {
    s2::SimdLevel simd = s2::SimdLevel::Auto;  // mức SIMD của kernel quét cạnh (ô > kInline cạnh)
    // Auto: Stage 1 chỉ cho ô nhiều cạnh. Với ô <= 2 cạnh, Stage 2 không rẽ nhánh rẻ hơn việc tính chỉ số mặt nạ (hai phép
    // chia + nhánh khó đoán), nên Stage 1 chỉ làm chậm. On = luôn dùng (đúng như bài báo), Off = tắt (ablation).
    Stage1Mode stage1 = Stage1Mode::Auto;
    // Lưới con (hướng 1, §12.2): 0 = tắt (như bài báo); 2 hoặc 4 = chia G×G mọi ô có > subgrid_min_edges cạnh (gồm cạnh giả).
    // Mặc định G = 4, E = 64: chỉ ô rất nhiều cạnh (F100K res 10: ×1.46 trên điểm bám biên; res 7–9 tới ×4, §12.5), bộ nhớ ≤ ×1.07
    // (F100K res 11; ≤ ×1.04 ở các cấu hình E3/E7).
    int subgrid = 4;
    std::uint32_t subgrid_min_edges = 64;
    // Hướng 2 (§12.4), chỉ đổi tốc độ, không đổi kết quả:
    //   head: đường của tầng C trong pipeline Staged (HeadPath ở trên). Truy vấn có thống kê QueryPath luôn qua query_head.
    //   scan: kernel quét SoA của tầng D (s2::ScanKernel::Skip như Pha 4, Hybrid = danh sách ≤ 16 khe không rẽ nhánh theo dữ liệu).
    // Mặc định Lean + Hybrid (A/B §12.4: trên điểm bám biên nhanh hơn ở mọi cấu hình E3/E7, điểm đều không đổi); Call + Skip = như Pha 4–6.
    HeadPath head = HeadPath::Lean;
    s2::ScanKernel scan = s2::ScanKernel::Hybrid;
  };

  struct Memory {
    std::size_t recs = 0, edges = 0;                 // byte
    std::size_t cells = 0, inline_cells = 0, ext_cells = 0;
    std::size_t real_edges = 0, pseudo_edges = 0, ext_slots = 0;
    std::size_t sub_cells = 0, sub_slots = 0;        // ô có lưới con; số khe cạnh của các danh sách ô con (nằm trong ext_slots)
    std::size_t total() const { return recs + edges; }
  };

  // Kết quả bước 1 của truy vấn tách đôi (xem query_head): để pipeline có thể prefetch SoA giữa hai bước.
  enum class Step : std::uint8_t { Out = 0, In = 1, BoxViolation = 2, NeedExt = 3 };
  // Lát cắt SoA mà bước 2 phải quét (Step::NeedExt): danh sách đầy đủ của ô, hoặc danh sách của ô con chứa p.
  struct Scan {
    std::uint32_t off = 0, n = 0;
    std::uint8_t parity0 = 0;
  };

  FastBoundaryStore() = default;
  static FastBoundaryStore build(const std::vector<BoundaryCell>& cells, const Options& opt);
  static FastBoundaryStore build(const std::vector<BoundaryCell>& cells) { return build(cells, Options{}); }

  std::size_t size() const { return n_; }
  const Options& options() const { return opt_; }
  // Đổi các công tắc hướng 2 (§12.4) mà không dựng lại: bố cục bộ nhớ giữ nguyên nên phép đo A/B chỉ khác đường mã.
  void set_head_path(HeadPath h) { opt_.head = h; }
  void set_scan_kernel(s2::ScanKernel k) {
    opt_.scan = k;
    scan_ = s2::scan_fn(level_, k);
  }
  s2::SimdLevel simd_level() const { return level_; }  // mức đã giải quyết thực sự
  const Rec& rec(std::size_t k) const { return recs_[k]; }
  const double* x0() const { return x0_.data(); }
  const double* y0() const { return y0_.data(); }
  const double* x1() const { return x1_.data(); }
  const double* y1() const { return y1_.data(); }

  void prefetch(std::size_t k) const {
    const char* p = reinterpret_cast<const char*>(&recs_[k]);
    __builtin_prefetch(p, 0, 3);
    __builtin_prefetch(p + 64, 0, 3);
  }
  // Prefetch dòng đầu của mỗi mảng SoA của lát cắt s (gọi sau query_head, trước khi chạy stage2_scan).
  void prefetch_scan(const Scan& s) const {
    const std::size_t o = s.off;
    __builtin_prefetch(x0_.data() + o, 0, 3);
    __builtin_prefetch(y0_.data() + o, 0, 3);
    __builtin_prefetch(x1_.data() + o, 0, 3);
    __builtin_prefetch(y1_.data() + o, 0, 3);
  }

  // Truy vấn đầy đủ (hộp → Stage 1 → [lưới con] → Stage 2). p ngoài hộp => BoxViolation.
  Result query(std::size_t k, Point p, QueryPath* path = nullptr) const {
    Scan sc;
    switch (query_head(k, p, path, &sc)) {
      case Step::In: return Result::In;
      case Step::Out: return Result::Out;
      case Step::BoxViolation: return Result::BoxViolation;
      case Step::NeedExt: break;
    }
    return stage2_scan(sc, p) ? Result::In : Result::Out;
  }

  // Bước 1: kiểm hộp, Stage 1, chọn lát cắt cần quét (lưới con), và Stage 2 cho ô <= kInline cạnh (chỉ chạm hai dòng của bản
  // ghi). NeedExt: còn phải quét lát cắt *scan của SoA. Giá trị trả về: 0 = Out, 1 = In (dùng trực tiếp làm kết quả), >= 2 = trường
  // hợp hiếm cần xử lý riêng.
  Step query_head(std::size_t k, Point p, QueryPath* path, Scan* scan) const {
    const Rec& r = recs_[k];
    if (!(p.x >= r.xmin && p.x <= r.xmax && p.y >= r.ymin && p.y <= r.ymax)) {
      if (path) *path = QueryPath::BoxViolation;
      return Step::BoxViolation;
    }
    const bool many = r.n_edges > kInline;  // ô nhiều cạnh: gần như luôn dự đoán đúng (≈2% ô)
    const bool mask = opt_.stage1 == Stage1Mode::On || (opt_.stage1 == Stage1Mode::Auto && many);
    if (mask || r.sub_g != 0) {  // sub_g != 0 chỉ có ở ô nhiều cạnh
      const double w = (r.xmax - r.xmin) / 8.0, h = (r.ymax - r.ymin) / 8.0;
      const int u = clamp7(static_cast<int>((p.x - r.xmin) / w));
      const int v = clamp7(static_cast<int>((p.y - r.ymin) / h));
      if (mask) {
        const std::uint64_t bit = std::uint64_t{1} << (v * 8 + u);
        if ((r.m_in & bit) != 0) {
          if (path) *path = QueryPath::Stage1In;
          return Step::In;
        }
        if ((r.m_out & bit) != 0) {
          if (path) *path = QueryPath::Stage1Out;
          return Step::Out;
        }
      }
      if (r.sub_g != 0) {
        const Step st = query_sub(r, p, u, v, scan);
        if (path) *path = st == Step::BoxViolation ? QueryPath::BoxViolation : QueryPath::Stage2;
        return st;
      }
    }
    if (path) *path = QueryPath::Stage2;
    if (many) {
      *scan = {r.ext_off, r.n_edges, r.u0};
      return Step::NeedExt;
    }
    // Stage 2 nhúng không rẽ nhánh: cả hai khe luôn được tính (khe thừa là cạnh lính canh => đóng góp 0).
    const unsigned a = s2::edge_flags(r.inl, p.x, p.y), b = s2::edge_flags(r.inl + 4, p.x, p.y);
    if (((a | b) & 2U) != 0) return stage2_inline_exact(r, p) ? Step::In : Step::Out;  // hiếm: p gần đường thẳng của cạnh
    return static_cast<Step>((r.u0 ^ a ^ b) & 1U);
  }

  // query_head luôn là một lời gọi hàm thật (HeadPath::Call): tái lập đúng mã máy của pipeline đã đo ở §12.3, để đo A/B trong cùng tiến trình.
  [[gnu::noinline]] Step query_head_call(std::size_t k, Point p, QueryPath* path, Scan* scan) const { return query_head(k, p, path, scan); }

  // Đường gọn của bước 1 (hướng 2a, §12.4; HeadPath::Lean). Đo ở §12.3: query_head tốn 160–240 lệnh mỗi điểm vì không được inline
  // (lời gọi hàm thật, Scan ghi qua bộ nhớ, kiểm path), hai cạnh nhúng dịch thành chuỗi setcc, và ô nhiều cạnh trả hai phép chia (chỉ số
  // mặt nạ) cùng một phép chia nguyên (8/G của hộp con). Ở đây:
  //   * luôn inline vào vòng lặp của pipeline, không con trỏ path, kiểm hộp không rẽ nhánh;
  //   * ô <= kInline cạnh: hai cạnh nhúng tính cùng lúc bằng s2::edge_flags2 (SSE2, cùng quyết định với edge_flags);
  //   * ô nhiều cạnh: chỉ số u, v bằng phép nhân với nghịch đảo lưu sẵn (many.inv_w / inv_h), hộp con tính với s cho sẵn.
  // Kết quả In / Out / BoxViolation giống hệt query_head. Chỉ số u, v có thể lệch 1 so với phép chia khi p cách biên tiểu ô vài ulp, khi
  // đó mặt nạ hoặc lát cắt *scan là của tiểu ô / ô con láng giềng — vẫn đúng cho p, vì tiểu ô của mặt nạ và hộp con đều đã nới biên an toàn
  // m ≥ 1e-12 về phía láng giềng (≫ sai số đó; cùng lập luận với §3 và §12.2), và p vẫn được kiểm lại chính xác trong hộp con.
  [[gnu::always_inline]] inline Step head_lean(std::size_t k, Point p, Scan* scan) const {
    const Rec& r = recs_[k];
    const bool in_box = (p.x >= r.xmin) & (p.x <= r.xmax) & (p.y >= r.ymin) & (p.y <= r.ymax);
    if (__builtin_expect(!in_box, 0)) return Step::BoxViolation;
    const bool many = r.n_edges > kInline;
    if (many || opt_.stage1 == Stage1Mode::On) return head_lean_mask(r, p, many, scan);
    const unsigned f = s2::edge_flags2(r.inl, p.x, p.y);
    if (__builtin_expect((f & 2U) != 0, 0)) return stage2_inline_exact(r, p) ? Step::In : Step::Out;  // hiếm: điểm suy biến
    return static_cast<Step>((r.u0 ^ f) & 1U);
  }

  // Bước 2: quét lát cắt SoA (danh sách đầy đủ của ô hoặc của ô con) bằng kernel SIMD.
  bool stage2_scan(const Scan& s, Point p) const {
    const std::size_t o = s.off;
    return scan_(x0_.data() + o, y0_.data() + o, x1_.data() + o, y1_.data() + o, s.n, p.x, p.y, s.parity0 != 0);
  }
  // Hình học chính xác trong ô, bỏ qua mặt nạ (để kiểm thử so với BBoxEdgeSet::contains). Điều kiện: p ∈ hộp ô. Ô có lưới con không
  // còn danh sách đầy đủ nên dùng danh sách của ô con chứa p.
  bool stage2(std::size_t k, Point p) const {
    const Rec& r = recs_[k];
    if (r.n_edges <= kInline) return stage2_inline_exact(r, p);
    return stage2_scan(scan_of(r, p), p);
  }

  // Duyệt các cạnh (x0, y0, x1, y1) mà Stage 2 thực sự đánh giá cho p trong ô k, bỏ qua mặt nạ: hai khe nhúng (kể cả khe lính
  // canh), danh sách đầy đủ, hoặc danh sách ô con chứa p. Dùng cho thống kê (cạnh x-active / không chắc). Điều kiện: p ∈ hộp ô.
  template <class F>
  void for_each_scanned_edge(std::size_t k, Point p, F&& f) const {
    const Rec& r = recs_[k];
    if (r.n_edges <= kInline) {
      f(r.inl);
      f(r.inl + 4);
      return;
    }
    const Scan s = scan_of(r, p);
    for (std::uint32_t j = 0; j < s.n; ++j) {
      const double e[4] = {x0_[s.off + j], y0_[s.off + j], x1_[s.off + j], y1_[s.off + j]};
      f(e);
    }
  }

  Memory memory() const { return mem_; }

 private:
  static int clamp7(int v) { return v < 0 ? 0 : (v > 7 ? 7 : v); }

  // Lưới con: ô con chứa p là (u, v) của lưới 8×8 gộp 8/G tiểu ô mỗi chiều. Ô con không có cạnh nào chạm hộp con (đã nới) nằm hẳn
  // trong hoặc ngoài đa giác ⇒ trả thẳng parity. p ngoài hộp con chỉ có thể do làm tròn chỉ số vượt biên m (không xảy ra); ô có lưới
  // con không giữ danh sách đầy đủ nên khi đó trả BoxViolation (nơi gọi kiểm chính xác trên toàn đa giác).
  static bool sub_slice(const Rec& r, Point p, int u, int v, Scan* scan) {
    const int G = r.sub_g, sh = G == 4 ? 1 : 2;
    const int U = u >> sh, V = v >> sh, j = V * G + U;
    const BBox sb = subgrid_box({r.xmin, r.ymin, r.xmax, r.ymax}, G, U, V);
    if (!(p.x >= sb.xmin && p.x <= sb.xmax && p.y >= sb.ymin && p.y <= sb.ymax)) return false;
    const SubDir& d = r.many.sub;
    *scan = {d.base + d.off[j], static_cast<std::uint32_t>(d.off[j + 1] - d.off[j]), static_cast<std::uint8_t>((d.par >> j) & 1U)};
    return true;
  }
  // Phần còn lại của head_lean: ô nhiều cạnh (Stage 1 trừ khi Off, lưới con, lát cắt cần quét), hoặc ô nhúng khi Stage 1 = On. Mặt
  // nạ áp khi Stage 1 = On, hoặc Auto ở ô nhiều cạnh — tức là mọi lần hàm này được gọi, trừ khi Stage 1 = Off.
  [[gnu::always_inline]] inline Step head_lean_mask(const Rec& r, Point p, bool many, Scan* scan) const {
    const bool mask = opt_.stage1 != Stage1Mode::Off;
    if (mask || r.sub_g != 0) {
      int u, v;
      if (many) {
        u = clamp7(static_cast<int>((p.x - r.xmin) * r.many.inv_w));
        v = clamp7(static_cast<int>((p.y - r.ymin) * r.many.inv_h));
      } else {  // Stage 1 = On ở ô nhúng: vùng cạnh nhúng chứa cạnh, không có nghịch đảo
        const double w = (r.xmax - r.xmin) / 8.0, h = (r.ymax - r.ymin) / 8.0;
        u = clamp7(static_cast<int>((p.x - r.xmin) / w));
        v = clamp7(static_cast<int>((p.y - r.ymin) / h));
      }
      if (mask) {
        const std::uint64_t bit = std::uint64_t{1} << (v * 8 + u);
        if ((r.m_in & bit) != 0) return Step::In;
        if ((r.m_out & bit) != 0) return Step::Out;
      }
      if (r.sub_g != 0) {
        const int G = r.sub_g;
        const bool four = G == 4;
        const int U = u >> (four ? 1 : 2), V = v >> (four ? 1 : 2), j = V * G + U;
        const BBox sb = subgrid_box_s({r.xmin, r.ymin, r.xmax, r.ymax}, G, four ? 2 : 4, U, V);
        const bool in_sub = (p.x >= sb.xmin) & (p.x <= sb.xmax) & (p.y >= sb.ymin) & (p.y <= sb.ymax);
        if (__builtin_expect(!in_sub, 0)) return Step::BoxViolation;
        const SubDir& d = r.many.sub;
        const std::uint32_t o0 = d.off[j], o1 = d.off[j + 1];
        *scan = {d.base + o0, o1 - o0, static_cast<std::uint8_t>((d.par >> j) & 1U)};
        return o1 == o0 ? static_cast<Step>(scan->parity0) : Step::NeedExt;
      }
    }
    if (many) {
      *scan = {r.ext_off, r.n_edges, r.u0};
      return Step::NeedExt;
    }
    const unsigned f = s2::edge_flags2(r.inl, p.x, p.y);  // Stage 1 = On, ô nhúng, mặt nạ không quyết được
    if ((f & 2U) != 0) return stage2_inline_exact(r, p) ? Step::In : Step::Out;
    return static_cast<Step>((r.u0 ^ f) & 1U);
  }
  static Step query_sub(const Rec& r, Point p, int u, int v, Scan* scan) {
    if (!sub_slice(r, p, u, v, scan)) return Step::BoxViolation;
    if (scan->n == 0) return static_cast<Step>(scan->parity0);
    return Step::NeedExt;
  }
  // Lát cắt phải quét cho p ∈ hộp ô k (ô > kInline cạnh), bỏ qua mặt nạ. Ném std::logic_error nếu p ngoài hộp con (không xảy ra).
  static Scan scan_of(const Rec& r, Point p) {
    Scan s{r.ext_off, r.n_edges, r.u0};
    if (r.sub_g == 0) return s;
    const double w = (r.xmax - r.xmin) / 8.0, h = (r.ymax - r.ymin) / 8.0;
    const int u = clamp7(static_cast<int>((p.x - r.xmin) / w)), v = clamp7(static_cast<int>((p.y - r.ymin) / h));
    if (!sub_slice(r, p, u, v, &s)) throw std::logic_error("FastBoundaryStore: điểm nằm ngoài hộp con");
    return s;
  }
  // Đường chính xác (có rẽ nhánh) cho ô nhúng: dùng khi cạnh nhúng không chắc chắn, và cho stage2().
  static bool stage2_inline_exact(const Rec& r, Point p) {
    bool parity = r.u0 != 0;
    for (std::uint32_t i = 0; i < r.n_edges; ++i) {
      const double* e = r.inl + 4 * i;
      if (s2::edge_filtered(e[0], e[1], e[2], e[3], p.x, p.y, &parity)) return true;  // nằm trên cạnh
    }
    return parity;
  }

  Options opt_;
  s2::SimdLevel level_ = s2::SimdLevel::Scalar;
  s2::ScanFn scan_ = &s2::scan_filtered;
  std::size_t n_ = 0;
  AlignedArray<Rec> recs_;
  AlignedArray<double> x0_, y0_, x1_, y1_;
  Memory mem_;
};

}  // namespace pip
