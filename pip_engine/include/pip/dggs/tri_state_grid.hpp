#pragma once
#include <cstdint>
#include <limits>
#include <memory>
#include <vector>

#include "pip/core/accelerated_pip.hpp"
#include "pip/core/bbox_edge_set.hpp"
#include "pip/core/parallel.hpp"
#include "pip/core/stage_profile.hpp"
#include "pip/core/types.hpp"
#include "pip/dggs/h3_encoder.hpp"
#include "pip/dggs/interior_flood.hpp"
#include "pip/dggs/query_types.hpp"
#include "pip/index/boundary_cell.hpp"
#include "pip/index/boundary_store.hpp"
#include "pip/index/cell_block_table.hpp"
#include "pip/index/cell_hash.hpp"
#include "pip/index/coarse_raster.hpp"
#include "pip/index/fast_boundary_store.hpp"
#include "pip/index/succinct_boundary_store.hpp"

namespace pip {

struct BuildStats {
  int res = 0;
  double delta_deg = -1.0;  // δ đã dùng (TriStateOptions::delta_deg, cách cũ); < 0 = hộp cung chính xác (§19)
  std::size_t n_interior = 0, n_boundary = 0, n_fallback = 0;
  std::size_t n_blocks = 0;  // số khối chữ số trong bảng trạng thái ô
  double build_seconds = 0.0;
  // Phân rã build_seconds theo pha (§16; steady_clock, tổng các pha = build_seconds trừ vài µs):
  //   init = AcceleratedPip + encoder; raster = pha 1 (mẫu cạnh → ô + vòng-1); bcells = pha 2 (cạnh, tâm, mặt nạ của ô biên);
  //   flood = pha 3 (loang vùng Cin); blocks = pha 4; flatten = pha 5 (kho phẳng); coarse = pha 6 (lưới thô, §17).
  struct Phases {
    double init = 0, raster = 0, bcells = 0, flood = 0, blocks = 0, flatten = 0, coarse = 0;
  } phase;
  std::size_t n_raster_samples = 0;  // số mẫu cạnh đã encode ở pha 1
  std::size_t n_cell_infos = 0;      // số lần cellToBoundary (hộp ô) ở pha 1–2
};

// Bố cục kho ô biên: Compact = Pha 3 (bản ghi 64 byte + SoA cạnh, chỉ mục Rank/Select/CSR như bài báo); Fast = Pha 4 (bản ghi 128 byte
// nhúng 2 cạnh, ít trượt cache hơn, tốn bộ nhớ hơn); Succinct = §21 (bản ghi 32 byte trỏ vào bảng cạnh dùng chung, mỗi cạnh lưu một lần).
// Mọi bố cục cho KẾT QUẢ GIỐNG HỆT (đều bằng ground truth).
enum class StoreLayout : std::uint8_t { Compact, Fast, Succinct };

// Cách xử lý lô điểm: Simple = vòng lặp từng điểm có prefetch bảng khối trước 12 điểm (đúng như Pha 3);
// Staged = pipeline nhiều tầng theo khúc 256 điểm (encode → prefetch bảng khối → tra bảng + prefetch bản ghi ô →
// Stage 1/2 → prefetch SoA → Stage 2 SIMD), che độ trễ bộ nhớ của mọi tầng.
enum class BatchMode : std::uint8_t { Simple, Staged };

struct TriStateOptions {
  // < 0 (mặc định, §19): hộp mỗi ô là hộp cung chính xác của vùng ô (cell_box_deg, cận chứng minh được). >= 0: cách của §1–§18 — hộp các
  // đỉnh nới đều δ độ (vd. estimate_delta_deg(res)); chỉ còn để đối chứng.
  double delta_deg = -1.0;
  FloodMode flood = FloodMode::Blocks;  // §16.5: loang vùng Cin theo khối 49 ô (res >= 2); Cells = loang từng ô như §1–§15
  StoreLayout layout = StoreLayout::Succinct;  // §21: mặc định của mọi đường chính (PolygonJoin, module Python, benchmark chuẩn)
  BoundaryStore::Options store{};   // Compact: sơ đồ offset (Succinct/CSR) và đệm khe cạnh
  FastBoundaryStore::Options fast{};  // Fast: mức SIMD của kernel quét cạnh, bật/tắt Stage 1
  SuccinctBoundaryStore::Options succinct{};  // Succinct: lưới con, Stage 1
  BatchMode batch = BatchMode::Staged;
  bool coarse = true;               // §17: dựng lưới thô (Tri-State phân cấp); truy vấn lô giải quyết sớm điểm ở ô thô chắc chắn trong / ngoài
  // §27 (2A): truy vấn lô loại điểm ngoài hộp bao của đa giác TRƯỚC khi mã hóa / tra bảng khối (điểm ngoài hộp bao chắc chắn ngoài đa giác,
  // kể cả NaN); khúc có ≥ 75% điểm trong hộp bao thì tự tắt bộ lọc một quãng (lùi lũy thừa). Kết quả giống hệt khi tắt.
  bool bbox_filter = true;
  // §27 (2D): build(poly, -1, opt) chọn res bằng mô hình chi phí (resolution_advisor.hpp) cho auto_expected_points điểm trong hộp bao,
  // build_threads luồng dựng, auto_query_threads luồng truy vấn và ngân sách bộ nhớ auto_ram_budget_bytes (0 = không giới hạn).
  double auto_expected_points = 1e6;
  unsigned auto_query_threads = 1;
  std::size_t auto_ram_budget_bytes = 0;
  EncoderBackend encoder_backend = EncoderBackend::Auto;     // backend của encoder vector hóa (Auto = rộng nhất khả dụng)
  DigitAssembly encoder_digits = DigitAssembly::Vector;      // cách ghép chữ số (Libh3 / Fast = Pha 2 / Vector = Pha 4)
  bool retain_reference = false;    // giữ BoundaryCell dạng AoS (kiểm thử, chẩn đoán, reflatten)
  unsigned build_threads = 1;       // §18: số luồng cho pha raster cạnh và pha ô biên (0 = mọi luồng phần cứng); chỉ mục thu được giống hệt mọi giá trị
  // §29: phân loại ô theo VÙNG TIỀN TỐ (prefix_box_deg) thay cho vùng hình học (cell_box_deg). Chỉ mục khi đó đúng cả khi ô của điểm là tổ tiên
  // (cellToParent) của ô ở res mịn hơn — mã ô lưu sẵn ở res 15 tra thẳng bằng phép bit, không mã hóa lại. Hộp lớn hơn (~1.2 lần bán kính) nên
  // có thêm ô biên. Cần delta_deg < 0 (hộp chứng minh được).
  bool prefix_cells = false;
};

struct TriStateMemory {
  std::size_t blocks = 0;    // bảng khối chữ số: trạng thái Cin/Cbound + chỉ số ô biên
  std::size_t fallback = 0;  // tập ô Fallback (hiếm)
  BoundaryStore::Memory store;   // Compact: chi tiết đầy đủ; Fast: recs = bản ghi 128 byte, edges = SoA cạnh
  FastBoundaryStore::Memory fast;  // chỉ có ý nghĩa với layout Fast
  SuccinctBoundaryStore::Memory succinct;  // chỉ có ý nghĩa với layout Succinct (store.recs = bản ghi, store.edges = phần còn lại)
  std::size_t coarse = 0;    // lưới thô (§17)
  std::size_t total() const { return blocks + fallback + store.total() + coarse; }
};

class TriStateIndex {
 public:
  static constexpr std::size_t kNoBoundary = std::numeric_limits<std::size_t>::max();

  // delta_deg < 0: hộp cung chính xác (mặc định, §19); >= 0: δ đều như §1–§18 (đối chứng). res = -1: tự chọn (§27, xem
  // TriStateOptions::auto_expected_points); res() cho res đã chọn. Ngoài -1 và [0, 15]: std::invalid_argument.
  static TriStateIndex build(const Polygon& poly, int res, double delta_deg = -1.0);
  static TriStateIndex build(const Polygon& poly, int res, const TriStateOptions& opt);

  // Vị từ đầy đủ: bảng khối -> Stage 1 -> Stage 2. Boundary-inclusive, bằng ground truth.
  // Phiên bản một điểm dùng latLngToCell của libh3.
  bool contains(Point p, QueryPath* path = nullptr) const;

  // Như contains() nhưng nhận sẵn cell id của p (0 = encode lỗi -> kiểm tra exact toàn đa giác).
  bool contains_cell(Point p, CellId cell, QueryPath* path = nullptr) const;

  // Theo lô. use_vec_encoder = true: encoder vector hóa (Pha 2/4), false: latLngToCell của libh3.
  // Hai đường cho KẾT QUẢ GIỐNG HỆT; khác nhau duy nhất về tốc độ. out[i] = 1 nếu điểm i thuộc đa giác.
  void contains_batch(const double* lon_deg, const double* lat_deg, std::size_t n, std::uint8_t* out,
                      QueryPath* paths = nullptr, bool use_vec_encoder = true, EncodeStats* stats = nullptr) const;
  void contains_batch(const Point* pts, std::size_t n, std::uint8_t* out, QueryPath* paths = nullptr,
                      bool use_vec_encoder = true, EncodeStats* stats = nullptr) const;

  // Như contains_batch (encoder vector hóa) nhưng chia cho `threads` luồng (0 = mọi luồng phần cứng) theo khúc `chunk` điểm, cân tải
  // động (parallel_chunks, §14). Kết quả giống hệt contains_batch. Lô không quá một khúc chạy thẳng trên luồng gọi.
  void contains_batch_mt(const double* lon_deg, const double* lat_deg, std::size_t n, std::uint8_t* out, unsigned threads = 0,
                         std::size_t chunk = kParallelChunk) const;

  // Như contains_batch nhưng nhận sẵn cell id của từng điểm (đo riêng phần chỉ mục, không tính encoder). cells[i] phải là ô của điểm i (như
  // encoder của engine cho) hoặc 0 (→ exact toàn đa giác); điểm ngoài miền lon [-180, 180] × lat [-90, 90] phải có ô 0 — encoder của engine tự
  // trả 0 cho chúng, còn latLngToCell của libh3 thì quấn kinh độ (§19).
  void contains_batch_cells(const double* lon_deg, const double* lat_deg, const CellId* cells, std::size_t n,
                            std::uint8_t* out, QueryPath* paths = nullptr) const;

  // Như contains_batch (encoder vector hóa; cells != nullptr: như contains_batch_cells) qua pipeline Staged, đồng thời cộng dồn thời
  // gian từng tầng vào prof (§12.3). Kết quả giống hệt contains_batch. Yêu cầu layout Fast (ném std::logic_error nếu không).
  void contains_batch_profiled(const double* lon_deg, const double* lat_deg, std::size_t n, std::uint8_t* out, StageProfile& prof,
                               const CellId* cells = nullptr) const;

  CellState state_of(CellId c) const;
  void prefetch_cell(CellId c) const { blocks_.prefetch(codec_.key(c)); }  // chẩn đoán/đo hiệu năng
  // Chỉ số k của ô biên trong BoundaryStore (kNoBoundary nếu c không phải ô biên). k = rank_base + popcount.
  std::size_t boundary_index_of(CellId c) const;
  bool boundary_box(CellId c, BBox& out) const;

  // Duyệt mọi ô Cin / mọi ô biên (f(CellId[, k])), dùng để dựng baseline Juhász và kiểm thử.
  template <class F>
  void for_each_interior_cell(F&& f) const {
    blocks_.for_each([&](const CellBlockTable::Entry& e) {
      std::uint64_t bits = e.in_mask & CellBlockTable::kLocalMask;
      while (bits != 0) {
        f(codec_.cell(e.key, static_cast<unsigned>(__builtin_ctzll(bits))));
        bits &= bits - 1;
      }
    });
  }
  template <class F>
  void for_each_boundary_cell(F&& f) const {
    blocks_.for_each([&](const CellBlockTable::Entry& e) {
      std::uint64_t bits = e.bnd_mask;
      while (bits != 0) {
        const unsigned local = static_cast<unsigned>(__builtin_ctzll(bits));
        const std::size_t k = e.rank_base + static_cast<std::size_t>(__builtin_popcountll(e.bnd_mask & ((std::uint64_t{1} << local) - 1)));
        f(codec_.cell(e.key, local), k);
        bits &= bits - 1;
      }
    });
  }

  // Duyệt mọi ô Fallback (f(CellId)): ô có hộp phẳng không hợp lệ (cắt antimeridian / gần cực), trả lời bằng exact toàn đa giác.
  template <class F>
  void for_each_fallback_cell(F&& f) const {
    fallback_.for_each([&](CellId c, std::uint32_t) { f(c); });
  }

  // Duyệt các khối chữ số (f(const CellBlockTable::Entry&)) và kích thước bảng khối: dùng cho đo đạc/đối chứng.
  template <class F>
  void for_each_block(F&& f) const {
    blocks_.for_each(f);
  }

  // §28: phần còn cần sau khi các ô của chỉ mục đã được gộp vào bảng ô chung của PolygonJoin: kho ô biên Succinct (chỉ số k giữ nguyên),
  // vị từ exact, thống kê dựng và bộ nhớ của kho. Chỉ mục bị tiêu thụ (dùng tiếp là lỗi). Yêu cầu layout Succinct.
  struct Parts {
    SuccinctBoundaryStore store;
    std::unique_ptr<AcceleratedPip> exact;
    BuildStats stats;
  };
  Parts into_parts() &&;
  std::size_t block_table_bytes() const { return blocks_.bytes(); }
  CellId block_key(CellId c) const { return codec_.key(c); }

  StoreLayout layout() const { return layout_; }
  // store() / fast_store() / succinct_store(): chỉ hợp lệ khi layout() là Compact / Fast / Succinct.
  const BoundaryStore& store() const { return store_; }
  const FastBoundaryStore& fast_store() const { return fast_; }
  const SuccinctBoundaryStore& succinct_store() const { return succ_; }
  std::size_t boundary_count() const {
    return layout_ == StoreLayout::Fast ? fast_.size() : (layout_ == StoreLayout::Succinct ? succ_.size() : store_.size());
  }
  bool boundary_center_in(std::size_t k) const {
    if (layout_ == StoreLayout::Fast) return fast_.rec(k).center_in != 0;
    if (layout_ == StoreLayout::Succinct) return succ_.center_in(k);
    return store_.rec(k).center_in != 0;
  }
  const H3VecEncoder& encoder() const { return *enc_; }
  const TriStateOptions& options() const { return opts_; }
  void set_batch_mode(BatchMode m) { opts_.batch = m; }  // đổi cách xử lý lô (không cần dựng lại chỉ mục)
  // Công tắc lưới thô (§17), đổi tại chỗ để đo A/B: chỉ có tác dụng khi lưới đã dựng. Đường có thống kê (QueryPath / EncodeStats), cell id
  // cho sẵn, encoder libh3 và BatchMode::Simple không bao giờ qua lưới thô.
  void set_coarse(bool on) { coarse_on_ = on && !coarse_.empty(); }
  bool coarse_enabled() const { return coarse_on_; }
  const CoarseRaster& coarse() const { return coarse_; }
  // Công tắc bộ lọc hộp bao (§27, 2A), đổi tại chỗ để đo A/B. Đường có thống kê (QueryPath / EncodeStats) không bao giờ qua bộ lọc.
  void set_bbox_filter(bool on) { bbox_on_ = on; }
  bool bbox_filter_enabled() const { return bbox_on_; }
  const BBox& poly_box() const { return poly_box_; }
  // Công tắc hướng 2 (§12.4) của bố cục Fast, đổi tại chỗ: không dựng lại, bố cục bộ nhớ giữ nguyên (đo A/B chỉ khác đường mã).
  void set_head_path(HeadPath h) {
    fast_.set_head_path(h);
    opts_.fast.head = h;
  }
  void set_scan_kernel(s2::ScanKernel k) {
    fast_.set_scan_kernel(k);
    opts_.fast.scan = k;
  }
  // Đổi encoder (backend / cách ghép chữ số) mà không dựng lại chỉ mục: dùng cho ablation.
  void set_encoder(EncoderBackend b, DigitAssembly d) {
    enc_ = std::make_unique<H3VecEncoder>(res_, b, d);
    opts_.encoder_backend = b;
    opts_.encoder_digits = d;
  }
  // Rỗng nếu dựng không có retain_reference.
  const std::vector<BoundaryCell>& boundary_cells() const { return reference_; }
  // Dựng lại kho Compact / Fast / Succinct với tùy chọn khác từ bản tham chiếu (yêu cầu retain_reference).
  void reflatten(const BoundaryStore::Options& opt);
  void reflatten(const FastBoundaryStore::Options& opt);
  void reflatten(const SuccinctBoundaryStore::Options& opt);

  const BuildStats& stats() const { return stats_; }
  const AcceleratedPip& exact() const { return *pip_; }
  const Polygon& polygon() const { return *poly_; }
  const CellBlockCodec& codec() const { return codec_; }
  int res() const { return res_; }
  TriStateMemory memory_report() const;

 private:
  const Polygon* poly_ = nullptr;
  std::unique_ptr<AcceleratedPip> pip_;
  std::unique_ptr<H3VecEncoder> enc_;
  CellBlockCodec codec_;
  CellBlockTable blocks_;
  CellHash fallback_{16};
  CoarseRaster coarse_;
  bool coarse_on_ = false;
  BBox poly_box_{};      // hộp bao các đỉnh (§27)
  bool bbox_on_ = false;
  BoundaryStore store_;
  FastBoundaryStore fast_;
  SuccinctBoundaryStore succ_;
  std::vector<BoundaryCell> reference_;
  BuildStats stats_;
  TriStateOptions opts_;
  StoreLayout layout_ = StoreLayout::Compact;
  int res_ = 0;

  // pre != nullptr: dùng cell id có sẵn thay vì encode. kProf: cộng dồn thời gian từng tầng vào *prof (chỉ khi paths == nullptr).
  // kHead: đường của tầng C (HeadPath, §12.4; Lean chỉ khi layout Fast và paths == nullptr).
  template <StoreLayout kLayout, bool kProf = false, HeadPath kHead = HeadPath::Inline>
  void batch_staged(const double* lon, const double* lat, std::size_t n, std::uint8_t* out, QueryPath* paths,
                    bool use_vec_encoder, EncodeStats* stats, const CellId* pre, StageProfile* prof = nullptr) const;
  void batch_simple(const double* lon, const double* lat, std::size_t n, std::uint8_t* out, QueryPath* paths,
                    bool use_vec_encoder, EncodeStats* stats, const CellId* pre) const;
  void dispatch_batch(const double* lon, const double* lat, std::size_t n, std::uint8_t* out, QueryPath* paths,
                      bool use_vec_encoder, EncodeStats* stats, const CellId* pre) const;
  BoundaryStore::Result query_boundary(std::size_t k, Point p, QueryPath* path) const {
    if (layout_ == StoreLayout::Fast) return fast_.query(k, p, path);
    if (layout_ == StoreLayout::Succinct) return succ_.query(k, p, path);
    return store_.query(k, p, path);
  }
};

}  // namespace pip
