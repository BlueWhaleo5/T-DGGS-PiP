#pragma once
#include "pip/dggs/tri_state_grid.hpp"
#include "pip/index/cell_hash.hpp"

namespace pip {

// Baseline Juhász et al. (SIGSPATIAL '26 demo): polyfill đa giác thành tập ô (quy tắc mặc
// định của H3 `polygonToCells`: ô thuộc tập khi TÂM ô nằm trong đa giác) rồi equi-join
// pt.cell_id == poly.cell_id. Không có bước kiểm tra hình học nào => sai ở biên.
//
// Tập ô được lấy từ cùng bước liệt kê ô của TriStateIndex (Cin + ô biên có tâm trong đa
// giác), nên khác biệt duy nhất so với Tri-State là xử lý ô biên bằng tâm ô.
//
// Bảng của bước join (§22): Paper = bảng băm khóa → giá trị (CellHash, 12 byte/khe), tra từng điểm, như mô tả của bài và như mọi lượt đo
// trước §22; Tuned = tập chỉ lưu khóa (CellSet, 8 byte/khe) tra theo lô có prefetch — cách cài hash-join tốt hơn cho CÙNG phương pháp,
// để tỉ số với Tri-State không dựa vào một bảng băm chưa tối ưu. Hai bảng cho kết quả giống hệt.
enum class JuhaszTable : std::uint8_t { Paper, Tuned };

class JuhaszBaseline {
 public:
  explicit JuhaszBaseline(const TriStateIndex& idx, int res, JuhaszTable table = JuhaszTable::Paper)
      : res_(res), table_(table), enc_(res) {
    reserve(idx.stats().n_interior + idx.stats().n_boundary + 16);
    idx.for_each_interior_cell([&](CellId c) { insert(c); });
    idx.for_each_boundary_cell([&](CellId c, std::size_t k) {
      if (idx.boundary_center_in(k)) insert(c);
    });
  }
  // Từ một tập ô phủ có sẵn (vd. h3_cover bên dưới): bước «dựng bảng băm» của hash-join.
  JuhaszBaseline(int res, const std::vector<CellId>& cells, JuhaszTable table = JuhaszTable::Paper) : res_(res), table_(table), enc_(res) {
    reserve(cells.size() + 16);
    for (CellId c : cells) insert(c);
  }

  // Bước «polygon covering» đúng như pipeline H3 của Juhász: polygonToCells của libh3 (ô thuộc tập khi TÂM ô nằm trong đa giác), gọi
  // cho từng phần của đa giác (vòng ngoài + các lỗ của nó, xác định bằng độ lồng chẵn-lẻ của các vòng). libh3 4.1 lan từ các ô dọc
  // cạnh vào trong và kiểm tâm từng ô bằng ray casting O(số đỉnh) — chậm với đa giác chi tiết ở res mịn («tooling gap» của bài).
  static std::vector<CellId> h3_cover(const Polygon& poly, int res);

  bool contains(Point p) const;  // encode bằng latLngToCell của libh3

  // Theo lô; use_vec_encoder chọn encoder vector hóa (kết quả giống hệt, chỉ khác tốc độ).
  void contains_batch(const double* lon_deg, const double* lat_deg, std::size_t n, std::uint8_t* out,
                      bool use_vec_encoder = true) const;
  // Chỉ bước equi-join, với cell id đã mã hóa sẵn (kịch bản «pre-indexed» của bài; cell 0 = mã hóa lỗi ⇒ ngoài).
  void contains_batch_cells(const CellId* cells, std::size_t n, std::uint8_t* out) const;
  // Như contains_batch (encoder vector hóa) nhưng cộng dồn thời gian hai tầng vào prof: enc (encode) và table (tra bảng băm). §12.3.
  void contains_batch_profiled(const double* lon_deg, const double* lat_deg, std::size_t n, std::uint8_t* out, StageProfile& prof) const;
  std::size_t bytes() const { return table_ == JuhaszTable::Tuned ? set_.bytes() : cells_.bytes(); }
  std::size_t num_cells() const { return table_ == JuhaszTable::Tuned ? set_.size() : cells_.size(); }
  JuhaszTable table() const { return table_; }

 private:
  template <bool kProf>
  void batch(const double* lon, const double* lat, std::size_t n, std::uint8_t* out, bool use_vec_encoder, StageProfile* prof) const;
  void reserve(std::size_t n) {
    if (table_ == JuhaszTable::Tuned) set_ = CellSet(n);
    else cells_ = CellHash(n);
  }
  void insert(CellId c) {
    if (table_ == JuhaszTable::Tuned) set_.insert(c);
    else cells_.insert(c, 1);
  }
  bool lookup(CellId c) const { return table_ == JuhaszTable::Tuned ? set_.contains(c) : cells_.contains(c); }

  int res_;
  JuhaszTable table_;
  CellHash cells_;  // JuhaszTable::Paper
  CellSet set_;     // JuhaszTable::Tuned
  H3VecEncoder enc_;
};

}  // namespace pip
