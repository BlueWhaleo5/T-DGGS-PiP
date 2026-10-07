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
class JuhaszBaseline {
 public:
  explicit JuhaszBaseline(const TriStateIndex& idx, int res)
      : res_(res), cells_(idx.stats().n_interior + idx.stats().n_boundary + 16), enc_(res) {
    idx.for_each_interior_cell([&](CellId c) { cells_.insert(c, 1); });
    idx.for_each_boundary_cell([&](CellId c, std::size_t k) {
      if (idx.boundary_center_in(k)) cells_.insert(c, 1);
    });
  }
  // Từ một tập ô phủ có sẵn (vd. h3_cover bên dưới): bước «dựng bảng băm» của hash-join.
  JuhaszBaseline(int res, const std::vector<CellId>& cells) : res_(res), cells_(cells.size() + 16), enc_(res) {
    for (CellId c : cells) cells_.insert(c, 1);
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
  std::size_t bytes() const { return cells_.bytes(); }
  std::size_t num_cells() const { return cells_.size(); }

 private:
  template <bool kProf>
  void batch(const double* lon, const double* lat, std::size_t n, std::uint8_t* out, bool use_vec_encoder, StageProfile* prof) const;

  int res_;
  CellHash cells_;
  H3VecEncoder enc_;
};

}  // namespace pip
