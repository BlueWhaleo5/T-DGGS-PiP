#pragma once
// Join nhiều đa giác × nhiều điểm trên Tri-State (Pha 6; là lõi của module Python pip_engine).
//
// Mỗi đa giác có một TriStateIndex riêng ở CÙNG độ phân giải H3. Một lời gọi join(lon, lat) xử lý theo khúc:
//   1. lọc hộp bao: lưới đều grid_deg × grid_deg trên miền lon/lat (CSR: ô lưới -> danh sách đa giác có hộp bao chạm ô),
//      điểm NaN / ngoài miền bị bỏ qua (H3 quấn kinh độ, còn kiểm tra hình học phẳng thì không — xem spec §9.11);
//   2. mã hóa H3 MỘT lần cho mỗi điểm có ít nhất một ứng viên (encoder vector, cùng res với mọi chỉ mục);
//   3. với từng đa giác có ứng viên: gom (lon, lat, cell) của ứng viên rồi gọi contains_batch_cells (pipeline lô nhanh).
// Kết quả là các cặp (chỉ số điểm, chỉ số đa giác), xếp theo khúc rồi theo thứ tự đa giác được chạm trong khúc
// (tất định, nhưng KHÔNG sắp theo điểm). Mọi phương thức truy vấn là const và an toàn khi gọi song song từ nhiều luồng.
// Đa luồng bên trong (§14): join chia các khúc cho T luồng rồi ghép kết quả theo đúng thứ tự khúc, nên đầu ra GIỐNG HỆT bản một luồng.
#include <cstddef>
#include <cstdint>
#include <memory>
#include <mutex>
#include <optional>
#include <vector>

#include "pip/core/types.hpp"
#include "pip/dggs/tri_state_grid.hpp"
#include "pip/engine/juhasz_baseline.hpp"
#include "pip/engine/metrics.hpp"
#include "pip/index/stage2_kernel.hpp"

namespace pip {

class PolygonJoin {
 public:
  struct Options {
    StoreLayout layout = StoreLayout::Succinct;  // §21: kho gọn như bài báo, tốc độ ≈ Fast (Fast: nhanh nhất, tốn ×1.5–2.3 bộ nhớ)
    Stage1Mode stage1 = Stage1Mode::Auto;
    s2::SimdLevel simd = s2::SimdLevel::Auto;
    // Điểm mỗi khúc (bộ nhớ trung gian ~ 60 byte/điểm của khúc). Khúc nhỏ giữ dữ liệu trung gian trong cache: cùng phiên đo,
    // VNM res 9 đạt 15.0–15.7 Mpts/s ở 2^10–2^14 so với 13.8 ở 2^18; 242 nước res 7: 6.7–7.6 Mpts/s, chênh trong nhiễu (spec §11.6).
    std::size_t chunk = std::size_t{1} << 13;
    unsigned stats_sample_every = 32;           // thống kê QueryPath trên 1/N ứng viên; 0 = tắt
    double grid_deg = 1.0;                      // cạnh ô lưới lọc hộp bao (độ)
    unsigned build_threads = 0;                 // 0 = hardware_concurrency; các đa giác dựng độc lập, song song
    // Số luồng mặc định của join / contains (mỗi lời gọi có thể ghi đè): 1 = một luồng như Pha 6 (mặc định, giữ hành vi cũ);
    // 0 = mọi luồng phần cứng. Kết quả không phụ thuộc số luồng (§14).
    unsigned query_threads = 1;
    // res = -1 (§27, 2D): chọn một res chung bằng mô hình chi phí cho auto_expected_points điểm (trải đều trên hộp bao hợp) và ngân sách bộ
    // nhớ auto_ram_budget_bytes (0 = không giới hạn); res() cho res đã chọn.
    double auto_expected_points = 1e6;
    std::size_t auto_ram_budget_bytes = 0;
  };

  struct Pairs {
    std::vector<std::int64_t> point;  // chỉ số điểm trong mảng đầu vào
    std::vector<std::int32_t> poly;   // chỉ số đa giác (thứ tự lúc dựng)
  };

  enum class Method : std::uint8_t { TriState, Exact, Juhasz };

  PolygonJoin(std::vector<Polygon> polygons, int res, const Options& opt);
  PolygonJoin(std::vector<Polygon> polygons, int res) : PolygonJoin(std::move(polygons), res, Options{}) {}

  std::size_t size() const { return polys_.size(); }
  int res() const { return res_; }
  const Options& options() const { return opt_; }
  const Polygon& polygon(std::size_t i) const { return *polys_[i]; }
  const TriStateIndex& index(std::size_t i) const { return *idx_[i]; }
  const BBox& bbox(std::size_t i) const { return boxes_[i]; }
  const BBox& union_bbox() const { return ubox_; }          // hộp bao hợp của mọi đa giác (miền của lưới lọc)
  double build_seconds() const { return build_seconds_; }   // thời gian thực dựng mọi chỉ mục (song song)
  std::size_t memory_bytes() const;                          // tổng chỉ mục Tri-State + lưới lọc

  // Join toàn bộ: thêm cặp vào out (không xóa nội dung cũ). metrics (nếu có) được CỘNG thêm số liệu của lời gọi này.
  // threads: nullopt = Options::query_threads; 0 = mọi luồng phần cứng; k = k luồng. Khi chạy nhiều luồng, các trường seconds_filter /
  // encode / query / sample của metrics là TỔNG thời gian của các luồng; seconds_total vẫn là thời gian thực của lời gọi.
  // cells (tùy chọn): mã ô H3 đã tính sẵn của từng điểm ở ĐÚNG độ phân giải của chỉ mục (pre-indexed Level 1) — bỏ qua bước mã hóa.
  // Giá trị cho điểm không hợp lệ / ngoài hộp bao không được dùng. Kết quả giống hệt join không truyền cells nếu cells đúng.
  void join(const double* lon, const double* lat, std::size_t n, Pairs& out, JoinMetrics* metrics = nullptr,
            std::optional<unsigned> threads = std::nullopt, const CellId* cells = nullptr) const;

  // Thuộc một đa giác: Tri-State, ground truth chính xác (x-bucket + orient2d) hoặc Juhász (tâm ô, KHÔNG exact; dựng lười).
  // Điểm ngoài hộp bao của đa giác (kể cả NaN / ngoài miền) luôn cho 0 mà không qua H3. threads: như join.
  void contains(std::size_t poly, const double* lon, const double* lat, std::size_t n, std::uint8_t* out,
                Method method = Method::TriState, std::optional<unsigned> threads = std::nullopt) const;

 private:
  struct Scratch;  // bộ đệm làm việc của một luồng trong join (polygon_join.cpp)
  void init_scratch(Scratch& s, std::size_t chunk) const;
  // Một khúc [b, b + mc) của join: lọc hộp bao, mã hóa H3, truy vấn từng đa giác; thêm cặp vào out, cộng số liệu vào m (trừ calls,
  // points, seconds_total).
  void join_chunk(const double* lon, const double* lat, const CellId* pre, std::size_t b, std::size_t mc, Scratch& s, Pairs& out,
                  JoinMetrics& m) const;
  void build_grid();
  const JuhaszBaseline& juhasz(std::size_t i) const;
  std::size_t bucket_of(double lon, double lat) const;

  int res_ = 0;
  Options opt_;
  std::vector<std::unique_ptr<Polygon>> polys_;      // địa chỉ ổn định: TriStateIndex giữ con trỏ tới đa giác
  std::vector<std::unique_ptr<TriStateIndex>> idx_;
  std::vector<BBox> boxes_;
  std::unique_ptr<H3VecEncoder> enc_;
  double build_seconds_ = 0.0;
  // lưới lọc hộp bao dạng CSR trên hộp bao hợp ubox_ (§27): ô (ix, iy) -> grid_polys_[grid_start_[k] .. grid_start_[k+1])
  BBox ubox_{};
  std::size_t nx_ = 0, ny_ = 0;
  std::vector<std::uint32_t> grid_start_;
  std::vector<std::int32_t> grid_polys_;
  // Juhász dựng lười cho từng đa giác (chỉ để so sánh trong app); bảo vệ bằng mutex vì contains() là const và đa luồng.
  mutable std::mutex juh_mu_;
  mutable std::vector<std::unique_ptr<JuhaszBaseline>> juh_;
};

}  // namespace pip
