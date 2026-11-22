#pragma once
// §27 (2D): chọn độ phân giải H3 theo chi phí cho Tri-State.
//
// Với Tri-State, ĐỘ CHÍNH XÁC KHÔNG PHỤ THUỘC res (mọi res cho đáp án exact), nên res chỉ là nút chỉnh tốc độ / bộ nhớ: res mịn dựng lâu hơn
// (~×2.5–4 mỗi bậc) và tốn bộ nhớ hơn (~×7 ô nội), đổi lại truy vấn rẻ hơn (ít điểm rơi vào ô biên, ít cạnh mỗi ô). Mô hình:
//   T_total(r) = T_build(r) + N · t_query(r)
// trong đó N là số điểm tới được chỉ mục (điểm trong hộp bao đa giác), và các đại lượng ước lượng từ hình học đa giác đo trong O(V):
//   số ô biên  N_bnd(r) = β(r) · L / e(r)        (L chu vi km, e(r) cạnh lục giác trung bình của H3)
//   số ô nội   N_in(r)  = ι(r) · A / a(r)        (A diện tích km², a(r) diện tích ô trung bình)
//   tỉ lệ điểm rơi ô biên p(r) = min(1, N_bnd(r) · a(r) / A_bbox), số cạnh mỗi ô biên k(r) = max(1, V / N_bnd(r))
//   T_build(r) = cV·V + cB·N_bnd + cI·N_in + cBk·N_bnd·√k
//   t_query(r) = t0 + tfull · p(r - 2) + te · p(r) · √k      (p(r - 2): phần điểm lưới thô §17 không giải quyết được)
// Hằng số hiệu chỉnh MỘT LẦN trên laptop AVX2 của dự án (Natural Earth: VNM NOR IDN CHL USA RUS CAN BRA ZAF GBR LON_URBAN, res 0–12, một
// luồng, điểm đều trong hộp bao; spec §27.4). Sai số tương đối trung vị: dựng 17%, truy vấn 23%, bộ nhớ 9% — đủ để chọn res (res chọn được
// chậm hơn res tốt nhất đo thật tối đa ~6% trên các kịch bản của juhasz_bench), KHÔNG dùng để dự báo thời gian chính xác.
#include <cstddef>
#include <cstdint>
#include <vector>

#include "pip/core/types.hpp"

namespace pip {

// Hình học đa giác đo trong O(V): chu vi và diện tích (phép chiếu sinusoidal, bằng diện tích; mọi vòng cộng trị tuyệt đối), hộp bao.
struct PolygonShape {
  std::size_t vertices = 0;
  double perimeter_km = 0.0, area_km2 = 0.0, bbox_area_km2 = 0.0;
  BBox bbox{};
};
PolygonShape measure_shape(const Polygon& poly);

struct AdvisorOptions {
  double expected_points = 1e6;     // số điểm tới được chỉ mục (điểm trong hộp bao đa giác) mà chỉ mục sẽ trả lời trong đời của nó
  unsigned build_threads = 1;       // như TriStateOptions::build_threads (0 = mọi luồng phần cứng)
  unsigned query_threads = 1;       // số luồng truy vấn (0 = mọi luồng phần cứng)
  std::size_t ram_budget_bytes = 0; // > 0: bỏ res có bộ nhớ ước lượng vượt ngân sách (res thô nhất luôn được giữ làm phương án cuối)
  int min_res = 2;                  // từ res 2 mới có lưới thô (§17) và loang theo khối (§16.5)
  int max_res = 12;
};

struct ResolutionEstimate {
  int res = -1;
  double n_boundary = 0.0, n_interior = 0.0, p_boundary = 0.0, edges_per_cell = 0.0;
  double build_seconds = 0.0, query_seconds = 0.0;  // đã chia theo số luồng
  double ram_bytes = 0.0;
  double total_seconds() const { return build_seconds + query_seconds; }
};

// Ước lượng cho một res (0..15).
ResolutionEstimate estimate_resolution(const PolygonShape& s, int res, const AdvisorOptions& o);
// res trong [min_res, max_res] cực tiểu hóa T_total (tôn trọng ram_budget_bytes). Duyệt ≤ 16 res: < 1 µs.
ResolutionEstimate advise_resolution(const PolygonShape& s, const AdvisorOptions& o);
// Nhiều đa giác cùng một res (PolygonJoin): tổng chi phí dựng (song song theo đa giác) + truy vấn, với expected_points điểm trải đều trên hộp
// bao hợp (đa giác i nhận phần tỉ lệ với diện tích hộp bao của nó).
ResolutionEstimate advise_resolution(const std::vector<PolygonShape>& shapes, const AdvisorOptions& o);
inline int suggest_resolution(const Polygon& poly, const AdvisorOptions& o = {}) { return advise_resolution(measure_shape(poly), o).res; }
// Số luồng dựng nên dùng ở res: dựng ước lượng một luồng < 2 ms thì 1 (tạo luồng tốn hơn phần lợi), ngược lại `threads`.
unsigned suggest_build_threads(const PolygonShape& s, int res, unsigned threads);

// Truy vấn MỘT LẦN chính xác (on-the-fly: không có chỉ mục dựng sẵn), out[i] = 1 nếu điểm i thuộc đa giác (giống hệt AcceleratedPip).
//   1. đếm điểm trong hộp bao (song song khi nhiều điểm); điểm ngoài hộp bao cho 0 ngay;
//   2. đo thật chi phí kiểm exact AcceleratedPip trên một mẫu điểm trong hộp bao (đáp án của mẫu được giữ);
//   3. nếu kiểm exact phần còn lại rẻ hơn 0.9 · T_total(r*) của mô hình: dùng AcceleratedPip, KHÔNG dựng lưới H3 (đường «pip»);
//      ngược lại dựng TriStateIndex ở r* rồi truy vấn lô (đường «index»): điểm trong hộp bao ≥ 75% thì chạy thẳng trên mảng gốc, không thì
//      nén điểm trong hộp bao rồi truy vấn phần nén.
struct OneshotStats {
  std::size_t in_bbox = 0;
  bool used_index = false;  // false: đường «pip» (không dựng lưới H3)
  int res = -1;             // res đã dựng (đường «index») hoặc r* của mô hình (đường «pip»)
  double pip_ns_per_point = 0.0;  // đo trên mẫu
  double model_total_seconds = 0.0;
};
void contains_oneshot(const Polygon& poly, const double* lon, const double* lat, std::size_t n, std::uint8_t* out, unsigned threads = 1,
                      OneshotStats* stats = nullptr);

}  // namespace pip
