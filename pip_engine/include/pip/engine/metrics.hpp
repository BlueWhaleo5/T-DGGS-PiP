#pragma once
// Bộ đếm của phép join nhiều đa giác (Pha 6): cộng dồn qua mọi lời gọi, xuất ra Python (.stats()) và Prometheus (pipeline.py).

#include <array>
#include <cstdint>

#include "pip/dggs/query_types.hpp"

namespace pip {

struct JoinMetrics {
  std::uint64_t calls = 0;
  std::uint64_t points = 0;           // điểm đưa vào join
  std::uint64_t points_invalid = 0;   // NaN hoặc ngoài miền lon [-180, 180] × lat [-90, 90]: bỏ qua, không thuộc đa giác nào
  std::uint64_t candidates = 0;       // cặp (điểm, đa giác) lọt qua lọc hộp bao — số truy vấn Tri-State thực sự chạy
  std::uint64_t pairs = 0;            // cặp kết quả (điểm thuộc đa giác)
  std::uint64_t encoded = 0;          // điểm đã mã hóa H3 (mỗi điểm một lần, dù thuộc hộp bao của nhiều đa giác)
  std::uint64_t encode_fallback = 0;  // điểm encoder vector phải gọi libh3
  // Thống kê đường đi lấy MẪU (1/N truy vấn chạy thêm một lần qua đường có ghi QueryPath — đường đó rẽ nhánh nên chậm hơn,
  // không dùng cho toàn bộ dữ liệu). Chỉ số theo enum QueryPath: Miss, Interior, Stage1In, Stage1Out, Stage2, Fallback, BoxViolation.
  std::uint64_t sampled = 0;
  std::uint64_t sample_mismatch = 0;  // mẫu mà đường nhanh và đường có QueryPath cho kết quả khác nhau — mong đợi 0
  std::array<std::uint64_t, 7> path{};
  // seconds_total: thời gian thực của các lời gọi. Các tầng (filter / encode / query / sample): khi join chạy nhiều luồng (§14) là TỔNG
  // thời gian của các luồng, nên tổng các tầng có thể vượt seconds_total.
  double seconds_total = 0.0, seconds_filter = 0.0, seconds_encode = 0.0, seconds_query = 0.0, seconds_sample = 0.0;

  void merge(const JoinMetrics& o) {
    calls += o.calls;
    points += o.points;
    points_invalid += o.points_invalid;
    candidates += o.candidates;
    pairs += o.pairs;
    encoded += o.encoded;
    encode_fallback += o.encode_fallback;
    sampled += o.sampled;
    sample_mismatch += o.sample_mismatch;
    for (std::size_t i = 0; i < path.size(); ++i) path[i] += o.path[i];
    seconds_total += o.seconds_total;
    seconds_filter += o.seconds_filter;
    seconds_encode += o.seconds_encode;
    seconds_query += o.seconds_query;
    seconds_sample += o.seconds_sample;
  }
  std::uint64_t path_count(QueryPath p) const { return path[static_cast<std::size_t>(p)]; }
  // Tỉ lệ Stage 1 phân định trong số truy vấn rơi vào ô biên (cùng định nghĩa với stage1_resolved_ratio của Pha 5).
  double stage1_ratio() const {
    const std::uint64_t s1 = path_count(QueryPath::Stage1In) + path_count(QueryPath::Stage1Out), s2 = path_count(QueryPath::Stage2);
    return s1 + s2 ? static_cast<double>(s1) / static_cast<double>(s1 + s2) : 0.0;
  }
  // Tỉ lệ truy vấn phải rơi về kiểm tra exact toàn đa giác (ô Fallback, encode lỗi, hoặc vi phạm hộp ô — mong đợi 0).
  double fallback_ratio() const {
    return sampled ? static_cast<double>(path_count(QueryPath::Fallback) + path_count(QueryPath::BoxViolation)) /
                         static_cast<double>(sampled)
                   : 0.0;
  }
  double encode_fallback_ratio() const { return encoded ? static_cast<double>(encode_fallback) / static_cast<double>(encoded) : 0.0; }
  double throughput_mpts() const { return seconds_total > 0 ? static_cast<double>(points) / seconds_total / 1e6 : 0.0; }
};

}  // namespace pip
