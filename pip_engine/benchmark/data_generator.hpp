#pragma once
#include <cstddef>
#include <cstdint>
#include <type_traits>
#include <vector>

#include "pip/core/types.hpp"

namespace pip::gen {

// Đa giác "hình sao" đơn (simple) quanh (cx,cy): n đỉnh theo góc tăng dần, bán kính
// r·(1 + jitter·u), u ∈ [-1,1]. Cần jitter < 1. `n_holes` lỗ cũng hình sao nhỏ, nằm gọn
// bên trong (bán kính ≤ 0.25·r·(1-jitter)) và không giao nhau.
Polygon make_star_polygon(std::size_t n_vertices, std::uint64_t seed, double cx = 0.0, double cy = 0.0,
                          double r = 1.0, double jitter = 0.3, std::size_t n_holes = 0,
                          std::size_t hole_vertices = 16);

// Đa giác "bờ biển fractal" (Pha 5): vòng ngoài có ĐÚNG n_vertices đỉnh. Đa giác hình sao quanh (cx, cy) có bán kính R(θ) là
// chuỗi fractal (dịch chuyển điểm giữa 1 chiều, Hurst 0.75) => luôn là đa giác ĐƠN (xem fractal_ring), cạnh ngắn dần khi thêm
// đỉnh nên chu vi gần như không đổi (khác đa giác sao ngẫu nhiên: cạnh dài xuyên tâm, chu vi ∝ n). roughness = biên độ tương
// đối của R ở cấp thô (0.12 là cỡ bờ biển vừa). n_holes lỗ fractal nhỏ (mỗi lỗ hole_vertices đỉnh) nằm trên vòng bán kính 0.45·r.
Polygon make_fractal_polygon(std::size_t n_vertices, std::uint64_t seed, double cx, double cy, double r, double roughness = 0.12,
                             std::size_t n_holes = 0, std::size_t hole_vertices = 0);

std::vector<Point> make_uniform_points(const BBox& box, std::size_t n, std::uint64_t seed);

// Điểm "khó": bám sát cạnh/đỉnh của đa giác với độ lệch 0, ±10^-k (k = 1..14),
// một phần đặt đúng lên đỉnh. Dùng để thử độ exact.
std::vector<Point> make_boundary_points(const Polygon& poly, std::size_t n, std::uint64_t seed);

// Như make_boundary_points nhưng k ∈ [kmin, kmax] (Pha 5 dùng k ∈ [3, 9], tức 1e-3 … 1e-9 độ như kế hoạch).
// kinds != nullptr: nhận loại của từng điểm (BoundaryPointKind); dãy điểm không đổi.
enum BoundaryPointKind : std::uint8_t { kOnVertex = 0, kOnEdge = 1, kOffset = 2 };  // đúng đỉnh / nội suy trên cạnh / lệch ±10^-k
std::vector<Point> make_boundary_points_k(const Polygon& poly, std::size_t n, std::uint64_t seed, int kmin, int kmax,
                                          std::vector<std::uint8_t>* kinds = nullptr);

// Điểm cụm Gaussian: n_clusters tâm là các ĐỈNH ngẫu nhiên của đa giác (cụm nằm vắt ngang biên), độ lệch chuẩn
// sigma_frac · max(rộng, cao) của hộp bao; 10% điểm là nền đều trong hộp bao.
std::vector<Point> make_cluster_points(const Polygon& poly, std::size_t n, std::uint64_t seed, std::size_t n_clusters = 16,
                                       double sigma_frac = 0.02);

// Ghi thẳng ra hai mảng SoA (lon, lat) đã cấp phát n phần tử — tránh vector<Point> trung gian cho 100M điểm.
void fill_uniform_soa(const BBox& box, std::size_t n, std::uint64_t seed, double* lon, double* lat);
void fill_soa_from_points(const std::vector<Point>& pts, double* lon, double* lat);

// Lưới Fibonacci TOÀN CẦU (Swinbank & Purser 2006; kịch bản «global» của Juhász, SIGSPATIAL '26): điểm i có sin(vĩ độ) =
// 1 − (2i + 1)/n và kinh độ = i · góc vàng (mod 360°), nên mật độ đều theo diện tích trên mặt cầu. Tất định (không seed).
void fill_fibonacci_soa(std::size_t n, double* lon, double* lat);

// Điểm «đô thị» kiểu hỗn hợp Gaussian (kịch bản urban của Juhász): n_clusters tâm bốc đều TRONG đa giác (theo `inside`), mỗi điểm
// = tâm của một cụm chọn đều + nhiễu Gaussian đẳng hướng theo km: độ lệch chuẩn sigma_frac · đường chéo hộp bao (đổi ra độ, kinh độ
// chia cos(vĩ độ)). Không cắt theo đa giác: cụm «rộng» tràn qua biên như bản đồ Fig. 3 của bài.
template <class Inside>
std::vector<Point> make_urban_points(const Polygon& poly, std::size_t n, std::uint64_t seed, Inside&& inside, std::size_t n_clusters = 5,
                                     double sigma_frac = 0.12);
std::vector<Point> make_urban_points_impl(const BBox& box, const std::vector<Point>& centers, std::size_t n, std::uint64_t seed,
                                          double sigma_frac);
std::vector<Point> pick_inside(const BBox& box, std::size_t k, std::uint64_t seed, bool (*inside)(const void*, Point), const void* ctx);

template <class Inside>
std::vector<Point> make_urban_points(const Polygon& poly, std::size_t n, std::uint64_t seed, Inside&& inside, std::size_t n_clusters,
                                     double sigma_frac) {
  const BBox box = poly.bbox();
  using F = std::remove_reference_t<Inside>;
  const auto centers = pick_inside(box, n_clusters, seed, [](const void* c, Point p) { return (*static_cast<const F*>(c))(p); }, &inside);
  return make_urban_points_impl(box, centers, n, seed + 1, sigma_frac);
}

}  // namespace pip::gen
