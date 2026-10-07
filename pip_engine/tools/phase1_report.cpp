// Báo cáo Pha 1: dựng Tri-State trên một đa giác thật, đo độ phình của breakpoints / danh sách cạnh,
// tỉ lệ Stage 1, độ đúng so với ground truth và sai số của baseline Juhász.
//   phase1_report <polygon.txt> <res> [n_points=1000000] [seed=1]
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

#include <h3api.h>

#include "data_generator.hpp"
#include "pip/engine/juhasz_baseline.hpp"
#include "polygon_io.hpp"

using namespace pip;

namespace {
struct Dist {
  double mean = 0, p50 = 0, p95 = 0, p99 = 0, max = 0;
};
Dist dist_of(std::vector<double> v) {
  Dist d;
  if (v.empty()) return d;
  std::sort(v.begin(), v.end());
  double s = 0;
  for (double x : v) s += x;
  d.mean = s / static_cast<double>(v.size());
  auto q = [&](double f) { return v[std::min(v.size() - 1, static_cast<std::size_t>(f * static_cast<double>(v.size())))]; };
  d.p50 = q(0.50);
  d.p95 = q(0.95);
  d.p99 = q(0.99);
  d.max = v.back();
  return d;
}
void print_dist(const char* name, const Dist& d) {
  std::printf("  %-26s mean=%9.2f p50=%8.0f p95=%8.0f p99=%8.0f max=%9.0f\n", name, d.mean, d.p50, d.p95, d.p99, d.max);
}
std::size_t ceil8(std::size_t k) { return (k + 7) / 8 * 8; }

struct Eval {
  std::size_t n = 0, inside = 0, tp = 0, fp = 0, fn = 0;
  std::size_t paths[7] = {};
  double seconds = 0;
};
}  // namespace

int main(int argc, char** argv) {
  if (argc < 3) {
    std::fprintf(stderr, "usage: phase1_report <polygon.txt> <res> [n_points] [seed]\n");
    return 2;
  }
  const Polygon poly = load_polygon_txt(argv[1]);
  const int res = std::atoi(argv[2]);
  const std::size_t n_points = argc > 3 ? static_cast<std::size_t>(std::atoll(argv[3])) : 1000000;
  const std::uint64_t seed = argc > 4 ? static_cast<std::uint64_t>(std::atoll(argv[4])) : 1;

  std::printf("== %s | res=%d | vertices=%zu rings=%zu ==\n", argv[1], res, poly.num_vertices(), poly.rings.size());
  TriStateOptions topt;
  topt.retain_reference = true;  // báo cáo phân phối cần bản AoS gốc của từng ô biên
  const TriStateIndex idx = TriStateIndex::build(poly, res, topt);
  const BuildStats& st = idx.stats();
  std::printf("Build: %.2fs, delta=%.2e deg | Cin=%zu Cbound=%zu Fallback=%zu\n", st.build_seconds, st.delta_deg,
              st.n_interior, st.n_boundary, st.n_fallback);

  // ---- Độ phình của breakpoints / danh sách cạnh --------------------------------------------
  std::vector<double> k_edges, bp_raw, bp;
  std::size_t tot_edges = 0, tot_bp = 0, tot_raw = 0, soa_edge_bytes = 0, tot_bc_over8 = 0, tot_bc_over64 = 0;
  for (const BoundaryCell& bc : idx.boundary_cells()) {
    const std::size_t k = bc.set.edges.size(), b = bc.set.breakpoints.size();
    k_edges.push_back(static_cast<double>(k));
    bp_raw.push_back(static_cast<double>(bc.set.raw_breakpoints));
    bp.push_back(static_cast<double>(b));
    tot_edges += k;
    tot_bp += b;
    tot_raw += bc.set.raw_breakpoints;
    soa_edge_bytes += ceil8(k) * 5 * sizeof(double);
    tot_bc_over8 += b > 8;
    tot_bc_over64 += b > 64;
  }
  std::printf("\nPhân phối theo ô biên (n=%zu):\n", idx.boundary_cells().size());
  print_dist("cạnh trong danh sách K", dist_of(k_edges));
  print_dist("breakpoints thô", dist_of(bp_raw));
  print_dist("breakpoints sau triệt tiêu", dist_of(bp));
  const double nb = static_cast<double>(std::max<std::size_t>(idx.boundary_cells().size(), 1));
  std::printf("  ô có breakpoints > 8: %.2f%% | > 64: %.2f%%\n", 100.0 * tot_bc_over8 / nb, 100.0 * tot_bc_over64 / nb);
  std::printf("  triệt tiêu cặp giảm breakpoints: %zu -> %zu (%.1f%%)\n", tot_raw, tot_bp,
              tot_raw ? 100.0 * (1.0 - static_cast<double>(tot_bp) / static_cast<double>(tot_raw)) : 0.0);

  const double poly_bytes = static_cast<double>(poly.num_vertices()) * sizeof(Point);
  const double bp_bytes = static_cast<double>(tot_bp) * 8.0;
  const double mask_bytes = nb * 16.0;
  const double hash_bytes = static_cast<double>(idx.memory_report().blocks);
  std::printf("\nBộ nhớ (ước tính, SoA pad-8 + 40B/cạnh):\n");
  std::printf("  đa giác gốc            : %10.2f MB\n", poly_bytes / 1e6);
  std::printf("  cạnh ô biên (SoA pad)  : %10.2f MB  (tổng K=%zu, nhân bản %.2fx so với số cạnh gốc)\n",
              static_cast<double>(soa_edge_bytes) / 1e6, tot_edges,
              static_cast<double>(tot_edges) / static_cast<double>(std::max<std::size_t>(poly.num_vertices(), 1)));
  std::printf("  breakpoints            : %10.2f MB\n", bp_bytes / 1e6);
  std::printf("  mặt nạ Stage 1         : %10.2f MB\n", mask_bytes / 1e6);
  std::printf("  bảng băm ô             : %10.2f MB\n", hash_bytes / 1e6);
  std::printf("  breakpoints / (cạnh SoA + breakpoints) = %.1f%%\n",
              100.0 * bp_bytes / std::max(1.0, bp_bytes + static_cast<double>(soa_edge_bytes)));

  // ---- Độ đúng + Stage 1 ----------------------------------------------------------------------
  const JuhaszBaseline juhasz(idx, res);
  std::printf("\nJuhász: %zu ô trong tập (%.2f MB)\n", juhasz.num_cells(), static_cast<double>(juhasz.bytes()) / 1e6);

  auto run = [&](const char* label, const std::vector<Point>& pts) {
    Eval tri, juh;
    const std::size_t np = pts.size();
    std::vector<double> lon(np), lat(np);
    for (std::size_t i = 0; i < np; ++i) {
      lon[i] = pts[i].x;
      lat[i] = pts[i].y;
    }
    auto best = [](int reps, auto&& f) {
      double b = 1e300;
      for (int r = 0; r < reps; ++r) {
        const auto t0 = std::chrono::steady_clock::now();
        f();
        b = std::min(b, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
      }
      return b;
    };
    std::vector<unsigned char> tri_out(np), tri_out_lib(np), juh_out(np), juh_out_lib(np);
    std::vector<QueryPath> paths(np);
    EncodeStats est;

    // Thời gian đầu-cuối theo lô, hai encoder (kết quả phải giống hệt nhau).
    const double t_tri_lib = best(2, [&] { idx.contains_batch(lon.data(), lat.data(), np, tri_out_lib.data(), nullptr, false); });
    const double t_tri_vec = best(2, [&] { idx.contains_batch(lon.data(), lat.data(), np, tri_out.data(), nullptr, true); });
    const double t_juh_lib = best(2, [&] { juhasz.contains_batch(lon.data(), lat.data(), np, juh_out_lib.data(), false); });
    const double t_juh_vec = best(2, [&] { juhasz.contains_batch(lon.data(), lat.data(), np, juh_out.data(), true); });
    // Một lượt không tính giờ để lấy đường đi + thống kê fallback của encoder.
    idx.contains_batch(lon.data(), lat.data(), np, tri_out.data(), paths.data(), true, &est);
    tri.seconds = t_tri_vec;
    juh.seconds = t_juh_vec;

    int shown = 0;
    for (std::size_t i = 0; i < np && shown < 5; ++i) {
      if (paths[i] != QueryPath::BoxViolation) continue;
      LatLng ll{pts[i].y * 3.14159265358979323846 / 180.0, pts[i].x * 3.14159265358979323846 / 180.0};
      H3Index c = 0;
      latLngToCell(&ll, res, &c);
      BBox B{};
      idx.boundary_box(c, B);
      const double dx = std::max({B.xmin - pts[i].x, pts[i].x - B.xmax, 0.0});
      const double dy = std::max({B.ymin - pts[i].y, pts[i].y - B.ymax, 0.0});
      std::printf("  [BoxViolation] p=(%.9f, %.9f) cell=%llx box w=%.3e h=%.3e | ngoài hộp dx=%.3e dy=%.3e (delta=%.3e)\n",
                  pts[i].x, pts[i].y, static_cast<unsigned long long>(c), B.xmax - B.xmin, B.ymax - B.ymin, dx, dy,
                  st.delta_deg);
      ++shown;
    }
    std::size_t enc_diff = 0;
    for (std::size_t i = 0; i < np; ++i) {
      enc_diff += (tri_out[i] != tri_out_lib[i]) + (juh_out[i] != juh_out_lib[i]);
      const bool truth = idx.exact().contains(pts[i]);
      tri.inside += truth;
      tri.fp += (tri_out[i] && !truth);
      tri.fn += (!tri_out[i] && truth);
      juh.fp += (juh_out[i] && !truth);
      juh.fn += (!juh_out[i] && truth);
      ++tri.paths[static_cast<int>(paths[i])];
    }
    const double n = static_cast<double>(np);
    const double neg = n - static_cast<double>(tri.inside), pos = static_cast<double>(tri.inside);
    std::printf("\n[%s] n=%zu, inside=%zu\n", label, np, tri.inside);
    std::printf("  Tri-State: FP=%zu FN=%zu (FPR=%.3e FNR=%.3e)\n", tri.fp, tri.fn, neg > 0 ? tri.fp / neg : 0.0,
                pos > 0 ? tri.fn / pos : 0.0);
    std::printf("  Juhász   : FP=%zu FN=%zu (FPR=%.3e FNR=%.3e)\n", juh.fp, juh.fn, neg > 0 ? juh.fp / neg : 0.0,
                pos > 0 ? juh.fn / pos : 0.0);
    std::printf("  Thông lượng đầu-cuối (Mpts/s)   libh3-encoder   vec-encoder   tăng tốc\n");
    std::printf("    Tri-State                      %12.2f %13.2f %9.2fx\n", n / t_tri_lib / 1e6, n / t_tri_vec / 1e6,
                t_tri_lib / t_tri_vec);
    std::printf("    Juhász                         %12.2f %13.2f %9.2fx\n", n / t_juh_lib / 1e6, n / t_juh_vec / 1e6,
                t_juh_lib / t_juh_vec);
    std::printf("  Encoder vector hóa: fallback %.2e (%llu/%llu điểm) | kết quả lệch giữa hai encoder: %zu\n",
                est.fallback_rate(), (unsigned long long)est.fb_total, (unsigned long long)est.n, enc_diff);
    const auto& P = tri.paths;
    const double in_bound = static_cast<double>(P[2] + P[3] + P[4]);
    std::printf("  đường đi: Miss=%zu Interior=%zu Stage1In=%zu Stage1Out=%zu Stage2=%zu Fallback=%zu BoxViolation=%zu\n",
                P[0], P[1], P[2], P[3], P[4], P[5], P[6]);
    if (in_bound > 0)
      std::printf("  Stage 1 phân định %.1f%% điểm rơi vào ô biên\n", 100.0 * static_cast<double>(P[2] + P[3]) / in_bound);
    return tri.fp + tri.fn + P[6] + enc_diff;
  };

  const BBox box = poly.bbox();
  const auto uniform = gen::make_uniform_points(box, n_points, seed);
  auto hard = gen::make_boundary_points(poly, std::max<std::size_t>(n_points / 2, 1), seed + 1);
  // Đầu vào hợp lệ phải có |lon| ≤ 180, |lat| ≤ 90 (điểm lệch ra ngoài miền sẽ bị H3 cuộn sang phía bên kia).
  hard.erase(std::remove_if(hard.begin(), hard.end(),
                            [](const Point& p) { return std::fabs(p.x) > 180.0 || std::fabs(p.y) > 90.0; }),
             hard.end());
  const std::size_t bad = run("điểm đều trong MBR", uniform) + run("điểm bám biên (lệch 0..1e-14)", hard);
  std::printf("\n%s\n", bad == 0 ? "KẾT QUẢ: Tri-State exact (0 FP, 0 FN, 0 BoxViolation)" : "KẾT QUẢ: CÓ SAI LỆCH - xem ở trên");
  return bad == 0 ? 0 : 1;
}
