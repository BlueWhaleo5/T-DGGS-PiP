// Đo lưới thô (§17): contains_batch CÓ / KHÔNG lưới thô, cùng chỉ mục, cùng điểm, biến thể xoay vòng trong mỗi lượt (lấy lượt nhanh nhất).
//
//   coarse_probe [--data ~/pip_data] [--reps 5] [--n 4000000] [--threads 0] [--out coarse_probe.csv] [--stages] [POLY:res ...]
//   --stages: phân rã chi phí trên điểm đều, khúc 256 (ns và chu kỳ / điểm): pass float32, encode_coarse, encode phẳng.
//
// Mỗi (đa giác, res): dựng chỉ mục (bố cục Fast như benchmark chuẩn); điểm đều trong hộp bao và điểm sát biên (make_boundary_points_k, k = 3..9
// như Pha 5). In: kích thước raster, thời gian pha dựng lưới thô, tỉ lệ điểm được lưới thô giải quyết, thông lượng (Mpts/s, một luồng và
// --threads luồng nếu > 0) có / không lưới thô, và số điểm hai chế độ khác nhau (phải = 0). Canary xung nhịp đầu / cuối mỗi cấu hình.
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <string>
#include <vector>

#include "data_generator.hpp"
#include "pip/dggs/tri_state_grid.hpp"
#include "polygon_io.hpp"

using namespace pip;

namespace {

double now_s() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

volatile std::uint64_t g_sink = 0;
double canary_ghz() {
  std::uint64_t x = 0x9E3779B97F4A7C15ULL;
  constexpr std::uint64_t n = 4'000'000;
  double best = 0.0;
  for (int r = 0; r < 3; ++r) {
    const double t0 = now_s();
    for (std::uint64_t i = 0; i < n; ++i) {
      x = x * 6364136223846793005ULL + 1442695040888963407ULL;
      asm volatile("" : "+r"(x));
    }
    best = std::max(best, 4.0 * static_cast<double>(n) / (now_s() - t0) / 1e9);
  }
  g_sink = x;
  return best;
}

BBox bbox_of(const Polygon& p) {
  BBox b{1e300, 1e300, -1e300, -1e300};
  for (const auto& r : p.rings)
    for (const Point& q : r) {
      b.xmin = std::min(b.xmin, q.x);
      b.xmax = std::max(b.xmax, q.x);
      b.ymin = std::min(b.ymin, q.y);
      b.ymax = std::max(b.ymax, q.y);
    }
  return b;
}

struct Soa {
  std::vector<double> lon, lat;
};

Soa to_soa(const std::vector<Point>& pts) {
  Soa s;
  s.lon.resize(pts.size());
  s.lat.resize(pts.size());
  for (std::size_t i = 0; i < pts.size(); ++i) {
    s.lon[i] = pts[i].x;
    s.lat[i] = pts[i].y;
  }
  return s;
}

double resolved_fraction(const TriStateIndex& idx, const Soa& s) {
  const std::size_t n = s.lon.size();
  std::vector<std::uint8_t> r(n);
  std::vector<std::uint32_t> sel(n);
  std::vector<CellId> cells(n);
  const std::size_t u = idx.encoder().encode_coarse(s.lon.data(), s.lat.data(), n, idx.coarse().view(), r.data(), sel.data(), cells.data());
  return 1.0 - static_cast<double>(u) / static_cast<double>(n);
}

}  // namespace

int main(int argc, char** argv) {
  std::string data = std::string(std::getenv("HOME") ? std::getenv("HOME") : ".") + "/pip_data";
  std::string out = "coarse_probe.csv";
  int reps = 5;
  std::size_t n = 4'000'000;
  unsigned threads = 0;
  bool stages = false;
  std::vector<std::pair<std::string, int>> cfg;
  for (int i = 1; i < argc; ++i) {
    const std::string a = argv[i];
    if (a == "--data" && i + 1 < argc) data = argv[++i];
    else if (a == "--reps" && i + 1 < argc) reps = std::atoi(argv[++i]);
    else if (a == "--n" && i + 1 < argc) n = static_cast<std::size_t>(std::atoll(argv[++i]));
    else if (a == "--threads" && i + 1 < argc) threads = static_cast<unsigned>(std::atoi(argv[++i]));
    else if (a == "--out" && i + 1 < argc) out = argv[++i];
    else if (a == "--stages") stages = true;
    else {
      const auto c = a.find(':');
      cfg.emplace_back(a.substr(0, c), std::atoi(a.c_str() + c + 1));
    }
  }
  if (cfg.empty())
    cfg = {{"VNM", 9}, {"NOR", 9}, {"IDN", 8}, {"CHL", 8}, {"USA", 6}, {"RUS", 6}, {"CAN", 8}, {"BRA", 5}, {"BRA", 6}, {"ZAF", 6}, {"ZAF", 7},
           {"LON_URBAN", 9}, {"LON_URBAN", 10}};

  std::ofstream f(out);
  f << "polygon,res,kind,raster_cells,raster_kib,coarse_build_ms,resolved_frac,mpts_flat,mpts_coarse,speedup,mpts_flat_mt,mpts_coarse_mt,diff,canary_ghz\n";
  std::printf("%-10s %3s | %9s %7s %7s | %-8s %7s | %9s %9s %7s | %9s %9s %7s | %4s  GHz\n", "polygon", "res", "raster", "KiB", "build", "points",
              "resolv", "flat", "coarse", "x", "flat MT", "coarse MT", "x", "diff");
  for (const auto& [name, res] : cfg) {
    const Polygon poly = load_polygon_txt(data + "/" + name + ".txt");
    TriStateOptions opt;
    opt.layout = StoreLayout::Fast;
    TriStateIndex idx = TriStateIndex::build(poly, res, opt);
    const BBox box = bbox_of(poly);
    const Soa pts[2] = {to_soa(gen::make_uniform_points(box, n, 1)), to_soa(gen::make_boundary_points_k(poly, n, 2, 3, 9))};
    if (stages) {
      constexpr std::size_t kC = 256;
      const Soa& u = pts[0];
      std::vector<std::int32_t> fa(kC), ib(kC), jb(kC);
      std::vector<std::uint8_t> ok(kC), rs(kC);
      std::vector<std::uint32_t> sel(kC);
      std::vector<CellId> cells(kC);
      double best_f = 1e300, best_e = 1e300, best_p = 1e300;
      std::size_t sink = 0;
      const CoarseView cv = idx.coarse().view();
      for (int rep = 0; rep < reps; ++rep) {
        double t0 = now_s();
        for (std::size_t b = 0; b < n; b += kC) idx.encoder().front_end_coarse(u.lon.data() + b, u.lat.data() + b, std::min(kC, n - b), fa.data(), ib.data(), jb.data(), ok.data());
        best_f = std::min(best_f, now_s() - t0);
        sink += static_cast<std::size_t>(fa[0]);
        t0 = now_s();
        for (std::size_t b = 0; b < n; b += kC) sink += idx.encoder().encode_coarse(u.lon.data() + b, u.lat.data() + b, std::min(kC, n - b), cv, rs.data(), sel.data(), cells.data());
        best_e = std::min(best_e, now_s() - t0);
        t0 = now_s();
        for (std::size_t b = 0; b < n; b += kC) idx.encoder().encode(u.lon.data() + b, u.lat.data() + b, std::min(kC, n - b), cells.data());
        best_p = std::min(best_p, now_s() - t0);
      }
      g_sink = sink;
      const double ghz_now = canary_ghz();
      const double nn = static_cast<double>(n);
      std::printf("%-10s %3d | pass float32 %6.2f ns (%5.1f ck) | encode_coarse %6.2f ns (%5.1f ck) | encode phẳng %6.2f ns (%5.1f ck) | %.2f GHz | giải quyết %.1f%%\n", name.c_str(), res,
                  best_f / nn * 1e9, best_f / nn * ghz_now * 1e9, best_e / nn * 1e9, best_e / nn * ghz_now * 1e9, best_p / nn * 1e9, best_p / nn * ghz_now * 1e9, ghz_now,
                  100.0 * resolved_fraction(idx, u));
      continue;
    }
    const char* kind[2] = {"uniform", "boundary"};
    const double c0 = canary_ghz();
    double best[2][2], best_mt[2][2];  // [kind][0 = phẳng, 1 = lưới thô]
    for (auto& r : best) r[0] = r[1] = 1e300;
    for (auto& r : best_mt) r[0] = r[1] = 1e300;
    std::vector<std::uint8_t> o[2] = {std::vector<std::uint8_t>(n), std::vector<std::uint8_t>(n)};
    std::size_t diff[2] = {0, 0};
    for (int rep = 0; rep < reps; ++rep)
      for (int k = 0; k < 2; ++k)
        for (int m = 0; m < 2; ++m) {
          const int mode = (rep + m) & 1;  // xoay vòng thứ tự phẳng / thô giữa các lượt
          idx.set_coarse(mode == 1);
          double t0 = now_s();
          idx.contains_batch(pts[k].lon.data(), pts[k].lat.data(), n, o[mode].data());
          best[k][mode] = std::min(best[k][mode], now_s() - t0);
          if (threads > 0) {
            t0 = now_s();
            idx.contains_batch_mt(pts[k].lon.data(), pts[k].lat.data(), n, o[mode].data(), threads);
            best_mt[k][mode] = std::min(best_mt[k][mode], now_s() - t0);
          }
          if (m == 1) {
            diff[k] = 0;
            for (std::size_t i = 0; i < n; ++i) diff[k] += o[0][i] != o[1][i];
          }
        }
    idx.set_coarse(true);
    const double ghz = 0.5 * (c0 + canary_ghz());
    for (int k = 0; k < 2; ++k) {
      const double rf = resolved_fraction(idx, pts[k]);
      const double flat = static_cast<double>(n) / best[k][0] / 1e6, crs = static_cast<double>(n) / best[k][1] / 1e6;
      const double flat_mt = threads ? static_cast<double>(n) / best_mt[k][0] / 1e6 : 0.0, crs_mt = threads ? static_cast<double>(n) / best_mt[k][1] / 1e6 : 0.0;
      std::printf("%-10s %3d | %9zu %7.0f %6.1fms | %-8s %6.1f%% | %9.2f %9.2f %6.2fx | %9.1f %9.1f %6.2fx | %4zu  %.2f\n", name.c_str(), res,
                  idx.coarse().stats().cells, static_cast<double>(idx.coarse().bytes()) / 1024.0, idx.stats().phase.coarse * 1e3, kind[k], 100.0 * rf,
                  flat, crs, crs / flat, flat_mt, crs_mt, threads ? crs_mt / flat_mt : 0.0, diff[k], ghz);
      std::fflush(stdout);
      f << name << ',' << res << ',' << kind[k] << ',' << idx.coarse().stats().cells << ',' << static_cast<double>(idx.coarse().bytes()) / 1024.0 << ','
        << idx.stats().phase.coarse * 1e3 << ',' << rf << ',' << flat << ',' << crs << ',' << crs / flat << ',' << flat_mt << ',' << crs_mt << ',' << diff[k]
        << ',' << ghz << '\n';
    }
  }
  return 0;
}
