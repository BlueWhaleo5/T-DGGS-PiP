// Phân rã thời gian dựng TriStateIndex theo pha (§16, tối ưu on-the-fly): đa giác Bảng 4 (London, Brazil, Nam Phi) + 7 quốc gia Bảng 1.
//
//   build_probe [--data ~/pip_data] [--reps 3] [--out build_probe.csv] [--legacy-delta] [--flood-cells] [--no-coarse] [--threads N] [POLY:res ...]
//
// Mỗi cấu hình dựng `reps` lần (bố cục Fast như benchmark chuẩn), lấy lần có build_seconds nhỏ nhất và in thời gian các pha
// (BuildStats::phase) cùng số đếm: mẫu raster, hộp ô (cellToBoundary), ô biên, ô Cin. Canary xung nhịp ghi đầu và cuối mỗi cấu hình.
// --legacy-delta: hộp ô theo cách của §1–§18 (hộp các đỉnh nới đều δ = estimate_delta_deg(res), tính trước, không tính vào thời gian dựng)
// thay cho hộp cung chính xác (§19).
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <string>
#include <vector>

#include "pip/dggs/delta_bound.hpp"
#include "pip/dggs/tri_state_grid.hpp"
#include "polygon_io.hpp"

using namespace pip;

namespace {

double now_s() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

volatile std::uint64_t g_sink = 0;
double canary_ghz() {  // như juhasz_bench / phase5_bench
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

std::size_t count_vertices(const Polygon& p) {
  std::size_t n = 0;
  for (const auto& r : p.rings) n += r.size();
  return n;
}

}  // namespace

int main(int argc, char** argv) {
  std::string data = std::string(std::getenv("HOME") ? std::getenv("HOME") : ".") + "/pip_data";
  std::string out = "build_probe.csv";
  int reps = 3;
  bool legacy_delta = false, flood_cells = false, no_coarse = false;
  unsigned threads = 1;
  std::vector<std::pair<std::string, int>> cfg;
  for (int i = 1; i < argc; ++i) {
    const std::string a = argv[i];
    if (a == "--data" && i + 1 < argc) data = argv[++i];
    else if (a == "--reps" && i + 1 < argc) reps = std::atoi(argv[++i]);
    else if (a == "--out" && i + 1 < argc) out = argv[++i];
    else if (a == "--flood-cells") flood_cells = true;  // loang vùng Cin từng ô như §1–§15 (mặc định: theo khối, §16.5)
    else if (a == "--no-coarse") no_coarse = true;  // không dựng lưới thô (§17)
    else if (a == "--threads" && i + 1 < argc) threads = static_cast<unsigned>(std::atoi(argv[++i]));  // luồng dựng (§18; 0 = tất cả)
    else if (a == "--legacy-delta") legacy_delta = true;  // hộp ô = hộp đỉnh + δ đều như §1–§18 (mặc định: hộp cung chính xác, §19)
    else {
      const auto c = a.find(':');
      cfg.emplace_back(a.substr(0, c), std::atoi(a.c_str() + c + 1));
    }
  }
  if (cfg.empty())
    cfg = {{"LON_URBAN", 9}, {"LON_URBAN", 10}, {"BRA", 5}, {"BRA", 6}, {"ZAF", 6}, {"ZAF", 7}, {"VNM", 9},
           {"NOR", 9},       {"IDN", 8},        {"CHL", 8}, {"USA", 6}, {"RUS", 6}, {"CAN", 8}};

  std::ofstream f(out);
  f << "polygon,n_vertices,res,build_s,init_s,raster_s,bcells_s,flood_s,blocks_s,flatten_s,coarse_s,n_raster_samples,n_cell_infos,"
       "n_boundary,n_interior,n_fallback,canary_ghz\n";
  std::printf("%-10s %3s %8s | %7s %7s %7s %7s %7s %7s %7s | %9s %8s %8s %9s  GHz\n", "polygon", "res", "build", "init", "raster", "bcells",
              "flood", "blocks", "flat", "coarse", "samples", "infos", "bound", "interior");
  TriStateOptions opt;
  opt.layout = StoreLayout::Succinct;  // bố cục đường chính (§21)
  opt.coarse = !no_coarse;
  opt.build_threads = threads;
  opt.flood = flood_cells ? FloodMode::Cells : FloodMode::Blocks;
  for (const auto& [name, res] : cfg) {
    const Polygon poly = load_polygon_txt(data + "/" + name + ".txt");
    opt.delta_deg = legacy_delta ? estimate_delta_deg(res) : -1.0;
    const double c0 = canary_ghz();
    BuildStats best;
    best.build_seconds = 1e300;
    for (int r = 0; r < reps; ++r) {
      const TriStateIndex idx = TriStateIndex::build(poly, res, opt);
      if (idx.stats().build_seconds < best.build_seconds) best = idx.stats();
    }
    const double ghz = 0.5 * (c0 + canary_ghz());
    const auto& p = best.phase;
    std::printf("%-10s %3d %7.0fms | %7.1f %7.1f %7.1f %7.1f %7.1f %7.1f %7.1f | %9zu %8zu %8zu %9zu  %.2f\n", name.c_str(), res,
                best.build_seconds * 1e3, p.init * 1e3, p.raster * 1e3, p.bcells * 1e3, p.flood * 1e3, p.blocks * 1e3, p.flatten * 1e3,
                p.coarse * 1e3, best.n_raster_samples, best.n_cell_infos, best.n_boundary, best.n_interior, ghz);
    std::fflush(stdout);
    f << name << ',' << count_vertices(poly) << ',' << res << ',' << best.build_seconds << ',' << p.init << ',' << p.raster << ',' << p.bcells
      << ',' << p.flood << ',' << p.blocks << ',' << p.flatten << ',' << p.coarse << ',' << best.n_raster_samples << ',' << best.n_cell_infos << ','
      << best.n_boundary << ',' << best.n_interior << ',' << best.n_fallback << ',' << ghz << '\n';
  }
  return 0;
}
