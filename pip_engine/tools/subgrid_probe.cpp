// Đo A/B lưới con của ô biên nhiều cạnh (FastBoundaryStore::Options::subgrid, §12.2) trong CÙNG một tiến trình, trên đúng cấu hình
// của E3 (đa giác tổng hợp F1K/F10K/F100K × res 10/12) và E7 (7 quốc gia Natural Earth ở res của E7), khối lượng «bám biên» (E3/E7)
// và «đều».
//
//   subgrid_probe [--n 1000000] [--data ~/pip_data] [--out DIR] [--reps 9] [--only NAME]
//
// Mỗi cấu hình dựng chỉ mục MỘT lần (giữ bản tham chiếu); mỗi lượt đổi lần lượt qua các biến thể bằng reflatten (thứ tự xoay vòng giữa
// các lượt), làm nóng rồi đo cả hai khối lượng; lấy lần nhanh nhất của --reps lượt. Juhász (không đổi theo biến thể) đo mỗi lượt làm
// mốc. Ghi <DIR>/results.csv và <DIR>/env.txt; mọi biến thể được so với ground truth (AcceleratedPip) trên toàn bộ điểm.
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <string>
#include <thread>
#include <vector>

#include "data_generator.hpp"
#include "pip/core/accelerated_pip.hpp"
#include "pip/dggs/tri_state_grid.hpp"
#include "pip/engine/juhasz_baseline.hpp"
#include "pip/index/stage2_kernel.hpp"
#include "polygon_io.hpp"

using namespace pip;

namespace {

double now_s() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

volatile std::uint64_t g_sink = 0;
double canary_ghz() {  // như phase5_bench: chuỗi imul + add 4 chu kỳ/vòng, lần nhanh nhất của 3 lượt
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

struct Workload {
  std::string name;
  std::vector<double> lon, lat;
  std::vector<std::uint8_t> truth;
  std::size_t size() const { return lon.size(); }
};

Workload make_workload(const std::string& kind, const Polygon& poly, std::size_t n, std::uint64_t seed, const AcceleratedPip& exact) {
  Workload w;
  w.name = kind;
  w.lon.resize(n);
  w.lat.resize(n);
  if (kind == "uniform") {
    gen::fill_uniform_soa(poly.bbox(), n, seed, w.lon.data(), w.lat.data());
  } else {  // E3/E7: 10% đúng đỉnh, 10% nội suy trên cạnh, 80% lệch 1e-3…1e-9 độ
    gen::fill_soa_from_points(gen::make_boundary_points_k(poly, n, seed, 3, 9), w.lon.data(), w.lat.data());
  }
  w.truth.resize(n);
  const unsigned nt = std::max(1U, std::thread::hardware_concurrency());
  const std::size_t chunk = (n + nt - 1) / nt;
  std::vector<std::thread> th;
  for (unsigned i = 0; i < nt; ++i)
    th.emplace_back([&, i] {
      for (std::size_t j = i * chunk; j < std::min(n, (i + 1) * chunk); ++j) w.truth[j] = exact.contains({w.lon[j], w.lat[j]}) ? 1 : 0;
    });
  for (auto& x : th) x.join();
  return w;
}

struct Variant {
  std::string name;
  int g;
  std::uint32_t min_edges;
};
// off_aa = bản sao của off (đối chứng A/A): chênh lệch off_aa ÷ off là dải nhiễu đo của chính phiên này. E = 2 / 4 (mọi ô > 2 / > 4
// cạnh có lưới con) thêm ở §20 cho dữ liệu thật res thô (USA/RUS res 6: phần lớn ô biên nhiều cạnh có 3–15 khe, dưới mọi E của §12.2).
const std::vector<Variant> kVariants = {{"off", 0, 0},       {"off_aa", 0, 0},   {"g4_e2", 4, 2},   {"g2_e2", 2, 2},   {"g4_e4", 4, 4},
                                         {"g4_e8", 4, 8},     {"g4_e16", 4, 16}, {"g4_e32", 4, 32}, {"g4_e64", 4, 64}};

struct Cell {  // kết quả của một (biến thể, khối lượng)
  double best = 1e300;
  std::size_t mismatch = 0, fp = 0, fn = 0;
};

struct Config {
  std::string name;
  Polygon poly;
  int res;
  std::uint64_t seed_boundary, seed_uniform;
};

std::string cpu_model() {
  std::ifstream f("/proc/cpuinfo");
  std::string line;
  while (std::getline(f, line))
    if (line.rfind("model name", 0) == 0) return line.substr(line.find(':') + 2);
  return "?";
}

void run_config(std::ofstream& csv, const Config& c, std::size_t n, int reps) {
  const std::size_t nv = c.poly.num_vertices();
  std::printf("-- %s (%zu đỉnh), res %d\n", c.name.c_str(), nv, c.res);
  std::fflush(stdout);
  TriStateOptions opt;
  opt.layout = StoreLayout::Fast;
  opt.retain_reference = true;
  TriStateIndex idx = TriStateIndex::build(c.poly, c.res, opt);
  const JuhaszBaseline juh(idx, c.res);
  const AcceleratedPip exact(c.poly);
  std::vector<Workload> ws;
  ws.push_back(make_workload("boundary", c.poly, n, c.seed_boundary, exact));
  ws.push_back(make_workload("uniform", c.poly, n, c.seed_uniform, exact));

  const std::size_t nvar = kVariants.size();
  std::vector<std::vector<Cell>> res(nvar + 1, std::vector<Cell>(ws.size()));  // hàng cuối = Juhász
  struct Mem {
    std::size_t index = 0, edges = 0, cells = 0, sub_cells = 0, sub_slots = 0, ext_slots = 0;
    double reflatten_s = 0.0;
  };
  std::vector<Mem> mem(nvar);
  std::vector<std::uint8_t> out(n);
  auto apply = [&](std::size_t v) {
    FastBoundaryStore::Options fo;
    fo.subgrid = kVariants[v].g;
    fo.subgrid_min_edges = kVariants[v].min_edges;
    const double t0 = now_s();
    idx.reflatten(fo);
    const double dt = now_s() - t0;
    const auto m = idx.fast_store().memory();
    mem[v] = {idx.memory_report().total(), m.edges, m.cells, m.sub_cells, m.sub_slots, m.ext_slots, dt};
  };
  const double ghz0 = canary_ghz();
  for (int r = 0; r < reps; ++r) {
    for (std::size_t q = 0; q < nvar; ++q) {
      const std::size_t v = (q + static_cast<std::size_t>(r)) % nvar;  // xoay vòng thứ tự biến thể giữa các lượt
      apply(v);
      for (std::size_t wi = 0; wi < ws.size(); ++wi) {
        const Workload& w = ws[wi];
        idx.contains_batch(w.lon.data(), w.lat.data(), std::min<std::size_t>(n, 100000), out.data());  // làm nóng (trang mới cấp phát)
        const double t0 = now_s();
        idx.contains_batch(w.lon.data(), w.lat.data(), n, out.data());
        res[v][wi].best = std::min(res[v][wi].best, now_s() - t0);
        if (r == 0) {
          for (std::size_t i = 0; i < n; ++i) {
            res[v][wi].fp += out[i] && !w.truth[i];
            res[v][wi].fn += !out[i] && w.truth[i];
          }
          res[v][wi].mismatch = res[v][wi].fp + res[v][wi].fn;
          if (res[v][wi].mismatch != 0)
            std::fprintf(stderr, "LỖI: %s res %d %s %s: %zu điểm khác ground truth\n", c.name.c_str(), c.res, w.name.c_str(),
                         kVariants[v].name.c_str(), res[v][wi].mismatch);
        }
      }
    }
    for (std::size_t wi = 0; wi < ws.size(); ++wi) {  // Juhász: mốc, cùng lượt
      const Workload& w = ws[wi];
      const double t0 = now_s();
      juh.contains_batch(w.lon.data(), w.lat.data(), n, out.data());
      res[nvar][wi].best = std::min(res[nvar][wi].best, now_s() - t0);
      if (r == 0)
        for (std::size_t i = 0; i < n; ++i) {
          res[nvar][wi].fp += out[i] && !w.truth[i];
          res[nvar][wi].fn += !out[i] && w.truth[i];
        }
    }
  }
  const double ghz = 0.5 * (ghz0 + canary_ghz());
  for (std::size_t v = 0; v <= nvar; ++v)
    for (std::size_t wi = 0; wi < ws.size(); ++wi) {
      const Cell& x = res[v][wi];
      const bool j = v == nvar;
      const Mem mm = j ? Mem{juh.bytes()} : mem[v];
      char buf[640];
      std::snprintf(buf, sizeof buf, "%s,%zu,%d,%s,%s,%d,%u,%zu,%.4f,%.2f,%zu,%zu,%zu,%zu,%zu,%zu,%zu,%zu,%zu,%.3f,%.3f\n", c.name.c_str(), nv,
                    c.res, ws[wi].name.c_str(), j ? "juhasz" : kVariants[v].name.c_str(), j ? -1 : kVariants[v].g,
                    j ? 0U : kVariants[v].min_edges, n, static_cast<double>(n) / x.best / 1e6, x.best / static_cast<double>(n) * 1e9,
                    x.fp + x.fn, x.fp, x.fn, mm.index, mm.edges, mm.cells, mm.sub_cells, mm.sub_slots, mm.ext_slots, mm.reflatten_s, ghz);
      csv << buf;
      std::printf("  %-6s res %2d %-8s %-7s %7.2f Mpts/s %8.1f ns  sai %zu  chỉ mục %.2f MB  ô có lưới con %zu/%zu\n", c.name.c_str(), c.res,
                  ws[wi].name.c_str(), j ? "juhasz" : kVariants[v].name.c_str(), static_cast<double>(n) / x.best / 1e6,
                  x.best / static_cast<double>(n) * 1e9, x.fp + x.fn, static_cast<double>(mm.index) / 1e6, mm.sub_cells, mm.cells);
    }
  csv.flush();
  std::fflush(stdout);
}

}  // namespace

int main(int argc, char** argv) {
  std::size_t n = 1'000'000;
  int reps = 9;
  std::string data = std::string(std::getenv("HOME") ? std::getenv("HOME") : ".") + "/pip_data", out_dir = ".", only;
  for (int i = 1; i < argc; ++i) {
    const std::string a = argv[i];
    if (a == "--n" && i + 1 < argc) n = std::stoull(argv[++i]);
    else if (a == "--data" && i + 1 < argc) data = argv[++i];
    else if (a == "--out" && i + 1 < argc) out_dir = argv[++i];
    else if (a == "--reps" && i + 1 < argc) reps = std::stoi(argv[++i]);
    else if (a == "--only" && i + 1 < argc) only = argv[++i];
  }
  std::ofstream csv(out_dir + "/results.csv");
  csv << "dataset,n_vertices,res,workload,variant,g,min_edges,n_points,throughput_mpts,ns_per_point,mismatch,fp,fn,index_bytes,"
         "fast_edge_bytes,boundary_cells,sub_cells,sub_slots,ext_slots,reflatten_s,canary_ghz\n";
  std::ofstream env(out_dir + "/env.txt");
  const double ghz_start = canary_ghz();
  env << "cpu: " << cpu_model() << "\nkernel Stage 2: " << s2::name(s2::resolve(s2::SimdLevel::Auto))
      << "\nđường chính xác (ExactFallback): " << s2::name(s2::exact_fallback()) << "\ncompiler: "
#if defined(__clang__)
      << "clang " << __clang_major__ << "." << __clang_minor__
#else
      << "g++ " << __GNUC__ << "." << __GNUC_MINOR__ << "." << __GNUC_PATCHLEVEL__
#endif
      << "\nn_points: " << n << ", reps: " << reps << " (lần nhanh nhất; biến thể xoay vòng thứ tự giữa các lượt)\ncanary đầu: " << ghz_start
      << " GHz\n";
  std::printf("canary %.2f GHz, kernel Stage 2 %s\n", ghz_start, s2::name(s2::resolve(s2::SimdLevel::Auto)));

  std::vector<Config> cfgs;
  for (std::size_t v : {1000u, 10000u, 100000u}) {  // E3: make_synth của phase5_bench, boundary seed 3, uniform seed 1 (E1)
    const std::string name = "F" + std::to_string(v / 1000) + "K";
    const Polygon poly = gen::make_fractal_polygon(v, 1000 + v, 105.85, 21.03, 0.05, 0.12, 2, std::max<std::size_t>(16, v / 50));
    for (int res : {10, 12}) cfgs.push_back({name, poly, res, 3, 1});
  }
  const std::pair<const char*, int> reals[] = {{"VNM", 9}, {"NOR", 9}, {"IDN", 8}, {"CHL", 8}, {"USA", 6}, {"RUS", 6}, {"CAN", 8}};  // E7, seed 7
  for (const auto& [code, res] : reals) cfgs.push_back({code, load_polygon_txt(data + "/" + code + ".txt"), res, 7, 7});
  for (const Config& c : cfgs)
    if (only.empty() || only == c.name) run_config(csv, c, n, reps);
  const double ghz_end = canary_ghz();
  env << "canary cuối: " << ghz_end << " GHz\n";
  std::printf("canary cuối %.2f GHz\n", ghz_end);
  return 0;
}
