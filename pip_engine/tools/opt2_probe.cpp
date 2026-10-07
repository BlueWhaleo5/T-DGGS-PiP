// Đo A/B hướng 2 (§12.4) trong CÙNG một tiến trình và trên CÙNG một chỉ mục: đường của tầng C (Options::head, hướng 2a) và kernel
// quét lai của tầng D (s2::ScanKernel::Hybrid, hướng 2b), đổi tại chỗ bằng set_head_path / set_scan_kernel nên bố cục bộ nhớ
// giữ nguyên giữa các biến thể. Cấu hình = E3 (F1K/F10K/F100K × res 10/12) và E7 (7 quốc gia Natural Earth ở res của E7); khối
// lượng «bám biên» (E3/E7: 10% đúng đỉnh, 10% trên cạnh, 80% lệch 1e-3…1e-9 độ), riêng phần điểm lệch của nó (giống dữ liệu thật), và
// «đều».
//
//   opt2_probe [--n 1000000] [--data ~/pip_data] [--out DIR] [--reps 9] [--only NAME] [--no-pmu]
//
// Biến thể: base (đúng engine của §12.3: query_head là lời gọi hàm thật, kernel Skip), base_aa (bản sao của base: đối chứng A/A, cho dải
// nhiễu của phiên), inline (query_head để trình biên dịch tự quyết), lean (2a), hybrid (2b), both (2a + 2b); Juhász đo mỗi lượt làm mốc. Mỗi lượt đổi lần lượt qua các biến thể (thứ tự xoay vòng giữa các lượt); mỗi biến
// thể chạy một lần thường (thời gian + chu kỳ PMU của cả lần gọi) và một lần có đo tầng (chu kỳ theo tầng). Lấy lượt tốt nhất: ít chu
// kỳ nhất (thước đo chính, không phụ thuộc xung nhịp đang dao động) và nhanh nhất (ns, tham khảo). Mọi lần chạy đầu được so với ground
// truth (AcceleratedPip). Ghi <DIR>/results.csv, <DIR>/stages.csv và <DIR>/env.txt.
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <string>
#include <thread>
#include <vector>

#include "data_generator.hpp"
#include "pip/core/accelerated_pip.hpp"
#include "pip/core/stage_profile.hpp"
#include "pip/dggs/tri_state_grid.hpp"
#include "pip/engine/juhasz_baseline.hpp"
#include "pip/index/stage2_kernel.hpp"
#include "pmu.hpp"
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

std::string cpu_model() {
  std::ifstream f("/proc/cpuinfo");
  std::string line;
  while (std::getline(f, line))
    if (line.rfind("model name", 0) == 0) return line.substr(line.find(':') + 2);
  return "?";
}

struct Workload {
  std::string name;
  std::vector<double> lon, lat;
  std::vector<std::uint8_t> truth;
  std::size_t size() const { return lon.size(); }
};

std::vector<std::uint8_t> truth_of(const AcceleratedPip& exact, const std::vector<double>& lon, const std::vector<double>& lat) {
  const std::size_t n = lon.size();
  std::vector<std::uint8_t> t(n);
  const unsigned nt = std::max(1U, std::thread::hardware_concurrency());
  const std::size_t chunk = (n + nt - 1) / nt;
  std::vector<std::thread> th;
  for (unsigned i = 0; i < nt; ++i)
    th.emplace_back([&, i] {
      for (std::size_t j = i * chunk; j < std::min(n, (i + 1) * chunk); ++j) t[j] = exact.contains({lon[j], lat[j]}) ? 1 : 0;
    });
  for (auto& x : th) x.join();
  return t;
}

struct Variant {
  std::string name;
  HeadPath head;
  s2::ScanKernel scan;
};
// base = đúng engine đã đo ở §12.3 (query_head là lời gọi hàm thật, kernel Skip); base_aa = bản sao (đối chứng A/A); inline = query_head để
// trình biên dịch tự quyết (g++-13 hiện tự inline); lean = 2a; hybrid = 2b; both = 2a + 2b.
const std::vector<Variant> kVariants = {{"base", HeadPath::Call, s2::ScanKernel::Skip},   {"base_aa", HeadPath::Call, s2::ScanKernel::Skip},
                                         {"inline", HeadPath::Inline, s2::ScanKernel::Skip}, {"lean", HeadPath::Lean, s2::ScanKernel::Skip},
                                         {"hybrid", HeadPath::Call, s2::ScanKernel::Hybrid},     {"both", HeadPath::Lean, s2::ScanKernel::Hybrid}};

struct Best {  // lượt tốt nhất của một (biến thể, khối lượng)
  double ns = 1e300;                                    // ns/điểm, lượt nhanh nhất
  double cyc = 1e300, ins = 0.0, brm = 0.0, l1m = 0.0;  // trên mỗi điểm, lượt ít chu kỳ nhất
  StageProfile prof;                                    // lần có đo tầng ít chu kỳ nhất
  double prof_cyc = 1e300;
  std::size_t mismatch = 0;
};

struct Config {
  std::string name;
  Polygon poly;
  int res;
  std::uint64_t seed_boundary, seed_uniform;
};

const char* const kStageNames[StageProfile::kStages] = {"enc", "probe", "table", "head", "scan"};

void run_config(std::ofstream& csv, std::ofstream& stages, const Config& c, std::size_t n, int reps, double tpn) {
  const std::size_t nv = c.poly.num_vertices();
  std::printf("-- %s (%zu đỉnh), res %d\n", c.name.c_str(), nv, c.res);
  std::fflush(stdout);
  TriStateOptions opt;
  opt.layout = StoreLayout::Fast;  // cấu hình mặc định khác (lưới con G = 4 / E = 64, Stage 1 Auto, pipeline Staged)
  TriStateIndex idx = TriStateIndex::build(c.poly, c.res, opt);
  const JuhaszBaseline juh(idx, c.res);
  const AcceleratedPip exact(c.poly);
  const TriStateMemory mem = idx.memory_report();

  std::vector<Workload> ws;
  {
    std::vector<std::uint8_t> kinds;
    Workload b{"boundary", std::vector<double>(n), std::vector<double>(n), {}};
    gen::fill_soa_from_points(gen::make_boundary_points_k(c.poly, n, c.seed_boundary, 3, 9, &kinds), b.lon.data(), b.lat.data());
    b.truth = truth_of(exact, b.lon, b.lat);
    Workload o{"boundary_offset", {}, {}, {}};
    for (std::size_t i = 0; i < n; ++i)
      if (kinds[i] == gen::kOffset) {
        o.lon.push_back(b.lon[i]);
        o.lat.push_back(b.lat[i]);
        o.truth.push_back(b.truth[i]);
      }
    ws.push_back(std::move(b));
    ws.push_back(std::move(o));
    Workload u{"uniform", std::vector<double>(n), std::vector<double>(n), {}};
    gen::fill_uniform_soa(c.poly.bbox(), n, c.seed_uniform, u.lon.data(), u.lat.data());
    u.truth = truth_of(exact, u.lon, u.lat);
    ws.push_back(std::move(u));
  }

  const std::size_t nvar = kVariants.size();
  std::vector<std::vector<Best>> res(nvar + 1, std::vector<Best>(ws.size()));  // hàng cuối = Juhász
  std::vector<std::uint8_t> out(n);
  const bool have_pmu = pmu::g_state.ok;
  auto snap = [&](std::uint64_t* s) {
    if (have_pmu) pmu::sample(s);
    else s[0] = profile_tick();
  };
  auto check = [&](const Workload& w, std::size_t& mism, const char* who) {
    std::size_t bad = 0;
    for (std::size_t i = 0; i < w.size(); ++i) bad += out[i] != w.truth[i];
    mism = bad;
    if (bad != 0 && std::string(who) != "juhasz")
      std::fprintf(stderr, "LỖI: %s res %d %s %s: %zu điểm khác ground truth\n", c.name.c_str(), c.res, w.name.c_str(), who, bad);
  };
  // Một lần chạy thường: thời gian + bộ đếm của cả lần gọi.
  auto plain = [&](Best& b, const Workload& w, auto&& call) {
    const double m = static_cast<double>(w.size());
    std::uint64_t s0[StageProfile::kCounters] = {}, s1[StageProfile::kCounters] = {};
    snap(s0);
    const double t0 = now_s();
    call();
    const double dt = now_s() - t0;
    snap(s1);
    b.ns = std::min(b.ns, dt / m * 1e9);
    const double cyc = static_cast<double>(s1[1] - s0[1]) / m;
    if (have_pmu && cyc < b.cyc) {
      b.cyc = cyc;
      b.ins = static_cast<double>(s1[2] - s0[2]) / m;
      b.brm = static_cast<double>(s1[3] - s0[3]) / m;
      b.l1m = static_cast<double>(s1[4] - s0[4]) / m;
    }
  };

  const double ghz0 = canary_ghz();
  for (int r = 0; r <= reps; ++r) {  // lượt 0 = làm nóng + kiểm đúng (không tính vào kết quả)
    const bool warm = r == 0;
    for (std::size_t q = 0; q < nvar; ++q) {
      const std::size_t v = (q + static_cast<std::size_t>(r)) % nvar;  // xoay vòng thứ tự biến thể giữa các lượt
      idx.set_head_path(kVariants[v].head);
      idx.set_scan_kernel(kVariants[v].scan);
      for (std::size_t wi = 0; wi < ws.size(); ++wi) {
        const Workload& w = ws[wi];
        Best tmp;
        Best& b = warm ? tmp : res[v][wi];
        plain(b, w, [&] { idx.contains_batch(w.lon.data(), w.lat.data(), w.size(), out.data()); });
        if (warm) check(w, res[v][wi].mismatch, kVariants[v].name.c_str());
        StageProfile prof;
        if (have_pmu) prof.sample = &pmu::sample;
        idx.contains_batch_profiled(w.lon.data(), w.lat.data(), w.size(), out.data(), prof);
        if (warm) {
          std::size_t bad = 0;
          check(w, bad, (kVariants[v].name + " (có đo tầng)").c_str());
          res[v][wi].mismatch = std::max(res[v][wi].mismatch, bad);
        } else {
          const double pc = static_cast<double>(prof.total(have_pmu ? 1 : 0));
          if (pc < b.prof_cyc) {
            b.prof_cyc = pc;
            b.prof = prof;
          }
        }
      }
    }
    for (std::size_t wi = 0; wi < ws.size(); ++wi) {  // Juhász: mốc, cùng lượt
      const Workload& w = ws[wi];
      Best tmp;
      Best& b = warm ? tmp : res[nvar][wi];
      plain(b, w, [&] { juh.contains_batch(w.lon.data(), w.lat.data(), w.size(), out.data()); });
      if (warm) check(w, res[nvar][wi].mismatch, "juhasz");
    }
  }
  const double ghz = 0.5 * (ghz0 + canary_ghz());

  for (std::size_t v = 0; v <= nvar; ++v)
    for (std::size_t wi = 0; wi < ws.size(); ++wi) {
      const Best& b = res[v][wi];
      const Workload& w = ws[wi];
      const bool j = v == nvar;
      const double m = static_cast<double>(w.size());
      const std::string name = j ? "juhasz" : kVariants[v].name;
      char buf[1024];
      std::snprintf(buf, sizeof buf, "%s,%zu,%d,%s,%s,%s,%s,%zu,%.3f,%.2f,%.2f,%.4f,%.4f,%zu,%zu,%zu,%zu,%zu,%.3f\n", c.name.c_str(), nv,
                    c.res, w.name.c_str(), name.c_str(), j ? "-" : pip::name(kVariants[v].head),
                    j ? "-" : s2::name(kVariants[v].scan), w.size(), b.ns, have_pmu ? b.cyc : 0.0, b.ins, b.brm, b.l1m, b.mismatch,
                    mem.fast.cells, mem.fast.sub_cells, mem.total(), juh.bytes(), ghz);
      csv << buf;
      if (!j)
        for (int st = 0; st < StageProfile::kStages; ++st) {
          const auto& a = b.prof.acc[st];
          std::snprintf(buf, sizeof buf, "%s,%d,%s,%s,%s,%.3f,%.3f,%.3f,%.4f,%.4f\n", c.name.c_str(), c.res, w.name.c_str(), name.c_str(),
                        kStageNames[st], static_cast<double>(a[0]) / tpn / m, static_cast<double>(a[1]) / m, static_cast<double>(a[2]) / m,
                        static_cast<double>(a[3]) / m, static_cast<double>(a[4]) / m);
          stages << buf;
        }
      const double base_cyc = res[0][wi].cyc;
      std::printf("  %-6s res %2d %-15s %-7s %7.1f ns %7.1f ck (×%.3f so với base) %6.1f lệnh %5.2f nhánh sai  sai %zu\n", c.name.c_str(),
                  c.res, w.name.c_str(), name.c_str(), b.ns, b.cyc, have_pmu && b.cyc > 0 ? base_cyc / b.cyc : 0.0, b.ins, b.brm, b.mismatch);
    }
  csv.flush();
  stages.flush();
  std::printf("  canary %.2f GHz\n", ghz);
  std::fflush(stdout);
}

}  // namespace

int main(int argc, char** argv) {
  std::size_t n = 1'000'000;
  int reps = 9;
  bool use_pmu = true;
  std::string data = std::string(std::getenv("HOME") ? std::getenv("HOME") : ".") + "/pip_data", out_dir = ".", only;
  for (int i = 1; i < argc; ++i) {
    const std::string a = argv[i];
    if (a == "--n" && i + 1 < argc) n = std::stoull(argv[++i]);
    else if (a == "--data" && i + 1 < argc) data = argv[++i];
    else if (a == "--out" && i + 1 < argc) out_dir = argv[++i];
    else if (a == "--reps" && i + 1 < argc) reps = std::stoi(argv[++i]);
    else if (a == "--only" && i + 1 < argc) only = argv[++i];
    else if (a == "--no-pmu") use_pmu = false;
  }
  const std::string pmu_err = use_pmu ? pmu::open() : std::string("tắt bằng --no-pmu");
  // Tick TSC mỗi ns (cho cột ns của stages.csv).
  const double c0 = now_s();
  const std::uint64_t t0 = profile_tick();
  while (now_s() - c0 < 0.2) {
  }
  const double tpn = static_cast<double>(profile_tick() - t0) / ((now_s() - c0) * 1e9);

  std::ofstream csv(out_dir + "/results.csv");
  csv << "dataset,n_vertices,res,workload,variant,head,scan,n_points,ns_point,cycles_point,instructions_point,branch_misses_point,"
         "l1d_misses_point,mismatch,boundary_cells,sub_cells,index_bytes,juhasz_bytes,canary_ghz\n";
  std::ofstream stages(out_dir + "/stages.csv");
  stages << "dataset,res,workload,variant,stage,ns_point,cycles_point,instructions_point,branch_misses_point,l1d_misses_point\n";
  std::ofstream env(out_dir + "/env.txt");
  const double ghz_start = canary_ghz();
  const FastBoundaryStore::Options fo;
  env << "cpu: " << cpu_model() << "\nkernel Stage 2: " << s2::name(s2::resolve(s2::SimdLevel::Auto))
      << "\nđường chính xác (ExactFallback): " << s2::name(s2::exact_fallback()) << "\nlưới con mặc định: G = " << fo.subgrid << ", ô > "
      << fo.subgrid_min_edges << " cạnh\nhướng 2 mặc định (§12.4): tầng C = " << name(fo.head) << ", kernel quét = "
      << s2::name(fo.scan) << "\ncompiler: "
#if defined(__clang__)
      << "clang " << __clang_major__ << "." << __clang_minor__
#else
      << "g++ " << __GNUC__ << "." << __GNUC_MINOR__ << "." << __GNUC_PATCHLEVEL__
#endif
      << "\nn_points: " << n << ", reps: " << reps << " (lượt tốt nhất; biến thể xoay vòng thứ tự giữa các lượt; lượt làm nóng không tính)"
      << "\nPMU (perf_event_open + rdpmc, chỉ user space): "
      << (pmu::g_state.ok ? "cycles, instructions, branch-misses, L1D read misses" : "không có — " + pmu_err) << "\nTSC: " << tpn
      << " tick/ns\ncanary đầu: " << ghz_start << " GHz\n";
  std::printf("canary %.2f GHz, kernel Stage 2 %s, PMU %s\n", ghz_start, s2::name(s2::resolve(s2::SimdLevel::Auto)),
              pmu::g_state.ok ? "có" : pmu_err.c_str());

  std::vector<Config> cfgs;
  for (std::size_t v : {1000u, 10000u, 100000u}) {  // E3: make_synth của phase5_bench, bám biên seed 3, đều seed 1 (E1)
    const std::string name = "F" + std::to_string(v / 1000) + "K";
    const Polygon poly = gen::make_fractal_polygon(v, 1000 + v, 105.85, 21.03, 0.05, 0.12, 2, std::max<std::size_t>(16, v / 50));
    for (int res : {10, 12}) cfgs.push_back({name, poly, res, 3, 1});
  }
  const std::pair<const char*, int> reals[] = {{"VNM", 9}, {"NOR", 9}, {"IDN", 8}, {"CHL", 8}, {"USA", 6}, {"RUS", 6}, {"CAN", 8}};  // E7, seed 7
  for (const auto& [code, res] : reals) cfgs.push_back({code, load_polygon_txt(data + "/" + code + ".txt"), res, 7, 7});
  for (const Config& c : cfgs)
    if (only.empty() || only == c.name) run_config(csv, stages, c, n, reps, tpn);
  const double ghz_end = canary_ghz();
  env << "canary cuối: " << ghz_end << " GHz\n";
  std::printf("canary cuối %.2f GHz\n", ghz_end);
  return 0;
}
