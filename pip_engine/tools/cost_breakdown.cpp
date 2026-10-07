// Phân rã chi phí mỗi điểm theo tầng của pipeline, Tri-State (bố cục Fast, cấu hình mặc định) so với Juhász (§12.3), để chọn cách làm
// hướng 2: tầng nào chiếm thời gian, và trong đó bao nhiêu là chờ bộ nhớ, bao nhiêu là dự đoán nhánh sai.
//
//   cost_breakdown [--n 1000000] [--data ~/pip_data] [--out DIR] [--reps 7] [--hot-cells 1000] [--only NAME] [--no-pmu]
//
// Cấu hình: USA res 6 và VNM res 9 (E7: hai đầu của tỉ lệ Tri-State ÷ Juhász trên điểm bám biên), F100K res 10 (E3: ô rất nhiều cạnh,
// làm tham chiếu). Khối lượng: «bám biên» (boundary, như E3/E7: 10% đúng đỉnh, 10% nội suy trên cạnh, 80% lệch 1e-3…1e-9 độ), hai phần
// của chính nó — boundary_offset (chỉ điểm lệch: giống dữ liệu thật) và boundary_degenerate (đúng đỉnh + trên cạnh: ca suy biến) — và
// «đều» (uniform). Mỗi khối lượng đo theo ba thứ tự điểm (số điểm = số điểm của khối lượng):
//   thuc — đúng khối lượng (thứ tự ngẫu nhiên, toàn bộ tập làm việc);
//   nong — chỉ các điểm thuộc --hot-cells ô H3 chọn ngẫu nhiên trong các ô mà khối lượng chạm tới (mỗi điểm được giữ với cùng xác suất,
//          nên phân bố loại ô và số cạnh giữ nguyên), lặp lại và xáo trộn cho đủ số điểm: tập làm việc nằm trong cache, nhánh vẫn ngẫu nhiên;
//   xep  — cùng các điểm của «nong» nhưng xếp theo ô rồi lặp lại cả dãy: bộ nhớ nóng VÀ nhánh dễ đoán.
// Đọc: thuc − nong ≈ chờ bộ nhớ; nong − xep ≈ dự đoán nhánh sai (cùng phần còn lại); xep ≈ tính toán thuần.
//
// Bộ đếm mỗi tầng: thời gian (TSC) và, nếu mở được PMU qua perf_event_open (WSL2 có PMU ảo hóa, không cần công cụ perf), chu kỳ lõi,
// số lệnh, nhánh đoán sai và trượt L1D (đọc bằng rdpmc ở ranh giới tầng, chỉ tính user space). Chu kỳ lõi không phụ thuộc xung nhịp
// đang dao động của laptop. Mỗi lượt đo xen kẽ bốn phép (thứ tự xoay vòng giữa các lượt): Tri-State có đo tầng / không đo (để thấy chi
// phí của chính phép đo), Juhász có đo / không đo; mỗi phép lấy lượt nhanh nhất. Mọi lần chạy đều so với ground truth (AcceleratedPip).
// Ghi <DIR>/results.csv (mỗi dãy × phương pháp một hàng), <DIR>/stages.csv (mỗi tầng một hàng, giá trị trên MỖI ĐIỂM của dãy) và
// <DIR>/env.txt.
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <random>
#include <stdexcept>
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

// Số tick của profile_tick() mỗi ns: đếm tick trong ~200 ms đo bằng steady_clock (TSC có tần số cố định).
double ticks_per_ns() {
  const double c0 = now_s();
  const std::uint64_t t0 = profile_tick();
  while (now_s() - c0 < 0.2) {
  }
  const std::uint64_t t1 = profile_tick();
  const double c1 = now_s();
  return static_cast<double>(t1 - t0) / ((c1 - c0) * 1e9);
}

std::string cpu_model() {
  std::ifstream f("/proc/cpuinfo");
  std::string line;
  while (std::getline(f, line))
    if (line.rfind("model name", 0) == 0) return line.substr(line.find(':') + 2);
  return "?";
}

struct Points {
  std::vector<double> lon, lat;
  std::vector<std::uint8_t> truth;
  std::size_t size() const { return lon.size(); }
};

// kinds != nullptr (khối lượng bám biên): nhận loại của từng điểm (gen::BoundaryPointKind).
Points make_workload(const std::string& kind, const Polygon& poly, std::size_t n, std::uint64_t seed, const AcceleratedPip& exact,
                     std::vector<std::uint8_t>* kinds = nullptr) {
  Points w;
  w.lon.resize(n);
  w.lat.resize(n);
  if (kind == "uniform") {
    gen::fill_uniform_soa(poly.bbox(), n, seed, w.lon.data(), w.lat.data());
  } else {  // E3/E7: 10% đúng đỉnh, 10% nội suy trên cạnh, 80% lệch 1e-3…1e-9 độ
    gen::fill_soa_from_points(gen::make_boundary_points_k(poly, n, seed, 3, 9, kinds), w.lon.data(), w.lat.data());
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

struct Series {  // một (khối lượng, thứ tự điểm)
  std::string workload, order;
  Points pts;
  std::size_t unique_points = 0, cells = 0;  // số điểm khác nhau; số ô H3 khác nhau mà dãy chạm tới
};

Points gather(const Points& w, const std::vector<std::uint32_t>& idx) {
  Points p;
  p.lon.resize(idx.size());
  p.lat.resize(idx.size());
  p.truth.resize(idx.size());
  for (std::size_t j = 0; j < idx.size(); ++j) {
    p.lon[j] = w.lon[idx[j]];
    p.lat[j] = w.lat[idx[j]];
    p.truth[j] = w.truth[idx[j]];
  }
  return p;
}

// Ba thứ tự điểm (thuc / nong / xep) của khối lượng w; xem đầu tệp.
std::vector<Series> make_series(const std::string& name, Points w, const H3VecEncoder& enc, std::size_t hot_cells, std::uint64_t seed) {
  const std::size_t n = w.size();
  std::vector<CellId> cell(n);
  enc.encode(w.lon.data(), w.lat.data(), n, cell.data());
  std::vector<CellId> distinct(cell);
  std::sort(distinct.begin(), distinct.end());
  distinct.erase(std::unique(distinct.begin(), distinct.end()), distinct.end());
  const std::size_t n_cells = distinct.size();
  std::mt19937_64 rng(seed);
  std::shuffle(distinct.begin(), distinct.end(), rng);
  distinct.resize(std::min(hot_cells, distinct.size()));
  std::sort(distinct.begin(), distinct.end());
  std::vector<std::uint32_t> sel;
  for (std::size_t i = 0; i < n; ++i)
    if (std::binary_search(distinct.begin(), distinct.end(), cell[i])) sel.push_back(static_cast<std::uint32_t>(i));
  if (sel.empty()) throw std::runtime_error("make_series: tập ô nóng rỗng");

  std::vector<Series> out;
  std::vector<std::uint32_t> hot(n), sorted(n);
  for (std::size_t j = 0; j < n; ++j) hot[j] = sel[j % sel.size()];
  std::shuffle(hot.begin(), hot.end(), rng);
  std::vector<std::uint32_t> by_cell(sel);
  std::stable_sort(by_cell.begin(), by_cell.end(), [&](std::uint32_t a, std::uint32_t b) { return cell[a] < cell[b]; });
  for (std::size_t j = 0; j < n; ++j) sorted[j] = by_cell[j % by_cell.size()];
  out.push_back({name, "nong", gather(w, hot), sel.size(), distinct.size()});
  out.push_back({name, "xep", gather(w, sorted), sel.size(), distinct.size()});
  out.insert(out.begin(), Series{name, "thuc", std::move(w), n, n_cells});
  return out;
}

struct Meas {  // lượt nhanh nhất của một phép đo
  double best = 1e300;  // giây (steady_clock) cho cả lần gọi
  StageProfile prof;    // các tầng của lượt nhanh nhất (phép có đo tầng)
  std::size_t mismatch = 0;
};

struct Config {
  std::string name;
  Polygon poly;
  int res;
  std::uint64_t seed_boundary, seed_uniform;
};

const char* const kStageNames[StageProfile::kStages] = {"enc", "probe", "table", "head", "scan"};

void run_config(std::ofstream& csv, std::ofstream& stages, const Config& c, std::size_t n, int reps, std::size_t hot_cells, double tpn) {
  const std::size_t nv = c.poly.num_vertices();
  std::printf("-- %s (%zu đỉnh), res %d\n", c.name.c_str(), nv, c.res);
  std::fflush(stdout);
  TriStateOptions opt;
  opt.layout = StoreLayout::Fast;  // cấu hình mặc định khác (lưới con G = 4, E = 64; Stage 1 Auto; pipeline Staged)
  const TriStateIndex idx = TriStateIndex::build(c.poly, c.res, opt);
  const JuhaszBaseline juh(idx, c.res);
  const AcceleratedPip exact(c.poly);
  const TriStateMemory mem = idx.memory_report();
  std::printf("   %zu ô biên (%zu có lưới con) | bản ghi %.2f MB, SoA %.2f MB, bảng khối %.2f MB, tổng %.2f MB | Juhász %zu ô, %.2f MB\n",
              mem.fast.cells, mem.fast.sub_cells, static_cast<double>(mem.fast.recs) / 1e6, static_cast<double>(mem.fast.edges) / 1e6,
              static_cast<double>(mem.blocks) / 1e6, static_cast<double>(mem.total()) / 1e6, juh.num_cells(),
              static_cast<double>(juh.bytes()) / 1e6);

  std::vector<Series> ss;
  auto add = [&](const std::string& name, Points w, std::uint64_t seed) {
    std::vector<Series> s = make_series(name, std::move(w), idx.encoder(), hot_cells, seed + 101);
    for (auto& x : s) ss.push_back(std::move(x));
  };
  {
    std::vector<std::uint8_t> kinds;
    Points b = make_workload("boundary", c.poly, n, c.seed_boundary, exact, &kinds);
    std::vector<std::uint32_t> off, deg;
    for (std::size_t i = 0; i < kinds.size(); ++i) (kinds[i] == gen::kOffset ? off : deg).push_back(static_cast<std::uint32_t>(i));
    Points bo = gather(b, off), bd = gather(b, deg);
    add("boundary", std::move(b), c.seed_boundary);
    add("boundary_offset", std::move(bo), c.seed_boundary + 1);
    add("boundary_degenerate", std::move(bd), c.seed_boundary + 2);
  }
  add("uniform", make_workload("uniform", c.poly, n, c.seed_uniform, exact), c.seed_uniform);

  constexpr int kMeas = 4;  // 0 Tri-State có đo tầng, 1 Tri-State không đo, 2 Juhász có đo tầng, 3 Juhász không đo
  std::vector<std::array<Meas, kMeas>> res(ss.size());
  std::vector<std::uint8_t> out(n);
  auto run = [&](std::size_t si, int q, bool check) {
    const Points& p = ss[si].pts;
    const std::size_t m = p.size();
    StageProfile prof;
    if (pmu::g_state.ok) prof.sample = &pmu::sample;
    const double t0 = now_s();
    switch (q) {
      case 0: idx.contains_batch_profiled(p.lon.data(), p.lat.data(), m, out.data(), prof); break;
      case 1: idx.contains_batch(p.lon.data(), p.lat.data(), m, out.data()); break;
      case 2: juh.contains_batch_profiled(p.lon.data(), p.lat.data(), m, out.data(), prof); break;
      default: juh.contains_batch(p.lon.data(), p.lat.data(), m, out.data()); break;
    }
    const double dt = now_s() - t0;
    Meas& r = res[si][q];
    if (dt < r.best) {
      r.best = dt;
      r.prof = prof;
    }
    if (check) {
      std::size_t bad = 0;
      for (std::size_t i = 0; i < m; ++i) bad += out[i] != p.truth[i];
      r.mismatch = bad;
      if (bad != 0 && q < 2)
        std::fprintf(stderr, "LỖI: %s res %d %s/%s Tri-State: %zu điểm khác ground truth\n", c.name.c_str(), c.res, ss[si].workload.c_str(),
                     ss[si].order.c_str(), bad);
    }
  };
  const double ghz0 = canary_ghz();
  for (std::size_t si = 0; si < ss.size(); ++si)  // làm nóng + kiểm đúng
    for (int q = 0; q < kMeas; ++q) run(si, q, true);
  for (auto& r : res)
    for (auto& x : r) x.best = 1e300;  // lượt làm nóng không tính
  for (int r = 0; r < reps; ++r)
    for (std::size_t s0 = 0; s0 < ss.size(); ++s0) {
      const std::size_t si = (s0 + static_cast<std::size_t>(r)) % ss.size();
      for (int q0 = 0; q0 < kMeas; ++q0) run(si, (q0 + r) % kMeas, false);
    }
  const double ghz = 0.5 * (ghz0 + canary_ghz());

  for (std::size_t si = 0; si < ss.size(); ++si) {
    const Series& s = ss[si];
    const double m = static_cast<double>(s.pts.size());
    for (int method = 0; method < 2; ++method) {
      const Meas& a = res[si][2 * method];
      const Meas& b = res[si][2 * method + 1];
      const StageProfile& p = a.prof;
      auto per = [&](int st, int ctr) { return static_cast<double>(p.acc[st][ctr]) / m; };
      auto ns = [&](int st) { return per(st, 0) / tpn; };
      const double tot = a.best / m * 1e9, plain = b.best / m * 1e9;
      const double steps = static_cast<double>(p.total(0)) / tpn / m;
      const double cyc = static_cast<double>(p.total(1)) / m;
      const std::size_t bad = std::max(a.mismatch, b.mismatch);  // hai lần chạy cho cùng kết quả
      const double pts = static_cast<double>(std::max<std::uint64_t>(p.points, 1));
      const char* meth = method == 0 ? "tristate" : "juhasz";
      char buf[1024];
      std::snprintf(buf, sizeof buf,
                    "%s,%zu,%d,%s,%s,%s,%zu,%zu,%zu,%.3f,%.3f,%.3f,%.3f,%.2f,%.5f,%.5f,%.3f,%zu,%zu,%zu,%zu,%zu,%zu,%zu,%zu,%.3f\n",
                    c.name.c_str(), nv, c.res, s.workload.c_str(), s.order.c_str(), meth, s.pts.size(), s.unique_points, s.cells, tot, plain,
                    tot - steps, cyc, cyc > 0 ? cyc / tot : 0.0, static_cast<double>(p.boundary) / pts, static_cast<double>(p.ext) / pts,
                    p.ext != 0 ? static_cast<double>(p.ext_slots) / static_cast<double>(p.ext) : 0.0, bad, mem.fast.cells,
                    mem.fast.sub_cells, mem.fast.recs, mem.fast.edges, mem.blocks, mem.total(), juh.bytes(), ghz);
      csv << buf;
      for (int st = 0; st < StageProfile::kStages; ++st) {
        if (method == 1 && st != StageProfile::kEnc && st != StageProfile::kTable) continue;
        std::snprintf(buf, sizeof buf, "%s,%d,%s,%s,%s,%s,%.3f,%.3f,%.3f,%.4f,%.4f\n", c.name.c_str(), c.res, s.workload.c_str(),
                      s.order.c_str(), meth, kStageNames[st], ns(st), per(st, 1), per(st, 2), per(st, 3), per(st, 4));
        stages << buf;
      }
      if (method == 0)
        std::printf("   %-19s %-4s Tri-State %6.1f ns (không đo %6.1f; %5.0f ck) = mã hóa %5.1f | A %4.1f | B %5.1f | C %5.1f | D %5.1f"
                    " ; vào C %3.0f%%, vào D %4.1f%% (%.1f khe) ; IPC C %.2f, nhánh sai C %.2f/điểm%s\n",
                    s.workload.c_str(), s.order.c_str(), tot, plain, cyc, ns(0), ns(1), ns(2), ns(3), ns(4),
                    100.0 * static_cast<double>(p.boundary) / pts, 100.0 * static_cast<double>(p.ext) / pts,
                    p.ext != 0 ? static_cast<double>(p.ext_slots) / static_cast<double>(p.ext) : 0.0,
                    per(StageProfile::kHead, 1) > 0 ? per(StageProfile::kHead, 2) / per(StageProfile::kHead, 1) : 0.0, per(StageProfile::kHead, 3),
                    bad != 0 ? "  <-- LỆCH" : "");
      else
        std::printf("   %-19s %-4s Juhász    %6.1f ns (không đo %6.1f; %5.0f ck) = mã hóa %5.1f | bảng băm %5.1f ; IPC bảng %.2f ; sai %zu\n",
                    s.workload.c_str(), s.order.c_str(), tot, plain, cyc, ns(0), ns(2),
                    per(StageProfile::kTable, 1) > 0 ? per(StageProfile::kTable, 2) / per(StageProfile::kTable, 1) : 0.0, bad);
    }
  }
  std::printf("   canary %.2f GHz\n", ghz);
  csv.flush();
  stages.flush();
  std::fflush(stdout);
}

}  // namespace

int main(int argc, char** argv) {
  std::size_t n = 1'000'000, hot_cells = 1000;
  int reps = 7;
  bool use_pmu = true;
  std::string data = std::string(std::getenv("HOME") ? std::getenv("HOME") : ".") + "/pip_data", out_dir = ".", only;
  for (int i = 1; i < argc; ++i) {
    const std::string a = argv[i];
    if (a == "--n" && i + 1 < argc) n = std::stoull(argv[++i]);
    else if (a == "--data" && i + 1 < argc) data = argv[++i];
    else if (a == "--out" && i + 1 < argc) out_dir = argv[++i];
    else if (a == "--reps" && i + 1 < argc) reps = std::stoi(argv[++i]);
    else if (a == "--hot-cells" && i + 1 < argc) hot_cells = std::stoull(argv[++i]);
    else if (a == "--only" && i + 1 < argc) only = argv[++i];
    else if (a == "--no-pmu") use_pmu = false;
  }
  const std::string pmu_err = use_pmu ? pmu::open() : std::string("tắt bằng --no-pmu");
  const double tpn = ticks_per_ns();
  std::ofstream csv(out_dir + "/results.csv");
  csv << "dataset,n_vertices,res,workload,order,method,n_points,unique_points,cells,ns_point,ns_point_unprofiled,ns_other,cycles_point,"
         "ghz_effective,frac_boundary,frac_ext,slots_per_ext,mismatch,boundary_cells,sub_cells,rec_bytes,soa_bytes,block_table_bytes,"
         "index_bytes,juhasz_bytes,canary_ghz\n";
  std::ofstream stages(out_dir + "/stages.csv");
  stages << "dataset,res,workload,order,method,stage,ns_point,cycles_point,instructions_point,branch_misses_point,l1d_misses_point\n";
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
      << "\nn_points: " << n << ", reps: " << reps << " (lượt nhanh nhất; thứ tự phép đo xoay vòng giữa các lượt), hot_cells: " << hot_cells
      << "\nTSC: " << tpn << " tick/ns\nPMU (perf_event_open + rdpmc, chỉ user space): "
      << (pmu::g_state.ok ? "cycles, instructions, branch-misses, L1D read misses" : "không có — " + pmu_err) << "\ncanary đầu: " << ghz_start
      << " GHz\n";
  std::printf("canary %.2f GHz, TSC %.3f tick/ns, kernel Stage 2 %s, PMU %s\n", ghz_start, tpn, s2::name(s2::resolve(s2::SimdLevel::Auto)),
              pmu::g_state.ok ? "có" : pmu_err.c_str());

  std::vector<Config> cfgs;
  const std::pair<const char*, int> reals[] = {{"USA", 6}, {"VNM", 9}};  // E7, seed 7
  for (const auto& [code, res] : reals) cfgs.push_back({code, load_polygon_txt(data + "/" + code + ".txt"), res, 7, 7});
  {  // E3: make_synth của phase5_bench, bám biên seed 3, đều seed 1
    const std::size_t v = 100000;
    cfgs.push_back({"F100K", gen::make_fractal_polygon(v, 1000 + v, 105.85, 21.03, 0.05, 0.12, 2, v / 50), 10, 3, 1});
  }
  for (const Config& c : cfgs)
    if (only.empty() || only == c.name) run_config(csv, stages, c, n, reps, hot_cells, tpn);
  const double ghz_end = canary_ghz();
  env << "canary cuối: " << ghz_end << " GHz\n";
  std::printf("canary cuối %.2f GHz\n", ghz_end);
  return 0;
}
