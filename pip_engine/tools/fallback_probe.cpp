// Đo A/B đường CHÍNH XÁC dự phòng của Stage 2 (s2::ExactFallback: Expansion = như Pha 0–6, Adaptive = orient2d_adaptive) trong CÙNG
// một tiến trình, xen kẽ từng lượt, trên đúng cấu hình của E3 (đa giác tổng hợp F1K/F10K/F100K × res 10/12) và E7 (7 quốc gia Natural
// Earth ở res của E7), khối lượng «bám biên» (make_boundary_points_k(…, 3, 9): 10% điểm ĐÚNG ĐỈNH, 10% nội suy trên cạnh, 80% lệch
// 1e-3…1e-9 độ) và «đều» (đối chứng: không có lane không chắc ⇒ phải không đổi).
//
//   fallback_probe [--n 1000000] [--data ~/pip_data] [--out DIR] [--reps 5] [--only NAME]
//
// Ghi <DIR>/results.csv (mỗi hàng: cấu hình × phương pháp × chế độ; lần nhanh nhất của --reps lượt, hai chế độ đo xen kẽ trong từng lượt)
// và <DIR>/env.txt. Mọi kết quả của phương pháp chính xác được so với ground truth (AcceleratedPip + orient2d tham chiếu) ở cả hai chế độ;
// Juhász (không có bước chính xác) đo một lần mỗi lượt làm mốc. Một luồng; canary_ghz như phase5_bench.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <random>
#include <string>
#include <thread>
#include <vector>

#include "data_generator.hpp"
#include "pip/core/accelerated_pip.hpp"
#include "pip/core/exact_predicates.hpp"
#include "pip/dggs/tri_state_grid.hpp"
#include "pip/engine/juhasz_baseline.hpp"
#include "pip/engine/rtree_baseline.hpp"
#include "pip/engine/slab_baseline.hpp"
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

enum Kind : std::uint8_t { kVertex = 0, kOnLine = 1, kOffset = 2 };
const char* kKindName[3] = {"vertex", "on_edge", "offset"};

// Bản sao từng bước của gen::make_boundary_points_k (cùng chuỗi lời gọi RNG) có ghi lại nhóm của mỗi điểm; được kiểm từng bit.
std::vector<Point> boundary_with_kind(const Polygon& poly, std::size_t n, std::uint64_t seed, std::vector<Kind>& kind) {
  std::vector<Edge> edges;
  for_each_edge(poly, [&](const Edge& e) { edges.push_back(e); });
  std::vector<Point> pts;
  pts.reserve(n);
  kind.clear();
  std::mt19937_64 rng(seed);
  std::uniform_real_distribution<double> u01(0.0, 1.0);
  std::uniform_int_distribution<std::size_t> pick(0, edges.size() - 1);
  std::uniform_int_distribution<int> kdist(3, 9);
  auto in_domain = [](double x, double y) { return x >= -180.0 && x <= 180.0 && y >= -90.0 && y <= 90.0; };
  for (std::size_t i = 0; i < n; ++i) {
    const Edge& e = edges[pick(rng)];
    const double mode = u01(rng);
    if (mode < 0.1) {
      pts.push_back(u01(rng) < 0.5 ? Point{e.x0, e.y0} : Point{e.x1, e.y1});
      kind.push_back(kVertex);
      continue;
    }
    const double t = u01(rng);
    Point q{e.x0 + t * (e.x1 - e.x0), e.y0 + t * (e.y1 - e.y0)};
    Kind k = kOnLine;
    if (mode >= 0.2) {
      const double dx = e.x1 - e.x0, dy = e.y1 - e.y0;
      const double len = std::hypot(dx, dy);
      const double off = std::pow(10.0, -kdist(rng)) * (u01(rng) < 0.5 ? -1.0 : 1.0);
      Point o{q.x + (-dy / len * off), q.y + dx / len * off};
      if (!in_domain(o.x, o.y)) o = {q.x - (-dy / len * off), q.y - dx / len * off};
      q = o;
      k = kOffset;
    }
    pts.push_back(q);
    kind.push_back(k);
  }
  const std::vector<Point> ref = gen::make_boundary_points_k(poly, n, seed, 3, 9);
  for (std::size_t i = 0; i < n; ++i)
    if (pts[i].x != ref[i].x || pts[i].y != ref[i].y) {
      std::fprintf(stderr, "LỖI: bản sao bộ sinh lệch ở i=%zu\n", i);
      std::exit(2);
    }
  return pts;
}

struct Soa {
  std::vector<double> lon, lat;
  std::size_t size() const { return lon.size(); }
  void push(Point p) {
    lon.push_back(p.x);
    lat.push_back(p.y);
  }
};

// Số cạnh x-active / «không chắc» mỗi điểm mà Stage 2 của Tri-State (bố cục Fast) thực sự đánh giá (như tri_stats của phase5_bench).
double unsure_per_point(const TriStateIndex& idx, const Soa& w) {
  const std::size_t m = w.size();
  std::vector<std::uint8_t> out(m);
  std::vector<QueryPath> paths(m);
  idx.contains_batch(w.lon.data(), w.lat.data(), m, out.data(), paths.data());
  std::vector<CellId> cells(m);
  idx.encoder().encode(w.lon.data(), w.lat.data(), m, cells.data());
  const FastBoundaryStore& fs = idx.fast_store();
  std::uint64_t unsure = 0;
  for (std::size_t i = 0; i < m; ++i) {
    if (paths[i] != QueryPath::Stage2) continue;
    const std::size_t k = idx.boundary_index_of(cells[i]);
    if (k == TriStateIndex::kNoBoundary) continue;
    fs.for_each_scanned_edge(k, {w.lon[i], w.lat[i]}, [&](const double* e) {
      if (e[0] <= w.lon[i] && w.lon[i] <= e[2]) unsure += (s2::edge_flags(e, w.lon[i], w.lat[i]) & 2U) != 0;
    });
  }
  return m ? static_cast<double>(unsure) / static_cast<double>(m) : 0.0;
}

std::vector<std::uint8_t> truth_of(const AcceleratedPip& pip, const Soa& w) {
  std::vector<std::uint8_t> t(w.size());
  const unsigned nt = std::max(1U, std::thread::hardware_concurrency());
  const std::size_t chunk = (w.size() + nt - 1) / nt;
  std::vector<std::thread> th;
  for (unsigned i = 0; i < nt; ++i)
    th.emplace_back([&, i] {
      for (std::size_t j = i * chunk; j < std::min(w.size(), (i + 1) * chunk); ++j) t[j] = pip.contains({w.lon[j], w.lat[j]}) ? 1 : 0;
    });
  for (auto& x : th) x.join();
  return t;
}

using RunFn = std::function<void(const double*, const double*, std::size_t, std::uint8_t*)>;
struct Method {
  std::string name, simd;
  RunFn run;
  bool exact = true;  // false: Juhász (không phụ thuộc chế độ, đo một lần mỗi lượt)
};

struct Csv {
  std::ofstream f;
  explicit Csv(const std::string& path) : f(path) {
    f << "dataset,n_vertices,res,workload,group,method,simd,fallback,n_points,throughput_mpts,ns_per_point,mismatch,fp,fn,"
         "unsure_per_point,canary_ghz\n";
  }
  void row(const std::string& ds, std::size_t nv, int res, const std::string& wl, const std::string& group, const Method& m,
           const std::string& mode, std::size_t n, double best_s, std::size_t mism, std::size_t fp, std::size_t fn, double upp, double ghz) {
    char buf[512];
    std::snprintf(buf, sizeof buf, "%s,%zu,%d,%s,%s,%s,%s,%s,%zu,%.4f,%.2f,%zu,%zu,%zu,%.4f,%.3f\n", ds.c_str(), nv, res, wl.c_str(),
                  group.c_str(), m.name.c_str(), m.simd.c_str(), mode.c_str(), n, static_cast<double>(n) / best_s / 1e6,
                  best_s / static_cast<double>(n) * 1e9, mism, fp, fn, upp, ghz);
    f << buf;
    f.flush();
  }
};

const s2::ExactFallback kModes[2] = {s2::ExactFallback::Expansion, s2::ExactFallback::Adaptive};

// Đo một khối lượng: mọi phương pháp, hai chế độ xen kẽ trong từng lượt (lượt r: m0/exp, m0/adp, m1/exp, …), lần nhanh nhất.
void measure(Csv& csv, const std::string& ds, std::size_t nv, int res, const std::string& wl, const std::string& group,
             const std::vector<Method>& methods, const Soa& w, const std::vector<std::uint8_t>& truth, double upp, int reps) {
  const std::size_t n = w.size();
  std::vector<std::uint8_t> out(n);
  std::vector<std::array<double, 2>> best(methods.size(), {1e300, 1e300});
  for (const Method& m : methods) m.run(w.lon.data(), w.lat.data(), std::min<std::size_t>(n, 100000), out.data());  // làm nóng
  const double ghz0 = canary_ghz();
  for (int r = 0; r < reps; ++r)
    for (std::size_t mi = 0; mi < methods.size(); ++mi)
      for (int k = 0; k < (methods[mi].exact ? 2 : 1); ++k) {
        s2::set_exact_fallback(kModes[methods[mi].exact ? ((k + r) & 1) : 1]);  // đổi thứ tự A/B giữa các lượt
        const int slot = methods[mi].exact ? ((k + r) & 1) : 1;
        const double t0 = now_s();
        methods[mi].run(w.lon.data(), w.lat.data(), n, out.data());
        best[mi][static_cast<std::size_t>(slot)] = std::min(best[mi][static_cast<std::size_t>(slot)], now_s() - t0);
      }
  const double ghz = 0.5 * (ghz0 + canary_ghz());
  for (std::size_t mi = 0; mi < methods.size(); ++mi) {
    const Method& m = methods[mi];
    for (int slot = m.exact ? 0 : 1; slot < 2; ++slot) {
      s2::set_exact_fallback(kModes[slot]);
      m.run(w.lon.data(), w.lat.data(), n, out.data());
      std::size_t mism = 0, fp = 0, fn = 0;
      for (std::size_t i = 0; i < n; ++i) {
        fp += out[i] && !truth[i];
        fn += !out[i] && truth[i];
      }
      mism = fp + fn;
      if (m.exact && mism != 0) std::fprintf(stderr, "LỖI: %s %s res %d %s %s: %zu điểm khác ground truth\n", ds.c_str(), wl.c_str(), res,
                                             m.name.c_str(), s2::name(kModes[slot]), mism);
      csv.row(ds, nv, res, wl, group, m, m.exact ? s2::name(kModes[slot]) : "-", n, best[mi][static_cast<std::size_t>(slot)], mism, fp, fn,
              upp, ghz);
      const double tp = static_cast<double>(n) / best[mi][static_cast<std::size_t>(slot)] / 1e6;
      std::printf("  %-6s res %2d %-8s %-8s %-9s %-6s %-9s %7.2f Mpts/s %8.1f ns  sai %zu\n", ds.c_str(), res, wl.c_str(), group.c_str(),
                  m.name.c_str(), m.simd.c_str(), m.exact ? s2::name(kModes[slot]) : "-", tp, 1e3 / tp, mism);
    }
  }
  s2::set_exact_fallback(s2::ExactFallback::Adaptive);
}

struct Config {
  std::string name;
  Polygon poly;
  int res;
  std::uint64_t seed_boundary, seed_uniform;
  bool groups;  // tách nhóm điểm bám biên (đỉnh / trên cạnh / lệch) cho Tri-State
};

void run_config(Csv& csv, const Config& c, std::size_t n, int reps) {
  const std::size_t nv = c.poly.num_vertices();
  std::printf("-- %s (%zu đỉnh), res %d\n", c.name.c_str(), nv, c.res);
  TriStateOptions opt;
  opt.layout = StoreLayout::Fast;
  const TriStateIndex idx = TriStateIndex::build(c.poly, c.res, opt);
  const JuhaszBaseline juh(idx, c.res);
  const SlabBaseline slab(c.poly, s2::SimdLevel::Auto);
  const EdgeRTree rtree(c.poly);
  const AcceleratedPip exact(c.poly);
  const std::vector<Method> methods = {
      {"tristate", s2::name(idx.fast_store().simd_level()),
       [&](const double* x, const double* y, std::size_t m, std::uint8_t* o) { idx.contains_batch(x, y, m, o); }},
      {"slab", s2::name(slab.level()), [&](const double* x, const double* y, std::size_t m, std::uint8_t* o) { slab.contains_batch(x, y, m, o); }},
      {"rtree", "none", [&](const double* x, const double* y, std::size_t m, std::uint8_t* o) { rtree.contains_batch(x, y, m, o); }},
      {"juhasz", "none", [&](const double* x, const double* y, std::size_t m, std::uint8_t* o) { juh.contains_batch(x, y, m, o); }, false},
  };
  for (const char* wl : {"boundary", "uniform"}) {
    Soa w;
    std::vector<Kind> kind;
    if (std::string(wl) == "boundary") {
      for (const Point& p : boundary_with_kind(c.poly, n, c.seed_boundary, kind)) w.push(p);
    } else {
      w.lon.resize(n);
      w.lat.resize(n);
      gen::fill_uniform_soa(c.poly.bbox(), n, c.seed_uniform, w.lon.data(), w.lat.data());
    }
    const std::vector<std::uint8_t> truth = truth_of(exact, w);
    measure(csv, c.name, nv, c.res, wl, "all", methods, w, truth, unsure_per_point(idx, w), reps);
    if (!c.groups || kind.empty()) continue;
    for (int g = 0; g < 3; ++g) {  // chỉ Tri-State và Juhász (mốc) theo nhóm
      Soa sub;
      std::vector<std::uint8_t> st;
      for (std::size_t i = 0; i < n; ++i)
        if (kind[i] == g) {
          sub.push({w.lon[i], w.lat[i]});
          st.push_back(truth[i]);
        }
      measure(csv, c.name, nv, c.res, wl, kKindName[g], {methods[0], methods[3]}, sub, st, unsure_per_point(idx, sub), reps);
    }
  }
}

// Giá một lời gọi vị từ chính xác ở các ca lane «không chắc» thực tế (p trùng đầu mút) và ở ca bộ lọc quyết được.
void micro(std::ofstream& env, const Polygon& poly) {
  std::vector<Edge> edges;
  for_each_edge(poly, [&](const Edge& e) { edges.push_back(e); });
  const std::size_t m = edges.size();
  const int reps = static_cast<int>(std::max<std::size_t>(1, 2'000'000 / m));
  using Fn = int (*)(Point, Point, Point);
  // p trùng đầu mút b (ca lane «không chắc» thực tế) và p lệch 1e-6 khỏi trung điểm (bộ lọc quyết); 4 biến thể đo XEN KẼ 7 lượt.
  const Fn fns[2] = {&orient2d, &orient2d_adaptive};
  double best[2][2] = {{1e300, 1e300}, {1e300, 1e300}};
  long acc = 0;
  for (int r = 0; r < 7; ++r)
    for (int c = 0; c < 2; ++c)
      for (int f = 0; f < 2; ++f) {
        const Fn fn = fns[f];
        const double t0 = now_s();
        for (int k = 0; k < reps; ++k)
          for (const Edge& e : edges)
            acc += c == 0 ? fn({e.x0, e.y0}, {e.x1, e.y1}, {e.x1, e.y1})
                          : fn({e.x0, e.y0}, {e.x1, e.y1}, {0.5 * (e.x0 + e.x1) + 1e-6, 0.5 * (e.y0 + e.y1)});
        best[c][f] = std::min(best[c][f], (now_s() - t0) / (static_cast<double>(reps) * static_cast<double>(m)) * 1e9);
      }
  g_sink = static_cast<std::uint64_t>(acc);
  char buf[256];
  std::snprintf(buf, sizeof buf, "ns/lời gọi (F10K, %zu cạnh): p trùng đầu mút: orient2d %.1f, orient2d_adaptive %.1f; bộ lọc quyết: %.1f / %.1f\n", m,
                best[0][0], best[0][1], best[1][0], best[1][1]);
  std::printf("%s", buf);
  env << buf;
}

std::string cpu_model() {
  std::ifstream f("/proc/cpuinfo");
  std::string line;
  while (std::getline(f, line))
    if (line.rfind("model name", 0) == 0) return line.substr(line.find(':') + 2);
  return "?";
}

}  // namespace

int main(int argc, char** argv) {
  std::size_t n = 1'000'000;
  int reps = 5;
  std::string data = std::string(std::getenv("HOME") ? std::getenv("HOME") : ".") + "/pip_data", out_dir = ".", only;
  for (int i = 1; i < argc; ++i) {
    const std::string a = argv[i];
    if (a == "--n" && i + 1 < argc) n = std::stoull(argv[++i]);
    else if (a == "--data" && i + 1 < argc) data = argv[++i];
    else if (a == "--out" && i + 1 < argc) out_dir = argv[++i];
    else if (a == "--reps" && i + 1 < argc) reps = std::stoi(argv[++i]);
    else if (a == "--only" && i + 1 < argc) only = argv[++i];
  }
  Csv csv(out_dir + "/results.csv");
  std::ofstream env(out_dir + "/env.txt");
  const double ghz_start = canary_ghz();
  env << "cpu: " << cpu_model() << "\nkernel Stage 2: " << s2::name(s2::resolve(s2::SimdLevel::Auto)) << "\ncompiler: "
#if defined(__clang__)
      << "clang " << __clang_major__ << "." << __clang_minor__
#else
      << "g++ " << __GNUC__ << "." << __GNUC_MINOR__ << "." << __GNUC_PATCHLEVEL__
#endif
      << "\nn_points: " << n << ", reps: " << reps << " (lần nhanh nhất, hai chế độ xen kẽ trong từng lượt)\ncanary đầu: " << ghz_start << " GHz\n";
  std::printf("canary %.2f GHz, kernel Stage 2 %s\n", ghz_start, s2::name(s2::resolve(s2::SimdLevel::Auto)));

  std::vector<Config> cfgs;
  for (std::size_t v : {1000u, 10000u, 100000u}) {  // E3: make_synth của phase5_bench, boundary seed 3, uniform seed 1 (E1)
    const std::string name = "F" + std::to_string(v / 1000) + "K";
    const Polygon poly = gen::make_fractal_polygon(v, 1000 + v, 105.85, 21.03, 0.05, 0.12, 2, std::max<std::size_t>(16, v / 50));
    if (v == 10000u) micro(env, poly);
    for (int res : {10, 12}) cfgs.push_back({name, poly, res, 3, 1, true});
  }
  const std::pair<const char*, int> reals[] = {{"VNM", 9}, {"NOR", 9}, {"IDN", 8}, {"CHL", 8}, {"USA", 6}, {"RUS", 6}, {"CAN", 8}};  // E7, seed 7
  for (const auto& [code, res] : reals) cfgs.push_back({code, load_polygon_txt(data + "/" + code + ".txt"), res, 7, 7, std::string(code) == "VNM"});
  for (const Config& c : cfgs)
    if (only.empty() || only == c.name) run_config(csv, c, n, reps);
  const double ghz_end = canary_ghz();
  env << "canary cuối: " << ghz_end << " GHz\n";
  std::printf("canary cuối %.2f GHz\n", ghz_end);
  return 0;
}
