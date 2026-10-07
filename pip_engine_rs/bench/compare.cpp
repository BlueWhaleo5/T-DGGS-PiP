// Bộ so sánh engine Tri-State: C++ (pip_engine) và Rust (pip_rs) trên CÙNG chỉ mục, CÙNG điểm, trong CÙNG tiến trình.
//
// Dữ liệu và khối lượng = benchmark chuẩn v1 của pip_engine (docs/results/benchmark): 7 quốc gia Natural Earth ở res như E7, 10M điểm
// đều trong hộp bao (seed 101) và 1M điểm sát biên (lệch 1e-3…1e-9°, seed 102). Với mỗi quốc gia:
//   0. dựng TriStateIndex bằng C++ (cấu hình mặc định: Fast, lưới con, Lean, Hybrid, Adaptive), rồi CHÉP các mảng phẳng của nó sang chỉ
//      mục Rust (pip_rs_index_new) — hai bên truy vấn trên cùng một chỉ mục;
//   1. kiểm: encoder Rust == encoder C++ từng bit trên MỌI điểm; đầu ra Rust == đầu ra C++ == ground truth chính xác trên MỌI điểm;
//   2. «st»: một luồng, xoay vòng `reps` lượt {cpp, rust} (thứ tự xoay theo lượt, như measure_rr của phase5_bench), lấy lượt nhanh nhất;
//   3. «mt»: T luồng, cùng sơ đồ chia khúc động cho cả hai bên (bộ đếm nguyên tử, khúc 16384 điểm), xoay vòng như trên.
// Biên dịch hai lần (g++-13 và clang++-17, scripts/build.sh): engine C++ đổi trình biên dịch, phần Rust giữ nguyên (cùng staticlib), nên
// số đo Rust ở hai lần chạy là mốc chung cho thấy phiên đo có trôi hay không.
#include <malloc.h>
#include <sys/utsname.h>
#include <x86intrin.h>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <ctime>
#include <fstream>
#include <functional>
#include <limits>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

#include "data_generator.hpp"
#include "pip/core/accelerated_pip.hpp"
#include "pip/dggs/tri_state_grid.hpp"
#include "pip/index/stage2_kernel.hpp"
#include "polygon_io.hpp"

using namespace pip;

// ------------------------------------------------------------------------------------------------------- giao diện C của pip_rs
extern "C" {
struct PipRsIndex;
struct PipRsIndexDesc {
  std::int32_t res;
  std::uint8_t stage1;
  std::size_t n_blocks;
  const CellBlockTable::Entry* blocks;
  std::size_t n_groups;
  std::size_t n_fallback;
  const std::uint64_t* fallback;
  std::size_t n_recs;
  std::size_t rec_size;
  const FastBoundaryStore::Rec* recs;
  std::size_t n_soa;
  const double* x0;
  const double* y0;
  const double* x1;
  const double* y1;
  std::size_t n_rings;
  const std::size_t* ring_len;
  const double* ring_xy;
};
PipRsIndex* pip_rs_index_new(const PipRsIndexDesc* d);
void pip_rs_index_free(PipRsIndex* p);
void pip_rs_contains_batch(const PipRsIndex* p, const double* lon, const double* lat, std::size_t n, std::uint8_t* out);
void pip_rs_contains_batch_mt(const PipRsIndex* p, const double* lon, const double* lat, std::size_t n, std::uint8_t* out,
                              std::uint32_t threads, std::size_t chunk);
void pip_rs_encode(const PipRsIndex* p, const double* lon, const double* lat, std::size_t n, std::uint64_t* cells);
std::size_t pip_rs_memory_bytes(const PipRsIndex* p);
std::size_t pip_rs_block_layout(const PipRsIndex* p, std::uint64_t* slots, std::uint64_t* keys, std::size_t cap);
int pip_rs_avx2();
const char* pip_rs_version();
}

// Bố cục mà phía Rust giả định (store.rs, block_table.rs kiểm cùng các số này lúc biên dịch).
static_assert(sizeof(FastBoundaryStore::Rec) == 128);
static_assert(offsetof(FastBoundaryStore::Rec, m_in) == 32);
static_assert(offsetof(FastBoundaryStore::Rec, n_edges) == 48);
static_assert(offsetof(FastBoundaryStore::Rec, u0) == 56);
static_assert(offsetof(FastBoundaryStore::Rec, sub_g) == 58);
static_assert(offsetof(FastBoundaryStore::Rec, inl) == 64);
static_assert(offsetof(FastBoundaryStore::ManyDir, inv_w) == 40);
static_assert(sizeof(CellBlockTable::Entry) == 32);

namespace {

using clk = std::chrono::steady_clock;
constexpr std::size_t kMillion = 1'000'000;
constexpr std::size_t kMtChunk = 16384;

double now_s() { return std::chrono::duration<double>(clk::now().time_since_epoch()).count(); }

// Xung nhịp lõi ước lượng (GHz): chuỗi phụ thuộc imul + add 4 chu kỳ/vòng, lần nhanh nhất của 3 lượt (như phase5_bench).
volatile std::uint64_t g_canary_sink = 0;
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
  g_canary_sink = x;
  return best;
}

std::string cpu_model() {
  std::ifstream f("/proc/cpuinfo");
  for (std::string line; std::getline(f, line);)
    if (line.rfind("model name", 0) == 0) return line.substr(line.find(':') + 2);
  return "?";
}

std::string compiler_id() {
#if defined(__clang__)
  std::string id = "clang";
#else
  std::string id = "gcc";
#endif
  const std::string flavor = RS_COMPARE_FLAVOR;
  return flavor.empty() ? id : id + "-" + flavor;
}
std::string cxx_flags() {
  const std::string f = RS_COMPARE_FLAVOR;
  return std::string("-O3 -DNDEBUG -ffp-contract=off -mpopcnt") + (f == "native" ? " -march=native" : "") + (f == "lto" ? " -flto" : "");
}
std::string rust_flags() {
  const std::string f = RS_COMPARE_FLAVOR;
  if (f == "rsnolto") return "opt-level=3, lto=false, codegen-units=16 (hồ sơ release mặc định của cargo), target-feature=+popcnt";
  return std::string("opt-level=3, lto=fat, codegen-units=1, ") + (f == "native" ? "target-cpu=native" : "target-feature=+popcnt");
}
std::string compiler_full() {
#if defined(__clang__)
  return std::string("clang++ ") + __clang_version__;
#else
  return std::string("g++ ") + __VERSION__;
#endif
}

// ---------------------------------------------------------------------------------------------------------- dữ liệu
struct Workload {
  std::string kind;
  std::vector<double> lon, lat;
  std::size_t size() const { return lon.size(); }
};

Workload make_workload(const std::string& kind, const Polygon& poly, std::size_t n, std::uint64_t seed) {
  Workload w;
  w.kind = kind;
  w.lon.resize(n);
  w.lat.resize(n);
  if (kind == "uniform") gen::fill_uniform_soa(poly.bbox(), n, seed, w.lon.data(), w.lat.data());
  else gen::fill_soa_from_points(gen::make_boundary_points_k(poly, n, seed, 3, 9), w.lon.data(), w.lat.data());
  for (std::size_t i = 0; i < n; ++i)
    if (!(w.lon[i] >= -180.0 && w.lon[i] <= 180.0 && w.lat[i] >= -90.0 && w.lat[i] <= 90.0))
      throw std::runtime_error("điểm ngoài miền lon/lat trong khối lượng " + kind);
  return w;
}

std::vector<std::uint8_t> compute_truth(const AcceleratedPip& pip, const Workload& w) {
  std::vector<std::uint8_t> t(w.size());
  const unsigned nt = std::max(1U, std::thread::hardware_concurrency());
  const std::size_t chunk = (w.size() + nt - 1) / nt;
  std::vector<std::thread> th;
  for (unsigned i = 0; i < nt; ++i)
    th.emplace_back([&, i] {
      const std::size_t a = i * chunk, b = std::min(w.size(), a + chunk);
      for (std::size_t j = a; j < b; ++j) t[j] = pip.contains({w.lon[j], w.lat[j]}) ? 1 : 0;
    });
  for (auto& x : th) x.join();
  return t;
}

std::size_t count_diff(const std::vector<std::uint8_t>& a, const std::vector<std::uint8_t>& b, std::size_t n) {
  std::size_t d = 0;
  for (std::size_t i = 0; i < n; ++i) d += a[i] != b[i];
  return d;
}

// -------------------------------------------------------------------------------------------- chép chỉ mục C++ sang Rust
struct RsIndex {
  PipRsIndex* p = nullptr;
  std::size_t n_blocks = 0, n_fallback = 0, n_recs = 0, n_soa = 0;
  bool layout_same = false;
  RsIndex() = default;
  RsIndex(const RsIndex&) = delete;
  RsIndex& operator=(const RsIndex&) = delete;
  ~RsIndex() { pip_rs_index_free(p); }
};

std::unique_ptr<RsIndex> make_rs(const TriStateIndex& idx, const Polygon& poly) {
  if (idx.layout() != StoreLayout::Fast) throw std::logic_error("chỉ hỗ trợ layout Fast");
  auto rs = std::make_unique<RsIndex>();
  // Bảng khối: các khối theo thứ tự khe; số nhóm = groups_for(size, 0.7) như CellBlockTable::compact(), kiểm lại bằng số byte.
  std::vector<CellBlockTable::Entry> blocks;
  idx.for_each_block([&](const CellBlockTable::Entry& e) { blocks.push_back(e); });
  const std::size_t n_groups =
      std::max<std::size_t>(1, static_cast<std::size_t>(static_cast<double>(blocks.size()) / (0.7 * CellBlockTable::kGroup)) + 1);
  const std::size_t expect_bytes = (n_groups * CellBlockTable::kGroup * 2 + 63) / 64 * 64 + n_groups * CellBlockTable::kGroup * 32;
  if (expect_bytes != idx.block_table_bytes())
    throw std::runtime_error("bảng khối C++ không có số nhóm như dự kiến (" + std::to_string(idx.block_table_bytes()) + " byte)");
  // Ô Fallback: khối có bit Fallback, duyệt 49 ô con, giữ ô mà state_of báo Fallback.
  std::vector<std::uint64_t> fb;
  const CellBlockCodec& codec = idx.codec();
  for (const auto& e : blocks)
    if ((e.in_mask & CellBlockTable::kFallbackBit) != 0)
      for (unsigned l = 0; l < codec.block_size(); ++l) {
        const CellId c = codec.cell(e.key, l);
        if (idx.state_of(c) == CellState::Fallback) fb.push_back(c);
      }
  if (fb.size() != idx.stats().n_fallback) throw std::runtime_error("số ô Fallback không khớp");
  const FastBoundaryStore& fs = idx.fast_store();
  const std::size_t n_soa = fs.memory().ext_slots + s2::kSimdSlack;
  std::vector<std::size_t> lens;
  std::vector<double> xy;
  for (const auto& r : poly.rings) {
    lens.push_back(r.size());
    for (const Point& p : r) {
      xy.push_back(p.x);
      xy.push_back(p.y);
    }
  }
  PipRsIndexDesc d{};
  d.res = idx.res();
  d.stage1 = static_cast<std::uint8_t>(fs.options().stage1);
  d.n_blocks = blocks.size();
  d.blocks = blocks.data();
  d.n_groups = n_groups;
  d.n_fallback = fb.size();
  d.fallback = fb.data();
  d.n_recs = fs.size();
  d.rec_size = sizeof(FastBoundaryStore::Rec);
  d.recs = fs.size() != 0 ? &fs.rec(0) : nullptr;
  d.n_soa = n_soa;
  d.x0 = fs.x0();
  d.y0 = fs.y0();
  d.x1 = fs.x1();
  d.y1 = fs.y1();
  d.n_rings = lens.size();
  d.ring_len = lens.data();
  d.ring_xy = xy.data();
  rs->p = pip_rs_index_new(&d);
  if (rs->p == nullptr) throw std::runtime_error("pip_rs_index_new thất bại (bố cục bản ghi không khớp)");
  rs->n_blocks = blocks.size();
  rs->n_fallback = fb.size();
  rs->n_recs = fs.size();
  rs->n_soa = n_soa;
  // Bố cục bảng khối của Rust phải trùng thứ tự khe với C++ (cùng số nhóm + chèn theo thứ tự khe).
  std::vector<std::uint64_t> slots(blocks.size()), keys(blocks.size());
  const std::size_t nb = pip_rs_block_layout(rs->p, slots.data(), keys.data(), blocks.size());
  rs->layout_same = nb == blocks.size();
  for (std::size_t i = 0; rs->layout_same && i < nb; ++i) rs->layout_same = keys[i] == blocks[i].key;
  return rs;
}

// ---------------------------------------------------------------------------------------------------------- đo
using RunFn = std::function<void(const double*, const double*, std::size_t, std::uint8_t*)>;
struct Method {
  std::string name, lang;
  unsigned threads = 1;
  RunFn run;
};

void cpp_mt(const TriStateIndex& idx, const double* lon, const double* lat, std::size_t n, std::uint8_t* out, unsigned T,
            std::size_t chunk) {
  if (T <= 1) {
    idx.contains_batch(lon, lat, n, out, nullptr, true);
    return;
  }
  std::atomic<std::size_t> next{0};
  std::vector<std::thread> th;
  th.reserve(T);
  for (unsigned t = 0; t < T; ++t)
    th.emplace_back([&] {
      for (;;) {
        const std::size_t a = next.fetch_add(chunk, std::memory_order_relaxed);
        if (a >= n) break;
        const std::size_t b = std::min(n, a + chunk);
        idx.contains_batch(lon + a, lat + a, b - a, out + a, nullptr, true);
      }
    });
  for (auto& x : th) x.join();
}

struct Ctx {
  std::FILE* csv;
  std::string experiment, country, workload;
  int res;
  std::size_t cpp_bytes, rs_bytes;
  const std::vector<std::uint8_t>* truth;
};

// Xoay vòng: mỗi lượt chạy mọi phương pháp một lần, thứ tự xoay theo lượt; lấy lượt nhanh nhất của từng phương pháp.
void measure_rr(std::vector<Method>& ms, const Workload& w, int reps, Ctx& c) {
  const std::size_t m = ms.size(), n = w.size();
  std::vector<std::vector<std::uint8_t>> outs(m, std::vector<std::uint8_t>(n));
  for (std::size_t i = 0; i < m; ++i) ms[i].run(w.lon.data(), w.lat.data(), std::min<std::size_t>(n, 200000), outs[i].data());  // làm nóng
  std::vector<double> best(m, 1e300);
  const double c0 = canary_ghz();
  for (int r = 0; r < reps; ++r)
    for (std::size_t k = 0; k < m; ++k) {
      const std::size_t i = (k + static_cast<std::size_t>(r)) % m;
      const double t0 = now_s();
      ms[i].run(w.lon.data(), w.lat.data(), n, outs[i].data());
      best[i] = std::min(best[i], now_s() - t0);
    }
  const double c1 = canary_ghz();
  const std::vector<std::uint8_t>* cpp_out = nullptr;
  for (std::size_t i = 0; i < m; ++i)
    if (ms[i].lang == "cpp") cpp_out = &outs[i];
  const bool drift = std::fabs(c1 - c0) / std::min(c0, c1) > 0.15;
  for (std::size_t i = 0; i < m; ++i) {
    const std::size_t err = count_diff(outs[i], *c.truth, n);
    const std::size_t diff = cpp_out ? count_diff(outs[i], *cpp_out, n) : 0;
    const double mpts = static_cast<double>(n) / best[i] / 1e6;
    std::fprintf(c.csv, "%s,%s,%d,%s,%s,%s,%s,%u,%zu,%.6f,%.4f,%.3f,%.3f,%.3f,%.3f,%zu,%zu,%zu,%s\n", c.experiment.c_str(),
                 c.country.c_str(), c.res, c.workload.c_str(), ms[i].name.c_str(), ms[i].lang.c_str(), compiler_id().c_str(),
                 ms[i].threads, n, best[i], mpts, best[i] / static_cast<double>(n) * 1e9, 0.5 * (c0 + c1), std::min(c0, c1),
                 std::max(c0, c1), err, diff, ms[i].lang == "cpp" ? c.cpp_bytes : c.rs_bytes, drift ? "xung_nhip_doi_trong_phep_do" : "");
    std::printf("    %-5s %-4s T=%-2u %8.2f Mpts/s  (%.2f ns/điểm)  sai=%zu  khác_C++=%zu  canary %.2f–%.2f GHz%s\n", c.experiment.c_str(),
                ms[i].lang.c_str(), ms[i].threads, mpts, best[i] / static_cast<double>(n) * 1e9, err, diff, std::min(c0, c1),
                std::max(c0, c1), drift ? "  [!] xung nhịp đổi trong phép đo" : "");
  }
  std::fflush(c.csv);
  std::fflush(stdout);
}

struct Country {
  const char* code;
  int res;
};
const std::vector<Country> kReals = {{"VNM", 9}, {"NOR", 9}, {"IDN", 8}, {"CHL", 8}, {"USA", 6}, {"RUS", 6}, {"CAN", 8}};

std::vector<unsigned> parse_list(const std::string& s) {
  std::vector<unsigned> v;
  std::stringstream ss(s);
  for (std::string tok; std::getline(ss, tok, ',');)
    if (!tok.empty()) v.push_back(static_cast<unsigned>(std::stoul(tok)));
  return v;
}

}  // namespace

int main(int argc, char** argv) {
  std::string out = "results.csv", env = "env.txt", verify = "verify.csv", only;
  std::string data = std::string(std::getenv("HOME") ? std::getenv("HOME") : ".") + "/pip_data";
  bool quick = false, do_st = true, do_mt = true;
  int reps = 5;
  std::vector<unsigned> threads = {1, 2, 4, 6, 8, 12};
  for (int i = 1; i < argc; ++i) {
    const std::string a = argv[i];
    auto next = [&]() -> std::string {
      if (i + 1 >= argc) throw std::runtime_error("thiếu giá trị cho " + a);
      return argv[++i];
    };
    if (a == "--profile") quick = next() == "quick";
    else if (a == "--out") out = next();
    else if (a == "--env") env = next();
    else if (a == "--verify") verify = next();
    else if (a == "--data") data = next();
    else if (a == "--only") only = next();
    else if (a == "--reps") reps = std::stoi(next());
    else if (a == "--threads") threads = parse_list(next());
    else if (a == "--no-st") do_st = false;
    else if (a == "--no-mt") do_mt = false;
    else {
      std::fprintf(stderr,
                   "usage: rs_compare [--profile quick|full] [--out results.csv] [--env env.txt] [--verify verify.csv] [--data DIR] "
                   "[--only NAME] [--reps N] [--threads 1,2,4,...] [--no-st] [--no-mt]\n");
      return 2;
    }
  }
  if (quick) {
    if (reps == 5) reps = 2;
    threads = {1, 4, 12};
  }
  if (!s2::avx2_supported() || pip_rs_avx2() == 0) std::printf("CẢNH BÁO: CPU không có AVX2/FMA — so sánh này dành cho đường AVX2\n");

  const bool fresh_csv = !std::ifstream(out).good();
  std::FILE* csv = std::fopen(out.c_str(), "a");
  if (!csv) throw std::runtime_error("không mở được " + out);
  if (fresh_csv)
    std::fprintf(csv, "experiment,country,res,workload,method,lang,compiler,threads,n_points,best_s,mpts,ns_per_point,canary_ghz,canary_lo,"
                      "canary_hi,err_vs_truth,diff_vs_cpp,index_bytes,note\n");
  const bool fresh_ver = !std::ifstream(verify).good();
  std::FILE* ver = std::fopen(verify.c_str(), "a");
  if (!ver) throw std::runtime_error("không mở được " + verify);
  if (fresh_ver)
    std::fprintf(ver, "compiler,country,res,workload,n_points,enc_mismatch,cpp_err,rust_err,rust_vs_cpp,n_blocks,n_fallback,n_recs,n_soa,"
                      "block_layout_same,cpp_index_bytes,rust_index_bytes\n");

  {
    std::ofstream e(env, std::ios::app);
    const std::time_t t = std::time(nullptr);
    char ts[64];
    std::strftime(ts, sizeof ts, "%Y-%m-%d %H:%M:%S UTC", std::gmtime(&t));
    utsname u{};
    uname(&u);
    e << "=== rs_compare (" << compiler_id() << ") bắt đầu " << ts << "\n"
      << "cpu: " << cpu_model() << " (" << std::thread::hardware_concurrency() << " luồng phần cứng)\n"
      << "kernel: " << u.sysname << " " << u.release << "\n"
      << "engine C++: " << compiler_full() << ", " << cxx_flags() << "; kernel SIMD: " << s2::name(s2::resolve(s2::SimdLevel::Auto))
      << "\nengine Rust: " << pip_rs_version() << ", " << rust_flags() << "; kernel AVX2 qua #[target_feature]"
      << "\nprofile: " << (quick ? "quick" : "full") << ", reps " << reps << ", luồng mt:";
    for (unsigned t2 : threads) e << " " << t2;
    e << ", khúc mt " << kMtChunk << " điểm\nxung nhịp lõi ước lượng lúc bắt đầu: " << canary_ghz() << " GHz\n";
  }
  std::printf("rs_compare: engine C++ = %s | engine Rust = %s\n", compiler_full().c_str(), pip_rs_version());

  std::vector<Country> reals = kReals;
  if (quick) reals = {{"VNM", 9}, {"USA", 6}};
  for (const Country& ct : reals) {
    if (!only.empty() && only != ct.code) continue;
    const Polygon poly = load_polygon_txt(data + "/" + ct.code + ".txt");
    TriStateOptions opt;
    opt.layout = StoreLayout::Fast;  // như build_tri của phase5_bench; mọi tùy chọn khác là mặc định
    const double tb = now_s();
    const TriStateIndex idx = TriStateIndex::build(poly, ct.res, opt);
    const double build_s = now_s() - tb;
    const auto rs = make_rs(idx, poly);
    const std::size_t cpp_bytes = idx.memory_report().total(), rs_bytes = pip_rs_memory_bytes(rs->p);
    std::printf("\n-- %s (%zu đỉnh), res %d: dựng C++ %.2fs, %zu khối, %zu ô biên, %zu ô Fallback; chỉ mục C++ %zu B, Rust %zu B; "
                "bố cục bảng khối %s\n",
                ct.code, poly.num_vertices(), ct.res, build_s, rs->n_blocks, rs->n_recs, rs->n_fallback, cpp_bytes, rs_bytes,
                rs->layout_same ? "trùng" : "KHÁC");
    const AcceleratedPip exact(poly);
    for (const char* kind : {"uniform", "boundary"}) {
      const bool uni = std::string(kind) == "uniform";
      const std::size_t n = uni ? (quick ? kMillion : 10 * kMillion) : (quick ? 200000 : kMillion);
      const Workload w = make_workload(kind, poly, n, uni ? 101 : 102);
      const std::vector<std::uint8_t> truth = compute_truth(exact, w);
      // 1. kiểm encoder từng bit và đầu ra trên mọi điểm
      std::size_t enc_mm = 0;
      {
        std::vector<CellId> a(n), b(n);
        idx.encoder().encode(w.lon.data(), w.lat.data(), n, a.data());
        pip_rs_encode(rs->p, w.lon.data(), w.lat.data(), n, b.data());
        for (std::size_t i = 0; i < n; ++i) enc_mm += a[i] != b[i];
      }
      std::vector<std::uint8_t> oc(n), orr(n);
      idx.contains_batch(w.lon.data(), w.lat.data(), n, oc.data(), nullptr, true);
      pip_rs_contains_batch(rs->p, w.lon.data(), w.lat.data(), n, orr.data());
      const std::size_t cpp_err = count_diff(oc, truth, n), rs_err = count_diff(orr, truth, n), rs_vs = count_diff(orr, oc, n);
      std::fprintf(ver, "%s,%s,%d,%s,%zu,%zu,%zu,%zu,%zu,%zu,%zu,%zu,%zu,%d,%zu,%zu\n", compiler_id().c_str(), ct.code, ct.res, kind, n,
                   enc_mm, cpp_err, rs_err, rs_vs, rs->n_blocks, rs->n_fallback, rs->n_recs, rs->n_soa, rs->layout_same ? 1 : 0, cpp_bytes,
                   rs_bytes);
      std::fflush(ver);
      std::printf("  [%s] %zu điểm: encoder khác %zu ô; sai so với ground truth: C++ %zu, Rust %zu; Rust khác C++ %zu\n", kind, n, enc_mm,
                  cpp_err, rs_err, rs_vs);

      Ctx c{csv, "st", ct.code, kind, ct.res, cpp_bytes, rs_bytes, &truth};
      const TriStateIndex* ip = &idx;
      const PipRsIndex* rp = rs->p;
      if (do_st) {
        std::vector<Method> ms = {
            {"tristate_cpp", "cpp", 1, [ip](const double* x, const double* y, std::size_t m, std::uint8_t* o) { ip->contains_batch(x, y, m, o, nullptr, true); }},
            {"tristate_rust", "rust", 1, [rp](const double* x, const double* y, std::size_t m, std::uint8_t* o) { pip_rs_contains_batch(rp, x, y, m, o); }},
        };
        measure_rr(ms, w, reps, c);
      }
      if (do_mt) {
        c.experiment = "mt";
        for (unsigned T : threads) {
          std::vector<Method> ms = {
              {"tristate_cpp", "cpp", T,
               [ip, T](const double* x, const double* y, std::size_t m, std::uint8_t* o) { cpp_mt(*ip, x, y, m, o, T, kMtChunk); }},
              {"tristate_rust", "rust", T,
               [rp, T](const double* x, const double* y, std::size_t m, std::uint8_t* o) { pip_rs_contains_batch_mt(rp, x, y, m, o, T, kMtChunk); }},
          };
          measure_rr(ms, w, reps, c);
        }
      }
    }
  }
  std::fclose(csv);
  std::fclose(ver);
  {
    std::ofstream e(env, std::ios::app);
    const std::time_t t = std::time(nullptr);
    char ts[64];
    std::strftime(ts, sizeof ts, "%Y-%m-%d %H:%M:%S UTC", std::gmtime(&t));
    e << "kết thúc " << ts << ", xung nhịp lõi ước lượng: " << canary_ghz() << " GHz\n\n";
  }
  return 0;
}
