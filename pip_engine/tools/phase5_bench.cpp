// Benchmark Pha 5: RQ1–RQ4 → results.csv (schema cố định của kế hoạch + cột mở rộng ở cuối).
//
//   phase5_bench <e1|e2|e3|e4|e5|e6|e7|e8|all|bench|bench_res|bench_mt>... [--profile quick|full] [--out results.csv] [--data ~/pip_data] [--env env.txt] [--only NAME]
//   (--only NAME giới hạn các thí nghiệm lặp theo đa giác vào đúng một đa giác, vd. F10K hoặc USA — để điều tra / chạy lại cục bộ)
//
//   e1  RQ1a  thông lượng theo SỐ ĐỈNH (1K/10K/100K) × res {10,12}: Tri-State, Juhász, R-tree, slab, GEOS, ground truth
//   e2  RQ1b  thông lượng theo SỐ ĐIỂM (1M/10M/100M), đa giác 10K đỉnh
//   e3  RQ1c  thông lượng theo PHÂN PHỐI ĐIỂM (đều / cụm Gaussian / bám biên 1e-3…1e-9)
//   e4  RQ2   độ chính xác (FPR/FNR) theo res 7…12: Tri-State vs Juhász, GEOS làm oracle độc lập
//   e5  RQ3   bộ nhớ theo số đỉnh (1K…300K): Tri-State (Fast / Compact+Rank/Select / Compact+CSR) vs R-tree vs bảng băm DGGS vs …
//   e6  RQ4   ablation: Stage 1, SIMD Stage 2, encoder, bitvector vs CSR, bố cục, pipeline
//   e7  RQ1   dữ liệu thật (Natural Earth, 7 quốc gia) ở res như Pha 4
//   e8        hiệu năng bộ dựng chỉ mục (ghi <out>_build.csv)
//   bench     BENCHMARK CHUẨN cố định (phiên bản 3, §30): Tri-State vs Juhász vs GEOS vs S2 (SI1, khi build với PIP_WITH_S2), 7 quốc gia,
//             điểm đều trong hộp bao + điểm đều trong đa giác + điểm sát biên; thêm hai phép kiểm công bằng: Tri-State phẳng (tắt lưới thô)
//             và Juhász với bảng tối ưu (scripts/run_benchmark.sh)
//   bench_res đánh đổi theo res cho VNM (res 7…10): Tri-State vs Juhász (bảng của bài và bảng tối ưu), GEOS làm mốc và oracle
//   (bench / bench_res không nằm trong «all»)
//
// «tristate» dùng cấu hình mặc định hiện hành (gồm các tối ưu §12). e1/e3/e4/e7 đo thêm «tristate_phase5» = engine như lúc đo Pha 4–6
// (tắt lưới con, HeadPath::Call, kernel Skip, đường chính xác Expansion) trên CÙNG chỉ mục, để so trước/sau trong cùng phiên (§12.5).
//
// Quy ước đo (§30): một luồng; mỗi phép đo giữ thời gian của MỌI lượt — throughput_mpts là TRUNG VỊ, kèm lượt nhanh nhất (throughput_best)
// và tứ phân vị (throughput_q1 / _q3); số lượt cố định ở benchmark chuẩn, thích nghi theo thời gian ước tính ở e1–e8; cycles_per_point là
// số tick TSC (rdtsc, tần số cố định) chia số điểm — KHÔNG phải chu kỳ lõi thực (xung nhịp lõi đổi theo DVFS). Ground truth chính xác
// (AcceleratedPip, orient2d) chạy đa luồng ngoài vùng đo: toàn bộ điểm khi n <= 10M, ngược lại 1M điểm đầu (mẫu ngẫu nhiên độc lập).
#include <x86intrin.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <functional>
#include <limits>
#include <memory>
#include <string>
#include <thread>
#include <vector>

#include "data_generator.hpp"
#include "pip/core/accelerated_pip.hpp"
#include "pip/core/parallel.hpp"
#include "pip/dggs/h3_encoder.hpp"
#include "pip/dggs/tri_state_grid.hpp"
#include "pip/engine/juhasz_baseline.hpp"
#include "pip/engine/rtree_baseline.hpp"
#include "pip/engine/slab_baseline.hpp"
#include "pip/index/stage2_kernel.hpp"
#ifdef PIP_HAVE_GEOS
#include "pip/engine/geos_baseline.hpp"
#endif
#ifdef PIP_HAVE_S2
#include "s2_util.hpp"
#endif
#include <malloc.h>

#include "polygon_io.hpp"

using namespace pip;
using clk = std::chrono::steady_clock;

namespace {

constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr std::size_t kMillion = 1'000'000;

double now_s() { return std::chrono::duration<double>(clk::now().time_since_epoch()).count(); }

double calibrate_tsc_hz() {
  const double t0 = now_s();
  const std::uint64_t c0 = __rdtsc();
  while (now_s() - t0 < 0.2) {}
  const std::uint64_t c1 = __rdtsc();
  return static_cast<double>(c1 - c0) / (now_s() - t0);
}

// Ước lượng xung nhịp LÕI (GHz) tại thời điểm gọi: chuỗi phụ thuộc imul + add dài 4 chu kỳ/vòng (imul r64 = 3, add = 1 trên Zen 3 lẫn
// Intel Skylake…Golden Cove), lấy lần nhanh nhất của 3 lượt (~10 ms). TSC không đổi khi DVFS/boost, nên cycles_per_point (tick TSC) không
// cho biết lõi chạy nhanh hay chậm; lần chạy Pha 5 đầu tiên bị lẫn hai trạng thái (lõi 2.0 GHz rồi ~4.5 GHz giữa chừng, lệch ×2.2 mà
// không có dấu vết trong CSV) ⇒ ghi canary_ghz vào MỌI hàng để chênh lệch như vậy luôn nhìn thấy được.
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
    const double dt = now_s() - t0;
    best = std::max(best, 4.0 * static_cast<double>(n) / dt / 1e9);
  }
  g_canary_sink = x;
  return best;
}

std::size_t rss_bytes() {
  std::ifstream f("/proc/self/statm");
  std::size_t total = 0, res = 0;
  f >> total >> res;
  return res * 4096;
}
std::size_t settled_rss() {
  malloc_trim(0);
  return rss_bytes();
}

// ------------------------------------------------------------------------------------------------------------- CSV
struct Row {
  // 14 cột bắt buộc, đúng thứ tự của kế hoạch
  std::string method, encoder, simd;
  int res = 0;
  std::size_t n_vertices = 0, n_points = 0;
  double throughput_mpts = kNaN, cycles_per_point = kNaN, fpr = kNaN, fnr = kNaN;
  std::size_t ram_bytes = 0;
  double stage1_resolved_ratio = kNaN, fallback_ratio = kNaN;
  std::string ground_truth_mode;
  // cột mở rộng (thêm vào cuối, tương thích ngược)
  std::string experiment, workload, polygon, layout;
  double build_seconds = kNaN;
  std::size_t tp = 0, tn = 0, fp = 0, fn = 0;
  double enc_fallback_ratio = kNaN;
  long long vs_geos_mismatch = -1;
  std::size_t rss_delta_bytes = 0;
  double canary_ghz = kNaN;  // xung nhịp lõi ước lượng ngay trước/sau phép đo (xem canary_ghz())
  std::string note;
  unsigned threads = 1;  // số luồng của phép đo (bench_mt, §14); mọi thí nghiệm khác = 1
  // §30: throughput_mpts là trung vị các lượt; lượt nhanh nhất và tứ phân vị của thông lượng, số lượt
  double throughput_best = kNaN, throughput_q1 = kNaN, throughput_q3 = kNaN;
  int rounds = 0;
};

class Csv {
 public:
  explicit Csv(const std::string& path) : path_(path) {
    std::ifstream probe(path);
    const bool fresh = !probe.good() || probe.peek() == std::ifstream::traits_type::eof();
    if (!fresh) {  // nối vào tệp cũ: tệp phải cùng schema (cột threads thêm ở §14, cột trung vị / tứ phân vị ở §30)
      std::string header;
      std::getline(probe, header);
      if (!header.empty() && header.back() == '\r') header.pop_back();
      if (header.size() < 7 || header.compare(header.size() - 7, 7, ",rounds") != 0)
        throw std::runtime_error(path + " có schema cũ (thiếu cột rounds, §30): hãy ghi ra tệp mới");
    }
    out_.open(path, std::ios::app);
    if (!out_) throw std::runtime_error("không ghi được " + path);
    if (fresh)
      out_ << "method,encoder,simd,res,n_vertices,n_points,throughput_mpts,cycles_per_point,fpr,fnr,ram_bytes,stage1_resolved_ratio,"
              "fallback_ratio,ground_truth_mode,experiment,workload,polygon,layout,build_seconds,tp,tn,fp,fn,enc_fallback_ratio,"
              "vs_geos_mismatch,rss_delta_bytes,canary_ghz,note,threads,throughput_best,throughput_q1,throughput_q3,rounds\n";
  }
  void write(const Row& r) {
    out_ << r.method << ',' << r.encoder << ',' << r.simd << ',' << r.res << ',' << r.n_vertices << ',' << r.n_points << ',';
    num(r.throughput_mpts, 4);
    num(r.cycles_per_point, 2);
    num(r.fpr, 9);
    num(r.fnr, 9);
    out_ << r.ram_bytes << ',';
    num(r.stage1_resolved_ratio, 6);
    num(r.fallback_ratio, 9);
    out_ << r.ground_truth_mode << ',' << r.experiment << ',' << r.workload << ',' << r.polygon << ',' << r.layout << ',';
    num(r.build_seconds, 3);
    out_ << r.tp << ',' << r.tn << ',' << r.fp << ',' << r.fn << ',';
    num(r.enc_fallback_ratio, 9);
    if (r.vs_geos_mismatch >= 0) out_ << r.vs_geos_mismatch;
    out_ << ',' << r.rss_delta_bytes << ',';
    num(r.canary_ghz, 3);
    out_ << r.note << ',' << r.threads << ',';
    num(r.throughput_best, 4);
    num(r.throughput_q1, 4);
    num(r.throughput_q3, 4);
    out_ << r.rounds << '\n';
    out_.flush();
  }

 private:
  void num(double v, int prec) {
    if (!std::isnan(v)) {
      char buf[48];
      std::snprintf(buf, sizeof buf, "%.*g", prec + 3, v);
      out_ << buf;
    }
    out_ << ',';
  }
  std::string path_;
  std::ofstream out_;
};

// --------------------------------------------------------------------------------------------------------- dữ liệu
struct Dataset {
  std::string name;
  Polygon poly;
  std::size_t n_vertices = 0;
};

constexpr double kCx = 105.85, kCy = 21.03, kR = 0.05;  // đa giác tổng hợp cỡ thành phố (bán kính ~5.5 km), gần Hà Nội

Dataset make_synth(std::size_t v) {
  Dataset d;
  d.name = v >= 1000 && v % 1000 == 0 ? "F" + std::to_string(v / 1000) + "K" : "F" + std::to_string(v);
  d.poly = gen::make_fractal_polygon(v, 1000 + v, kCx, kCy, kR, 0.12, 2, std::max<std::size_t>(16, v / 50));
  d.n_vertices = d.poly.num_vertices();
  return d;
}

std::string g_data_dir;
std::string g_only;  // --only NAME: chỉ chạy đa giác có tên NAME (vd. F10K, USA) ở các thí nghiệm lặp theo đa giác; rỗng = tất cả
bool wanted(const std::string& name) { return g_only.empty() || g_only == name; }

Dataset load_real(const std::string& code) {
  Dataset d;
  d.name = code;
  d.poly = load_polygon_txt(g_data_dir + "/" + code + ".txt");
  d.n_vertices = d.poly.num_vertices();
  return d;
}

struct Workload {
  std::string name;
  std::vector<double> lon, lat;
  std::size_t size() const { return lon.size(); }
};

// exact: vị từ chính xác, chỉ cần cho «inside» (lấy mẫu loại bỏ; độc lập với mọi phương pháp được đo).
Workload make_workload(const std::string& kind, const Dataset& ds, std::size_t n, std::uint64_t seed, const AcceleratedPip* exact = nullptr) {
  Workload w;
  w.name = kind;
  w.lon.resize(n);
  w.lat.resize(n);
  if (kind == "uniform") {
    gen::fill_uniform_soa(ds.poly.bbox(), n, seed, w.lon.data(), w.lat.data());
  } else if (kind == "inside") {  // §22: điểm đều TRONG đa giác — không còn phần điểm ở xa mà lưới thô loại rất rẻ
    if (exact == nullptr) throw std::runtime_error("khối lượng 'inside' cần vị từ exact");
    auto keep = [exact](const double* x, const double* y, std::size_t m, std::uint8_t* k) {
      parallel_chunks(m, kParallelChunk, 0, [&](unsigned, std::size_t a, std::size_t b) {
        for (std::size_t i = a; i < b; ++i) k[i] = exact->contains({x[i], y[i]}) ? 1 : 0;
      });
    };
    gen::fill_uniform_inside_soa(ds.poly.bbox(), n, seed, keep, w.lon.data(), w.lat.data());
  } else if (kind == "cluster") {
    gen::fill_soa_from_points(gen::make_cluster_points(ds.poly, n, seed), w.lon.data(), w.lat.data());
  } else if (kind == "boundary") {  // 1e-3 … 1e-9 độ như kế hoạch (bộ kiểm exact mặc định dùng 1e-1 … 1e-14)
    gen::fill_soa_from_points(gen::make_boundary_points_k(ds.poly, n, seed, 3, 9), w.lon.data(), w.lat.data());
  } else {
    throw std::runtime_error("workload không rõ: " + kind);
  }
  // Điểm ngoài miền lon/lat hợp lệ nằm ngoài hợp đồng của engine (H3 gập kinh độ/vĩ độ nên khác ground truth phẳng): không bao giờ để lọt
  // vào phép đo. (NaN cũng bị bắt vì mọi so sánh với NaN đều sai.)
  std::size_t bad = 0, first = 0;
  for (std::size_t i = 0; i < w.size(); ++i)
    if (!(w.lon[i] >= -180.0 && w.lon[i] <= 180.0 && w.lat[i] >= -90.0 && w.lat[i] <= 90.0) && bad++ == 0) first = i;
  if (bad != 0)
    throw std::runtime_error("khối lượng '" + kind + "' của " + ds.name + " có " + std::to_string(bad) + " điểm ngoài miền lon/lat (đầu tiên: i=" +
                             std::to_string(first) + ", lon=" + std::to_string(w.lon[first]) + ", lat=" + std::to_string(w.lat[first]) + ")");
  return w;
}

struct Truth {
  std::vector<std::uint8_t> v;
  std::size_t n = 0, pos = 0, neg = 0;
  std::string mode;
};

Truth compute_truth(const AcceleratedPip& pip, const Workload& w, std::size_t cap) {
  Truth t;
  t.n = std::min(w.size(), cap);
  t.mode = t.n == w.size() ? "exact_all" : "exact_sample" + std::to_string(t.n / kMillion) + "M";
  t.v.resize(t.n);
  const unsigned nt = std::max(1U, std::thread::hardware_concurrency());
  const std::size_t chunk = (t.n + nt - 1) / nt;
  std::vector<std::thread> th;
  for (unsigned i = 0; i < nt; ++i)
    th.emplace_back([&, i] {
      const std::size_t a = i * chunk, b = std::min(t.n, a + chunk);
      for (std::size_t j = a; j < b; ++j) t.v[j] = pip.contains({w.lon[j], w.lat[j]}) ? 1 : 0;
    });
  for (auto& x : th) x.join();
  for (std::size_t i = 0; i < t.n; ++i) (t.v[i] ? t.pos : t.neg)++;
  return t;
}

// ------------------------------------------------------------------------------------------------------ phép đo
using RunFn = std::function<void(const double*, const double*, std::size_t, std::uint8_t*)>;

struct Spec {
  std::string method, encoder = "none", simd = "none", layout = "-";
  int res = 0;
  std::size_t ram_bytes = 0, rss_delta = 0;
  double build_seconds = kNaN;
  RunFn run;
  std::size_t cap = std::numeric_limits<std::size_t>::max();  // giới hạn số điểm (phương pháp quá chậm)
  unsigned threads = 1;                                        // số luồng của run (bench_mt, §14)
  std::function<void(const Workload&, std::size_t, Row&)> stats;  // điền stage1/fallback (tùy chọn)
};

struct Ctx {
  Ctx(Csv* c, std::string e, const Dataset* d, const Workload* w, const Truth* t, std::vector<std::uint8_t>* o,
      std::vector<std::uint8_t>* g, double hz)
      : csv(c), experiment(std::move(e)), ds(d), wl(w), truth(t), out(o), geos_out(g), tsc_hz(hz) {}
  Csv* csv;
  std::string experiment;
  const Dataset* ds;
  const Workload* wl;
  const Truth* truth;
  std::vector<std::uint8_t>* out;
  std::vector<std::uint8_t>* geos_out;  // đầu ra của GEOS trên cùng khối lượng (oracle độc lập)
  double tsc_hz;
  std::vector<std::uint8_t> geos_store;  // nơi giữ bản sao đầu ra GEOS (geos_out trỏ vào đây)
};

// Thời gian (giây) và số tick TSC của từng lượt đo một phương pháp.
struct Rounds {
  std::vector<double> secs;
  std::vector<std::uint64_t> ticks;
  void add(double s, std::uint64_t t) {
    secs.push_back(s);
    ticks.push_back(t);
  }
};

void finish_row(const Spec& s, Ctx& c, std::size_t n, const Rounds& rounds, double canary0, double canary1, const std::vector<std::uint8_t>& out);

void measure(const Spec& s, Ctx& c) {
  const Workload& w = *c.wl;
  const std::size_t n = std::min(w.size(), s.cap);
  std::vector<std::uint8_t>& out = *c.out;
  const std::size_t wn = std::min<std::size_t>(n, 200000);
  double t0 = now_s();
  s.run(w.lon.data(), w.lat.data(), wn, out.data());  // làm nóng
  const double warm = now_s() - t0;
  const double est = warm * static_cast<double>(n) / static_cast<double>(wn);
  const int reps = est < 1.0 ? 5 : (est < 5.0 ? 3 : (est < 30.0 ? 2 : 1));
  const double canary0 = canary_ghz();
  Rounds rounds;
  for (int r = 0; r < reps; ++r) {
    t0 = now_s();
    const std::uint64_t k0 = __rdtsc();
    s.run(w.lon.data(), w.lat.data(), n, out.data());
    const std::uint64_t k1 = __rdtsc();
    rounds.add(now_s() - t0, k1 - k0);
  }
  const double canary1 = canary_ghz();
  finish_row(s, c, n, rounds, canary0, canary1, out);
}

// Đo xoay vòng (benchmark chuẩn, «bench»): mỗi lượt chạy mọi phương pháp một lần, thứ tự xoay theo lượt; giữ thời gian mọi lượt của
// từng phương pháp (trung vị và tứ phân vị, §30). Xung nhịp trôi trong phiên (laptop, §12.2) vì thế rơi đều lên mọi phương pháp thay vì dồn vào phương pháp đo sau cùng
// như measure(). Mỗi phương pháp có bộ đệm đầu ra riêng; GEOS (nếu có trong danh sách) làm oracle độc lập cho các phương pháp còn lại.
void measure_rr(std::vector<Spec>& specs, Ctx& c, int reps) {
  const Workload& w = *c.wl;
  const std::size_t m = specs.size();
  std::vector<std::uint8_t>* const given_geos = c.geos_out;  // đầu ra GEOS đo ở lượt trước trên cùng khối lượng (bench_res), nếu có
  std::vector<std::vector<std::uint8_t>> outs(m, std::vector<std::uint8_t>(w.size()));
  std::vector<std::size_t> ns(m);
  for (std::size_t i = 0; i < m; ++i) {
    ns[i] = std::min(w.size(), specs[i].cap);
    specs[i].run(w.lon.data(), w.lat.data(), std::min<std::size_t>(ns[i], 200000), outs[i].data());  // làm nóng
  }
  std::vector<Rounds> rounds(m);
  const double canary0 = canary_ghz();
  for (int r = 0; r < reps; ++r)
    for (std::size_t k = 0; k < m; ++k) {
      const std::size_t i = (k + static_cast<std::size_t>(r)) % m;
      const double t0 = now_s();
      const std::uint64_t k0 = __rdtsc();
      specs[i].run(w.lon.data(), w.lat.data(), ns[i], outs[i].data());
      const std::uint64_t k1 = __rdtsc();
      rounds[i].add(now_s() - t0, k1 - k0);
    }
  const double canary1 = canary_ghz();
  std::vector<std::uint8_t>* geos = given_geos;
  for (std::size_t i = 0; i < m; ++i)
    if (specs[i].method == "geos") {
      c.geos_store.assign(outs[i].begin(), outs[i].begin() + static_cast<std::ptrdiff_t>(std::min(c.truth->n, ns[i])));
      geos = &c.geos_store;
    }
  for (std::size_t i = 0; i < m; ++i) {
    c.geos_out = specs[i].method == "geos" ? nullptr : geos;
    finish_row(specs[i], c, ns[i], rounds[i], canary0, canary1, outs[i]);
  }
  c.geos_out = given_geos;
}

// Điền một hàng kết quả rồi ghi ra CSV: thông lượng (trung vị các lượt, kèm lượt nhanh nhất và tứ phân vị; tick TSC của lượt trung vị),
// độ chính xác trên phần có ground truth (`out` là đầu ra của một lượt đủ n điểm), số điểm khác GEOS (nếu c.geos_out khác null) và thống kê
// đường đi (nếu spec có).
void finish_row(const Spec& s, Ctx& c, std::size_t n, const Rounds& rounds, double canary0, double canary1, const std::vector<std::uint8_t>& out) {
  const Workload& w = *c.wl;
  Row r;
  r.canary_ghz = 0.5 * (canary0 + canary1);
  if (std::fabs(canary1 - canary0) > 0.15 * std::max(canary0, canary1)) r.note = "xung_nhip_doi_trong_phep_do";
  r.method = s.method;
  r.encoder = s.encoder;
  r.simd = s.simd;
  r.res = s.res;
  r.n_vertices = c.ds->n_vertices;
  r.n_points = n;
  {
    std::vector<std::size_t> ord(rounds.secs.size());
    for (std::size_t k = 0; k < ord.size(); ++k) ord[k] = k;
    std::sort(ord.begin(), ord.end(), [&](std::size_t a, std::size_t b) { return rounds.secs[a] > rounds.secs[b]; });  // thông lượng tăng dần
    auto tp = [&](std::size_t k) { return static_cast<double>(n) / rounds.secs[ord[k]] / 1e6; };
    auto q = [&](double f) {  // tứ phân vị của thông lượng, nội suy tuyến tính
      const double x = f * static_cast<double>(ord.size() - 1);
      const std::size_t k = static_cast<std::size_t>(x);
      return k + 1 < ord.size() ? tp(k) + (x - static_cast<double>(k)) * (tp(k + 1) - tp(k)) : tp(ord.size() - 1);
    };
    r.throughput_mpts = q(0.5);
    r.throughput_q1 = q(0.25);
    r.throughput_q3 = q(0.75);
    r.throughput_best = tp(ord.size() - 1);
    r.rounds = static_cast<int>(ord.size());
    r.cycles_per_point = static_cast<double>(rounds.ticks[ord[ord.size() / 2]]) / static_cast<double>(n);
  }
  r.ram_bytes = s.ram_bytes;
  r.ground_truth_mode = c.truth->mode;
  r.experiment = c.experiment;
  r.workload = w.name;
  r.polygon = c.ds->name;
  r.layout = s.layout;
  r.build_seconds = s.build_seconds;
  r.rss_delta_bytes = s.rss_delta;
  r.threads = s.threads;
  // độ chính xác trên phần có ground truth (đầu ra của lượt cuối có n điểm >= truth.n, trừ khi cap nhỏ hơn)
  const std::size_t m = std::min(c.truth->n, n);
  // Juhász xấp xỉ; S2 dùng cạnh trắc địa (mô hình khác vị từ phẳng): lệch ground truth của hai phương pháp này là kết quả đo, không phải lỗi.
  const bool exact_method = s.method.rfind("juhasz", 0) != 0 && s.method.rfind("s2_", 0) != 0;
  std::size_t tp = 0, tn = 0, fp = 0, fn = 0, vs_geos = 0, shown = 0;
  for (std::size_t i = 0; i < m; ++i) {
    const bool t = c.truth->v[i] != 0, o = out[i] != 0;
    (t ? (o ? tp : fn) : (o ? fp : tn))++;
    if (c.geos_out != nullptr) vs_geos += (*c.geos_out)[i] != out[i];
    if (exact_method && t != o && shown++ < 3)  // phương pháp exact mà lệch ground truth: in điểm để điều tra (không bao giờ mong đợi)
      std::printf("  !! lệch ground truth tại i=%zu: lon=%.17g lat=%.17g truth=%d got=%d geos=%s\n", i, w.lon[i], w.lat[i], static_cast<int>(t),
                  static_cast<int>(o), c.geos_out ? (((*c.geos_out)[i] != 0) ? "1" : "0") : "-");
  }
  r.tp = tp;
  r.tn = tn;
  r.fp = fp;
  r.fn = fn;
  r.fpr = tn + fp ? static_cast<double>(fp) / static_cast<double>(tn + fp) : kNaN;
  r.fnr = tp + fn ? static_cast<double>(fn) / static_cast<double>(tp + fn) : kNaN;
  if (c.geos_out != nullptr) r.vs_geos_mismatch = static_cast<long long>(vs_geos);
  if (s.stats) s.stats(w, std::min<std::size_t>(n, 2 * kMillion), r);
  c.csv->write(r);
  std::printf("  %-26s %-10s %-6s %-8s res=%-2d %9.3f Mpts/s %8.1f tick/pt  FPR=%.3g FNR=%.3g  ram=%.2f MB%s\n", (r.threads > 1 ? r.method + " T=" + std::to_string(r.threads) : r.method).c_str(),
              r.encoder.c_str(), r.simd.c_str(), r.workload.c_str(), r.res, r.throughput_mpts, r.cycles_per_point,
              std::isnan(r.fpr) ? 0.0 : r.fpr, std::isnan(r.fnr) ? 0.0 : r.fnr, static_cast<double>(r.ram_bytes) / 1e6,
              r.vs_geos_mismatch > 0 ? (exact_method ? "  <-- LỆCH GEOS (phương pháp exact!)" : "  (khác GEOS: Juhász không exact)") : "");
  std::fflush(stdout);
}

// ------------------------------------------------------------------------------------------- tập baseline / chỉ mục
struct Baselines {
  std::unique_ptr<EdgeRTree> rtree;
  std::unique_ptr<SlabBaseline> slab_scalar, slab_avx2, slab_avx512;
  std::unique_ptr<AcceleratedPip> exact;
#ifdef PIP_HAVE_GEOS
  std::unique_ptr<GeosBaseline> geos;
#endif
  double t_rtree = kNaN, t_slab = kNaN, t_exact = kNaN, t_geos = kNaN;
  std::size_t rss_geos = 0, heap_geos = 0;
};

std::size_t heap_in_use() {  // byte đang cấp phát qua malloc/new (glibc): chính xác hơn RSS khi đo cấu trúc nhỏ
  const struct mallinfo2 m = mallinfo2();
  return m.uordblks + m.hblkhd;
}

Baselines build_baselines(const Dataset& ds, bool with_geos = true) {
  Baselines b;
  auto t = [&](auto&& f) {
    const double t0 = now_s();
    f();
    return now_s() - t0;
  };
  b.t_rtree = t([&] { b.rtree = std::make_unique<EdgeRTree>(ds.poly); });
  b.t_slab = t([&] {
    b.slab_scalar = std::make_unique<SlabBaseline>(ds.poly, s2::SimdLevel::Scalar);
    if (s2::avx2_supported()) b.slab_avx2 = std::make_unique<SlabBaseline>(ds.poly, s2::SimdLevel::Avx2);
    if (s2::avx512_supported()) b.slab_avx512 = std::make_unique<SlabBaseline>(ds.poly, s2::SimdLevel::Avx512);
  });
  b.t_exact = t([&] { b.exact = std::make_unique<AcceleratedPip>(ds.poly); });
#ifdef PIP_HAVE_GEOS
  if (with_geos) {
    const std::size_t rss0 = settled_rss(), heap0 = heap_in_use();
    b.t_geos = t([&] { b.geos = std::make_unique<GeosBaseline>(ds.poly); });
    const std::size_t rss1 = settled_rss(), heap1 = heap_in_use();
    b.rss_geos = rss1 > rss0 ? rss1 - rss0 : 0;
    b.heap_geos = heap1 > heap0 ? heap1 - heap0 : 0;
    if (!b.geos->valid()) std::printf("  CẢNH BÁO: hình học GEOS của %s không hợp lệ (%s)\n", ds.name.c_str(), b.geos->type_name().c_str());
  }
#else
  (void)with_geos;
#endif
  return b;
}

std::vector<Spec> baseline_specs(const Baselines& b, bool include_exact = true, bool include_geos = true) {
  std::vector<Spec> v;
#ifdef PIP_HAVE_GEOS
  if (include_geos && b.geos) {
    Spec s;
    s.method = "geos";
    s.ram_bytes = b.heap_geos;  // GEOS không có API đo kích thước: heap tăng thêm khi dựng hình học + prepare + bộ định vị (mallinfo2)
    s.rss_delta = b.rss_geos;
    s.build_seconds = b.t_geos;
    const GeosBaseline* g = b.geos.get();
    s.run = [g](const double* x, const double* y, std::size_t n, std::uint8_t* o) { g->contains_batch(x, y, n, o); };
    v.push_back(std::move(s));
  }
#else
  (void)include_geos;
#endif
  {
    Spec s;
    s.method = "rtree";
    s.ram_bytes = b.rtree->bytes();
    s.build_seconds = b.t_rtree;
    const EdgeRTree* t = b.rtree.get();
    s.run = [t](const double* x, const double* y, std::size_t n, std::uint8_t* o) { t->contains_batch(x, y, n, o); };
    v.push_back(std::move(s));
  }
  for (const SlabBaseline* sb : {b.slab_scalar.get(), b.slab_avx2.get(), b.slab_avx512.get()}) {
    if (sb == nullptr) continue;
    Spec s;
    s.method = "slab";
    s.simd = s2::name(sb->level());
    s.ram_bytes = sb->bytes();
    s.build_seconds = b.t_slab;
    s.run = [sb](const double* x, const double* y, std::size_t n, std::uint8_t* o) { sb->contains_batch(x, y, n, o); };
    v.push_back(std::move(s));
  }
  if (include_exact) {  // chính ground truth (x-bucket + orient2d chính xác cho mọi cạnh x-active), đo trên tối đa 2M điểm
    Spec s;
    s.method = "exact_scalar";
    s.ram_bytes = b.exact->index().bytes();
    s.build_seconds = b.t_exact;
    s.cap = 2 * kMillion;
    const AcceleratedPip* e = b.exact.get();
    s.run = [e](const double* x, const double* y, std::size_t n, std::uint8_t* o) {
      for (std::size_t i = 0; i < n; ++i) o[i] = e->contains({x[i], y[i]}) ? 1 : 0;
    };
    v.push_back(std::move(s));
  }
  return v;
}

#ifdef PIP_HAVE_S2
// §30: S2ShapeIndex (tối đa 1 cạnh mỗi ô chỉ mục — SI1 của ACT, nhanh nhất trên NYC) + S2ContainsPointQuery (CLOSED) cho một đa giác.
struct S2Base {
  std::unique_ptr<MutableS2ShapeIndex> index;
  double build_seconds = kNaN;
  std::size_t heap = 0;
};

S2Base build_s2(const Dataset& ds) {
  S2Base b;
  malloc_trim(0);
  const std::size_t h0 = heap_in_use();
  const double t0 = now_s();
  MutableS2ShapeIndex::Options io;
  io.set_max_edges_per_cell(1);
  b.index = std::make_unique<MutableS2ShapeIndex>(io);
  bool ok = true;
  b.index->Add(std::make_unique<S2Polygon::OwningShape>(s2util::make_polygon(ds.poly, ok)));
  b.index->ForceBuild();
  b.build_seconds = now_s() - t0;
  malloc_trim(0);
  const std::size_t h1 = heap_in_use();
  b.heap = h1 > h0 ? h1 - h0 : 0;
  if (!ok) std::printf("  CẢNH BÁO: S2Builder không dựng được %s\n", ds.name.c_str());
  return b;
}

// Như ACT, S2 nhận S2Point tính sẵn NGOÀI phép đo (có lợi cho S2: mọi phương pháp khác đọc lon/lat thô trong phép đo). run nhận con trỏ vào
// w.lon (cả khi bị chia khúc), nên vị trí trong khối lượng = x − w.lon.data().
Spec s2_spec(const S2Base& b, const Workload& w) {
  auto pts = std::make_shared<std::vector<S2Point>>(w.size());
  for (std::size_t i = 0; i < w.size(); ++i) (*pts)[i] = s2util::to_point(w.lon[i], w.lat[i]);
  Spec s;
  s.method = "s2_si1";
  s.ram_bytes = b.heap;  // heap tăng thêm khi dựng S2Polygon + chỉ mục (mallinfo2), như GEOS
  s.build_seconds = b.build_seconds;
  const MutableS2ShapeIndex* idx = b.index.get();
  const double* base = w.lon.data();
  s.run = [pts, idx, base](const double* x, const double*, std::size_t n, std::uint8_t* o) {
    const S2Point* p = pts->data() + (x - base);
    S2ContainsPointQuery<MutableS2ShapeIndex> q(idx, S2ContainsPointQueryOptions(S2VertexModel::CLOSED));
    for (std::size_t i = 0; i < n; ++i) o[i] = q.Contains(p[i]) ? 1 : 0;
  };
  return s;
}
#endif

struct Tri {
  std::unique_ptr<TriStateIndex> idx;
  std::unique_ptr<JuhaszBaseline> juh;        // bảng băm như bài (JuhaszTable::Paper)
  std::unique_ptr<JuhaszBaseline> juh_tuned;  // §22: cùng tập ô, bảng chỉ khóa + tra theo lô có prefetch (JuhaszTable::Tuned)
  double build_seconds = kNaN;
  int res = 0;
};

bool g_coarse = true;  // --no-coarse: chỉ mục không dựng lưới thô (§17), tức Tri-State phẳng như §1–§16

Tri build_tri(const Dataset& ds, int res, bool retain, bool with_juhasz = true) {
  Tri t;
  t.res = res;
  TriStateOptions opt;
  opt.layout = StoreLayout::Succinct;  // build_seconds là thời gian dựng của bố cục đường chính (§21)
  opt.coarse = g_coarse;
  opt.retain_reference = true;  // tri_spec đổi cấu hình bằng reflatten nên luôn cần bản tham chiếu (retain chỉ còn để tương thích chữ ký)
  (void)retain;
  const double t0 = now_s();
  t.idx = std::make_unique<TriStateIndex>(TriStateIndex::build(ds.poly, res, opt));
  t.build_seconds = now_s() - t0;
  if (with_juhasz) {
    t.juh = std::make_unique<JuhaszBaseline>(*t.idx, res);
    t.juh_tuned = std::make_unique<JuhaszBaseline>(*t.idx, res, JuhaszTable::Tuned);
  }
  return t;
}

// Thống kê đường đi trên mẫu: tỉ lệ Stage 1 phân định (trong các điểm vào ô biên), tỉ lệ lane exact-fallback ở Stage 2
// (cạnh x-active mà bộ lọc tĩnh không chắc chắn ⇒ phải gọi orient2d chính xác / số cạnh x-active được đánh giá) và tỉ lệ fallback encoder.
void tri_stats(const TriStateIndex& idx, bool vec_encoder, const Workload& w, std::size_t m, Row& r) {
  std::vector<std::uint8_t> out(m);
  std::vector<QueryPath> paths(m);
  EncodeStats es;
  idx.contains_batch(w.lon.data(), w.lat.data(), m, out.data(), paths.data(), vec_encoder, vec_encoder ? &es : nullptr);
  std::size_t s1 = 0, s2n = 0;
  for (QueryPath p : paths) {
    s1 += p == QueryPath::Stage1In || p == QueryPath::Stage1Out;
    s2n += p == QueryPath::Stage2;
  }
  r.stage1_resolved_ratio = s1 + s2n ? static_cast<double>(s1) / static_cast<double>(s1 + s2n) : kNaN;
  r.enc_fallback_ratio = vec_encoder ? es.fallback_rate() : 0.0;
  if (idx.layout() == StoreLayout::Compact) return;
  std::vector<CellId> cells(m);
  idx.encoder().encode(w.lon.data(), w.lat.data(), m, cells.data());
  std::uint64_t active = 0, unsure = 0;
  for (std::size_t i = 0; i < m; ++i) {
    if (paths[i] != QueryPath::Stage2) continue;
    const std::size_t k = idx.boundary_index_of(cells[i]);
    if (k == TriStateIndex::kNoBoundary) continue;
    const double px = w.lon[i], py = w.lat[i];
    auto count = [&](const double* e) {  // đúng các cạnh Stage 2 quét (gồm lưới con nếu bật)
      if (e[0] <= px && px <= e[2]) {
        ++active;
        unsure += (s2::edge_flags(e, px, py) & 2U) != 0;
      }
    };
    if (idx.layout() == StoreLayout::Fast) idx.fast_store().for_each_scanned_edge(k, {px, py}, count);
    else idx.succinct_store().for_each_scanned_edge(k, {px, py}, count);
  }
  r.fallback_ratio = active ? static_cast<double>(unsure) / static_cast<double>(active) : 0.0;
}

// Cấu hình một biến thể của Tri-State (đổi kho / encoder / chế độ lô trên CÙNG chỉ mục bằng reflatten, không dựng lại).
struct Variant {
  std::string method;
  StoreLayout layout = StoreLayout::Succinct;  // §21: bố cục của đường chính
  Stage1Mode s1 = Stage1Mode::Auto;
  s2::SimdLevel simd = s2::SimdLevel::Auto;
  BoundaryStore::Scheme scheme = BoundaryStore::Scheme::Succinct;
  BatchMode batch = BatchMode::Staged;
  EncoderBackend enc_backend = EncoderBackend::Auto;
  bool libh3 = false;
  // Engine như lúc đo Pha 4–6, tức trước mọi tối ưu §12: không lưới con (§12.2), tầng C gọi query_head ngoài dòng (HeadPath::Call),
  // kernel quét Skip (§12.4) và đường chính xác Expansion (§12.1). Đo cùng phiên với bản mặc định để so trước/sau mà không trộn phiên.
  bool phase5_engine = false;
};

// Tri-State «toàn vô hướng»: encoder scalar + FMA phần cứng và Stage 2 vô hướng; cùng bố cục, Stage 1 tự động và pipeline lô như bản
// đầy đủ. Là đường cơ sở scalar công bằng cho mọi tỉ số «SIMD ×» và cho so sánh scalar-với-scalar với slab (plan: «scalar + AVX2»).
Variant scalar_variant() {
  return {"tristate_scalar", StoreLayout::Succinct, Stage1Mode::Auto, s2::SimdLevel::Scalar, BoundaryStore::Scheme::Succinct, BatchMode::Staged,
          EncoderBackend::ScalarFma};
}

// Chỉ khi CPU có AVX-512 (Pha 5b): «tristate» mặc định (SimdLevel::Auto, encoder Auto) tự chọn AVX-512, nên cần thêm bản ÉP AVX2 (cả encoder
// lẫn Stage 2) đo CÙNG PHIÊN để so AVX-512 với AVX2 trên cùng phần cứng. Phải gọi SAU khi các bản dùng cấu hình Auto đã đo xong (đổi cấu hình chỉ mục).
Variant avx2_variant() {
  return {"tristate_avx2", StoreLayout::Succinct, Stage1Mode::Auto, s2::SimdLevel::Avx2, BoundaryStore::Scheme::Succinct, BatchMode::Staged,
          EncoderBackend::Avx2};
}

// Engine Pha 4–6 (xem Variant::phase5_engine; bố cục Fast như lúc đó). Như mọi biến thể khác, tri_spec cấu hình lại chỉ mục ⇒ đo sau các bản
// dùng cấu hình mặc định.
Variant phase5_variant() {
  Variant v{"tristate_phase5", StoreLayout::Fast};
  v.phase5_engine = true;
  return v;
}

Spec tri_spec(Tri& t, const Variant& v) {
  TriStateIndex& idx = *t.idx;
  if (v.layout == StoreLayout::Fast) {
    FastBoundaryStore::Options fo;
    fo.simd = v.simd;
    fo.stage1 = v.s1;
    if (v.phase5_engine) {
      fo.subgrid = 0;
      fo.head = HeadPath::Call;
      fo.scan = s2::ScanKernel::Skip;
    }
    idx.reflatten(fo);
  } else if (v.layout == StoreLayout::Succinct) {
    SuccinctBoundaryStore::Options so;
    so.simd = v.simd;
    so.stage1 = v.s1 != Stage1Mode::Off;
    idx.reflatten(so);
  } else {
    BoundaryStore::Options so;
    so.scheme = v.scheme;
    so.slot_pad = 1;
    so.simd = v.simd;
    so.stage1 = v.s1 != Stage1Mode::Off;
    idx.reflatten(so);
  }
  idx.set_batch_mode(v.batch);
  idx.set_encoder(v.enc_backend, DigitAssembly::Vector);
  Spec s;
  s.method = v.method;
  s.res = t.res;
  s.build_seconds = t.build_seconds;
  s.layout = v.layout == StoreLayout::Fast       ? "fast"
             : v.layout == StoreLayout::Succinct ? "succinct"
                                                 : (v.scheme == BoundaryStore::Scheme::Succinct ? "compact_succinct" : "compact_csr");
  s.simd = s2::name(s2::resolve(v.simd));
  s.encoder = v.libh3 ? "libh3" : (v.enc_backend == EncoderBackend::Auto ? "vec" : (v.enc_backend == EncoderBackend::ScalarFma ? "vec_scalar" : (v.enc_backend == EncoderBackend::Avx2 ? "vec_avx2" : "vec")));
  s.ram_bytes = idx.memory_report().total();
  const TriStateIndex* ip = &idx;
  const bool libh3 = v.libh3;
  if (libh3) s.cap = 2 * kMillion;  // libh3 chậm cố định (~0.55 Mpts/s): đo trên 2M điểm là đủ ổn định
  if (v.phase5_engine) {  // đường chính xác là công tắc toàn cục (dùng chung với slab, R-tree): chỉ đổi trong lúc chạy biến thể này
    s.run = [ip](const double* x, const double* y, std::size_t n, std::uint8_t* o) {
      const s2::ExactFallback prev = s2::exact_fallback();
      s2::set_exact_fallback(s2::ExactFallback::Expansion);
      ip->contains_batch(x, y, n, o, nullptr, true);
      s2::set_exact_fallback(prev);
    };
  } else {
    s.run = [ip, libh3](const double* x, const double* y, std::size_t n, std::uint8_t* o) { ip->contains_batch(x, y, n, o, nullptr, !libh3); };
  }
  s.stats = [ip, libh3](const Workload& w, std::size_t m, Row& r) { tri_stats(*ip, !libh3, w, m, r); };
  return s;
}

// §22: Tri-State PHẲNG (không lưới thô §17) trên CÙNG chỉ mục và cùng cấu hình kho với `tri` (spec «tristate» vừa tạo): lưới thô chỉ tắt
// trong lúc chạy biến thể này, nên nó đo xen kẽ được với «tristate» trong cùng vòng xoay. Tách phần lợi thế của lưới thô khỏi các tỉ số
// với Juhász / GEOS / slab (không phương pháp nào trong số đó có thứ bậc ô). Bộ nhớ không tính lưới thô.
Spec tri_flat_spec(const Spec& tri, Tri& t) {
  Spec s = tri;
  s.method = "tristate_flat";
  TriStateIndex* ip = t.idx.get();
  s.ram_bytes = ip->memory_report().total() - ip->memory_report().coarse;
  s.run = [ip](const double* x, const double* y, std::size_t n, std::uint8_t* o) {
    const bool prev = ip->coarse_enabled();
    ip->set_coarse(false);
    ip->contains_batch(x, y, n, o, nullptr, true);
    ip->set_coarse(prev);
  };
  return s;
}

// tuned = false: bảng băm như bài («juhasz»); true: bảng tối ưu («juhasz_tuned», §22), cùng tập ô và cùng encoder.
Spec juhasz_spec(Tri& t, bool libh3, bool tuned = false) {
  Spec s;
  s.method = tuned ? "juhasz_tuned" : "juhasz";
  s.encoder = libh3 ? "libh3" : "vec";
  s.res = t.res;
  s.layout = tuned ? "keyset_prefetch" : "hash";
  const JuhaszBaseline* j = tuned ? t.juh_tuned.get() : t.juh.get();
  s.ram_bytes = j->bytes();
  s.build_seconds = t.build_seconds;
  if (libh3) s.cap = 2 * kMillion;
  s.run = [j, libh3](const double* x, const double* y, std::size_t n, std::uint8_t* o) { j->contains_batch(x, y, n, o, !libh3); };
  return s;
}

// -------------------------------------------------------------------------------------------------- cấu hình hồ sơ
struct Profile {
  bool quick = false;
  std::vector<std::size_t> vertices{1000, 10000, 100000};
  std::size_t n_main = 10 * kMillion;
  std::vector<std::size_t> n_scale{kMillion, 10 * kMillion, 100 * kMillion};
  std::size_t n_exact = kMillion;  // e4
  std::vector<std::size_t> mem_vertices{1000, 3000, 10000, 30000, 100000, 300000};
  std::vector<int> res_main{10, 12};
  std::vector<int> res_sweep{7, 8, 9, 10, 11, 12};
};

Profile make_profile(const std::string& name) {
  Profile p;
  if (name == "quick") {
    p.quick = true;
    p.vertices = {1000, 10000};
    p.n_main = kMillion;
    p.n_scale = {200000, kMillion};
    p.n_exact = 200000;
    p.mem_vertices = {1000, 10000, 30000};
    p.res_main = {10};
    p.res_sweep = {8, 10};
  }
  return p;
}

std::size_t truth_cap(std::size_t n) { return n <= 10 * kMillion ? n : kMillion; }

// Chạy một khối lượng trên mọi phương pháp cho sẵn. GEOS (nếu có trong danh sách) chạy trước để làm oracle.
void run_specs(Ctx& c, std::vector<Spec>& specs) {
  for (Spec& s : specs) {
    if (s.method != "geos") continue;
    measure(s, c);
    c.geos_store.assign(c.out->begin(), c.out->begin() + static_cast<std::ptrdiff_t>(std::min(c.truth->n, c.wl->size())));
    c.geos_out = &c.geos_store;  // giữ nguyên cho mọi phương pháp chạy sau trên cùng khối lượng (kể cả ở lần gọi run_specs khác)
  }
  for (Spec& s : specs)
    if (s.method != "geos") measure(s, c);
}

// ---------------------------------------------------------------------------------------------------- thí nghiệm
void exp_e1(Csv& csv, const Profile& P, double tsc) {
  std::printf("\n=== E1 (RQ1a): thông lượng theo số đỉnh, %zu điểm đều ===\n", P.n_main);
  for (std::size_t v : P.vertices) {
    Dataset ds = make_synth(v);
    if (!wanted(ds.name)) continue;
    std::printf("-- %s (%zu đỉnh)\n", ds.name.c_str(), ds.n_vertices);
    Workload w = make_workload("uniform", ds, P.n_main, 1);
    Baselines b = build_baselines(ds);
    Truth truth = compute_truth(*b.exact, w, truth_cap(w.size()));
    std::vector<std::uint8_t> out(w.size());
    Ctx c{&csv, "e1", &ds, &w, &truth, &out, nullptr, tsc};
    std::vector<Spec> specs = baseline_specs(b);
    run_specs(c, specs);
    for (int res : P.res_main) {
      Tri t = build_tri(ds, res, false);
      std::printf("  [res %d] dựng Tri-State %.2fs: %zu ô Cin, %zu ô biên\n", res, t.build_seconds, t.idx->stats().n_interior,
                  t.idx->stats().n_boundary);
      std::vector<Spec> ts;
      ts.push_back(tri_spec(t, {"tristate"}));
      ts.push_back(tri_spec(t, {"tristate", StoreLayout::Succinct, Stage1Mode::Auto, s2::SimdLevel::Auto, BoundaryStore::Scheme::Succinct,
                                BatchMode::Staged, EncoderBackend::Auto, true}));
      ts.push_back(juhasz_spec(t, false));
      ts.push_back(juhasz_spec(t, true));
      // tri_spec cấu hình chỉ mục lúc gọi: hai bản tristate dùng cùng cấu hình (Succinct) nên an toàn khi chạy lần lượt
      run_specs(c, ts);
      Spec p5 = tri_spec(t, phase5_variant());  // các bản dưới đây đều cấu hình lại chỉ mục ⇒ chỉ gọi sau khi bản mặc định đã đo xong
      measure(p5, c);
      if (s2::avx512_supported()) {
        Spec a2 = tri_spec(t, avx2_variant());
        measure(a2, c);
      }
      Spec sc = tri_spec(t, scalar_variant());  // cấu hình lại chỉ mục ⇒ chỉ được gọi SAU khi các bản AVX2 ở trên đã đo xong
      measure(sc, c);
    }
  }
}

void exp_e2(Csv& csv, const Profile& P, double tsc) {
  std::printf("\n=== E2 (RQ1b): thông lượng theo số điểm, đa giác 10K đỉnh, res 10 ===\n");
  Dataset ds = make_synth(10000);
  Baselines b = build_baselines(ds);
  Tri t = build_tri(ds, 10, false);
  for (std::size_t n : P.n_scale) {
    std::printf("-- n = %zu\n", n);
    Workload w = make_workload("uniform", ds, n, 2);
    Truth truth = compute_truth(*b.exact, w, truth_cap(w.size()));
    std::vector<std::uint8_t> out(w.size());
    Ctx c{&csv, "e2", &ds, &w, &truth, &out, nullptr, tsc};
    std::vector<Spec> specs = baseline_specs(b, false);
    specs.push_back(tri_spec(t, {"tristate"}));
    specs.push_back(juhasz_spec(t, false));
    run_specs(c, specs);
  }
}

void exp_e3(Csv& csv, const Profile& P, double tsc) {
  std::printf("\n=== E3 (RQ1c): phân phối điểm (cụm Gaussian, bám biên 1e-3…1e-9), mọi cỡ đa giác × res chính ===\n");
  for (std::size_t v : P.vertices) {
    Dataset ds = make_synth(v);
    if (!wanted(ds.name)) continue;
    Baselines b = build_baselines(ds);
    std::vector<Tri> tris;
    for (int res : P.res_main) tris.push_back(build_tri(ds, res, false));
    for (const char* kind : {"cluster", "boundary"}) {
      std::printf("-- %s, %s\n", ds.name.c_str(), kind);
      Workload w = make_workload(kind, ds, P.n_main, 3);
      Truth truth = compute_truth(*b.exact, w, truth_cap(w.size()));
      std::vector<std::uint8_t> out(w.size());
      Ctx c{&csv, "e3", &ds, &w, &truth, &out, nullptr, tsc};
      std::vector<Spec> specs = baseline_specs(b, false);
      for (Tri& t : tris) {  // mỗi res một chỉ mục riêng nên các cấu hình không giẫm lên nhau
        specs.push_back(tri_spec(t, {"tristate"}));
        specs.push_back(juhasz_spec(t, false));
      }
      run_specs(c, specs);
      for (Tri& t : tris) {  // các bản dưới cấu hình lại chỉ mục ⇒ đo sau khi bản mặc định đã chạy xong (khối lượng sau gọi lại tri_spec mặc định)
        Spec p5 = tri_spec(t, phase5_variant());
        measure(p5, c);
        if (s2::avx512_supported()) {
          Spec a2 = tri_spec(t, avx2_variant());
          measure(a2, c);
        }
        Spec sc = tri_spec(t, scalar_variant());
        measure(sc, c);
      }
    }
  }
}

void exp_e4(Csv& csv, const Profile& P, double tsc) {
  std::printf("\n=== E4 (RQ2): FPR/FNR theo độ phân giải H3 (Tri-State vs Juhász; GEOS làm oracle) ===\n");
  struct Job {
    Dataset ds;
    std::vector<int> res;
  };
  std::vector<Job> jobs;
  for (std::size_t v : P.vertices) jobs.push_back({make_synth(v), P.res_sweep});
  if (!P.quick) {
    jobs.push_back({load_real("VNM"), {7, 8, 9, 10}});
    jobs.push_back({load_real("NOR"), {7, 8, 9}});
  }
  for (Job& j : jobs) {
    if (!wanted(j.ds.name)) continue;
    std::printf("-- %s (%zu đỉnh)\n", j.ds.name.c_str(), j.ds.n_vertices);
    Baselines b = build_baselines(j.ds);
    struct Slot {
      Workload w;
      Truth truth;
      std::vector<std::uint8_t> out, geos_out;
    };
    std::vector<Slot> slots;
    for (const char* kind : {"uniform", "cluster", "boundary"}) {
      Slot sl;
      sl.w = make_workload(kind, j.ds, P.n_exact, 4);
      sl.truth = compute_truth(*b.exact, sl.w, truth_cap(sl.w.size()));
      sl.out.resize(sl.w.size());
      slots.push_back(std::move(sl));
    }
#ifdef PIP_HAVE_GEOS
    for (Slot& sl : slots) {  // GEOS: oracle độc lập + hàng kết quả riêng
      Ctx c{&csv, "e4", &j.ds, &sl.w, &sl.truth, &sl.out, nullptr, tsc};
      std::vector<Spec> gs = baseline_specs(b, false, true);
      gs.erase(std::remove_if(gs.begin(), gs.end(), [](const Spec& s) { return s.method != "geos"; }), gs.end());
      for (Spec& s : gs) measure(s, c);
      sl.geos_out.assign(sl.out.begin(), sl.out.begin() + static_cast<std::ptrdiff_t>(sl.truth.n));
    }
#endif
    for (int res : j.res) {
      Tri t = build_tri(j.ds, res, false);
      std::printf("  [res %d] dựng %.2fs: %zu ô Cin, %zu ô biên\n", res, t.build_seconds, t.idx->stats().n_interior, t.idx->stats().n_boundary);
      std::vector<Spec> ts;
      ts.push_back(tri_spec(t, {"tristate"}));
      ts.push_back(juhasz_spec(t, false));
      for (Spec& s : ts)
        for (Slot& sl : slots) {
          Ctx c{&csv, "e4", &j.ds, &sl.w, &sl.truth, &sl.out, sl.geos_out.empty() ? nullptr : &sl.geos_out, tsc};
          measure(s, c);
        }
      Spec p5 = tri_spec(t, phase5_variant());  // engine Pha 4–6 trên cùng chỉ mục (cấu hình lại ⇒ đo sau cùng)
      for (Slot& sl : slots) {
        Ctx c{&csv, "e4", &j.ds, &sl.w, &sl.truth, &sl.out, sl.geos_out.empty() ? nullptr : &sl.geos_out, tsc};
        measure(p5, c);
      }
    }
  }
}

void exp_e5(Csv& csv, const Profile& P, double tsc) {
  std::printf("\n=== E5 (RQ3): bộ nhớ theo số đỉnh ===\n");
  for (int res : P.res_main) {
    for (std::size_t v : P.mem_vertices) {
      Dataset ds = make_synth(v);
      if (!wanted(ds.name)) continue;
      std::printf("-- %s (%zu đỉnh), res %d\n", ds.name.c_str(), ds.n_vertices, res);
      Baselines b = build_baselines(ds);
      Tri t = build_tri(ds, res, true);
      Workload w = make_workload("uniform", ds, kMillion, 5);
      Truth truth = compute_truth(*b.exact, w, w.size());
      std::vector<std::uint8_t> out(w.size());
      Ctx c{&csv, "e5", &ds, &w, &truth, &out, nullptr, tsc};
      std::vector<Spec> specs = baseline_specs(b, false);
      run_specs(c, specs);
      std::vector<Spec> ts;
      ts.push_back(juhasz_spec(t, false));
      ts.push_back(tri_spec(t, {"tristate"}));
      for (Spec& s : ts) measure(s, c);
      Variant vs{"tristate_compact_succinct", StoreLayout::Compact, Stage1Mode::On, s2::SimdLevel::Auto, BoundaryStore::Scheme::Succinct};
      Variant vc{"tristate_compact_csr", StoreLayout::Compact, Stage1Mode::On, s2::SimdLevel::Auto, BoundaryStore::Scheme::Csr};
      Spec a = tri_spec(t, vs);
      measure(a, c);
      Spec d = tri_spec(t, vc);
      measure(d, c);
    }
  }
}

void exp_e6(Csv& csv, const Profile& P, double tsc) {
  std::printf("\n=== E6 (RQ4): ablation ===\n");
  struct Job {
    Dataset ds;
    int res;
  };
  std::vector<Job> jobs;
  jobs.push_back({make_synth(10000), 10});
  if (!P.quick) {
    jobs.push_back({make_synth(100000), 12});
    jobs.push_back({load_real("VNM"), 9});
    jobs.push_back({load_real("USA"), 6});
  }
  const bool avx2 = s2::avx2_supported();
  using L = StoreLayout;
  std::vector<Variant> variants = {
      {"tristate"},  // đầy đủ: Fast, Stage 1 tự động, SIMD, encoder vector, pipeline
      {"tristate_s1_on", L::Fast, Stage1Mode::On},
      {"tristate_s1_off", L::Fast, Stage1Mode::Off},
      {"tristate_simd_scalar", L::Fast, Stage1Mode::Auto, s2::SimdLevel::Scalar},
      scalar_variant(),  // encoder scalar+FMA VÀ Stage 2 vô hướng cùng lúc (toàn bộ SIMD tắt)
      {"tristate_enc_scalarfma", L::Fast, Stage1Mode::Auto, s2::SimdLevel::Auto, BoundaryStore::Scheme::Succinct, BatchMode::Staged,
       EncoderBackend::ScalarFma},
      {"tristate_enc_libh3", L::Fast, Stage1Mode::Auto, s2::SimdLevel::Auto, BoundaryStore::Scheme::Succinct, BatchMode::Staged,
       EncoderBackend::Auto, true},
      {"tristate_simple_batch", L::Fast, Stage1Mode::Auto, s2::SimdLevel::Auto, BoundaryStore::Scheme::Succinct, BatchMode::Simple},
      {"tristate_compact_succinct", L::Compact, Stage1Mode::On, s2::SimdLevel::Auto, BoundaryStore::Scheme::Succinct},
      {"tristate_compact_csr", L::Compact, Stage1Mode::On, s2::SimdLevel::Auto, BoundaryStore::Scheme::Csr},
      {"tristate_phase3_like", L::Compact, Stage1Mode::On, s2::SimdLevel::Scalar, BoundaryStore::Scheme::Succinct, BatchMode::Simple},
      {"tristate_all_off", L::Compact, Stage1Mode::On, s2::SimdLevel::Scalar, BoundaryStore::Scheme::Succinct, BatchMode::Simple,
       EncoderBackend::Auto, true},
  };
  (void)avx2;
  if (s2::avx512_supported()) {  // Pha 5b: tách đóng góp AVX-512 so với AVX2 (cùng phiên, cùng phần cứng)
    variants.push_back(avx2_variant());
    variants.push_back({"tristate_s2_avx2", L::Fast, Stage1Mode::Auto, s2::SimdLevel::Avx2});  // encoder Auto = AVX-512, Stage 2 ép AVX2
    variants.push_back({"tristate_enc_avx2", L::Fast, Stage1Mode::Auto, s2::SimdLevel::Auto, BoundaryStore::Scheme::Succinct,
                        BatchMode::Staged, EncoderBackend::Avx2});  // Stage 2 Auto = AVX-512, encoder ép AVX2
  }
  for (Job& j : jobs) {
    if (!wanted(j.ds.name)) continue;
    std::printf("-- %s (%zu đỉnh), res %d\n", j.ds.name.c_str(), j.ds.n_vertices, j.res);
    Tri t = build_tri(j.ds, j.res, true, false);
    AcceleratedPip exact(j.ds.poly);
    struct Slot {
      Workload w;
      Truth truth;
      std::vector<std::uint8_t> out;
    };
    std::vector<Slot> slots;
    for (const char* kind : {"uniform", "boundary", "cluster"}) {
      Slot sl;
      const std::size_t n = std::string(kind) == "uniform" ? P.n_main : std::min<std::size_t>(P.n_main, 2 * kMillion);
      sl.w = make_workload(kind, j.ds, n, 6);
      sl.truth = compute_truth(exact, sl.w, truth_cap(sl.w.size()));
      sl.out.resize(sl.w.size());
      slots.push_back(std::move(sl));
    }
    for (const Variant& v : variants) {
      Spec s = tri_spec(t, v);  // cấu hình chỉ mục một lần cho mỗi biến thể
      for (Slot& sl : slots) {
        Ctx c{&csv, "e6", &j.ds, &sl.w, &sl.truth, &sl.out, nullptr, tsc};
        measure(s, c);
      }
    }
  }
}

void exp_e7(Csv& csv, const Profile& P, double tsc) {
  std::printf("\n=== E7 (RQ1): dữ liệu thật Natural Earth ===\n");
  struct Real {
    const char* code;
    int res;
  };
  std::vector<Real> reals = {{"VNM", 9}, {"NOR", 9}, {"IDN", 8}, {"CHL", 8}, {"USA", 6}, {"RUS", 6}, {"CAN", 8}};
  if (P.quick) reals = {{"VNM", 9}, {"USA", 6}};
  for (const Real& r : reals) {
    if (!wanted(r.code)) continue;
    Dataset ds = load_real(r.code);
    std::printf("-- %s (%zu đỉnh), res %d\n", ds.name.c_str(), ds.n_vertices, r.res);
    Baselines b = build_baselines(ds);
    Tri t = build_tri(ds, r.res, false);
    for (const char* kind : {"uniform", "boundary"}) {
      Workload w = make_workload(kind, ds, std::string(kind) == "uniform" ? P.n_main : std::min<std::size_t>(P.n_main, kMillion), 7);
      Truth truth = compute_truth(*b.exact, w, truth_cap(w.size()));
      std::vector<std::uint8_t> out(w.size());
      Ctx c{&csv, "e7", &ds, &w, &truth, &out, nullptr, tsc};
      std::printf("  workload %s\n", kind);
      std::vector<Spec> specs = baseline_specs(b, false);
      specs.push_back(tri_spec(t, {"tristate"}));
      specs.push_back(tri_spec(t, {"tristate", StoreLayout::Succinct, Stage1Mode::Auto, s2::SimdLevel::Auto, BoundaryStore::Scheme::Succinct,
                                   BatchMode::Staged, EncoderBackend::Auto, true}));
      specs.push_back(juhasz_spec(t, false));
      specs.push_back(juhasz_spec(t, true));
      run_specs(c, specs);
      Spec p5 = tri_spec(t, phase5_variant());  // cấu hình lại chỉ mục ⇒ sau bản mặc định; khối lượng sau gọi lại tri_spec mặc định
      measure(p5, c);
      if (s2::avx512_supported()) {
        Spec a2 = tri_spec(t, avx2_variant());
        measure(a2, c);
      }
    }
  }
}

// ------------------------------------------------------------------------------------------- benchmark chuẩn (cố định)
// «bench» — MỘT benchmark cố định để so Tri-State với Juhász và hai phương pháp exact cùng loại «lọc rồi tinh chỉnh»: GEOS PreparedGeometry
// (thư viện chuẩn của PostGIS/Shapely) và slab theo x ở mức SIMD cao nhất của máy (cài đặt của dự án). Cấu hình cố định, ĐỪNG đổi (muốn
// khác thì tạo phiên bản mới): 7 quốc gia Natural Earth ở res như E7; một luồng; Juhász dùng CÙNG encoder H3 vector với Tri-State; ground
// truth chính xác cho mọi điểm; đo xoay vòng 5 lượt (measure_rr), lấy lượt nhanh nhất.
//   phiên bản 1 (2026-10-06): điểm đều 10M trong hộp bao (seed 101) và điểm sát biên 1M (lệch 1e-3…1e-9°, gồm điểm trùng đỉnh / nằm trên
//                             cạnh; seed 102); tristate, juhasz, geos, slab.
//   phiên bản 2 (2026-10-19, §22): thêm điểm đều 10M trong đa giác (seed 105) và hai phép kiểm công bằng: tristate_flat (tắt lưới thô) và
//                             juhasz_tuned (bảng chỉ khóa, tra theo lô có prefetch).
// «bench_res» — đánh đổi theo res cho VNM (res 7…10): Tri-State vs Juhász (hai bảng), cùng GEOS / slab làm mốc không phụ thuộc res và làm
// oracle; 1M điểm đều (seed 103) và 1M điểm sát biên (seed 104).
const std::vector<std::pair<const char*, int>> kBenchReals = {{"VNM", 9}, {"NOR", 9}, {"IDN", 8}, {"CHL", 8}, {"USA", 6}, {"RUS", 6}, {"CAN", 8}};

std::string best_simd_name() {
  return s2::name(s2::avx512_supported() ? s2::SimdLevel::Avx512 : (s2::avx2_supported() ? s2::SimdLevel::Avx2 : s2::SimdLevel::Scalar));
}

// Mốc exact của benchmark chuẩn: GEOS (bỏ R-tree, ground truth và slab — §30: x-slab không phải baseline mạnh, xem spec).
std::vector<Spec> bench_baselines(const Baselines& b) {
  std::vector<Spec> v;
  for (Spec& s : baseline_specs(b, false, true))
    if (s.method == "geos") v.push_back(std::move(s));
  return v;
}

void exp_bench(Csv& csv, const Profile& P, double tsc) {
  std::printf("\n=== BENCH: benchmark chuẩn — Tri-State vs Juhász vs GEOS vs S2 (%s), dữ liệu thật ===\n", best_simd_name().c_str());
  std::vector<std::pair<const char*, int>> reals = kBenchReals;
  if (P.quick) reals = {{"VNM", 9}, {"USA", 6}};
  const int reps = P.quick ? 3 : 7;
  for (const auto& [code, res] : reals) {
    if (!wanted(code)) continue;
    Dataset ds = load_real(code);
    std::printf("-- %s (%zu đỉnh), res %d\n", ds.name.c_str(), ds.n_vertices, res);
    Baselines b = build_baselines(ds);
#ifdef PIP_HAVE_S2
    const S2Base s2b = build_s2(ds);
#endif
    Tri t = build_tri(ds, res, false);
    const Spec tri = tri_spec(t, {"tristate"});
    // điểm đều trong hộp bao (seed 101), điểm đều TRONG đa giác (§22, seed 105), điểm sát biên (seed 102)
    for (const char* kind : {"uniform", "inside", "boundary"}) {
      const bool big = std::string(kind) != "boundary";
      const std::size_t n = big ? (P.quick ? kMillion : 10 * kMillion) : (P.quick ? 200000 : kMillion);
      const std::uint64_t seed = std::string(kind) == "uniform" ? 101 : (std::string(kind) == "inside" ? 105 : 102);
      Workload w = make_workload(kind, ds, n, seed, b.exact.get());
      Truth truth = compute_truth(*b.exact, w, truth_cap(w.size()));
      std::vector<std::uint8_t> out(w.size());
      Ctx c{&csv, "bench", &ds, &w, &truth, &out, nullptr, tsc};
      std::vector<Spec> specs;
      specs.push_back(tri);
      specs.push_back(tri_flat_spec(tri, t));
      specs.push_back(juhasz_spec(t, false));
      specs.push_back(juhasz_spec(t, false, true));
      for (Spec& s : bench_baselines(b)) specs.push_back(std::move(s));
#ifdef PIP_HAVE_S2
      specs.push_back(s2_spec(s2b, w));
#endif
      measure_rr(specs, c, reps);
    }
  }
}

void exp_bench_res(Csv& csv, const Profile& P, double tsc) {
  std::printf("\n=== BENCH_RES: đánh đổi theo res (VNM) — Tri-State vs Juhász, GEOS làm mốc ===\n");
  Dataset ds = load_real("VNM");
  Baselines b = build_baselines(ds);
  const int reps = P.quick ? 3 : 7;
  struct Slot {
    Workload w;
    Truth truth;
    std::vector<std::uint8_t> geos;  // đầu ra GEOS trên khối lượng này: oracle độc lập cho các hàng theo res (§22)
  };
  std::vector<Slot> slots;
  for (const char* kind : {"uniform", "boundary"}) {
    Slot sl;
    sl.w = make_workload(kind, ds, P.quick ? 200000 : kMillion, std::string(kind) == "uniform" ? 103 : 104);
    sl.truth = compute_truth(*b.exact, sl.w, truth_cap(sl.w.size()));
    slots.push_back(std::move(sl));
  }
  for (Slot& sl : slots) {  // mốc không phụ thuộc res
    std::vector<std::uint8_t> out(sl.w.size());
    Ctx c{&csv, "bench_res", &ds, &sl.w, &sl.truth, &out, nullptr, tsc};
    std::vector<Spec> specs = bench_baselines(b);
    measure_rr(specs, c, reps);
    sl.geos = c.geos_store;
  }
  for (int res : P.quick ? std::vector<int>{7, 9} : std::vector<int>{7, 8, 9, 10}) {
    Tri t = build_tri(ds, res, false);
    std::printf("  [res %d] dựng %.2fs: %zu ô Cin, %zu ô biên\n", res, t.build_seconds, t.idx->stats().n_interior, t.idx->stats().n_boundary);
    for (Slot& sl : slots) {
      std::vector<std::uint8_t> out(sl.w.size());
      Ctx c{&csv, "bench_res", &ds, &sl.w, &sl.truth, &out, sl.geos.empty() ? nullptr : &sl.geos, tsc};
      std::vector<Spec> specs;
      specs.push_back(tri_spec(t, {"tristate"}));
      specs.push_back(juhasz_spec(t, false));
      specs.push_back(juhasz_spec(t, false, true));
      measure_rr(specs, c, reps);
    }
  }
}

// «bench_mt» (§14) — đa luồng trên benchmark chuẩn: cùng 7 quốc gia ở cùng res, cùng hai khối lượng (10M điểm đều seed 101, 1M điểm
// sát biên seed 102). Với mỗi số luồng T, MỌI phương pháp chạy qua CÙNG sơ đồ chia khúc (parallel_chunks, khúc kParallelChunk điểm, cân
// tải động) và được đo xoay vòng như «bench»: Tri-State, Juhász (cùng encoder; bảng của bài và bảng tối ưu §22) và GEOS — GEOS mỗi luồng
// một bản hình học + PreparedGeometry + context riêng, vì context GEOS không dùng chung giữa các luồng được. Đúng/sai vẫn kiểm trên mọi điểm.
Spec mt_spec(Spec s, unsigned T) {
  RunFn base = std::move(s.run);
  s.threads = T;
  s.stats = nullptr;
  s.run = [base, T](const double* x, const double* y, std::size_t n, std::uint8_t* o) {
    parallel_chunks(n, kParallelChunk, T, [&](unsigned, std::size_t a, std::size_t b) { base(x + a, y + a, b - a, o + a); });
  };
  return s;
}

void exp_bench_mt(Csv& csv, const Profile& P, double tsc) {
  const std::vector<unsigned> threads = P.quick ? std::vector<unsigned>{1, 12} : std::vector<unsigned>{1, 6, 12};  // §30: bài chỉ dùng 1 / 12
  std::printf("\n=== BENCH_MT: đa luồng (%u luồng phần cứng), mọi phương pháp cùng sơ đồ chia khúc %zu điểm ===\n",
              std::thread::hardware_concurrency(), kParallelChunk);
  std::vector<std::pair<const char*, int>> reals = kBenchReals;
  if (P.quick) reals = {{"VNM", 9}, {"USA", 6}};
  const int reps = P.quick ? 3 : 7;
  const unsigned tmax = *std::max_element(threads.begin(), threads.end());
  for (const auto& [code, res] : reals) {
    if (!wanted(code)) continue;
    Dataset ds = load_real(code);
    std::printf("-- %s (%zu đỉnh), res %d\n", ds.name.c_str(), ds.n_vertices, res);
    Baselines b = build_baselines(ds);
    Tri t = build_tri(ds, res, false);
    std::vector<Spec> base;
    base.push_back(tri_spec(t, {"tristate"}));
    base.push_back(juhasz_spec(t, false));
    base.push_back(juhasz_spec(t, false, true));
    for (Spec& s : bench_baselines(b)) base.push_back(std::move(s));
#ifdef PIP_HAVE_GEOS
    std::vector<std::unique_ptr<GeosBaseline>> pool;  // một bản GEOS cho mỗi luồng
    for (unsigned k = 0; k < tmax; ++k) pool.push_back(std::make_unique<GeosBaseline>(ds.poly));
#else
    (void)tmax;
#endif
    for (const char* kind : {"uniform", "boundary"}) {
      const bool uni = std::string(kind) == "uniform";
      const std::size_t n = uni ? (P.quick ? kMillion : 10 * kMillion) : (P.quick ? 200000 : kMillion);
      Workload w = make_workload(kind, ds, n, uni ? 101 : 102);
      Truth truth = compute_truth(*b.exact, w, truth_cap(w.size()));
      std::vector<std::uint8_t> out(w.size());
      for (unsigned T : threads) {
        Ctx c{&csv, "bench_mt", &ds, &w, &truth, &out, nullptr, tsc};
        std::vector<Spec> specs;
        for (const Spec& s0 : base) {
          Spec s = mt_spec(s0, T);
#ifdef PIP_HAVE_GEOS
          if (s.method == "geos") {
            std::vector<const GeosBaseline*> g;
            for (unsigned k = 0; k < T; ++k) g.push_back(pool[k].get());
            s.run = [g, T](const double* x, const double* y, std::size_t m, std::uint8_t* o) {
              parallel_chunks(m, kParallelChunk, T,
                              [&](unsigned wk, std::size_t a, std::size_t e) { g[wk]->contains_batch(x + a, y + a, e - a, o + a); });
            };
          }
#endif
          specs.push_back(std::move(s));
        }
        std::printf("  [%s, %u luồng]\n", kind, T);
        measure_rr(specs, c, reps);
      }
    }
  }
}

// E8: thời gian và kích thước khi DỰNG chỉ mục theo số đỉnh × độ phân giải (bộ dựng một luồng). Ghi build_times.csv riêng
// (cạnh --out, hậu tố _build.csv) vì không có thông lượng truy vấn.
void exp_e8(const std::string& csv_path, const Profile& P) {
  std::printf("\n=== E8: hiệu năng bộ dựng chỉ mục ===\n");
  std::ifstream probe(csv_path);
  const bool fresh = !probe.good() || probe.peek() == std::ifstream::traits_type::eof();
  std::ofstream f(csv_path, std::ios::app);
  if (fresh) f << "polygon,n_vertices,res,build_seconds,n_interior_cells,n_boundary_cells,n_blocks,mean_edges_per_boundary_cell,index_bytes,rss_delta_bytes,canary_ghz\n";
  std::vector<std::size_t> vs = P.quick ? std::vector<std::size_t>{1000, 10000} : std::vector<std::size_t>{1000, 10000, 100000, 300000};
  std::vector<int> rs = P.quick ? std::vector<int>{8, 10} : std::vector<int>{8, 10, 11, 12};
  for (std::size_t v : vs) {
    Dataset ds = make_synth(v);
    for (int res : rs) {
      const std::size_t rss0 = settled_rss();
      Tri t = build_tri(ds, res, false, false);
      const std::size_t rss1 = settled_rss();
      const double ghz = canary_ghz();
      const TriStateMemory mem = t.idx->memory_report();
      const double mean_k = static_cast<double>(mem.fast.real_edges + mem.fast.pseudo_edges) / static_cast<double>(std::max<std::size_t>(mem.fast.cells, 1));
      f << ds.name << ',' << ds.n_vertices << ',' << res << ',' << t.build_seconds << ',' << t.idx->stats().n_interior << ','
        << t.idx->stats().n_boundary << ',' << t.idx->stats().n_blocks << ',' << mean_k << ',' << mem.total() << ',' << (rss1 > rss0 ? rss1 - rss0 : 0) << ','
        << ghz << '\n';
      f.flush();
      std::printf("  %-6s res=%-2d  dựng %8.2fs | Cin %9zu | ô biên %8zu | %.1f cạnh/ô | chỉ mục %.2f MB\n", ds.name.c_str(), res, t.build_seconds,
                  t.idx->stats().n_interior, t.idx->stats().n_boundary, mean_k, static_cast<double>(mem.total()) / 1e6);
      std::fflush(stdout);
    }
  }
}

void write_env(const std::string& path, double tsc_hz) {
  std::ofstream f(path);
  f << "Môi trường benchmark Pha 5\n";
  std::ifstream cpu("/proc/cpuinfo");
  std::string line;
  bool got_model = false, got_flags = false;
  while (std::getline(cpu, line) && !(got_model && got_flags))
    if ((line.rfind("model name", 0) == 0 && !got_model) || (line.rfind("flags", 0) == 0 && !got_flags)) {
      if (line.rfind("flags", 0) == 0) {
        got_flags = true;
        f << "flags (avx*): ";
        std::size_t pos = 0;
        while ((pos = line.find("avx", pos)) != std::string::npos) {
          const std::size_t e = line.find(' ', pos);
          f << line.substr(pos, e - pos) << ' ';
          pos = e == std::string::npos ? line.size() : e;
        }
        f << '\n';
      } else {
        got_model = true;
        f << line << '\n';
      }
    }
  f << "TSC (đo): " << tsc_hz / 1e9 << " GHz\n";
  f << "lưới thô Tri-State phân cấp (§17): " << (g_coarse ? "BẬT (mặc định)" : "TẮT (--no-coarse, Tri-State phẳng §16)") << "\n";
  f << "xung nhịp lõi ước lượng lúc bắt đầu (canary imul+add): " << canary_ghz() << " GHz (mỗi hàng của results.csv có canary_ghz riêng)\n";
  f << "avx2_supported=" << s2::avx2_supported() << " avx512_supported=" << s2::avx512_supported() << '\n';
  f << "đường chính xác cho lane không chắc (s2::ExactFallback): " << s2::name(s2::exact_fallback()) << '\n';
  {
    const SuccinctBoundaryStore::Options so;  // các biến thể tristate* (trừ tristate_phase5) dùng bố cục Succinct mặc định
    f << "bố cục kho ô biên của tristate* (§21): Succinct (bản ghi 32 byte + bảng cạnh dùng chung); tristate_phase5: Fast\n";
    f << "lưới con mặc định (§12.2): G = " << so.subgrid << ", ô > " << so.subgrid_min_edges << " khe" << (so.subgrid == 0 ? " (tắt)" : "") << '\n';
    f << "tristate_phase5 (e1/e3/e4/e7, cùng chỉ mục): lưới con 0, tầng C = " << name(HeadPath::Call) << ", kernel quét = "
      << s2::name(s2::ScanKernel::Skip) << ", đường chính xác = " << s2::name(s2::ExactFallback::Expansion) << " (engine Pha 4–6)\n";
    f << "bench_mt (§14): chia khúc động parallel_chunks, khúc " << kParallelChunk
      << " điểm, cho MỌI phương pháp; GEOS mỗi luồng một bản PreparedGeometry + context riêng\n";
    f << "bench (phiên bản 3, §30; khối lượng như phiên bản 2, §22): uniform (hộp bao, seed 101), inside (đều trong đa giác, lấy mẫu loại "
         "bỏ bằng vị từ exact, seed 105), boundary (seed 102); tristate_flat = cùng chỉ mục, lưới thô tắt trong lúc đo; juhasz_tuned = cùng "
         "tập ô, bảng chỉ khóa (8 byte/khe, tải <= 0.7) tra theo lô có prefetch; juhasz = bảng băm của bài (12 byte/khe, tra từng điểm); "
         "s2_si1 = MutableS2ShapeIndex (1 cạnh/ô) + S2ContainsPointQuery CLOSED, S2Point tính sẵn ngoài phép đo (chỉ khi PIP_WITH_S2); "
         "không còn slab\n";
    f << "số lượt (§30): bench / bench_res / bench_mt 7 lượt xoay vòng (quick: 3); throughput_mpts = TRUNG VỊ, throughput_best = lượt "
         "nhanh nhất, throughput_q1 / _q3 = tứ phân vị; bench_mt ở 1 / 6 / 12 luồng\n";
#ifdef PIP_HAVE_S2
    f << "S2: có (s2geometry, PIP_WITH_S2)\n";
#else
    f << "S2: không biên dịch (thiếu PIP_WITH_S2) — benchmark chuẩn thiếu cột s2_si1\n";
#endif
  }
#ifdef PIP_HAVE_GEOS
  f << "GEOS " << GeosBaseline::version() << '\n';
#else
  f << "GEOS: không biên dịch\n";
#endif
#ifdef __VERSION__
  f << "compiler: " << __VERSION__ << '\n';
#endif
  f << "hardware_concurrency (chỉ ground truth đa luồng): " << std::thread::hardware_concurrency() << '\n';
  // Kernel / HĐH / loại máy (Pha 5b yêu cầu ghi kernel; trên EC2 DMI product_name là tên instance, vd «c6i.xlarge»). Tệp thiếu => bỏ qua.
  auto first_line = [](const char* p) {
    std::ifstream in(p);
    std::string s;
    std::getline(in, s);
    return s;
  };
  const std::string kernel = first_line("/proc/sys/kernel/osrelease"), product = first_line("/sys/devices/virtual/dmi/id/product_name"),
                    vendor = first_line("/sys/devices/virtual/dmi/id/sys_vendor");
  if (!kernel.empty()) f << "kernel: " << kernel << '\n';
  {
    std::ifstream os("/etc/os-release");
    while (std::getline(os, line))
      if (line.rfind("PRETTY_NAME=", 0) == 0) f << "os: " << line.substr(12) << '\n';
  }
  if (!product.empty()) f << "machine (DMI): " << vendor << (vendor.empty() ? "" : " ") << product << '\n';
  {
    std::ifstream c("/proc/cpuinfo");
    std::string cores, siblings, microcode;
    while (std::getline(c, line) && (cores.empty() || siblings.empty() || microcode.empty())) {
      const auto val = [&] { return line.substr(line.find(':') + 2); };
      if (line.rfind("cpu cores", 0) == 0 && cores.empty()) cores = val();
      if (line.rfind("siblings", 0) == 0 && siblings.empty()) siblings = val();
      if (line.rfind("microcode", 0) == 0 && microcode.empty()) microcode = val();
    }
    f << "cpu cores/siblings (mỗi socket): " << cores << '/' << siblings << "  microcode: " << microcode << '\n';
  }
}

}  // namespace

int main(int argc, char** argv) {
  std::vector<std::string> exps;
  std::string profile = "full", out = "results.csv", env_path;
  g_data_dir = std::string(std::getenv("HOME") ? std::getenv("HOME") : ".") + "/pip_data";
  for (int i = 1; i < argc; ++i) {
    const std::string a = argv[i];
    if (a == "--profile" && i + 1 < argc) profile = argv[++i];
    else if (a == "--out" && i + 1 < argc) out = argv[++i];
    else if (a == "--data" && i + 1 < argc) g_data_dir = argv[++i];
    else if (a == "--env" && i + 1 < argc) env_path = argv[++i];
    else if (a == "--only" && i + 1 < argc) g_only = argv[++i];
    else if (a == "--no-coarse") g_coarse = false;
    else exps.push_back(a);
  }
  if (exps.empty()) {
    std::fprintf(stderr, "usage: phase5_bench <e1|e2|e3|e4|e5|e6|e7|e8|all|bench|bench_res|bench_mt>... [--profile quick|full] [--out results.csv] [--data DIR] [--env env.txt]\n");
    return 2;
  }
  if (std::find(exps.begin(), exps.end(), "all") != exps.end()) exps = {"e8", "e1", "e2", "e3", "e4", "e5", "e6", "e7"};
  const Profile P = make_profile(profile);
  const double tsc = calibrate_tsc_hz();
  std::printf("phase5_bench: profile=%s, TSC=%.3f GHz, xung nhịp lõi ước lượng=%.2f GHz, avx2=%d avx512=%d, ghi %s\n", profile.c_str(), tsc / 1e9,
              canary_ghz(), s2::avx2_supported(), s2::avx512_supported(), out.c_str());
  if (!env_path.empty()) write_env(env_path, tsc);
  Csv csv(out);
  for (const std::string& e : exps) {
    if (e == "e1") exp_e1(csv, P, tsc);
    else if (e == "e2") exp_e2(csv, P, tsc);
    else if (e == "e3") exp_e3(csv, P, tsc);
    else if (e == "e4") exp_e4(csv, P, tsc);
    else if (e == "e5") exp_e5(csv, P, tsc);
    else if (e == "e6") exp_e6(csv, P, tsc);
    else if (e == "e7") exp_e7(csv, P, tsc);
    else if (e == "bench") exp_bench(csv, P, tsc);
    else if (e == "bench_res") exp_bench_res(csv, P, tsc);
    else if (e == "bench_mt") exp_bench_mt(csv, P, tsc);
    else if (e == "e8") exp_e8(out.substr(0, out.size() >= 4 && out.compare(out.size() - 4, 4, ".csv") == 0 ? out.size() - 4 : out.size()) + "_build.csv", P);
    else {
      std::fprintf(stderr, "thí nghiệm không rõ: %s\n", e.c_str());
      return 2;
    }
  }
  return 0;
}
