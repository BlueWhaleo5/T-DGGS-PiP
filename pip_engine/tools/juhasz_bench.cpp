// Benchmark theo THƯỚC ĐO CỦA JUHÁSZ (bài demo SIGSPATIAL '26 trong docs/, Fig. 3–5): Bảng 4 / Hình 6–7 của benchmark chuẩn (§15).
//
//   juhasz_bench [--profile quick|full] [--out results_juhasz.csv] [--dir OUT_DIR] [--data ~/pip_data] [--env juhasz_env.txt]
//   juhasz_bench probe POLY res... [--data DIR]      (chỉ đo bước phủ ô của ba phương pháp, để chọn res)
//   juhasz_bench adaptive [--profile quick|full] [--out adaptive.csv | --dir OUT_DIR]   (§27: res thích nghi + Level 2 công bằng; xem adaptive())
//
// Bài đo pipeline DGGS theo ba pha và báo: total latency, encode rate, vector matched, DGGS matched (missed / extra), join speedup;
// ba kịch bản: on-the-fly (mã hóa điểm + phủ ô đa giác + join), pre-indexed Level 1 (điểm mã hóa sẵn: phủ ô + join), Level 2 (cả hai
// có sẵn: chỉ join). Ở đây đo RIÊNG từng pha cho mỗi phương pháp; báo cáo cộng các pha theo kịch bản:
//   pha     Juhász (hash-join)                          Tri-State                                       GEOS («vector»)
//   encode  encoder vector của dự án; juhasz_h3: libh3   cùng encoder vector                             không có
//   cover   polygonToCells của libh3 + dựng bảng băm     TriStateIndex::build (bố cục Succinct, §21)     BuildArea + prepare + chỉ mục
//   join    tra bảng băm theo cell id                    bảng khối + kiểm exact ô biên (cần lon/lat)     PreparedIntersects từng điểm
// encode và join đo ở 1 luồng và ở mọi luồng phần cứng (parallel_chunks, khúc 16384). cover: hàng 1 luồng là bộ dựng một luồng; ở hàng
// nhiều luồng, Tri-State dùng bộ dựng song song (build_threads = số luồng phần cứng, §18), còn polygonToCells của libh3 và prepare của
// GEOS không có bản song song nên giữ số một luồng. Mỗi pha lấy TRUNG VỊ của nhiều lượt đo xoay vòng giữa các phương pháp (§30; trước đó:
// lượt nhanh nhất).
// «juhasz_tuned» (§22) = cùng phủ libh3 và cùng encoder với «juhasz», nhưng bảng của bước join là tập chỉ khóa tra theo lô có prefetch
// (JuhaszTable::Tuned): kiểm xem tỉ số với Tri-State có dựa vào một bảng băm chưa tối ưu hay không. Kết quả giống hệt «juhasz».
// Cột fused_s = đường một lệnh của engine (contains_batch: nhận lon/lat thô, tự mã hóa; với Tri-State lưới thô §17 loại điểm ở xa
// trước khi mã hóa ở res mịn), nên on-the-fly theo đường này = cover_s + fused_s (report_juhasz.py báo cả hai cách tính).
// Dữ liệu (chỉ Natural Earth, xuất bằng tools/export_ne.py): «urban» = vùng đô thị London (ne_10m_urban_areas) + điểm hỗn hợp Gaussian
// 5 cụm; «global» = Brazil, Nam Phi + lưới Fibonacci toàn cầu. Ground truth chính xác (AcceleratedPip) cho mọi điểm.
#include <h3api.h>
#include <malloc.h>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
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
#include "pip/dggs/resolution_advisor.hpp"
#include "pip/dggs/tri_state_grid.hpp"
#include "pip/engine/juhasz_baseline.hpp"
#ifdef PIP_HAVE_GEOS
#include "pip/engine/geos_baseline.hpp"
#endif
#include "polygon_io.hpp"

using namespace pip;

#ifndef PIP_HAVE_GEOS
int main() {
  std::fprintf(stderr, "juhasz_bench cần GEOS (PIP_WITH_GEOS=ON)\n");
  return 1;
}
#else
namespace {

constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr double kRad = 3.14159265358979323846 / 180.0;

double now_s() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

// Xung nhịp lõi ước lượng (như phase5_bench): chuỗi imul + add phụ thuộc, 4 chu kỳ / vòng, lấy lần nhanh nhất của 3 lượt.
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

std::size_t heap_in_use() {
  const struct mallinfo2 m = mallinfo2();
  return m.uordblks + m.hblkhd;
}

int reps_for(double est_s) { return est_s < 0.5 ? 7 : (est_s < 3.0 ? 5 : 3); }

double median(std::vector<double> v) {  // §30: số báo cáo của mọi pha
  std::sort(v.begin(), v.end());
  const std::size_t m = v.size() / 2;
  return v.size() % 2 != 0 ? v[m] : 0.5 * (v[m - 1] + v[m]);
}

// ------------------------------------------------------------------------------------------------- pha cover (dựng)
struct Built {
  std::unique_ptr<TriStateIndex> tri;
  std::unique_ptr<JuhaszBaseline> juh;
  std::unique_ptr<JuhaszBaseline> juh_t;  // §22: cùng phủ libh3, bảng tối ưu (JuhaszTable::Tuned)
  std::vector<std::unique_ptr<GeosBaseline>> geos;  // [0] dùng cho 1 luồng; đủ một bản mỗi luồng cho đo đa luồng
  double t_tri = 0, t_juh = 0, t_juh_fill = 0, t_juh_t = 0, t_geos = 0;
  double t_tri_mt = 0;  // bộ dựng Tri-State với build_threads = số luồng phần cứng (§18); Juhász và GEOS không có bộ dựng song song
  std::size_t ram_tri = 0, ram_juh = 0, ram_juh_t = 0, ram_geos = 0, n_cover = 0, n_tri_cells = 0;
  long long cover_only_h3 = 0, cover_only_tri = 0;  // ô chỉ có trong phủ libh3 / chỉ có trong tập «tâm trong» của Tri-State
};

bool g_coarse = true;  // --no-coarse: không dựng lưới thô (§17), tức Tri-State phẳng như §1–§16

TriStateOptions tri_options(unsigned threads = 1) {
  TriStateOptions o;
  o.coarse = g_coarse;
  o.layout = StoreLayout::Succinct;  // như benchmark chuẩn (§21); retain_reference = false (cấu hình dùng thật)
  o.build_threads = threads;
  return o;
}

// Dựng cả ba phương pháp (Tri-State thêm một lần với `pool` luồng), xoay vòng thứ tự, lấy TRUNG VỊ của mỗi bước (§30). Dừng thêm vòng khi
// một vòng > 20 s.
Built build_all(const Polygon& poly, int res, unsigned pool, bool quick) {
  Built b;
  const int max_rounds = quick ? 1 : 5;
  std::vector<double> v_tri, v_tri_mt, v_juh, v_juh_fill, v_juh_t, v_geos;
  for (int round = 0; round < max_rounds; ++round) {
    const double r0 = now_s();
    for (int k = 0; k < 4; ++k) {
      switch ((k + round) % 4) {
        case 0: {
          const double t0 = now_s();
          auto idx = std::make_unique<TriStateIndex>(TriStateIndex::build(poly, res, tri_options()));
          v_tri.push_back(now_s() - t0);
          b.tri = std::move(idx);
          break;
        }
        case 3: {
          const double t0 = now_s();
          const TriStateIndex idx = TriStateIndex::build(poly, res, tri_options(pool));
          v_tri_mt.push_back(now_s() - t0);
          break;
        }
        case 1: {
          b.juh.reset();
          b.juh_t.reset();
          const double t0 = now_s();
          std::vector<CellId> cells = JuhaszBaseline::h3_cover(poly, res);
          const double t1 = now_s();
          auto j = std::make_unique<JuhaszBaseline>(res, cells);
          const double t2 = now_s();
          auto jt = std::make_unique<JuhaszBaseline>(res, cells, JuhaszTable::Tuned);
          const double t3 = now_s();
          v_juh_fill.push_back(t1 - t0);
          v_juh.push_back(t2 - t0);
          v_juh_t.push_back((t1 - t0) + (t3 - t2));  // cùng polygonToCells + dựng bảng tối ưu
          b.n_cover = cells.size();
          b.juh = std::move(j);
          b.juh_t = std::move(jt);
          break;
        }
        default: {
          b.geos.clear();
          const std::size_t h0 = heap_in_use();
          const double t0 = now_s();
          auto g = std::make_unique<GeosBaseline>(poly);
          (void)g->contains({poly.rings[0][0].x, poly.rings[0][0].y});  // chỉ mục của PreparedGeometry dựng lười ở truy vấn đầu
          v_geos.push_back(now_s() - t0);
          const std::size_t h1 = heap_in_use();
          b.ram_geos = h1 > h0 ? h1 - h0 : 0;
          b.geos.push_back(std::move(g));
          break;
        }
      }
    }
    if (now_s() - r0 > 20.0) break;
  }
  b.t_tri = median(v_tri), b.t_tri_mt = median(v_tri_mt), b.t_juh = median(v_juh), b.t_juh_fill = median(v_juh_fill);
  b.t_juh_t = median(v_juh_t), b.t_geos = median(v_geos);
  for (unsigned k = 1; k < pool; ++k) b.geos.push_back(std::make_unique<GeosBaseline>(poly));
  b.ram_tri = b.tri->memory_report().total();
  b.ram_juh = b.juh->bytes();
  b.ram_juh_t = b.juh_t->bytes();
  // Đối chiếu: phủ của libh3 phải trùng tập Cin + ô biên có tâm trong đa giác của Tri-State (cùng quy tắc tâm ô)
  CellHash tri_cells(b.tri->stats().n_interior + b.tri->stats().n_boundary + 16);
  b.tri->for_each_interior_cell([&](CellId c) { tri_cells.insert(c, 1); });
  b.tri->for_each_boundary_cell([&](CellId c, std::size_t k) {
    if (b.tri->boundary_center_in(k)) tri_cells.insert(c, 1);
  });
  b.n_tri_cells = tri_cells.size();
  std::vector<CellId> cover = JuhaszBaseline::h3_cover(poly, res);
  CellHash h3c(cover.size() + 16);
  for (CellId c : cover) {
    h3c.insert(c, 1);
    if (!tri_cells.contains(c)) ++b.cover_only_h3;
  }
  tri_cells.for_each([&](CellId c, std::uint32_t) {
    if (!h3c.contains(c)) ++b.cover_only_tri;
  });
  return b;
}

// ------------------------------------------------------------------------------------------------------------ CSV
struct Row {
  std::string scenario, polygon, method;
  std::size_t n_vertices = 0, n_points = 0;
  int res = 0;
  unsigned threads = 1;
  double encode_s = kNaN, cover_s = kNaN, join_s = kNaN, fused_s = kNaN;
  // phần của cover_s: polygonToCells của Juhász. cover_delta_s (thời gian estimate_delta_deg của Tri-State) chỉ có ở các lượt §15–§18; từ §19
  // bộ dựng không còn δ nên cột luôn trống (giữ để CSV cùng dạng với các lượt cũ trong history.zip).
  double cover_delta_s = kNaN, cover_polyfill_s = kNaN;
  std::size_t vector_matched = 0, matched = 0, missed = 0, extra = 0, cells = 0, ram = 0;
  double canary = kNaN;
  std::string note;
};

class Csv {
 public:
  explicit Csv(const std::string& path) : out_(path) {
    if (!out_) throw std::runtime_error("không ghi được " + path);
    out_ << "scenario,polygon,n_vertices,res,n_points,method,threads,encode_s,cover_s,join_s,fused_s,cover_delta_s,cover_polyfill_s,vector_matched,matched,missed,extra,"
            "cells,ram_bytes,canary_ghz,note\n";
  }
  void write(const Row& r) {
    out_ << r.scenario << ',' << r.polygon << ',' << r.n_vertices << ',' << r.res << ',' << r.n_points << ',' << r.method << ','
         << r.threads << ',';
    for (double v : {r.encode_s, r.cover_s, r.join_s, r.fused_s, r.cover_delta_s, r.cover_polyfill_s}) num(v);
    out_ << r.vector_matched << ',' << r.matched << ',' << r.missed << ',' << r.extra << ',' << r.cells << ',' << r.ram << ',';
    num(r.canary);
    out_ << r.note << '\n';
    out_.flush();
  }

 private:
  void num(double v) {
    if (!std::isnan(v)) {
      char buf[40];
      std::snprintf(buf, sizeof buf, "%.6g", v);
      out_ << buf;
    }
    out_ << ',';
  }
  std::ofstream out_;
};

// ------------------------------------------------------------------------------------------------- điểm và truth
struct Points {
  std::vector<double> lon, lat;
  std::size_t size() const { return lon.size(); }
};

Points fibonacci(std::size_t n) {
  Points p;
  p.lon.resize(n);
  p.lat.resize(n);
  gen::fill_fibonacci_soa(n, p.lon.data(), p.lat.data());
  return p;
}

Points urban(const Polygon& poly, const AcceleratedPip& exact, std::size_t n, std::uint64_t seed) {
  Points p;
  p.lon.resize(n);
  p.lat.resize(n);
  const auto v = gen::make_urban_points(poly, n, seed, [&](Point q) { return exact.contains(q); });
  gen::fill_soa_from_points(v, p.lon.data(), p.lat.data());
  return p;
}

std::vector<std::uint8_t> truth_of(const AcceleratedPip& exact, const Points& p, unsigned hw) {
  std::vector<std::uint8_t> t(p.size());
  parallel_chunks(p.size(), kParallelChunk, hw, [&](unsigned, std::size_t a, std::size_t e) {
    for (std::size_t i = a; i < e; ++i) t[i] = exact.contains({p.lon[i], p.lat[i]}) ? 1 : 0;
  });
  return t;
}

void h3_encode(int res, const double* lon, const double* lat, std::size_t n, CellId* out) {
  for (std::size_t i = 0; i < n; ++i) {
    LatLng ll{lat[i] * kRad, lon[i] * kRad};
    H3Index c = 0;
    if (latLngToCell(&ll, res, &c) != E_SUCCESS) c = 0;
    out[i] = c;
  }
}

// Đo xoay vòng một nhóm hàm (mỗi lượt chạy mọi hàm một lần, thứ tự xoay), trả TRUNG VỊ thời gian của từng hàm (§30). Lượt làm nóng không
// tính.
std::vector<double> measure_rr(const std::vector<std::function<void()>>& fs) {
  const std::size_t m = fs.size();
  std::vector<std::vector<double>> t(m);
  double longest = 0.0;
  for (std::size_t i = 0; i < m; ++i) {  // làm nóng + ước lượng thời gian
    const double t0 = now_s();
    fs[i]();
    longest = std::max(longest, now_s() - t0);
  }
  const int reps = reps_for(longest);
  for (int r = 0; r < reps; ++r)
    for (std::size_t k = 0; k < m; ++k) {
      const std::size_t i = (k + static_cast<std::size_t>(r)) % m;
      const double t0 = now_s();
      fs[i]();
      t[i].push_back(now_s() - t0);
    }
  std::vector<double> med(m);
  for (std::size_t i = 0; i < m; ++i) med[i] = median(t[i]);
  return med;
}

struct Acc {
  std::size_t matched = 0, missed = 0, extra = 0;
};
Acc accuracy(const std::vector<std::uint8_t>& out, const std::vector<std::uint8_t>& truth) {
  Acc a;
  for (std::size_t i = 0; i < out.size(); ++i) {
    a.matched += out[i] != 0;
    a.missed += truth[i] != 0 && out[i] == 0;
    a.extra += truth[i] == 0 && out[i] != 0;
  }
  return a;
}

// ---------------------------------------------------------------------------------------- dữ liệu cho bản đồ (Fig. 4)
// Ghi: đa giác; mẫu điểm của Juhász (tp/tn lấy mẫu, fn/fp đủ) toàn vùng; và một khung zoom quanh ô lưới 0.02° có nhiều điểm sai
// nhất: mọi điểm trong khung + biên các ô biên của Tri-State trong khung, gắn cờ «cover» (tâm trong đa giác: Juhász coi cả ô là
// trong ⇒ điểm extra) hay «gap» (tâm ngoài: Juhász bỏ cả ô ⇒ điểm missed).
void export_map(const std::string& dir, const std::string& name, int res, const Polygon& poly, const TriStateIndex& tri, const Points& p,
                const std::vector<std::uint8_t>& juh, const std::vector<std::uint8_t>& truth) {
  const std::string base = dir + "/juhasz_map_" + name + "_r" + std::to_string(res);
  {
    std::ofstream f(dir + "/juhasz_map_" + name + "_polygon.csv");
    f << "ring,lon,lat\n";
    for (std::size_t r = 0; r < poly.rings.size(); ++r)
      for (const Point& q : poly.rings[r]) f << r << ',' << q.x << ',' << q.y << '\n';
  }
  constexpr double kBin = 0.02, kPad = 0.004;
  using Key = std::pair<long long, long long>;  // (ô lưới theo kinh độ, theo vĩ độ); floor nên đúng cả với tọa độ âm
  std::vector<Key> keys;
  for (std::size_t i = 0; i < p.size(); ++i)
    if (juh[i] != truth[i])
      keys.emplace_back(static_cast<long long>(std::floor(p.lon[i] / kBin)), static_cast<long long>(std::floor(p.lat[i] / kBin)));
  std::sort(keys.begin(), keys.end());
  Key best_key{0, 0};
  std::size_t best_n = 0;
  for (std::size_t i = 0; i < keys.size();) {
    std::size_t j = i;
    while (j < keys.size() && keys[j] == keys[i]) ++j;
    if (j - i > best_n) {
      best_n = j - i;
      best_key = keys[i];
    }
    i = j;
  }
  const double bx = static_cast<double>(best_key.first) * kBin, by = static_cast<double>(best_key.second) * kBin;
  // khung vuông theo km quanh tâm ô lưới dày lỗi nhất (kinh độ nới theo 1/cos(vĩ độ))
  const double cx = bx + 0.5 * kBin, cy = by + 0.5 * kBin, hh = 0.5 * kBin + kPad, hw = hh / std::max(0.05, std::cos(cy * kRad));
  const BBox win{cx - hw, cy - hh, cx + hw, cy + hh};
  auto in_win = [&](double x, double y) { return x >= win.xmin && x <= win.xmax && y >= win.ymin && y <= win.ymax; };
  {
    std::ofstream f(base + "_window.csv");
    f << "xmin,ymin,xmax,ymax,n_wrong_in_bin\n" << win.xmin << ',' << win.ymin << ',' << win.xmax << ',' << win.ymax << ',' << best_n << '\n';
  }
  {
    std::ofstream f(base + "_points.csv");
    f << "lon,lat,kind,in_window\n";
    const std::size_t step = std::max<std::size_t>(1, p.size() / 60000);
    const char* kinds[2][2] = {{"tn", "fp"}, {"fn", "tp"}};  // [truth][juhász]
    for (std::size_t i = 0; i < p.size(); ++i) {
      const bool wrong = juh[i] != truth[i], w = in_win(p.lon[i], p.lat[i]);
      if (wrong || w || i % step == 0)
        f << p.lon[i] << ',' << p.lat[i] << ',' << kinds[truth[i] != 0][juh[i] != 0] << ',' << (w ? 1 : 0) << '\n';
    }
  }
  {
    std::ofstream f(base + "_cells.csv");
    f << "cell,kind,k,lon,lat\n";
    tri.for_each_boundary_cell([&](CellId c, std::size_t k) {
      LatLng ctr;
      cellToLatLng(c, &ctr);
      if (!in_win(ctr.lng / kRad, ctr.lat / kRad)) return;
      CellBoundary cb;
      cellToBoundary(c, &cb);
      const char* kind = tri.boundary_center_in(k) ? "cover" : "gap";
      for (int v = 0; v <= cb.numVerts; ++v) {
        const LatLng& q = cb.verts[v % cb.numVerts];
        char hex[24];
        std::snprintf(hex, sizeof hex, "%llx", static_cast<unsigned long long>(c));
        f << hex << ',' << kind << ',' << v << ',' << q.lng / kRad << ',' << q.lat / kRad << '\n';
      }
    });
  }
  std::printf("  bản đồ: %s_{points,cells}.csv (khung %.3f,%.3f – %.3f,%.3f; %zu điểm sai trong ô dày nhất)\n", base.c_str(), win.xmin, win.ymin,
              win.xmax, win.ymax, best_n);
}

// ------------------------------------------------------------------------------------------------- một cấu hình
struct Ctx {
  Csv* csv;
  std::string scenario, polygon, dir;
  std::size_t n_vertices = 0;
  unsigned hw = 1;
  bool map = false;
};

void run_config(Ctx& c, const Built& b, int res, const Points& p, const std::vector<std::uint8_t>& truth) {
  const std::size_t n = p.size();
  const double* x = p.lon.data();
  const double* y = p.lat.data();
  std::size_t vec_pos = 0;
  for (std::uint8_t t : truth) vec_pos += t;
  const H3VecEncoder& enc = b.tri->encoder();
  std::vector<CellId> cells(n), cells_h3(n);
  const unsigned hw = c.hw;
  const double can0 = canary_ghz();

  // ---- pha encode: encoder vector và libh3, 1 luồng và hw luồng
  auto enc_vec = [&](unsigned T) {
    return [&, T] { parallel_chunks(n, kParallelChunk, T, [&](unsigned, std::size_t a, std::size_t e) { enc.encode(x + a, y + a, e - a, cells.data() + a); }); };
  };
  auto enc_h3 = [&](unsigned T) {
    return [&, T] { parallel_chunks(n, kParallelChunk, T, [&](unsigned, std::size_t a, std::size_t e) { h3_encode(res, x + a, y + a, e - a, cells_h3.data() + a); }); };
  };
  const std::vector<double> te = measure_rr({enc_vec(1), enc_h3(1), enc_vec(hw), enc_h3(hw)});
  std::size_t enc_mismatch = 0;
  for (std::size_t i = 0; i < n; ++i) enc_mismatch += cells[i] != cells_h3[i];

  // ---- pha join (điểm đã mã hóa) và đường gộp (fused), theo từng số luồng
  std::vector<std::uint8_t> o_tri(n), o_juh(n), o_geos(n), o_ftri(n), o_fjuh(n), o_jt(n), o_fjt(n);
  struct J {
    double tri, juh, geos, ftri, fjuh, jt, fjt;
  };
  auto join_at = [&](unsigned T) {
    auto par = [&, T](auto&& f) { parallel_chunks(n, kParallelChunk, T, f); };
    const std::vector<double> t = measure_rr({
        [&] { par([&](unsigned, std::size_t a, std::size_t e) { b.tri->contains_batch_cells(x + a, y + a, cells.data() + a, e - a, o_tri.data() + a); }); },
        [&] { par([&](unsigned, std::size_t a, std::size_t e) { b.juh->contains_batch_cells(cells.data() + a, e - a, o_juh.data() + a); }); },
        [&] { par([&](unsigned w, std::size_t a, std::size_t e) { b.geos[w]->contains_batch(x + a, y + a, e - a, o_geos.data() + a); }); },
        [&] { par([&](unsigned, std::size_t a, std::size_t e) { b.tri->contains_batch(x + a, y + a, e - a, o_ftri.data() + a); }); },
        [&] { par([&](unsigned, std::size_t a, std::size_t e) { b.juh->contains_batch(x + a, y + a, e - a, o_fjuh.data() + a); }); },
        [&] { par([&](unsigned, std::size_t a, std::size_t e) { b.juh_t->contains_batch_cells(cells.data() + a, e - a, o_jt.data() + a); }); },
        [&] { par([&](unsigned, std::size_t a, std::size_t e) { b.juh_t->contains_batch(x + a, y + a, e - a, o_fjt.data() + a); }); },
    });
    return J{t[0], t[1], t[2], t[3], t[4], t[5], t[6]};
  };
  const J j1 = join_at(1);
  const J jm = join_at(hw);
  const double can1 = canary_ghz();
  const std::string flag = std::fabs(can1 - can0) > 0.15 * std::max(can0, can1) ? "xung_nhip_doi_trong_phep_do" : "";

  const Acc a_tri = accuracy(o_tri, truth), a_juh = accuracy(o_juh, truth), a_geos = accuracy(o_geos, truth);
  const Acc a_ftri = accuracy(o_ftri, truth), a_fjuh = accuracy(o_fjuh, truth);
  if (a_ftri.missed + a_ftri.extra != a_tri.missed + a_tri.extra || a_fjuh.matched != a_juh.matched)
    std::printf("  !! đường gộp khác đường tách pha (tri %zu/%zu, juh %zu/%zu)\n", a_ftri.missed, a_ftri.extra, a_fjuh.matched, a_juh.matched);
  if (o_jt != o_juh || o_fjt != o_fjuh) std::printf("  !! Juhász bảng tối ưu khác bảng của bài\n");
  if (a_tri.missed + a_tri.extra + a_geos.missed + a_geos.extra != 0)
    std::printf("  !! phương pháp exact lệch ground truth: tri %zu/%zu geos %zu/%zu\n", a_tri.missed, a_tri.extra, a_geos.missed, a_geos.extra);

  for (unsigned T : {1U, hw}) {
    const bool m = T != 1;
    const J& j = m ? jm : j1;
    auto row = [&](const char* method, double e, double cov, double jn, double fu, const Acc& acc, std::size_t ncell, std::size_t ram,
                   double part_fill = kNaN) {
      Row r;
      r.scenario = c.scenario;
      r.polygon = c.polygon;
      r.n_vertices = c.n_vertices;
      r.res = res;
      r.n_points = n;
      r.method = method;
      r.threads = T;
      r.encode_s = e;
      r.cover_s = cov;
      r.join_s = jn;
      r.fused_s = fu;
      r.cover_polyfill_s = part_fill;
      r.vector_matched = vec_pos;
      r.matched = acc.matched;
      r.missed = acc.missed;
      r.extra = acc.extra;
      r.cells = ncell;
      r.ram = ram;
      r.canary = 0.5 * (can0 + can1);
      r.note = flag;
      c.csv->write(r);
      const double tot = (std::isnan(e) ? 0.0 : e) + cov + jn;
      std::printf("  %-10s T=%-2u enc %8.4f  cover %8.4f  join %8.4f  fused %8.4f  | tổng %8.4f s  matched %9zu (vector %zu) miss %zu extra %zu\n",
                  method, T, std::isnan(e) ? 0.0 : e, cov, jn, std::isnan(fu) ? 0.0 : fu, tot, acc.matched, vec_pos, acc.missed, acc.extra);
    };
    row("tristate", te[m ? 2 : 0], m ? b.t_tri_mt : b.t_tri, j.tri, j.ftri, a_tri, b.tri->stats().n_interior + b.tri->stats().n_boundary, b.ram_tri);
    row("juhasz", te[m ? 2 : 0], b.t_juh, j.juh, j.fjuh, a_juh, b.n_cover, b.ram_juh, b.t_juh_fill);
    row("juhasz_tuned", te[m ? 2 : 0], b.t_juh_t, j.jt, j.fjt, a_juh, b.n_cover, b.ram_juh_t, b.t_juh_fill);
    row("juhasz_h3", te[m ? 3 : 1], b.t_juh, j.juh, kNaN, a_juh, b.n_cover, b.ram_juh, b.t_juh_fill);
    row("geos", 0.0, b.t_geos, j.geos, kNaN, a_geos, 0, b.ram_geos);
  }
  if (enc_mismatch != 0) std::printf("  !! encoder vector khác libh3 ở %zu điểm\n", enc_mismatch);
  if (c.map) export_map(c.dir, c.polygon, res, b.tri->polygon(), *b.tri, p, o_juh, truth);
}

Polygon load(const std::string& data, const std::string& name) { return load_polygon_txt(data + "/" + name + ".txt"); }

int probe(const std::string& data, const std::string& name, const std::vector<int>& res) {
  const Polygon poly = load(data, name);
  std::printf("%s: %zu vòng, %zu đỉnh\n", name.c_str(), poly.rings.size(), poly.num_vertices());
  for (int r : res) {
    const Built b = build_all(poly, r, 1, true);
    std::printf("  res %2d: tri %.3f s (%zu Cin + %zu biên)  juhász %.3f s (polygonToCells %.3f s, %zu ô)  geos %.4f s  | phủ libh3 − tâm "
                "Tri-State: +%lld / −%lld ô\n",
                r, b.t_tri, b.tri->stats().n_interior, b.tri->stats().n_boundary, b.t_juh, b.t_juh_fill, b.n_cover, b.t_geos, b.cover_only_h3,
                b.cover_only_tri);
    std::fflush(stdout);
  }
  return 0;
}

// ------------------------------------------------------------------------- §27: chọn res thích nghi (2D) và Level 2 công bằng
// Bộ lọc hộp bao dùng cho BASELINE (§27): khúc 256 điểm, chỉ chạy f trên điểm trong hộp bao, điểm ngoài cho 0 — cùng phép loại rẻ mà
// Tri-State có sẵn (TriStateOptions::bbox_filter), để tỉ số Level 2 / đường gộp không dựa vào việc chỉ một bên có bộ lọc.
template <class F>
void bbox_prefiltered(const BBox& bb, const double* x, const double* y, const CellId* cells, std::size_t n, std::uint8_t* out, F&& f) {
  constexpr std::size_t kC = 256;
  double gx[kC], gy[kC];
  CellId gc[kC];
  std::uint32_t gi[kC];
  std::uint8_t go[kC];
  for (std::size_t b = 0; b < n; b += kC) {
    const std::size_t m = std::min(kC, n - b);
    std::size_t k = 0;
    for (std::size_t i = 0; i < m; ++i) {
      gi[k] = static_cast<std::uint32_t>(i);
      k += static_cast<std::size_t>(bb.contains({x[b + i], y[b + i]}));
    }
    std::memset(out + b, 0, m);
    if (k == 0) continue;
    for (std::size_t j = 0; j < k; ++j) {
      gx[j] = x[b + gi[j]];
      gy[j] = y[b + gi[j]];
      if (cells != nullptr) gc[j] = cells[b + gi[j]];
    }
    f(gx, gy, cells != nullptr ? gc : nullptr, k, go);
    for (std::size_t j = 0; j < k; ++j) out[b + gi[j]] = go[j];
  }
}

// juhasz_bench adaptive: hai phần, ghi chung một CSV (cột kind).
//   onthefly — 14 cấu hình on-the-fly của Bảng 4 (urban LON_URBAN r9/r10 1M; global BRA r5/r6, ZAF r6/r7 × 0.1M/1M/5M Fibonacci), T = 1 và
//     mọi luồng: geos (dựng + PreparedIntersects), tri_fixed (dựng ở res của Bảng 4 + truy vấn lô), tri_auto_res (đếm điểm trong hộp bao →
//     r* của mô hình → dựng + truy vấn lô), tri_oneshot (contains_oneshot: đường «pip» hoặc «index» ghi ở cột path).
//   l2 — Level 2 (cell id có sẵn, chỉ mục dựng sẵn) và đường gộp, một luồng và mọi luồng: Tri-State có / không bộ lọc hộp bao, Juhász bảng
//     tối ưu có / không bộ lọc hộp bao (bbox_prefiltered) — tỉ số công bằng của §27.
int adaptive(const std::string& data, const std::string& out_path, bool quick) {
  const unsigned hw = std::max(1U, std::thread::hardware_concurrency());
  std::ofstream csv(out_path);
  if (!csv) throw std::runtime_error("không ghi được " + out_path);
  csv << "kind,scenario,polygon,res,n_points,threads,method,res_used,path,in_bbox,seconds,missed,extra,canary_ghz\n";
  auto write = [&](const char* kind, const char* scen, const char* poly, int res, std::size_t n, unsigned T, const std::string& method, int res_used,
                   const char* path, std::size_t in_bbox, double s, const Acc& a, double can) {
    csv << kind << ',' << scen << ',' << poly << ',' << res << ',' << n << ',' << T << ',' << method << ',' << res_used << ',' << path << ','
        << in_bbox << ',' << s << ',' << a.missed << ',' << a.extra << ',' << can << '\n';
    csv.flush();
  };
  struct Cfg {
    const char* scenario;
    const char* poly;
    int res;
    std::size_t n;
  };
  std::vector<Cfg> cfgs;
  if (quick) {
    cfgs = {{"urban", "LON_URBAN", 9, 200'000}, {"global", "ZAF", 6, 100'000}};
  } else {
    cfgs = {{"urban", "LON_URBAN", 9, 1'000'000}, {"urban", "LON_URBAN", 10, 1'000'000}};
    for (const char* p : {"BRA", "ZAF"})
      for (int r : std::string(p) == "BRA" ? std::vector<int>{5, 6} : std::vector<int>{6, 7})
        for (std::size_t n : {std::size_t{100'000}, std::size_t{1'000'000}, std::size_t{5'000'000}}) cfgs.push_back({"global", p, r, n});
  }
  std::printf("juhasz_bench adaptive: %zu cấu hình, T = 1 và %u, ghi %s\n", cfgs.size(), hw, out_path.c_str());
  std::size_t wins[3][2] = {};  // [fixed, auto, oneshot][T == 1 ? 0 : 1]: số cấu hình thắng GEOS
  std::string cur_poly;
  Polygon poly;
  std::unique_ptr<AcceleratedPip> exact;
  std::vector<std::unique_ptr<GeosBaseline>> geos;
  for (const Cfg& c : cfgs) {
    if (cur_poly != c.poly) {
      cur_poly = c.poly;
      poly = load(data, c.poly);
      exact = std::make_unique<AcceleratedPip>(poly);
      geos.clear();
      for (unsigned k = 0; k < hw; ++k) {
        geos.push_back(std::make_unique<GeosBaseline>(poly));
        (void)geos.back()->contains({poly.rings[0][0].x, poly.rings[0][0].y});
      }
    }
    const Points p = std::string(c.scenario) == "urban" ? urban(poly, *exact, c.n, 201) : fibonacci(c.n);
    const auto truth = truth_of(*exact, p, hw);
    const std::size_t n = p.size();
    const double* x = p.lon.data();
    const double* y = p.lat.data();
    const BBox bb = poly.bbox();
    std::size_t nb = 0;
    for (std::size_t i = 0; i < n; ++i) nb += bb.contains({x[i], y[i]});
    std::printf("\n=== %s %s res %d, %zu điểm (%zu trong hộp bao) ===\n", c.scenario, c.poly, c.res, n, nb);
    std::fflush(stdout);
    for (unsigned T : {1U, hw}) {
      const double can0 = canary_ghz();
      std::vector<std::uint8_t> o_geos(n), o_fix(n), o_auto(n), o_one(n);
      int r_auto = -1;
      OneshotStats one{};
      const std::vector<double> t = measure_rr({
          [&] { const GeosBaseline g(poly); (void)g.contains({poly.rings[0][0].x, poly.rings[0][0].y}); },
          [&] {
            parallel_chunks(n, kParallelChunk, T, [&](unsigned w, std::size_t a, std::size_t e) { geos[w]->contains_batch(x + a, y + a, e - a, o_geos.data() + a); });
          },
          [&] {
            const TriStateIndex ix = TriStateIndex::build(poly, c.res, tri_options(T));
            ix.contains_batch_mt(x, y, n, o_fix.data(), T);
          },
          [&] {  // cùng quy tắc luồng với contains_oneshot: đếm song song từ 2^17 điểm, dựng nhỏ một luồng
            std::atomic<std::size_t> cnt{0};
            parallel_chunks(n, kParallelChunk, n >= (std::size_t{1} << 17) ? T : 1U, [&](unsigned, std::size_t a, std::size_t e) {
              std::size_t k = 0;
              for (std::size_t i = a; i < e; ++i) k += bb.contains({x[i], y[i]});
              cnt += k;
            });
            AdvisorOptions ao;
            ao.expected_points = static_cast<double>(cnt.load());
            ao.build_threads = T;
            ao.query_threads = T;
            const PolygonShape shape = measure_shape(poly);
            r_auto = advise_resolution(shape, ao).res;
            const TriStateIndex ix = TriStateIndex::build(poly, r_auto, tri_options(suggest_build_threads(shape, r_auto, T)));
            ix.contains_batch_mt(x, y, n, o_auto.data(), T);
          },
          [&] { contains_oneshot(poly, x, y, n, o_one.data(), T, &one); },
      });
      const double can = 0.5 * (can0 + canary_ghz());
      const double t_geos = t[0] + t[1];
      const Acc a_geos = accuracy(o_geos, truth), a_fix = accuracy(o_fix, truth), a_auto = accuracy(o_auto, truth), a_one = accuracy(o_one, truth);
      write("onthefly", c.scenario, c.poly, c.res, n, T, "geos", -1, "", nb, t_geos, a_geos, can);
      write("onthefly", c.scenario, c.poly, c.res, n, T, "tri_fixed", c.res, "index", nb, t[2], a_fix, can);
      write("onthefly", c.scenario, c.poly, c.res, n, T, "tri_auto_res", r_auto, "index", nb, t[3], a_auto, can);
      write("onthefly", c.scenario, c.poly, c.res, n, T, "tri_oneshot", one.res, one.used_index ? "index" : "pip", nb, t[4], a_one, can);
      const unsigned ti = T == 1 ? 0 : 1;
      wins[0][ti] += t[2] < t_geos;
      wins[1][ti] += t[3] < t_geos;
      wins[2][ti] += t[4] < t_geos;
      std::printf("  T=%-2u geos %8.2f ms | fixed r%-2d %8.2f ms (×%.2f) | auto r%-2d %8.2f ms (×%.2f) | oneshot %-5s r%-2d %8.2f ms (×%.2f)  "
                  "sai: %zu/%zu/%zu/%zu\n",
                  T, t_geos * 1e3, c.res, t[2] * 1e3, t_geos / t[2], r_auto, t[3] * 1e3, t_geos / t[3], one.used_index ? "index" : "pip", one.res,
                  t[4] * 1e3, t_geos / t[4], a_geos.missed + a_geos.extra, a_fix.missed + a_fix.extra, a_auto.missed + a_auto.extra,
                  a_one.missed + a_one.extra);
      std::fflush(stdout);
    }
  }
  std::printf("\nthắng GEOS (on-the-fly, %zu cấu hình): fixed %zu (T=1) / %zu (T=%u); auto_res %zu / %zu; oneshot %zu / %zu\n", cfgs.size(), wins[0][0],
              wins[0][1], hw, wins[1][0], wins[1][1], wins[2][0], wins[2][1]);

  // ---- l2: Level 2 và đường gộp, có / không bộ lọc hộp bao ở CẢ HAI phía (chỉ cấu hình 5M điểm toàn cầu và urban)
  std::printf("\n--- Level 2 / đường gộp: bộ lọc hộp bao ở cả hai phía ---\n");
  for (const Cfg& c : cfgs) {
    if (std::string(c.scenario) == "global" && c.n != (quick ? 100'000 : 5'000'000)) continue;
    if (std::string(c.scenario) == "urban" && c.res != 9) continue;
    poly = load(data, c.poly);
    cur_poly.clear();
    exact = std::make_unique<AcceleratedPip>(poly);
    const Points p = std::string(c.scenario) == "urban" ? urban(poly, *exact, c.n, 201) : fibonacci(c.n);
    const auto truth = truth_of(*exact, p, hw);
    const std::size_t n = p.size();
    const double* x = p.lon.data();
    const double* y = p.lat.data();
    const BBox bb = poly.bbox();
    TriStateIndex tri = TriStateIndex::build(poly, c.res, tri_options());
    const JuhaszBaseline jt(c.res, JuhaszBaseline::h3_cover(poly, c.res), JuhaszTable::Tuned);
    std::vector<CellId> cells(n);
    tri.encoder().encode(x, y, n, cells.data());
    for (unsigned T : {1U, hw}) {
      const double can0 = canary_ghz();
      std::vector<std::vector<std::uint8_t>> o(8, std::vector<std::uint8_t>(n));
      auto par = [&, T](auto&& f) { parallel_chunks(n, kParallelChunk, T, f); };
      const std::vector<double> t = measure_rr({
          [&] { tri.set_bbox_filter(true); par([&](unsigned, std::size_t a, std::size_t e) { tri.contains_batch_cells(x + a, y + a, cells.data() + a, e - a, o[0].data() + a); }); },
          [&] { tri.set_bbox_filter(false); par([&](unsigned, std::size_t a, std::size_t e) { tri.contains_batch_cells(x + a, y + a, cells.data() + a, e - a, o[1].data() + a); }); },
          [&] { par([&](unsigned, std::size_t a, std::size_t e) { jt.contains_batch_cells(cells.data() + a, e - a, o[2].data() + a); }); },
          [&] {
            par([&](unsigned, std::size_t a, std::size_t e) {
              bbox_prefiltered(bb, x + a, y + a, cells.data() + a, e - a, o[3].data() + a,
                               [&](const double*, const double*, const CellId* gc, std::size_t k, std::uint8_t* go) { jt.contains_batch_cells(gc, k, go); });
            });
          },
          [&] { tri.set_bbox_filter(true); par([&](unsigned, std::size_t a, std::size_t e) { tri.contains_batch(x + a, y + a, e - a, o[4].data() + a); }); },
          [&] { tri.set_bbox_filter(false); par([&](unsigned, std::size_t a, std::size_t e) { tri.contains_batch(x + a, y + a, e - a, o[5].data() + a); }); },
          [&] { par([&](unsigned, std::size_t a, std::size_t e) { jt.contains_batch(x + a, y + a, e - a, o[6].data() + a); }); },
          [&] {
            par([&](unsigned, std::size_t a, std::size_t e) {
              bbox_prefiltered(bb, x + a, y + a, nullptr, e - a, o[7].data() + a,
                               [&](const double* gx, const double* gy, const CellId*, std::size_t k, std::uint8_t* go) { jt.contains_batch(gx, gy, k, go); });
            });
          },
      });
      tri.set_bbox_filter(true);
      const double can = 0.5 * (can0 + canary_ghz());
      const char* names[8] = {"tri_join_bbox", "tri_join_nobbox", "juhasz_tuned_join", "juhasz_tuned_join_bbox",
                              "tri_fused_bbox", "tri_fused_nobbox", "juhasz_tuned_fused", "juhasz_tuned_fused_bbox"};
      for (int k = 0; k < 8; ++k) write("l2", c.scenario, c.poly, c.res, n, T, names[k], c.res, "", 0, t[k], accuracy(o[k], truth), can);
      // Juhász (tâm ô) có thể cho «trong» với điểm ngoài hộp bao (ô có tâm trong đa giác chìa ra ngoài hộp): bộ lọc chỉ được BỚT các điểm
      // extra đó, không được đổi điểm nào trong hộp bao.
      for (int k : {2, 6}) {
        std::size_t changed_inside = 0, removed_extra = 0;
        for (std::size_t i = 0; i < n; ++i) {
          if (o[k][i] == o[k + 1][i]) continue;
          if (bb.contains({x[i], y[i]})) ++changed_inside;
          else removed_extra += truth[i] == 0;
        }
        if (changed_inside != 0) std::printf("  !! bộ lọc hộp bao đổi %zu kết quả Juhász trong hộp bao\n", changed_inside);
        else if (removed_extra != 0) std::printf("  (bộ lọc hộp bao bớt %zu điểm extra ngoài hộp bao của Juhász)\n", removed_extra);
      }
      std::printf("  %s %s r%d T=%-2u join: tri %.2f/%.2f ms (lọc/không)  juh_t %.2f/%.2f ms → tri÷juh_t ×%.2f (cùng lọc) ×%.2f (chỉ tri lọc) | "
                  "fused: tri %.2f/%.2f  juh_t %.2f/%.2f → ×%.2f (cùng lọc)\n",
                  c.scenario, c.poly, c.res, T, t[0] * 1e3, t[1] * 1e3, t[3] * 1e3, t[2] * 1e3, t[3] / t[0], t[2] / t[0], t[4] * 1e3, t[5] * 1e3,
                  t[7] * 1e3, t[6] * 1e3, t[7] / t[4]);
      std::fflush(stdout);
    }
  }
  std::printf("\nXong: %s\n", out_path.c_str());
  return 0;
}

}  // namespace

int main(int argc, char** argv) {
  std::string profile = "full", out = "results_juhasz.csv", dir = ".", env;
  std::string data = std::string(std::getenv("HOME") ? std::getenv("HOME") : ".") + "/pip_data";
  std::vector<std::string> pos;
  bool out_set = false;
  for (int i = 1; i < argc; ++i) {
    const std::string a = argv[i];
    auto next = [&]() -> std::string {
      if (i + 1 >= argc) throw std::runtime_error("thiếu giá trị cho " + a);
      return argv[++i];
    };
    if (a == "--profile") profile = next();
    else if (a == "--out") {
      out = next();
      out_set = true;
    }
    else if (a == "--dir") dir = next();
    else if (a == "--data") data = next();
    else if (a == "--env") env = next();
    else if (a == "--no-coarse") g_coarse = false;
    else pos.push_back(a);
  }
  if (!pos.empty() && pos[0] == "adaptive") return adaptive(data, out_set ? out : dir + "/adaptive.csv", profile == "quick");
  if (!pos.empty() && pos[0] == "probe") {
    if (pos.size() < 3) throw std::runtime_error("probe POLY res...");
    std::vector<int> res;
    for (std::size_t i = 2; i < pos.size(); ++i) res.push_back(std::stoi(pos[i]));
    return probe(data, pos[1], res);
  }
  const bool quick = profile == "quick";
  const unsigned hw = std::max(1U, std::thread::hardware_concurrency());

  // Định nghĩa cố định (phiên bản 1; phiên bản 2 của benchmark chuẩn, §22, giữ nguyên kịch bản và chỉ thêm juhasz_tuned). urban: như Fig. 3–4 của bài (1M điểm, 5 cụm, H3 res 9 và 10). global: như Fig. 5 (Brazil, Nam
  // Phi; lưới Fibonacci 100k / 1M / 5M; res thô / mịn mỗi nước chọn theo cỡ tập phủ: ~30K ô / ~220K ô. Mịn hơn thì polygonToCells
  // của libh3 tốn hàng chục giây mỗi lần dựng: Nam Phi res 8 21 s, Brazil res 6 16.5 s — xem probe).
  struct Global {
    const char* poly;
    std::vector<int> res;
  };
  const std::vector<int> urban_res = quick ? std::vector<int>{9} : std::vector<int>{9, 10};
  const std::size_t urban_n = quick ? 200'000 : 1'000'000;
  const std::vector<Global> globals = quick ? std::vector<Global>{{"ZAF", {6}}} : std::vector<Global>{{"BRA", {5, 6}}, {"ZAF", {6, 7}}};
  const std::vector<std::size_t> global_n = quick ? std::vector<std::size_t>{100'000} : std::vector<std::size_t>{100'000, 1'000'000, 5'000'000};

  Csv csv(out);
  const double can = canary_ghz();
  if (!env.empty()) {
    std::ofstream f(env);
    f << "juhasz_bench (§15): profile=" << profile << ", luồng phần cứng " << hw << ", canary lúc bắt đầu " << can << " GHz\n";
    f << "lưới thô Tri-State phân cấp (§17): " << (g_coarse ? "BẬT (mặc định)" : "TẮT (--no-coarse, Tri-State phẳng §16)") << "\n";
    f << "số liệu (§30): mỗi pha (dựng, mã hóa, join, gộp) là TRUNG VỊ của các lượt xoay vòng (dựng: tới 5 vòng; pha khác 7 / 5 / 3 lượt "
         "theo thời gian ước tính)\n";
    f << "urban: LON_URBAN (ne_10m_urban_areas chứa -0.1276,51.5072), " << urban_n << " điểm hỗn hợp Gaussian 5 cụm (seed 201), res";
    for (int r : urban_res) f << ' ' << r;
    f << "\nglobal: lưới Fibonacci toàn cầu, n =";
    for (std::size_t n : global_n) f << ' ' << n;
    for (const auto& g : globals) {
      f << "; " << g.poly << " res";
      for (int r : g.res) f << ' ' << r;
    }
    f << "\nGEOS " << GeosBaseline::version() << "\n";
  }
  std::printf("juhasz_bench: profile=%s, %u luồng phần cứng, canary %.2f GHz, ghi %s\n", profile.c_str(), hw, can, out.c_str());

  {  // ---- urban
    const Polygon poly = load(data, "LON_URBAN");
    const AcceleratedPip exact(poly);
    const Points p = urban(poly, exact, urban_n, 201);
    const auto truth = truth_of(exact, p, hw);
    Ctx c{&csv, "urban", "LON_URBAN", dir, poly.num_vertices(), hw, true};
    for (int r : urban_res) {
      std::printf("\n=== urban LON_URBAN (%zu đỉnh) res %d, %zu điểm ===\n", c.n_vertices, r, p.size());
      const Built b = build_all(poly, r, hw, quick);
      std::printf("  phủ: libh3 %zu ô, Tri-State «tâm trong» %zu ô (chỉ libh3 %lld, chỉ Tri-State %lld)\n", b.n_cover, b.n_tri_cells, b.cover_only_h3,
                  b.cover_only_tri);
      run_config(c, b, r, p, truth);
    }
  }
  for (const auto& g : globals) {  // ---- global
    const Polygon poly = load(data, g.poly);
    const AcceleratedPip exact(poly);
    Ctx c{&csv, "global", g.poly, dir, poly.num_vertices(), hw, false};
    for (int r : g.res) {
      std::printf("\n=== global %s (%zu đỉnh) res %d ===\n", g.poly, c.n_vertices, r);
      const Built b = build_all(poly, r, hw, quick);
      std::printf("  phủ: libh3 %zu ô, Tri-State «tâm trong» %zu ô (chỉ libh3 %lld, chỉ Tri-State %lld)\n", b.n_cover, b.n_tri_cells, b.cover_only_h3,
                  b.cover_only_tri);
      for (std::size_t n : global_n) {
        const Points p = fibonacci(n);
        const auto truth = truth_of(exact, p, hw);
        std::printf("  -- %zu điểm Fibonacci\n", n);
        run_config(c, b, r, p, truth);
      }
    }
  }
  std::printf("\nXong: %s\n", out.c_str());
  return 0;
}
#endif
