// Join điểm × NHIỀU đa giác trên dữ liệu NYC (spec §26): điểm đón khách taxi × boroughs / neighborhoods / census blocks — bộ dữ liệu mà ACT
// (Kipf và cộng sự, EDBT 2020) dùng — so với Google S2ShapeIndex, baseline chính xác mà ACT lấy làm mốc.
//
//   nyc_bench [--data ~/pip_data/nyc] [--out DIR] [--res 9,10,11] [--n 0] [--truth 1000000] [--reps 7] [--grid 0.005] [--only LAYER]
//
// Phương pháp (một luồng; §30: throughput_mpts = TRUNG VỊ của --reps lượt, kèm lượt nhanh nhất và tứ phân vị Q1 / Q3):
//   tristate         PolygonJoin::join nhận lon/lat thô: lọc hộp bao + mã hóa H3 + truy vấn (chi phí mã hóa NẰM TRONG phép đo)
//   tristate_cells   như trên nhưng mã ô H3 của điểm đã tính sẵn (kịch bản pre-indexed; cách ACT đo: mã ô tính trước khi đo)
//   tristate_shared  §28: bảng ô dùng chung cho mọi đa giác (PolygonJoin::Options::shared); tristate / tristate_cells là đường cũ (shared =
//                    false: chỉ mục riêng từng đa giác + lưới lọc hộp bao --grid). Hậu tố _cells: mã ô sẵn.
//   tristate_shared_anc15   bảng chung (vùng ô hình học) tra bằng cellToParent(mã res 15, res) — cách tắt phổ biến khi dữ liệu lưu mã res 15;
//                    phân cấp H3 không lồng nhau nên KHÔNG được bảo đảm đúng: diff_vs_planar đo số cặp sai.
//   tristate_shared_prefix[_h3_15]  §29: bảng chung phân loại theo vùng tiền tố (Options::prefix_cells). Hậu tố _h3_15: nhận mã res 15 nguyên,
//                    lấy tổ tiên bằng phép bit trong phép đo — đúng với mọi res lưu trữ ≥ res chỉ mục.
//   s2_si10, s2_si1  MutableS2ShapeIndex (tối đa 10 / 1 cạnh mỗi ô, như SI10 / SI1 của ACT) + S2ContainsPointQuery, mô hình đỉnh CLOSED;
//                    nhận S2Point tính sẵn. Hậu tố _latlng: đổi lat/lng → S2Point nằm trong phép đo.
// Ngữ nghĩa KHÁC nhau: Tri-State dùng cạnh thẳng trong (kinh độ, vĩ độ) như GEOS; S2 dùng cạnh trắc địa trên cầu. Ở cỡ khối phố NYC hai
// mô hình lệch nhau cỡ micromet tới milimet, nên một số điểm sát cạnh được phân khác nhau: cột diff_vs_planar đếm số cặp (điểm, đa giác)
// khác với vị từ exact phẳng trên --truth điểm đầu (Tri-State phải = 0; S2 khác 0 không có nghĩa S2 sai).
// Bộ nhớ: index_bytes = số tự báo (PolygonJoin::memory_bytes / MutableS2ShapeIndex::SpaceUsed — cả hai KHÔNG tính hình học), heap_bytes = heap
// thật tăng thêm khi dựng (mallinfo2 sau malloc_trim; gồm bản sao đa giác, AcceleratedPip / S2Polygon) — dùng heap_bytes để so.
// Ghi <DIR>/results.csv và <DIR>/env.txt.
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <malloc.h>

#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "pip/core/accelerated_pip.hpp"
#include "pip/dggs/h3_encoder.hpp"
#include "pip/engine/polygon_join.hpp"
#include "nyc_io.hpp"

#include "s2_util.hpp"

using namespace pip;

namespace {

double now_s() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

// Heap đang dùng (glibc): đo RAM thật của cả cấu trúc — kể cả bản sao hình học và chỉ mục phụ — cho mọi phương pháp như nhau, vì
// MutableS2ShapeIndex::SpaceUsed() không tính các S2Polygon (kèm chỉ mục riêng của chúng) và PolygonJoin::memory_bytes() không tính đa giác
// và AcceleratedPip.
std::size_t heap_in_use() {
  const struct mallinfo2 m = mallinfo2();
  return m.uordblks + m.hblkhd;
}

using nyc::Keys;
using nyc::load_points;
using nyc::load_polys;
using nyc::planar_truth;
using nyc::sym_diff;

struct Row {
  std::string layer, method;
  int res = 0;
  std::size_t n_points = 0, pairs = 0, mem = 0, diff = 0, failed = 0, heap = 0;
  double build_s = 0, mpts = 0, best = 0, q1 = 0, q3 = 0;  // Mpts/s: trung vị, lượt nhanh nhất, tứ phân vị của THÔNG LƯỢNG
};

// §30: thông lượng từ thời gian của mọi lượt — trung vị (cột chính), lượt nhanh nhất và tứ phân vị (nội suy tuyến tính).
void set_throughput(Row& r, const std::vector<double>& secs) {
  std::vector<double> t;
  for (double s : secs) t.push_back(static_cast<double>(r.n_points) / s / 1e6);
  std::sort(t.begin(), t.end());
  auto q = [&](double f) {
    const double x = f * static_cast<double>(t.size() - 1);
    const std::size_t i = static_cast<std::size_t>(x);
    return i + 1 < t.size() ? t[i] + (x - static_cast<double>(i)) * (t[i + 1] - t[i]) : t.back();
  };
  r.mpts = q(0.5), r.q1 = q(0.25), r.q3 = q(0.75), r.best = t.back();
}

Keys keys_of(const PolygonJoin::Pairs& pr, std::size_t n_truth) {
  Keys k;
  for (std::size_t i = 0; i < pr.point.size(); ++i)
    if (static_cast<std::size_t>(pr.point[i]) < n_truth) k.push_back((static_cast<std::uint64_t>(pr.point[i]) << 20) | static_cast<std::uint32_t>(pr.poly[i]));
  std::sort(k.begin(), k.end());
  return k;
}

}  // namespace

int main(int argc, char** argv) {
  std::string data = std::string(std::getenv("HOME") ? std::getenv("HOME") : ".") + "/pip_data/nyc", out_dir = ".", only;
  std::vector<int> ress = {9, 10, 11};
  std::size_t n_limit = 0, n_truth = 1000000;
  int reps = 7;
  double grid = 0.005;
  for (int i = 1; i < argc; ++i) {
    const std::string a = argv[i];
    if (a == "--data" && i + 1 < argc) data = argv[++i];
    else if (a == "--out" && i + 1 < argc) out_dir = argv[++i];
    else if (a == "--n" && i + 1 < argc) n_limit = std::stoull(argv[++i]);
    else if (a == "--truth" && i + 1 < argc) n_truth = std::stoull(argv[++i]);
    else if (a == "--reps" && i + 1 < argc) reps = std::stoi(argv[++i]);
    else if (a == "--grid" && i + 1 < argc) grid = std::stod(argv[++i]);
    else if (a == "--only" && i + 1 < argc) only = argv[++i];
    else if (a == "--res" && i + 1 < argc) {
      ress.clear();
      std::stringstream ss(argv[++i]);
      for (std::string t; std::getline(ss, t, ',');) ress.push_back(std::stoi(t));
    } else {
      std::fprintf(stderr, "tham số lạ: %s\n", a.c_str());
      return 2;
    }
  }
  std::vector<double> lon, lat;
  load_points(data + "/points.f64", n_limit, lon, lat);
  const std::size_t n = lon.size();
  n_truth = std::min(n_truth, n);
  std::printf("%zu điểm; kiểm đúng sai trên %zu điểm đầu\n", n, n_truth);
  std::vector<S2Point> s2pts(n);
  for (std::size_t k = 0; k < n; ++k) s2pts[k] = s2util::to_point(lon[k], lat[k]);

  std::vector<Row> rows;
  std::size_t tri_bad = 0;
  for (const char* layer : {"boroughs", "neighborhoods", "census"}) {
    if (!only.empty() && only != layer) continue;
    const std::vector<Polygon> polys = load_polys(data + "/" + layer + ".polys");
    std::size_t nv = 0;
    for (const Polygon& p : polys) nv += p.num_vertices();
    const Keys truth = planar_truth(polys, lon.data(), lat.data(), n_truth);
    std::printf("== %s: %zu đa giác, %zu đỉnh; %zu cặp đúng trên %zu điểm\n", layer, polys.size(), nv, truth.size(), n_truth);

    // Cấu hình: đường cũ (chỉ mục riêng từng đa giác + lưới lọc), bảng ô dùng chung §28, bảng chung phân loại theo vùng tiền tố §29.
    struct Cfg {
      bool shared, prefix;
    };
    for (int res : ress)
      for (const Cfg cfg : {Cfg{false, false}, Cfg{true, false}, Cfg{true, true}}) {
      PolygonJoin::Options opt;
      opt.grid_deg = grid;
      opt.stats_sample_every = 0;
      opt.query_threads = 1;
      opt.shared = cfg.shared;
      opt.prefix_cells = cfg.prefix;
      malloc_trim(0);
      const std::size_t h0 = heap_in_use();
      const PolygonJoin join(polys, res, opt);
      malloc_trim(0);
      const std::size_t heap = heap_in_use() - std::min(heap_in_use(), h0);
      // Đầu vào của từng phương pháp: lon/lat thô; mã ô ở đúng res; tổ tiên ở res của mã res 15 (cellToParent, tính trước — cách tắt phổ
      // biến khi dữ liệu lưu mã res 15); mã res 15 nguyên (chỉ với vùng tiền tố: join tự lấy tổ tiên bằng phép bit, NẰM TRONG phép đo).
      enum class In { Raw, Cells, Anc15, Fine15 };
      std::vector<In> inputs = {In::Raw};
      if (!cfg.prefix) inputs.push_back(In::Cells);
      if (cfg.shared && !cfg.prefix) inputs.push_back(In::Anc15);
      if (cfg.prefix) inputs.push_back(In::Fine15);
      for (const In in : inputs) {
        std::vector<CellId> cells;
        if (in != In::Raw) {
          cells.resize(n);
          H3VecEncoder(in == In::Cells ? res : 15).encode(lon.data(), lat.data(), n, cells.data());
          if (in == In::Anc15) {
            const CellBlockCodec codec(res);
            for (CellId& c : cells) c = c == 0 ? 0 : codec.ancestor(c);
          }
        }
        const bool pre = in != In::Raw;
        const char* suffix = in == In::Cells ? "_cells" : in == In::Anc15 ? "_anc15" : in == In::Fine15 ? "_h3_15" : "";
        const std::string method = std::string(cfg.shared ? "tristate_shared" : "tristate") + (cfg.prefix ? "_prefix" : "") + suffix;
        Row r{layer, method, res, n, 0, join.memory_bytes(), 0, 0, 0, join.build_seconds(), 0};
        r.heap = heap;
        std::vector<double> secs;
        PolygonJoin::Pairs pr;
        for (int rep = 0; rep < reps; ++rep) {
          pr.point.clear(), pr.poly.clear();
          const double t0 = now_s();
          join.join(lon.data(), lat.data(), n, pr, nullptr, 1U, pre ? cells.data() : nullptr);
          secs.push_back(now_s() - t0);
        }
        set_throughput(r, secs);
        r.pairs = pr.point.size(), r.diff = sym_diff(keys_of(pr, n_truth), truth);
        if (in != In::Anc15) tri_bad += r.diff;  // _anc15 trên chỉ mục vùng ô hình học: KHÔNG được bảo đảm đúng — chính là điều cần đo
        rows.push_back(r);
        std::printf("  %-22s res %2d: %7.2f Mpts/s, %9zu cặp, khác exact phẳng %zu, dựng %.2f s, %.1f MB (heap %.1f MB)\n", r.method.c_str(), res,
                    r.mpts, r.pairs, r.diff, r.build_s, r.mem / 1e6, r.heap / 1e6);
        std::fflush(stdout);
      }
      }

    for (int max_edges : {10, 1}) {
      MutableS2ShapeIndex::Options io;
      io.set_max_edges_per_cell(max_edges);
      malloc_trim(0);
      const std::size_t h0 = heap_in_use();
      MutableS2ShapeIndex index(io);
      std::size_t failed = 0;
      const double tb = now_s();
      for (const Polygon& p : polys) {
        bool ok = true;
        index.Add(std::make_unique<S2Polygon::OwningShape>(s2util::make_polygon(p, ok)));  // lỗi dựng: đa giác rỗng, giữ chỉ số hình
        failed += ok ? 0 : 1;
      }
      index.ForceBuild();
      const double build_s = now_s() - tb;
      malloc_trim(0);
      const std::size_t heap = heap_in_use() - std::min(heap_in_use(), h0);
      for (int from_latlng = 0; from_latlng < 2; ++from_latlng) {
        Row r{layer, std::string("s2_si") + std::to_string(max_edges) + (from_latlng ? "_latlng" : ""), 0, n, 0, index.SpaceUsed(), 0, failed, 0, build_s, 0};
        r.heap = heap;
        std::vector<double> secs;
        Keys got;
        for (int rep = 0; rep < reps; ++rep) {
          got.clear();
          std::size_t pairs = 0;
          auto q = MakeS2ContainsPointQuery(&index, S2ContainsPointQueryOptions(S2VertexModel::CLOSED));
          const double t0 = now_s();
          for (std::size_t k = 0; k < n; ++k) {
            const S2Point p = from_latlng ? s2util::to_point(lon[k], lat[k]) : s2pts[k];
            q.VisitContainingShapeIds(p, [&](int id) {
              ++pairs;
              if (k < n_truth) got.push_back((static_cast<std::uint64_t>(k) << 20) | static_cast<std::uint32_t>(id));
              return true;
            });
          }
          secs.push_back(now_s() - t0);
          r.pairs = pairs;
        }
        std::sort(got.begin(), got.end());
        set_throughput(r, secs);
        r.diff = sym_diff(got, truth);
        rows.push_back(r);
        std::printf("  %-22s       : %7.2f Mpts/s, %9zu cặp, khác exact phẳng %zu, dựng %.2f s, %.1f MB (heap %.1f MB), %zu đa giác S2 không dựng được\n",
                    r.method.c_str(), r.mpts, r.pairs, r.diff, r.build_s, r.mem / 1e6, r.heap / 1e6, failed);
        std::fflush(stdout);
      }
    }
  }
  std::ofstream f(out_dir + "/results.csv");
  f << "layer,method,res,n_points,pairs,throughput_mpts,build_seconds,index_bytes,heap_bytes,diff_vs_planar,s2_build_failures,"
       "throughput_best,throughput_q1,throughput_q3,reps\n";
  for (const Row& r : rows)
    f << r.layer << ',' << r.method << ',' << r.res << ',' << r.n_points << ',' << r.pairs << ',' << r.mpts << ',' << r.build_s << ',' << r.mem << ','
      << r.heap << ',' << r.diff << ',' << r.failed << ',' << r.best << ',' << r.q1 << ',' << r.q3 << ',' << reps << '\n';
  std::ofstream env(out_dir + "/env.txt");
  env << "nyc_bench (spec §26, §28, §29, §30)\npoints=" << n << " truth_points=" << n_truth << " reps=" << reps << " grid_deg=" << grid
      << "\nthroughput_mpts = median of the reps (throughput_best / _q1 / _q3: fastest rep and quartiles)"
      << "\nmột luồng; S2: MutableS2ShapeIndex + S2ContainsPointQuery (CLOSED), S2Builder UNDIRECTED, IdentitySnap\n";
  return tri_bad == 0 ? 0 : 1;
}
