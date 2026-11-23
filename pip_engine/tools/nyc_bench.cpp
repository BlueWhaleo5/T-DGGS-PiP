// Join điểm × NHIỀU đa giác trên dữ liệu NYC (spec §26): điểm đón khách taxi × boroughs / neighborhoods / census blocks — bộ dữ liệu mà ACT
// (Kipf và cộng sự, EDBT 2020) dùng — so với Google S2ShapeIndex, baseline chính xác mà ACT lấy làm mốc.
//
//   nyc_bench [--data ~/pip_data/nyc] [--out DIR] [--res 9,10,11] [--n 0] [--truth 1000000] [--reps 3] [--grid 0.005] [--only LAYER]
//
// Phương pháp (một luồng, lấy lượt nhanh nhất của --reps):
//   tristate         PolygonJoin::join nhận lon/lat thô: lọc hộp bao + mã hóa H3 + truy vấn (chi phí mã hóa NẰM TRONG phép đo)
//   tristate_cells   như trên nhưng mã ô H3 của điểm đã tính sẵn (kịch bản pre-indexed; cách ACT đo: mã ô tính trước khi đo)
//   tristate_shared  §28: bảng ô dùng chung cho mọi đa giác (PolygonJoin::Options::shared); tristate / tristate_cells là đường cũ (shared =
//                    false: chỉ mục riêng từng đa giác + lưới lọc hộp bao --grid). Hậu tố _cells: mã ô sẵn.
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

#include "s2/mutable_s2shape_index.h"
#include "s2/s2builder.h"
#include "s2/s2builderutil_s2polygon_layer.h"
#include "s2/s2builderutil_snap_functions.h"
#include "s2/s2contains_point_query.h"
#include "s2/s2latlng.h"
#include "s2/s2polygon.h"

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

std::vector<Polygon> load_polys(const std::string& path) {
  std::ifstream in(path);
  if (!in) throw std::runtime_error("không mở được " + path);
  std::size_t np = 0;
  in >> np;
  std::vector<Polygon> polys(np);
  for (Polygon& p : polys) {
    std::size_t nr = 0;
    in >> nr;
    p.rings.resize(nr);
    for (auto& ring : p.rings) {
      std::size_t n = 0;
      in >> n;
      ring.resize(n);
      for (Point& v : ring) in >> v.x >> v.y;
    }
  }
  if (!in) throw std::runtime_error("tệp đa giác lỗi: " + path);
  return polys;
}

void load_points(const std::string& path, std::size_t limit, std::vector<double>& lon, std::vector<double>& lat) {
  std::ifstream in(path, std::ios::binary);
  if (!in) throw std::runtime_error("không mở được " + path);
  std::uint64_t n = 0;
  in.read(reinterpret_cast<char*>(&n), 8);
  const std::size_t m = limit ? std::min<std::size_t>(limit, n) : n;
  lon.resize(m), lat.resize(m);
  in.read(reinterpret_cast<char*>(lon.data()), static_cast<std::streamsize>(8 * m));
  in.seekg(static_cast<std::streamoff>(8 + 8 * n));
  in.read(reinterpret_cast<char*>(lat.data()), static_cast<std::streamsize>(8 * m));
  if (!in) throw std::runtime_error("tệp điểm lỗi: " + path);
}

using Keys = std::vector<std::uint64_t>;  // (chỉ số điểm << 20) | chỉ số đa giác, đã sắp

// Vị từ exact phẳng cho n điểm đầu: lưới đều lọc hộp bao rồi AcceleratedPip từng ứng viên.
Keys planar_truth(const std::vector<Polygon>& polys, const double* lon, const double* lat, std::size_t n) {
  std::vector<std::unique_ptr<AcceleratedPip>> pip(polys.size());
  std::vector<BBox> box(polys.size());
  BBox all{1e300, 1e300, -1e300, -1e300};
  for (std::size_t i = 0; i < polys.size(); ++i) {
    pip[i] = std::make_unique<AcceleratedPip>(polys[i]);
    box[i] = polys[i].bbox();
    all = {std::min(all.xmin, box[i].xmin), std::min(all.ymin, box[i].ymin), std::max(all.xmax, box[i].xmax), std::max(all.ymax, box[i].ymax)};
  }
  constexpr double kCell = 0.002;
  const std::size_t nx = static_cast<std::size_t>((all.xmax - all.xmin) / kCell) + 1, ny = static_cast<std::size_t>((all.ymax - all.ymin) / kCell) + 1;
  std::vector<std::vector<std::uint32_t>> grid(nx * ny);
  for (std::size_t i = 0; i < polys.size(); ++i)
    for (std::size_t iy = static_cast<std::size_t>((box[i].ymin - all.ymin) / kCell); iy <= static_cast<std::size_t>((box[i].ymax - all.ymin) / kCell); ++iy)
      for (std::size_t ix = static_cast<std::size_t>((box[i].xmin - all.xmin) / kCell); ix <= static_cast<std::size_t>((box[i].xmax - all.xmin) / kCell); ++ix)
        grid[iy * nx + ix].push_back(static_cast<std::uint32_t>(i));
  Keys keys;
  for (std::size_t k = 0; k < n; ++k) {
    const Point p{lon[k], lat[k]};
    if (!all.contains(p)) continue;
    const std::size_t ix = static_cast<std::size_t>((p.x - all.xmin) / kCell), iy = static_cast<std::size_t>((p.y - all.ymin) / kCell);
    for (std::uint32_t i : grid[iy * nx + ix])
      if (box[i].contains(p) && pip[i]->contains(p)) keys.push_back((static_cast<std::uint64_t>(k) << 20) | i);
  }
  std::sort(keys.begin(), keys.end());
  return keys;
}

std::size_t sym_diff(const Keys& a, const Keys& b) {
  Keys d;
  std::set_symmetric_difference(a.begin(), a.end(), b.begin(), b.end(), std::back_inserter(d));
  return d.size();
}

struct Row {
  std::string layer, method;
  int res = 0;
  std::size_t n_points = 0, pairs = 0, mem = 0, diff = 0, failed = 0, heap = 0;
  double build_s = 0, mpts = 0;
};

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
  int reps = 3;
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
  for (std::size_t k = 0; k < n; ++k) s2pts[k] = S2LatLng::FromDegrees(lat[k], lon[k]).ToPoint();

  std::vector<Row> rows;
  std::size_t tri_bad = 0;
  for (const char* layer : {"boroughs", "neighborhoods", "census"}) {
    if (!only.empty() && only != layer) continue;
    const std::vector<Polygon> polys = load_polys(data + "/" + layer + ".polys");
    std::size_t nv = 0;
    for (const Polygon& p : polys) nv += p.num_vertices();
    const Keys truth = planar_truth(polys, lon.data(), lat.data(), n_truth);
    std::printf("== %s: %zu đa giác, %zu đỉnh; %zu cặp đúng trên %zu điểm\n", layer, polys.size(), nv, truth.size(), n_truth);

    for (int res : ress)
      for (int shared = 0; shared < 2; ++shared) {  // §28: đường cũ (chỉ mục riêng từng đa giác + lưới lọc) và bảng ô dùng chung
      PolygonJoin::Options opt;
      opt.grid_deg = grid;
      opt.stats_sample_every = 0;
      opt.query_threads = 1;
      opt.shared = shared != 0;
      malloc_trim(0);
      const std::size_t h0 = heap_in_use();
      const PolygonJoin join(polys, res, opt);
      malloc_trim(0);
      const std::size_t heap = heap_in_use() - std::min(heap_in_use(), h0);
      const H3VecEncoder enc(res);
      std::vector<CellId> cells(n);
      enc.encode(lon.data(), lat.data(), n, cells.data());
      for (int pre = 0; pre < 2; ++pre) {
        const std::string method = std::string(shared ? "tristate_shared" : "tristate") + (pre ? "_cells" : "");
        Row r{layer, method, res, n, 0, join.memory_bytes(), 0, 0, 0, join.build_seconds(), 0};
        r.heap = heap;
        double best = 1e300;
        PolygonJoin::Pairs pr;
        for (int rep = 0; rep < reps; ++rep) {
          pr.point.clear(), pr.poly.clear();
          const double t0 = now_s();
          join.join(lon.data(), lat.data(), n, pr, nullptr, 1U, pre ? cells.data() : nullptr);
          best = std::min(best, now_s() - t0);
        }
        r.pairs = pr.point.size(), r.mpts = n / best / 1e6, r.diff = sym_diff(keys_of(pr, n_truth), truth);
        tri_bad += r.diff;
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
        auto poly = std::make_unique<S2Polygon>();
        S2Builder builder{S2Builder::Options(s2builderutil::IdentitySnapFunction(S1Angle::Zero()))};
        builder.StartLayer(std::make_unique<s2builderutil::S2PolygonLayer>(
            poly.get(), s2builderutil::S2PolygonLayer::Options(S2Builder::EdgeType::UNDIRECTED)));
        for (const auto& ring : p.rings)
          for (std::size_t i = 0; i < ring.size(); ++i) {
            const Point& a = ring[i];
            const Point& b = ring[(i + 1) % ring.size()];
            builder.AddEdge(S2LatLng::FromDegrees(a.y, a.x).ToPoint(), S2LatLng::FromDegrees(b.y, b.x).ToPoint());
          }
        S2Error err;
        if (!builder.Build(&err)) {
          ++failed;
          poly = std::make_unique<S2Polygon>();  // giữ chỉ số hình = chỉ số đa giác
        }
        index.Add(std::make_unique<S2Polygon::OwningShape>(std::move(poly)));
      }
      index.ForceBuild();
      const double build_s = now_s() - tb;
      malloc_trim(0);
      const std::size_t heap = heap_in_use() - std::min(heap_in_use(), h0);
      for (int from_latlng = 0; from_latlng < 2; ++from_latlng) {
        Row r{layer, std::string("s2_si") + std::to_string(max_edges) + (from_latlng ? "_latlng" : ""), 0, n, 0, index.SpaceUsed(), 0, failed, 0, build_s, 0};
        r.heap = heap;
        double best = 1e300;
        Keys got;
        for (int rep = 0; rep < reps; ++rep) {
          got.clear();
          std::size_t pairs = 0;
          auto q = MakeS2ContainsPointQuery(&index, S2ContainsPointQueryOptions(S2VertexModel::CLOSED));
          const double t0 = now_s();
          for (std::size_t k = 0; k < n; ++k) {
            const S2Point p = from_latlng ? S2LatLng::FromDegrees(lat[k], lon[k]).ToPoint() : s2pts[k];
            q.VisitContainingShapeIds(p, [&](int id) {
              ++pairs;
              if (k < n_truth) got.push_back((static_cast<std::uint64_t>(k) << 20) | static_cast<std::uint32_t>(id));
              return true;
            });
          }
          best = std::min(best, now_s() - t0);
          r.pairs = pairs;
        }
        std::sort(got.begin(), got.end());
        r.mpts = n / best / 1e6, r.diff = sym_diff(got, truth);
        rows.push_back(r);
        std::printf("  %-22s       : %7.2f Mpts/s, %9zu cặp, khác exact phẳng %zu, dựng %.2f s, %.1f MB (heap %.1f MB), %zu đa giác S2 không dựng được\n",
                    r.method.c_str(), r.mpts, r.pairs, r.diff, r.build_s, r.mem / 1e6, r.heap / 1e6, failed);
        std::fflush(stdout);
      }
    }
  }
  std::ofstream f(out_dir + "/results.csv");
  f << "layer,method,res,n_points,pairs,throughput_mpts,build_seconds,index_bytes,heap_bytes,diff_vs_planar,s2_build_failures\n";
  for (const Row& r : rows)
    f << r.layer << ',' << r.method << ',' << r.res << ',' << r.n_points << ',' << r.pairs << ',' << r.mpts << ',' << r.build_s << ',' << r.mem << ','
      << r.heap << ',' << r.diff << ',' << r.failed << '\n';
  std::ofstream env(out_dir + "/env.txt");
  env << "nyc_bench (spec §26, §28)\npoints=" << n << " truth_points=" << n_truth << " reps=" << reps << " grid_deg=" << grid
      << "\nmột luồng; S2: MutableS2ShapeIndex + S2ContainsPointQuery (CLOSED), S2Builder UNDIRECTED, IdentitySnap\n";
  return tri_bad == 0 ? 0 : 1;
}
