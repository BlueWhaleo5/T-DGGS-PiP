// Lỗi của cách tắt «tổ tiên của mã res 15» trên dữ liệu NYC, theo cách chỉ mục phân loại ô H3 (spec §29).
//
//   nesting_probe [--data ~/pip_data/nyc] [--out DIR] [--res 9,10,11,12] [--n 0] [--only LAYER] [--threads 0]
//
// Dữ liệu dùng H3 thường lưu MỘT mã ô mịn cho mỗi điểm (ở đây res 15) rồi lấy ô ở res của chỉ mục bằng cellToParent (phép bit). Phân cấp H3
// không lồng nhau về hình học (§29.1): tổ tiên có thể khác ô mà latLngToCell gán cho điểm ở res đó. Công cụ đếm cặp (điểm, đa giác) khác vị
// từ exact phẳng khi chỉ mục phân loại ô theo:
//   hex     ĐÚNG HÌNH LỤC GIÁC («ô lõi»): đa giác cellToBoundary (cạnh thẳng trong lon/lat, như các phép đa giác của libh3 và chế độ
//           CONTAINMENT_FULL / CONTAINMENT_OVERLAPPING của polygonToCellsExperimental ở H3 ≥ 4.2) nằm trọn trong đa giác → nhận cặp ngay; giao
//           biên đa giác → kiểm exact; không giao → bỏ. Quan hệ lục giác–đa giác tính chính xác (orient2d).
//   box     Tri-State, vùng ô hình học (§19: hộp lon/lat chứng minh được của ô) — PolygonJoin bảng chung, prefix_cells = false.
//   prefix  Tri-State, vùng tiền tố (§29) — PolygonJoin bảng chung, prefix_cells = true.
// Mỗi cách tra bằng hai đầu vào: cell = ô của điểm ở đúng res (latLngToCell — đối chứng), anc15 = cellToParent(latLngToCell(p, 15), res).
// Ghi <DIR>/nesting.csv (layer,res,method,query,n_points,n_moved,truth_pairs,wrong_pairs,false_pos,false_neg; n_moved = số điểm có tổ tiên
// khác ô của điểm) và <DIR>/env.txt. Mã thoát 1 nếu prefix (hoặc box với cell) sai ở bất kỳ cặp nào.
#include <h3api.h>

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iterator>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "nyc_io.hpp"
#include "pip/core/accelerated_pip.hpp"
#include "pip/core/exact_predicates.hpp"
#include "pip/core/parallel.hpp"
#include "pip/dggs/h3_encoder.hpp"
#include "pip/engine/polygon_join.hpp"
#include "pip/index/cell_block_table.hpp"

using namespace pip;

namespace {

constexpr double kRad2Deg = 57.29577951308232;

// Hai đoạn ĐÓNG a-b và c-d có điểm chung (chính xác).
bool segments_touch(Point a, Point b, Point c, Point d) {
  const int o1 = orient2d(a, b, c), o2 = orient2d(a, b, d), o3 = orient2d(c, d, a), o4 = orient2d(c, d, b);
  if (o1 * o2 < 0 && o3 * o4 < 0) return true;
  return (o1 == 0 && point_on_segment(a, b, c)) || (o2 == 0 && point_on_segment(a, b, d)) || (o3 == 0 && point_on_segment(c, d, a)) ||
         (o4 == 0 && point_on_segment(c, d, b));
}

struct Hex {
  Polygon poly;  // một vòng: các đỉnh cellToBoundary (độ), cạnh thẳng trong lon/lat
  BBox box{1e300, 1e300, -1e300, -1e300};
};

Hex hex_of(CellId c) {
  CellBoundary cb;
  Hex h;
  if (cellToBoundary(c, &cb) != E_SUCCESS) return h;
  h.poly.rings.resize(1);
  for (int i = 0; i < cb.numVerts; ++i) {
    const Point v{cb.verts[i].lng * kRad2Deg, cb.verts[i].lat * kRad2Deg};
    h.poly.rings[0].push_back(v);
    h.box = {std::min(h.box.xmin, v.x), std::min(h.box.ymin, v.y), std::max(h.box.xmax, v.x), std::max(h.box.ymax, v.y)};
  }
  return h;
}

enum class Rel : std::uint32_t { Out = 0, In = 1, Bnd = 2 };

// Quan hệ của lục giác h với đa giác P: Bnd nếu biên P chạm biên h hoặc một vòng của P nằm trong h; ngược lại h nằm trọn trong (In) hoặc
// ngoài (Out) vùng của P, quyết bằng một đỉnh của h.
Rel relation(const Hex& h, const Polygon& P, const AcceleratedPip& pip) {
  const auto& hv = h.poly.rings[0];
  bool touch = false;
  pip.index().query(h.box.xmin, h.box.xmax, [&](const Edge& e) {
    if (touch || std::max(e.y0, e.y1) < h.box.ymin || std::min(e.y0, e.y1) > h.box.ymax) return;
    for (std::size_t k = 0; k < hv.size() && !touch; ++k) touch = segments_touch({e.x0, e.y0}, {e.x1, e.y1}, hv[k], hv[(k + 1) % hv.size()]);
  });
  if (touch) return Rel::Bnd;
  for (const auto& ring : P.rings)
    if (!ring.empty() && h.box.contains(ring[0]) && point_in_polygon_exact(h.poly, ring[0])) return Rel::Bnd;
  return pip.contains(hv[0]) ? Rel::In : Rel::Out;
}

struct Errors {
  std::size_t pairs = 0, fp = 0, fn = 0;
};

Errors compare(nyc::Keys got, const nyc::Keys& truth) {
  std::sort(got.begin(), got.end());
  got.erase(std::unique(got.begin(), got.end()), got.end());
  Errors e;
  nyc::Keys d;
  std::set_difference(got.begin(), got.end(), truth.begin(), truth.end(), std::back_inserter(d));
  e.fp = d.size();
  d.clear();
  std::set_difference(truth.begin(), truth.end(), got.begin(), got.end(), std::back_inserter(d));
  e.fn = d.size();
  e.pairs = got.size();
  return e;
}

}  // namespace

int main(int argc, char** argv) {
  std::string data = std::string(std::getenv("HOME") ? std::getenv("HOME") : ".") + "/pip_data/nyc", out_dir = ".", only;
  std::vector<int> ress = {9, 10, 11, 12};
  std::size_t n_limit = 0;
  unsigned threads = 0;
  for (int i = 1; i < argc; ++i) {
    const std::string a = argv[i];
    if (a == "--data" && i + 1 < argc) data = argv[++i];
    else if (a == "--out" && i + 1 < argc) out_dir = argv[++i];
    else if (a == "--n" && i + 1 < argc) n_limit = std::stoull(argv[++i]);
    else if (a == "--only" && i + 1 < argc) only = argv[++i];
    else if (a == "--threads" && i + 1 < argc) threads = static_cast<unsigned>(std::stoul(argv[++i]));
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
  nyc::load_points(data + "/points.f64", n_limit, lon, lat);
  const std::size_t n = lon.size();
  std::vector<CellId> c15(n);
  H3VecEncoder(15).encode(lon.data(), lat.data(), n, c15.data());
  std::printf("%zu điểm\n", n);

  std::ofstream csv(out_dir + "/nesting.csv");
  csv << "layer,res,method,query,n_points,n_moved,truth_pairs,wrong_pairs,false_pos,false_neg\n";
  std::size_t bad = 0;
  for (const char* layer : {"boroughs", "neighborhoods", "census"}) {
    if (!only.empty() && only != layer) continue;
    const std::vector<Polygon> polys = nyc::load_polys(data + "/" + layer + ".polys");
    std::vector<std::unique_ptr<AcceleratedPip>> pip(polys.size());
    for (std::size_t i = 0; i < polys.size(); ++i) pip[i] = std::make_unique<AcceleratedPip>(polys[i]);
    const nyc::BoxGrid grid(polys);
    const nyc::Keys truth = nyc::planar_truth(polys, lon.data(), lat.data(), n);
    std::printf("== %s: %zu đa giác, %zu cặp đúng\n", layer, polys.size(), truth.size());

    for (const int res : ress) {
      std::vector<CellId> geo(n), anc(n);
      H3VecEncoder(res).encode(lon.data(), lat.data(), n, geo.data());
      const CellBlockCodec codec(res);
      std::size_t moved = 0;
      for (std::size_t i = 0; i < n; ++i) {
        anc[i] = c15[i] == 0 ? 0 : codec.ancestor(c15[i]);
        moved += anc[i] != geo[i];
      }
      auto row = [&](const char* method, const char* query, const Errors& e) {
        csv << layer << ',' << res << ',' << method << ',' << query << ',' << n << ',' << moved << ',' << truth.size() << ',' << e.fp + e.fn << ','
            << e.fp << ',' << e.fn << '\n';
        std::printf("  res %2d %-6s %-5s: %8zu cặp sai (thừa %zu, thiếu %zu); %zu điểm có tổ tiên ≠ ô của điểm\n", res, method, query, e.fp + e.fn,
                    e.fp, e.fn, moved);
        std::fflush(stdout);
      };

      // ---- hex: quan hệ lục giác–đa giác cho mọi ô được tra (ô của điểm và tổ tiên), song song theo khúc ô ----
      std::vector<CellId> U(geo);
      U.insert(U.end(), anc.begin(), anc.end());
      std::sort(U.begin(), U.end());
      U.erase(std::unique(U.begin(), U.end()), U.end());
      if (!U.empty() && U.front() == 0) U.erase(U.begin());
      constexpr std::size_t kChunk = 4096;
      std::vector<std::vector<std::uint32_t>> part((U.size() + kChunk - 1) / kChunk);  // (đa giác << 1) | (In ? 1 : 0), chỉ In / Bnd
      std::vector<std::uint32_t> cnt(U.size(), 0);
      parallel_chunks(U.size(), kChunk, threads, [&](unsigned, std::size_t a, std::size_t b) {
        std::vector<std::uint32_t>& out = part[a / kChunk];
        std::vector<std::uint32_t> cand;
        for (std::size_t u = a; u < b; ++u) {
          const Hex h = hex_of(U[u]);
          if (h.poly.rings.empty() || h.box.xmax - h.box.xmin > 180.0) continue;
          cand.clear();
          for (std::size_t iy = grid.iy_of(h.box.ymin); iy <= grid.iy_of(h.box.ymax); ++iy)
            for (std::size_t ix = grid.ix_of(h.box.xmin); ix <= grid.ix_of(h.box.xmax); ++ix)
              for (std::uint32_t p : grid.cells[iy * grid.nx + ix]) cand.push_back(p);
          std::sort(cand.begin(), cand.end());
          cand.erase(std::unique(cand.begin(), cand.end()), cand.end());
          for (std::uint32_t p : cand) {
            const BBox& pb = grid.box[p];
            if (pb.xmax < h.box.xmin || pb.xmin > h.box.xmax || pb.ymax < h.box.ymin || pb.ymin > h.box.ymax) continue;
            const Rel r = relation(h, polys[p], *pip[p]);
            if (r == Rel::Out) continue;
            out.push_back((p << 1) | (r == Rel::In ? 1U : 0U));
            ++cnt[u];
          }
        }
      });
      std::vector<std::uint32_t> off(U.size() + 1, 0), items;
      for (std::size_t u = 0; u < U.size(); ++u) off[u + 1] = off[u] + cnt[u];
      for (auto& v : part) items.insert(items.end(), v.begin(), v.end());
      std::vector<std::vector<std::uint32_t>>().swap(part);
      for (const bool use_anc : {false, true}) {
        const std::vector<CellId>& q = use_anc ? anc : geo;
        nyc::Keys got;
        std::size_t core = 0;  // cặp nhận thẳng từ ô lõi, không kiểm exact
        for (std::size_t i = 0; i < n; ++i) {
          const auto it = std::lower_bound(U.begin(), U.end(), q[i]);
          if (q[i] == 0 || it == U.end() || *it != q[i]) continue;
          const std::size_t u = static_cast<std::size_t>(it - U.begin());
          const Point p{lon[i], lat[i]};
          for (std::uint32_t k = off[u]; k < off[u + 1]; ++k) {
            const std::uint32_t poly = items[k] >> 1;
            const bool in_core = (items[k] & 1U) != 0;
            core += in_core;
            if (in_core || pip[poly]->contains(p)) got.push_back(nyc::key(i, poly));
          }
        }
        std::printf("  res %2d hex    %-5s: %.1f%% cặp nhận thẳng từ ô lõi\n", res, use_anc ? "anc15" : "cell", 100.0 * core / std::max<std::size_t>(truth.size(), 1));
        row("hex", use_anc ? "anc15" : "cell", compare(std::move(got), truth));
      }

      // ---- box / prefix: PolygonJoin bảng chung ----
      for (const bool prefix : {false, true}) {
        PolygonJoin::Options opt;
        opt.stats_sample_every = 0;
        opt.build_threads = threads;
        opt.prefix_cells = prefix;
        const PolygonJoin join(polys, res, opt);
        for (const bool use_anc : {false, true}) {
          PolygonJoin::Pairs pr;
          join.join(lon.data(), lat.data(), n, pr, nullptr, threads, use_anc ? (prefix ? c15.data() : anc.data()) : geo.data());
          nyc::Keys got(pr.point.size());
          for (std::size_t k = 0; k < got.size(); ++k) got[k] = nyc::key(static_cast<std::size_t>(pr.point[k]), static_cast<std::size_t>(pr.poly[k]));
          const Errors e = compare(std::move(got), truth);
          if (prefix || !use_anc) bad += e.fp + e.fn;
          row(prefix ? "prefix" : "box", use_anc ? "anc15" : "cell", e);
        }
      }
    }
  }
  std::ofstream env(out_dir + "/env.txt");
  env << "nesting_probe (spec §29)\npoints=" << n << " res=";
  for (std::size_t i = 0; i < ress.size(); ++i) env << (i ? "," : "") << ress[i];
  env << "\nanc15 = cellToParent(latLngToCell(p, 15), res); hex = lục giác cellToBoundary cạnh thẳng lon/lat, quan hệ exact\n";
  return bad == 0 ? 0 : 1;
}
