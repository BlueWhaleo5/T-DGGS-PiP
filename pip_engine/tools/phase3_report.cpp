// Báo cáo Pha 3: bộ nhớ của chỉ mục phẳng (bảng khối chữ số + kho SoA + offset Rank/Select hoặc CSR) so với
// bố cục Pha 2, bốn biến thể bố cục, tốc độ truy vấn và độ đúng.
//   phase3_report <polygon.txt> <res> [n_points=1000000] [seed=1] [csv_out]
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include "data_generator.hpp"
#include "pip/engine/juhasz_baseline.hpp"
#include "polygon_io.hpp"

using namespace pip;
using clk = std::chrono::steady_clock;

namespace {
template <class F>
double best_seconds(int reps, F&& f) {
  double best = 1e300;
  for (int r = 0; r < reps; ++r) {
    const auto t0 = clk::now();
    f();
    best = std::min(best, std::chrono::duration<double>(clk::now() - t0).count());
  }
  return best;
}
double mb(std::size_t b) { return static_cast<double>(b) / 1e6; }

// Kích thước bảng băm từng ô của Pha 2: CellHash(n + 16), capacity lũy thừa 2 với tải ≤ 0.7, 12 byte/ô.
std::size_t phase2_cell_hash_bytes(std::size_t n_cells) {
  std::size_t cap = 16;
  const std::size_t want = n_cells + 16;
  while (cap * 7 < want * 10) cap *= 2;
  return cap * 12;
}
}  // namespace

int main(int argc, char** argv) {
  if (argc < 3) {
    std::fprintf(stderr, "usage: phase3_report <polygon.txt> <res> [n_points] [seed] [csv_out]\n");
    return 2;
  }
  const Polygon poly = load_polygon_txt(argv[1]);
  const int res = std::atoi(argv[2]);
  const std::size_t n_points = argc > 3 ? static_cast<std::size_t>(std::atoll(argv[3])) : 1000000;
  const std::uint64_t seed = argc > 4 ? static_cast<std::uint64_t>(std::atoll(argv[4])) : 1;
  const char* csv_path = argc > 5 ? argv[5] : nullptr;
  const std::string name = std::string(argv[1]).substr(std::string(argv[1]).find_last_of("/\\") + 1);

  std::printf("== %s | res=%d | đỉnh=%zu vòng=%zu ==\n", name.c_str(), res, poly.num_vertices(), poly.rings.size());
  TriStateOptions topt;
  topt.retain_reference = true;  // để dựng lại kho phẳng với nhiều bố cục và ước lượng bố cục Pha 2
  TriStateIndex idx = TriStateIndex::build(poly, res, topt);
  const BuildStats& st = idx.stats();
  std::printf("Build %.2fs | Cin=%zu Cbound=%zu Fallback=%zu | khối chữ số=%zu (%.1f ô Cin/khối)\n", st.build_seconds,
              st.n_interior, st.n_boundary, st.n_fallback, st.n_blocks,
              static_cast<double>(st.n_interior) / static_cast<double>(std::max<std::size_t>(st.n_blocks, 1)));

  // ---- Tác động của điều kiện danh sách cạnh: bbox-giao (Pha 1-2) vs giao đoạn-hộp chính xác (Pha 3) ----------
  std::size_t k_bbox = 0, k_exact = 0;
  for (const BoundaryCell& bc : idx.boundary_cells()) {
    const BBox& b = bc.set.box;
    idx.exact().index().query(b.xmin, b.xmax, [&](const Edge& e) {
      const double ey_min = std::min(e.y0, e.y1), ey_max = std::max(e.y0, e.y1);
      if (!(ey_max < b.ymin || ey_min > b.ymax)) ++k_bbox;
    });
    k_exact += bc.set.edges.size();
  }
  const double nbc = static_cast<double>(std::max<std::size_t>(st.n_boundary, 1));
  std::printf("Danh sách cạnh/ô: bbox-giao %.2f -> giao-chính-xác %.2f (giảm %.1f%%); nhân bản so với cạnh gốc: %.2fx -> %.2fx\n",
              static_cast<double>(k_bbox) / nbc, static_cast<double>(k_exact) / nbc,
              100.0 * (1.0 - static_cast<double>(k_exact) / static_cast<double>(std::max<std::size_t>(k_bbox, 1))),
              static_cast<double>(k_bbox) / static_cast<double>(std::max<std::size_t>(poly.num_vertices(), 1)),
              static_cast<double>(k_exact) / static_cast<double>(std::max<std::size_t>(poly.num_vertices(), 1)));

  // ---- Bộ nhớ Pha 2 (ước lượng từ chính dữ liệu này) -----------------------------------------------------------
  std::size_t old_cells = phase2_cell_hash_bytes(st.n_interior + st.n_boundary + st.n_fallback);
  std::size_t old_geom = 0;
  for (const BoundaryCell& bc : idx.boundary_cells()) {
    old_geom += sizeof(BoundaryCell);
    old_geom += bc.set.edges.empty() ? 0 : bc.set.edges.size() * sizeof(Edge) + 16;       // vector + chi phí malloc
    old_geom += bc.set.breakpoints.empty() ? 0 : bc.set.breakpoints.size() * 8 + 16;
  }
  const JuhaszBaseline juhasz(idx, res);
  std::printf("\nBộ nhớ (MB)\n");
  std::printf("  Pha 2 (ước lượng, cùng dữ liệu): bảng băm từng ô %.2f + ô biên AoS/heap %.2f = %.2f\n", mb(old_cells), mb(old_geom),
              mb(old_cells + old_geom));
  std::printf("  Baseline Juhász (bảng băm tập ô polyfill): %.2f\n", mb(juhasz.bytes()));

  // ---- Bốn bố cục ---------------------------------------------------------------------------------------------------
  const BBox box = poly.bbox();
  const auto uniform = gen::make_uniform_points(box, n_points, seed);
  auto hard = gen::make_boundary_points(poly, std::max<std::size_t>(n_points / 2, 1), seed + 1);
  hard.erase(std::remove_if(hard.begin(), hard.end(), [](const Point& p) { return std::fabs(p.x) > 180.0 || std::fabs(p.y) > 90.0; }),
             hard.end());
  auto soa = [](const std::vector<Point>& v, std::vector<double>& lon, std::vector<double>& lat) {
    lon.resize(v.size());
    lat.resize(v.size());
    for (std::size_t i = 0; i < v.size(); ++i) {
      lon[i] = v[i].x;
      lat[i] = v[i].y;
    }
  };
  std::vector<double> ulon, ulat, hlon, hlat;
  soa(uniform, ulon, ulat);
  soa(hard, hlon, hlat);
  const H3VecEncoder enc(res);
  std::vector<CellId> ucells(uniform.size()), hcells(hard.size());
  enc.encode(ulon.data(), ulat.data(), uniform.size(), ucells.data());
  enc.encode(hlon.data(), hlat.data(), hard.size(), hcells.data());

  struct Variant {
    const char* name;
    BoundaryStore::Scheme scheme;
    unsigned pad;
  };
  const Variant variants[] = {{"succinct, khe liền (pad 1)", BoundaryStore::Scheme::Succinct, 1},
                              {"CSR,       khe liền (pad 1)", BoundaryStore::Scheme::Csr, 1},
                              {"succinct, đệm 8 (khối SIMD)", BoundaryStore::Scheme::Succinct, 8},
                              {"CSR,       đệm 8 (khối SIMD)", BoundaryStore::Scheme::Csr, 8}};

  std::printf("\n%-30s | %8s %8s %8s %8s %8s %9s | %s\n", "bố cục", "bảng khối", "recs", "cạnh", "bp", "offset", "TỔNG", "so với Pha 2");
  FILE* csv = csv_path ? std::fopen(csv_path, "a") : nullptr;
  if (csv && std::ftell(csv) == 0)
    std::fprintf(csv, "polygon,res,vertices,layout,total_mb,blocks_mb,recs_mb,edges_mb,bp_mb,offsets_mb,phase2_est_mb,juhasz_mb,uniform_e2e_mpts,uniform_index_mpts,hard_e2e_mpts,hard_index_mpts\n");

  struct Row {
    TriStateMemory mem;
    double ue, ui, he, hi;
  };
  std::vector<Row> rows;
  std::size_t bad_total = 0;
  for (const Variant& v : variants) {
    BoundaryStore::Options so;
    so.scheme = v.scheme;
    so.slot_pad = v.pad;
    idx.reflatten(so);
    const TriStateMemory mem = idx.memory_report();
    std::printf("%-30s | %8.2f %8.2f %8.2f %8.2f %8.3f %9.2f | %.1fx nhỏ hơn\n", v.name, mb(mem.blocks + mem.fallback), mb(mem.store.recs),
                mb(mem.store.edges), mb(mem.store.breakpoints), mb(mem.store.offsets), mb(mem.total()),
                static_cast<double>(old_cells + old_geom) / static_cast<double>(std::max<std::size_t>(mem.total(), 1)));

    // Tốc độ: đầu-cuối (encoder vector + chỉ mục) và chỉ riêng chỉ mục (cell id tính sẵn)
    std::vector<std::uint8_t> out(std::max(uniform.size(), hard.size()));
    const double ue = best_seconds(2, [&] { idx.contains_batch(ulon.data(), ulat.data(), uniform.size(), out.data()); });
    const double he = best_seconds(2, [&] { idx.contains_batch(hlon.data(), hlat.data(), hard.size(), out.data()); });
    volatile std::uint64_t sink = 0;
    const double ui = best_seconds(2, [&] {
      std::uint64_t acc = 0;
      for (std::size_t i = 0; i < uniform.size(); ++i) acc += idx.contains_cell(uniform[i], ucells[i]);
      sink = sink + acc;
    });
    const double hi = best_seconds(2, [&] {
      std::uint64_t acc = 0;
      for (std::size_t i = 0; i < hard.size(); ++i) acc += idx.contains_cell(hard[i], hcells[i]);
      sink = sink + acc;
    });
    // độ đúng so với ground truth
    std::size_t bad = 0;
    idx.contains_batch(ulon.data(), ulat.data(), uniform.size(), out.data());
    for (std::size_t i = 0; i < uniform.size(); ++i) bad += out[i] != static_cast<std::uint8_t>(idx.exact().contains(uniform[i]));
    idx.contains_batch(hlon.data(), hlat.data(), hard.size(), out.data());
    for (std::size_t i = 0; i < hard.size(); ++i) bad += out[i] != static_cast<std::uint8_t>(idx.exact().contains(hard[i]));
    bad_total += bad;
    rows.push_back({mem,
                    static_cast<double>(uniform.size()) / ue / 1e6, static_cast<double>(uniform.size()) / ui / 1e6,
                    static_cast<double>(hard.size()) / he / 1e6, static_cast<double>(hard.size()) / hi / 1e6});
    if (bad != 0) std::printf("   !!! %zu điểm lệch ground truth\n", bad);
    if (csv)
      std::fprintf(csv, "%s,%d,%zu,\"%s\",%.3f,%.3f,%.3f,%.3f,%.3f,%.4f,%.3f,%.3f,%.3f,%.3f,%.3f,%.3f\n", name.c_str(), res,
                   poly.num_vertices(), v.name, mb(mem.total()), mb(mem.blocks + mem.fallback), mb(mem.store.recs), mb(mem.store.edges),
                   mb(mem.store.breakpoints), mb(mem.store.offsets), mb(old_cells + old_geom), mb(juhasz.bytes()), rows.back().ue,
                   rows.back().ui, rows.back().he, rows.back().hi);
  }

  std::printf("\nThông lượng truy vấn (Mpts/s)    | điểm đều: đầu-cuối  chỉ-mục | điểm bám biên: đầu-cuối  chỉ-mục\n");
  for (std::size_t i = 0; i < rows.size(); ++i)
    std::printf("%-32s | %17.2f %9.2f | %20.2f %9.2f\n", variants[i].name, rows[i].ue, rows[i].ui, rows[i].he, rows[i].hi);

  const TriStateMemory m0 = rows[0].mem;
  const double total = static_cast<double>(m0.total());
  std::printf("\nThành phần của bố cục succinct/pad 1 (%.2f MB): bảng khối %.1f%% | recs %.1f%% | cạnh %.1f%% | breakpoints %.1f%% | offset Rank/Select %.2f%%\n",
              mb(m0.total()), 100.0 * static_cast<double>(m0.blocks + m0.fallback) / total, 100.0 * static_cast<double>(m0.store.recs) / total,
              100.0 * static_cast<double>(m0.store.edges) / total, 100.0 * static_cast<double>(m0.store.breakpoints) / total,
              100.0 * static_cast<double>(m0.store.offsets) / total);
  if (m0.store.offsets_data != 0)
    std::printf("Offset Rank/Select: dữ liệu bitvector %.1f KB + thư mục %.1f KB (%.2f%% độ dài); CSR cùng dữ liệu: %.1f KB\n",
                static_cast<double>(m0.store.offsets_data) / 1e3, static_cast<double>(m0.store.offsets_directory) / 1e3,
                100.0 * static_cast<double>(m0.store.offsets_directory) / static_cast<double>(std::max<std::size_t>(m0.store.offsets_data, 1)),
                static_cast<double>(rows[1].mem.store.offsets) / 1e3);
  std::printf("\n%s\n", bad_total == 0 ? "KẾT QUẢ: mọi bố cục exact (0 điểm lệch ground truth)" : "KẾT QUẢ: CÓ SAI LỆCH");
  if (csv) std::fclose(csv);
  return bad_total == 0 ? 0 : 1;
}
