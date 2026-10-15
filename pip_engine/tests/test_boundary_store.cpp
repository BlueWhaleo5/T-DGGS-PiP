#include <gtest/gtest.h>

#include <h3api.h>

#include <cmath>
#include <cstdio>
#include <cstdint>
#include <limits>
#include <random>
#include <unordered_map>

#include "data_generator.hpp"
#include "pip/core/accelerated_pip.hpp"
#include "pip/engine/juhasz_baseline.hpp"
#include "pip/index/cell_block_table.hpp"

using namespace pip;

namespace {
constexpr double kDeg2Rad = 3.14159265358979323846 / 180.0;

CellId cell_at(double lon, double lat, int res) {
  LatLng ll{lat * kDeg2Rad, lon * kDeg2Rad};
  H3Index c = 0;
  latLngToCell(&ll, res, &c);
  return c;
}
}  // namespace

TEST(CellBlockCodec, RoundTripAndSiblingsShareKey) {
  std::mt19937_64 rng(1);
  std::uniform_real_distribution<double> ulon(-180, 180), ulat(-80, 80);
  for (int res = 0; res <= 15; ++res) {
    const CellBlockCodec codec(res);
    for (int i = 0; i < 20000; ++i) {
      const CellId c = cell_at(ulon(rng), ulat(rng), res);
      const unsigned local = codec.local(c);
      ASSERT_LT(local, codec.block_size()) << "res " << res;
      ASSERT_EQ(codec.cell(codec.key(c), local), c) << "res " << res;
    }
    if (res < 2) continue;
    // Mọi hậu duệ ở độ phân giải res của một ô ở res-2 phải chung key, local đôi một khác nhau, và < 49.
    for (int i = 0; i < 300; ++i) {
      const CellId c = cell_at(ulon(rng), ulat(rng), res);
      H3Index grand = 0;
      ASSERT_EQ(cellToParent(c, res - 2, &grand), E_SUCCESS);
      int64_t n = 0;
      ASSERT_EQ(cellToChildrenSize(grand, res, &n), E_SUCCESS);
      std::vector<H3Index> kids(static_cast<std::size_t>(n));
      ASSERT_EQ(cellToChildren(grand, res, kids.data()), E_SUCCESS);
      std::uint64_t used = 0;
      for (H3Index k : kids) {
        ASSERT_EQ(codec.key(k), codec.key(kids[0]));
        const unsigned l = codec.local(k);
        ASSERT_EQ((used >> l) & 1U, 0U) << "trùng chỉ số ô con";
        used |= std::uint64_t{1} << l;
      }
      ASSERT_EQ(static_cast<int64_t>(__builtin_popcountll(used)), n);
    }
  }
}

TEST(CellBlockTable, MatchesUnorderedMapUnderRandomOps) {
  std::mt19937_64 rng(2);
  for (int round = 0; round < 6; ++round) {
    CellBlockTable t(8);
    std::unordered_map<CellId, std::uint64_t> ref;
    const int n = 200000;
    for (int i = 0; i < n; ++i) {
      const CellId key = (rng() % 400000 + 1) << 6;  // nhiều va chạm khóa
      const std::uint64_t bit = std::uint64_t{1} << (rng() % 49);
      t.get_or_insert(key).in_mask |= bit;
      ref[key] |= bit;
    }
    if (round % 2) t.compact(0.5 + 0.05 * round);
    ASSERT_EQ(t.size(), ref.size());
    for (const auto& [k, v] : ref) {
      const auto* e = t.find(k);
      ASSERT_NE(e, nullptr);
      ASSERT_EQ(e->in_mask, v);
    }
    for (int i = 0; i < 50000; ++i) {
      const CellId key = ((rng() % 800000) + 1) << 6;
      ASSERT_EQ(t.find(key) != nullptr, ref.count(key) != 0);
    }
    std::size_t visited = 0;
    t.for_each([&](const CellBlockTable::Entry&) { ++visited; });
    ASSERT_EQ(visited, ref.size());
  }
}

TEST(TriStateBlocks, BoundaryIndexRoundTripAndCounts) {
  for (int res : {6, 8, 9}) {
    // poly nằm trong Fixture; idx giữ con trỏ tới poly nên Fixture không được di chuyển sau khi dựng.
    const Polygon poly = gen::make_star_polygon(900, 5, 105.8, 21.0, 0.25, 0.35, 2);
    TriStateOptions opt;
    opt.retain_reference = true;
    const TriStateIndex idx = TriStateIndex::build(poly, res, opt);
    const auto& ref = idx.boundary_cells();
    ASSERT_EQ(ref.size(), idx.stats().n_boundary);
    ASSERT_EQ(idx.boundary_count(), ref.size());
    for (std::size_t i = 0; i < ref.size(); ++i) {
      ASSERT_EQ(idx.state_of(ref[i].id), CellState::Boundary);
      ASSERT_EQ(idx.boundary_index_of(ref[i].id), i) << "res " << res;
    }
    // for_each_boundary_cell phủ đúng một lần mọi chỉ số k và id khớp bản tham chiếu
    std::vector<int> seen(ref.size(), 0);
    idx.for_each_boundary_cell([&](CellId c, std::size_t k) {
      ASSERT_LT(k, ref.size());
      ASSERT_EQ(ref[k].id, c);
      ++seen[k];
    });
    for (int v : seen) ASSERT_EQ(v, 1);
    // Cin: đếm khớp thống kê, mỗi ô có state In và tâm nằm trong đa giác (kiểm mẫu)
    AcceleratedPip pip(poly);
    std::size_t n_in = 0, bad = 0;
    idx.for_each_interior_cell([&](CellId c) {
      ++n_in;
      if (idx.state_of(c) != CellState::In) ++bad;
      if (n_in % 97 == 0) {
        LatLng ll;
        cellToLatLng(c, &ll);
        if (!pip.contains({ll.lng / kDeg2Rad, ll.lat / kDeg2Rad})) ++bad;
      }
    });
    ASSERT_EQ(n_in, idx.stats().n_interior);
    ASSERT_EQ(bad, 0u);
    // ô ngẫu nhiên quanh đa giác: state_of nhất quán với boundary_index_of
    std::mt19937_64 rng(res);
    std::uniform_real_distribution<double> ux(105.4, 106.2), uy(20.6, 21.4);
    for (int i = 0; i < 20000; ++i) {
      const CellId c = cell_at(ux(rng), uy(rng), res);
      const CellState st = idx.state_of(c);
      ASSERT_EQ(st == CellState::Boundary, idx.boundary_index_of(c) != TriStateIndex::kNoBoundary);
    }
    const TriStateMemory mem = idx.memory_report();
    std::printf("[blocks] res=%d Cin=%zu Cbound=%zu | khối=%zu | bảng khối %.2f MB (%.2f byte/ô Cin) | kho phẳng %.2f MB\n", res,
                idx.stats().n_interior, idx.stats().n_boundary, idx.stats().n_blocks,
                static_cast<double>(mem.blocks) / 1e6,
                static_cast<double>(mem.blocks) / static_cast<double>(std::max<std::size_t>(idx.stats().n_interior, 1)),
                static_cast<double>(mem.store.total()) / 1e6);
  }
}

// Kho phẳng cho đúng cùng đáp án với BBoxEdgeSet::contains (bản AoS gốc) và ground truth, ở mọi sơ đồ.
TEST(BoundaryStore, MatchesReferenceAndGroundTruthForAllLayouts) {
  const Polygon poly = gen::make_star_polygon(1400, 17, 105.8, 21.0, 0.25, 0.4, 3);
  TriStateOptions opt;
  opt.retain_reference = true;
  TriStateIndex idx = TriStateIndex::build(poly, 8, opt);
  const auto& ref = idx.boundary_cells();
  ASSERT_GT(ref.size(), 100u);

  std::mt19937_64 rng(77);
  struct Variant {
    BoundaryStore::Scheme scheme;
    unsigned pad;
  };
  const Variant variants[] = {{BoundaryStore::Scheme::Succinct, 1}, {BoundaryStore::Scheme::Csr, 1},
                              {BoundaryStore::Scheme::Succinct, 8}, {BoundaryStore::Scheme::Csr, 4}};
  for (const Variant& v : variants) {
    BoundaryStore::Options so;
    so.scheme = v.scheme;
    so.slot_pad = v.pad;
    idx.reflatten(so);
    const BoundaryStore& st = idx.store();
    ASSERT_EQ(st.size(), ref.size());

    std::size_t checked = 0, stage2_checked = 0;
    for (std::size_t k = 0; k < ref.size(); ++k) {
      const BoundaryRec& r = st.rec(k);
      const BBoxEdgeSet& set = ref[k].set;
      ASSERT_EQ(r.n_edges, set.edges.size());
      ASSERT_EQ(r.n_bp, set.breakpoints.size());
      ASSERT_EQ(r.u0 != 0, set.u0);
      // bố cục: khe của ô k, đệm, căn dòng cache, sentinel
      const std::size_t off = st.edge_offset(k), slots = st.edge_slots(k);
      ASSERT_EQ(slots, (set.edges.size() + v.pad - 1) / v.pad * v.pad);
      if (v.pad % 8 == 0) {
        ASSERT_EQ(off % 8, 0u);
        ASSERT_EQ(reinterpret_cast<std::uintptr_t>(st.x0() + off) % 64, 0u);
      }
      for (std::size_t i = set.edges.size(); i < slots; ++i) {
        ASSERT_EQ(st.x0()[off + i], std::numeric_limits<double>::infinity());
        ASSERT_EQ(st.x1()[off + i], -std::numeric_limits<double>::infinity());
      }
      for (std::size_t i = 0; i < set.edges.size(); ++i) {
        ASSERT_EQ(st.x0()[off + i], set.edges[i].x0);
        ASSERT_EQ(st.y1()[off + i], set.edges[i].y1);
      }
      for (std::size_t i = 0; i < set.breakpoints.size(); ++i) ASSERT_EQ(st.breakpoints()[st.bp_offset(k) + i], set.breakpoints[i]);

      if (k % 5 != 0) continue;  // mẫu: mỗi ô thứ 5
      const BBox& b = set.box;
      std::uniform_real_distribution<double> ux(b.xmin, b.xmax), uy(b.ymin, b.ymax);
      for (int i = 0; i < 40; ++i) {
        const Point p{ux(rng), uy(rng)};
        const bool want_ref = set.contains(p);
        ASSERT_EQ(st.stage2(k, p), want_ref) << "ô " << k;
        QueryPath path;
        const auto res = st.query(k, p, &path);
        ASSERT_NE(res, BoundaryStore::Result::BoxViolation);
        ASSERT_EQ(res == BoundaryStore::Result::In, want_ref) << "ô " << k << " path " << static_cast<int>(path);
        // và với ground truth toàn đa giác (p có thể nằm ngoài ô thật nhưng trong hộp: stage2 vẫn đúng với mọi p ∈ hộp)
        ASSERT_EQ(want_ref, point_in_polygon_exact(poly, p));
        ++checked;
        stage2_checked += path == QueryPath::Stage2;
      }
    }
    // join đầu-cuối giống nhau giữa các bố cục
    const auto pts = gen::make_uniform_points(poly.bbox(), 60000, 3);
    const auto hard = gen::make_boundary_points(poly, 40000, 4);
    std::vector<Point> all = pts;
    all.insert(all.end(), hard.begin(), hard.end());
    std::vector<std::uint8_t> out(all.size());
    idx.contains_batch(all.data(), all.size(), out.data());
    std::size_t bad = 0;
    for (std::size_t i = 0; i < all.size(); ++i) bad += out[i] != static_cast<std::uint8_t>(point_in_polygon_exact(poly, all[i]));
    ASSERT_EQ(bad, 0u) << "scheme " << static_cast<int>(v.scheme) << " pad " << v.pad;
    const auto mem = idx.store().memory();
    std::printf("[store] %s pad=%u | %zu ô, %zu cạnh thật, %zu khe | recs %.2f KB, cạnh %.2f KB, offset %.2f KB | %zu mẫu (%zu qua Stage2)\n",
                v.scheme == BoundaryStore::Scheme::Succinct ? "succinct" : "csr", v.pad, mem.cells, mem.real_edges, mem.slots,
                mem.recs / 1e3, mem.edges / 1e3, mem.offsets / 1e3, checked, stage2_checked);
  }
}

TEST(BoundaryStore, SuccinctOffsetsSmallerThanCsr) {
  const Polygon poly = gen::make_star_polygon(3000, 23, 105.8, 21.0, 0.25, 0.4, 2);
  TriStateOptions opt;
  opt.retain_reference = true;
  TriStateIndex idx = TriStateIndex::build(poly, 9, opt);
  BoundaryStore::Options a, b;
  a.scheme = BoundaryStore::Scheme::Succinct;
  b.scheme = BoundaryStore::Scheme::Csr;
  idx.reflatten(a);
  const auto ma = idx.store().memory();
  idx.reflatten(b);
  const auto mb = idx.store().memory();
  std::printf("[offsets] %zu ô: succinct %.1f KB (%.1f bit/ô, thư mục %.1f KB) vs CSR %.1f KB (%.1f bit/ô)\n", ma.cells,
              ma.offsets / 1e3, 8.0 * ma.offsets / ma.cells, ma.offsets_directory / 1e3, mb.offsets / 1e3, 8.0 * mb.offsets / mb.cells);
  EXPECT_LT(ma.offsets, mb.offsets);
}

TEST(TriStateBlocks, JuhaszBaselineUnchangedByRefactor) {
  // Tập ô của baseline = Cin + ô biên có tâm trong đa giác: đếm khớp với duyệt trực tiếp.
  const Polygon poly = gen::make_star_polygon(800, 31, 105.8, 21.0, 0.2, 0.3, 1);
  TriStateOptions opt;
  opt.retain_reference = true;
  const TriStateIndex idx = TriStateIndex::build(poly, 8, opt);
  const JuhaszBaseline juh(idx, 8);
  std::size_t expect = idx.stats().n_interior;
  for (const BoundaryCell& bc : idx.boundary_cells()) expect += bc.center_in ? 1 : 0;
  EXPECT_EQ(juh.num_cells(), expect);
}
