// Kiểm thử Pha 4 ở mức chỉ mục: bố cục Fast (bản ghi 128 byte, 2 cạnh nhúng, cạnh giả cho breakpoint), kernel Stage 2
// SIMD trong cả hai bố cục, và pipeline lô nhiều tầng. Mọi tổ hợp phải cho kết quả bằng ground truth.
#include <gtest/gtest.h>

#include <h3api.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>
#include <string>
#include <vector>

#include "data_generator.hpp"
#include "pip/core/accelerated_pip.hpp"
#include "pip/dggs/tri_state_grid.hpp"
#include "pip/engine/juhasz_baseline.hpp"
#include "pip/index/stage2_kernel.hpp"
#include "test_util.hpp"

using namespace pip;
using pip_test::scaled;

namespace {

std::vector<s2::SimdLevel> all_levels() {
  std::vector<s2::SimdLevel> v{s2::SimdLevel::Scalar};
  if (s2::avx2_supported()) v.push_back(s2::SimdLevel::Avx2);
  if (s2::avx512_supported()) v.push_back(s2::SimdLevel::Avx512);
  return v;
}

std::string describe(StoreLayout l, BatchMode b, s2::SimdLevel s, bool vec_enc, Stage1Mode stage1) {
  return std::string(l == StoreLayout::Fast ? "fast" : "compact") + "/" + (b == BatchMode::Staged ? "staged" : "simple") +
         "/" + s2::name(s) + (vec_enc ? "/vec-enc" : "/libh3-enc") + (stage1 == Stage1Mode::On ? "/stage1-on" : (stage1 == Stage1Mode::Off ? "/stage1-off" : "/stage1-auto"));
}

// Tất cả điểm kiểm thử: đều trong MBR + bám biên (cách cạnh 1e-9..1e-3 độ) + điểm trên đỉnh đa giác.
std::vector<Point> make_points(const Polygon& poly, std::size_t n_uniform, std::size_t n_hard, std::uint64_t seed) {
  std::vector<Point> pts = gen::make_uniform_points(poly.bbox(), n_uniform, seed);
  const auto hard = gen::make_boundary_points(poly, n_hard, seed + 1);
  pts.insert(pts.end(), hard.begin(), hard.end());
  for (const auto& ring : poly.rings)
    for (std::size_t i = 0; i < ring.size(); i += std::max<std::size_t>(1, ring.size() / 50)) pts.push_back(ring[i]);
  return pts;
}

}  // namespace

// Từng ô: Fast (mọi mức SIMD) == BBoxEdgeSet == ground truth; bố cục đúng như thiết kế.
TEST(SimdStore, FastStoreMatchesReferencePerCell) {
  const Polygon poly = gen::make_star_polygon(scaled(3000), 41, 105.8, 21.0, 0.25, 0.4, 2);
  TriStateOptions opt;
  opt.retain_reference = true;
  TriStateIndex idx = TriStateIndex::build(poly, 8, opt);
  const auto& ref = idx.boundary_cells();
  ASSERT_GT(ref.size(), 100u);
  std::mt19937_64 rng(5);

  for (s2::SimdLevel lvl : all_levels()) {
    FastBoundaryStore::Options fo;
    fo.simd = lvl;
    fo.subgrid = 0;  // bố cục gốc: mọi ô nhiều cạnh giữ danh sách đầy đủ tại ext_off (lưới con: SubgridPerCellMatchesReference)
    idx.reflatten(fo);
    const FastBoundaryStore& st = idx.fast_store();
    ASSERT_EQ(st.size(), ref.size());
    ASSERT_EQ(st.simd_level(), lvl);

    std::size_t n_inline = 0, n_ext = 0, n_pseudo = 0, checked = 0;
    for (std::size_t k = 0; k < ref.size(); ++k) {
      const FastBoundaryStore::Rec& r = st.rec(k);
      const BBoxEdgeSet& set = ref[k].set;
      ASSERT_EQ(reinterpret_cast<std::uintptr_t>(&r) % 128, 0u) << "bản ghi phải căn 128 byte (2 dòng cache liền kề)";
      ASSERT_EQ(r.n_edges, set.edges.size() + set.breakpoints.size());
      ASSERT_EQ(r.u0 != 0, set.u0);
      ASSERT_EQ(r.m_in, ref[k].m_in);
      ASSERT_EQ(r.m_out, ref[k].m_out);
      ASSERT_EQ(r.center_in != 0, ref[k].center_in);
      n_pseudo += set.breakpoints.size();
      // nội dung cạnh: cạnh thật rồi cạnh giả, ở dạng nhúng (n <= 2) hoặc trong SoA (n > 2)
      const bool ext = r.n_edges > FastBoundaryStore::kInline;
      (ext ? n_ext : n_inline)++;
      auto edge = [&](std::size_t i, double out4[4]) {
        if (ext) {
          out4[0] = st.x0()[r.ext_off + i];
          out4[1] = st.y0()[r.ext_off + i];
          out4[2] = st.x1()[r.ext_off + i];
          out4[3] = st.y1()[r.ext_off + i];
        } else {
          for (int c = 0; c < 4; ++c) out4[c] = r.inl[4 * i + c];
        }
      };
      double e[4];
      for (std::size_t i = 0; i < set.edges.size(); ++i) {
        edge(i, e);
        ASSERT_EQ(e[0], set.edges[i].x0);
        ASSERT_EQ(e[1], set.edges[i].y0);
        ASSERT_EQ(e[2], set.edges[i].x1);
        ASSERT_EQ(e[3], set.edges[i].y1);
      }
      for (std::size_t j = 0; j < set.breakpoints.size(); ++j) {  // cạnh giả: nằm ngang trên đỉnh hộp
        edge(set.edges.size() + j, e);
        ASSERT_EQ(e[0], set.breakpoints[j]);
        ASSERT_GT(e[1], r.ymax);
        ASSERT_EQ(e[1], e[3]);
        ASSERT_GT(e[2], r.xmax);
      }
      if (k % 4 != 0) continue;
      const BBox& b = set.box;
      std::uniform_real_distribution<double> ux(b.xmin, b.xmax), uy(b.ymin, b.ymax);
      for (int i = 0; i < 50; ++i) {
        Point p{ux(rng), uy(rng)};
        if (i % 7 == 0 && !set.edges.empty()) p = {set.edges[i % set.edges.size()].x0, set.edges[i % set.edges.size()].y0};  // trên đỉnh
        if (i % 11 == 0 && !set.breakpoints.empty()) p.x = set.breakpoints[i % set.breakpoints.size()];  // đúng hoành độ breakpoint
        if (!b.contains(p)) continue;
        const bool want = set.contains(p);
        ASSERT_EQ(st.stage2(k, p), want) << "ô " << k << " mức " << s2::name(lvl);
        QueryPath path;
        const auto res = st.query(k, p, &path);
        ASSERT_NE(res, BoundaryStore::Result::BoxViolation);
        ASSERT_EQ(res == BoundaryStore::Result::In, want) << "ô " << k << " path " << static_cast<int>(path);
        ++checked;
      }
    }
    const auto mem = st.memory();
    ASSERT_EQ(mem.inline_cells, n_inline);
    ASSERT_EQ(mem.ext_cells, n_ext);
    ASSERT_EQ(mem.pseudo_edges, n_pseudo);
    ASSERT_EQ(mem.recs, ref.size() * 128);
    std::printf("[fast-store] mức %-6s | %zu ô: %zu nhúng (%.1f%%), %zu nhiều cạnh, %zu cạnh giả | recs %.1f KB, cạnh SoA %.1f KB | %zu mẫu\n",
                s2::name(lvl), ref.size(), n_inline, 100.0 * static_cast<double>(n_inline) / static_cast<double>(ref.size()), n_ext,
                n_pseudo, mem.recs / 1e3, mem.edges / 1e3, checked);
  }
}

// Lưới con (§12.2), từng ô: bố cục thư mục / danh sách ô con đúng như restrict(), và query(k, p) == BBoxEdgeSet == ground truth
// với mọi G, ngưỡng cạnh, chế độ Stage 1 và mức SIMD — gồm điểm nằm ĐÚNG trên biên giữa các ô con (và lệch 1 ulp, lệch đúng biên an
// toàn m), đỉnh cạnh và hoành độ breakpoint.
TEST(SimdStore, SubgridPerCellMatchesReference) {
  // Số đỉnh cố định (cần nhiều ô biên nhiều cạnh); chế độ quick (SDE) chỉ thưa bớt số ô được thử.
  const Polygon poly = gen::make_star_polygon(6000, 43, 105.8, 21.0, 0.25, 0.45, 2);
  const std::size_t stride = pip_test::quick_mode() ? 29 : 3;
  TriStateOptions opt;
  opt.retain_reference = true;
  TriStateIndex idx = TriStateIndex::build(poly, 7, opt);
  const auto& ref = idx.boundary_cells();
  std::mt19937_64 rng(8);
  std::size_t checked = 0, sub_cells_seen = 0;
  for (int G : {2, 4})
    for (std::uint32_t min_edges : {2u, 8u})
      for (Stage1Mode stage1 : {Stage1Mode::Off, Stage1Mode::Auto, Stage1Mode::On})
        for (s2::SimdLevel lvl : all_levels()) {
          FastBoundaryStore::Options fo;
          fo.simd = lvl;
          fo.stage1 = stage1;
          fo.subgrid = G;
          fo.subgrid_min_edges = min_edges;
          idx.reflatten(fo);
          const FastBoundaryStore& st = idx.fast_store();
          std::size_t n_sub = 0, sub_slots = 0, full_slots = 0;
          for (std::size_t k = 0; k < ref.size(); ++k) {
            const FastBoundaryStore::Rec& r = st.rec(k);
            const BBoxEdgeSet& set = ref[k].set;
            const bool want_sub = r.n_edges > FastBoundaryStore::kInline && r.n_edges > min_edges;
            if (r.sub_g != 0) {
              ASSERT_TRUE(want_sub);
              ASSERT_EQ(r.sub_g, G);
              ++n_sub;
              // danh sách ô con j = restrict(hộp con j): cạnh thật rồi cạnh giả trên đỉnh hộp con
              for (int j = 0; j < G * G; ++j) {
                const BBoxEdgeSet ss = set.restrict(subgrid_box(set.box, G, j % G, j / G));
                const std::size_t a = r.many.sub.base + r.many.sub.off[j], b = r.many.sub.base + r.many.sub.off[j + 1];
                ASSERT_EQ(b - a, ss.edges.size() + ss.breakpoints.size());
                ASSERT_EQ(((r.many.sub.par >> j) & 1U) != 0, ss.u0);
                for (std::size_t i = 0; i < ss.edges.size(); ++i) {
                  ASSERT_EQ(st.x0()[a + i], ss.edges[i].x0);
                  ASSERT_EQ(st.y1()[a + i], ss.edges[i].y1);
                }
                for (std::size_t i = 0; i < ss.breakpoints.size(); ++i) ASSERT_EQ(st.x0()[a + ss.edges.size() + i], ss.breakpoints[i]);
                sub_slots += b - a;
              }
            } else if (want_sub) {
              ASSERT_GT(r.n_edges, 1000u) << "chỉ bỏ lưới con khi thư mục uint16 không đủ";
            }
            if (r.sub_g == 0 && r.n_edges > FastBoundaryStore::kInline) full_slots += r.n_edges;  // ô có lưới con: không còn danh sách đầy đủ
            if (k % stride != 0) continue;
            // điểm thử: ngẫu nhiên trong hộp + đúng trên biên ô con (± 1 ulp, ± biên an toàn m) + đỉnh + hoành độ breakpoint
            const BBox& B = set.box;
            std::uniform_real_distribution<double> ux(B.xmin, B.xmax), uy(B.ymin, B.ymax);
            std::vector<Point> pts;
            for (int i = 0; i < 12; ++i) pts.push_back({ux(rng), uy(rng)});
            for (int t = 1; t < G; ++t) {  // biên trong thứ t theo x và theo y
              const BBox hi = subgrid_box(B, G, t, t), lo = subgrid_box(B, G, t - 1, t - 1);
              const double xb = B.xmin + (t * (8 / G)) * ((B.xmax - B.xmin) / 8.0), yb = B.ymin + (t * (8 / G)) * ((B.ymax - B.ymin) / 8.0);
              for (double x : {xb, std::nextafter(xb, -1e9), std::nextafter(xb, 1e9), hi.xmin, lo.xmax}) pts.push_back({x, uy(rng)});
              for (double y : {yb, std::nextafter(yb, -1e9), std::nextafter(yb, 1e9), hi.ymin, lo.ymax}) pts.push_back({ux(rng), y});
              pts.push_back({xb, yb});  // góc chung của bốn ô con
            }
            for (std::size_t i = 0; i < std::min<std::size_t>(set.edges.size(), 6); ++i) {
              pts.push_back({set.edges[i].x0, set.edges[i].y0});
              pts.push_back({set.edges[i].x1, set.edges[i].y1});
            }
            for (std::size_t i = 0; i < std::min<std::size_t>(set.breakpoints.size(), 4); ++i) pts.push_back({set.breakpoints[i], uy(rng)});
            for (const Point& p : pts) {
              if (!B.contains(p)) continue;
              const bool want = set.contains(p);
              ASSERT_EQ(st.stage2(k, p), want) << "ô " << k << " (stage2, bỏ qua mặt nạ)";
              std::size_t visited = 0;
              st.for_each_scanned_edge(k, p, [&](const double*) { ++visited; });
              if (r.sub_g != 0) {
                ASSERT_LE(visited, r.many.sub.off[G * G]);
              }
              QueryPath path;
              const auto res = st.query(k, p, &path);
              ASSERT_NE(res, BoundaryStore::Result::BoxViolation);
              ASSERT_EQ(res == BoundaryStore::Result::In, want)
                  << "ô " << k << " G=" << G << " min=" << min_edges << " stage1=" << static_cast<int>(stage1) << " " << s2::name(lvl)
                  << " p=(" << p.x << "," << p.y << ")";
              ++checked;
            }
          }
          const auto mem = st.memory();
          ASSERT_EQ(mem.sub_cells, n_sub);
          ASSERT_EQ(mem.sub_slots, sub_slots);
          ASSERT_EQ(mem.ext_slots, full_slots + sub_slots);  // lưới con THAY danh sách đầy đủ
          ASSERT_GT(n_sub, 50u);
          sub_cells_seen += n_sub;
        }
  std::printf("[subgrid] %zu ô có lưới con (cộng mọi cấu hình), %zu phép so khớp == BBoxEdgeSet\n", sub_cells_seen, checked);
}

// Đường gọn head_lean (hướng 2a, §12.4), từng ô: kết quả cuối (In / Out, sau khi quét lát cắt nếu NeedExt) bằng query() (đường Pha 4–6)
// và BBoxEdgeSet::contains với mọi tổ hợp lưới con (tắt; G = 2 / 4 với ngưỡng 2; G = 4 với ngưỡng 64), Stage 1 (Off / Auto / On), mức
// SIMD và kernel quét (Skip / Hybrid). Điểm thử gồm điểm đúng trên biên các tiểu ô 8×8 của mặt nạ (cũng là biên ô con), lệch ± 1 ulp và
// ± biên an toàn m, góc chung, đỉnh và hoành độ breakpoint: nơi chỉ số u, v tính bằng phép nhân với nghịch đảo có thể lệch 1 so với phép
// chia (test đếm và yêu cầu có lệch thật, để chắc lập luận biên an toàn đã được thử).
TEST(SimdStore, LeanHeadMatchesQueryPerCell) {
  const Polygon poly = gen::make_star_polygon(6000, 43, 105.8, 21.0, 0.25, 0.45, 2);
  const std::size_t stride = pip_test::quick_mode() ? 29 : 3;
  TriStateOptions opt;
  opt.retain_reference = true;
  TriStateIndex idx = TriStateIndex::build(poly, 7, opt);
  const auto& ref = idx.boundary_cells();
  std::mt19937_64 rng(9);
  std::size_t checked = 0, index_differs = 0, need_ext = 0;
  const std::pair<int, std::uint32_t> grids[] = {{0, 0}, {2, 2}, {4, 2}, {4, 64}};
  for (const auto& [G, min_edges] : grids)
    for (Stage1Mode stage1 : {Stage1Mode::Off, Stage1Mode::Auto, Stage1Mode::On})
      for (s2::SimdLevel lvl : all_levels()) {
        FastBoundaryStore::Options fo;
        fo.simd = lvl;
        fo.stage1 = stage1;
        fo.subgrid = G;
        fo.subgrid_min_edges = min_edges;
        fo.head = HeadPath::Lean;
        idx.reflatten(fo);
        for (s2::ScanKernel kern : {s2::ScanKernel::Skip, s2::ScanKernel::Hybrid}) {
          idx.set_scan_kernel(kern);
          const FastBoundaryStore& st = idx.fast_store();
          ASSERT_EQ(st.options().scan, kern);
          for (std::size_t k = 0; k < ref.size(); k += stride) {
            const BBoxEdgeSet& set = ref[k].set;
            const BBox& B = set.box;
            const FastBoundaryStore::Rec& r = st.rec(k);
            std::uniform_real_distribution<double> ux(B.xmin, B.xmax), uy(B.ymin, B.ymax);
            const double w = (B.xmax - B.xmin) / 8.0, h = (B.ymax - B.ymin) / 8.0;
            const double m = std::max(1e-9 * std::max(B.xmax - B.xmin, B.ymax - B.ymin), 1e-12);
            std::vector<Point> pts;
            for (int i = 0; i < 8; ++i) pts.push_back({ux(rng), uy(rng)});
            for (int t = 1; t < 8; ++t) {
              const double xb = B.xmin + t * w, yb = B.ymin + t * h;
              for (double x : {xb, std::nextafter(xb, -1e9), std::nextafter(xb, 1e9), xb - m, xb + m}) pts.push_back({x, uy(rng)});
              for (double y : {yb, std::nextafter(yb, -1e9), std::nextafter(yb, 1e9), yb - m, yb + m}) pts.push_back({ux(rng), y});
              pts.push_back({xb, yb});
            }
            for (std::size_t i = 0; i < std::min<std::size_t>(set.edges.size(), 6); ++i) {
              pts.push_back({set.edges[i].x0, set.edges[i].y0});
              pts.push_back({set.edges[i].x1, set.edges[i].y1});
            }
            for (std::size_t i = 0; i < std::min<std::size_t>(set.breakpoints.size(), 4); ++i) pts.push_back({set.breakpoints[i], uy(rng)});
            for (const Point& p : pts) {
              if (!B.contains(p)) continue;
              const bool want = set.contains(p);
              ASSERT_EQ(st.query(k, p) == BoundaryStore::Result::In, want) << "ô " << k << " (query)";
              FastBoundaryStore::Scan sc;
              const FastBoundaryStore::Step step = st.head_lean(k, p, &sc);
              ASSERT_NE(step, FastBoundaryStore::Step::BoxViolation) << "ô " << k << " p=(" << p.x << "," << p.y << ")";
              const bool got = step == FastBoundaryStore::Step::NeedExt ? st.stage2_scan(sc, p) : step == FastBoundaryStore::Step::In;
              ASSERT_EQ(got, want) << "ô " << k << " G=" << G << " min=" << min_edges << " stage1=" << static_cast<int>(stage1) << " "
                                   << s2::name(lvl) << "/" << s2::name(kern) << " p=(" << p.x << "," << p.y << ")";
              need_ext += step == FastBoundaryStore::Step::NeedExt;
              if (r.n_edges > FastBoundaryStore::kInline) {
                const int ud = std::clamp(static_cast<int>((p.x - r.xmin) / ((r.xmax - r.xmin) / 8.0)), 0, 7);
                const int vd = std::clamp(static_cast<int>((p.y - r.ymin) / ((r.ymax - r.ymin) / 8.0)), 0, 7);
                const int um = std::clamp(static_cast<int>((p.x - r.xmin) * r.many.inv_w), 0, 7);
                const int vm = std::clamp(static_cast<int>((p.y - r.ymin) * r.many.inv_h), 0, 7);
                index_differs += ud != um || vd != vm;
              }
              ++checked;
            }
          }
        }
      }
  std::printf("[lean-head] %zu phép so khớp == query == BBoxEdgeSet; %zu điểm có chỉ số u/v (phép nhân) khác phép chia; %zu NeedExt\n",
              checked, index_differs, need_ext);
  EXPECT_GT(index_differs, 0u) << "điểm trên biên tiểu ô phải thực sự làm lệch chỉ số";
  EXPECT_GT(need_ext, 0u);
}

// Lưới con, toàn chỉ mục: mọi tổ hợp (G, ngưỡng, Stage 1, SIMD, cách xử lý lô, có/không thống kê đường đi) bằng ground truth trên
// điểm đều + bám biên + đỉnh; không vi phạm hộp. Đa giác dày (K ≫ 8: gần như mọi ô có lưới con) và thưa (≈ dữ liệu thật).
TEST(SimdIndex, SubgridMatchesGroundTruth) {
  for (int dense = 0; dense < 2; ++dense) {
    const Polygon poly = dense ? gen::make_star_polygon(scaled(8000), 77, 105.8, 21.0, 0.3, 0.45, 2)
                               : gen::make_fractal_polygon(static_cast<std::size_t>(scaled(20000)), 21, 105.85, 21.03, 0.05, 0.12, 2, 200);
    const int res = dense ? 7 : 10;
    const std::vector<Point> pts = make_points(poly, static_cast<std::size_t>(scaled(20000)), static_cast<std::size_t>(scaled(30000)), 31);
    std::vector<std::uint8_t> truth(pts.size());
    const AcceleratedPip exact(poly);
    for (std::size_t i = 0; i < pts.size(); ++i) truth[i] = exact.contains(pts[i]) ? 1 : 0;
    TriStateOptions opt;
    opt.retain_reference = true;
    opt.layout = StoreLayout::Fast;
    TriStateIndex idx = TriStateIndex::build(poly, res, opt);
    std::size_t configs = 0;
    for (int G : {2, 4})
      for (std::uint32_t min_edges : {2u, 8u})
        for (Stage1Mode stage1 : {Stage1Mode::Off, Stage1Mode::Auto})
          for (s2::SimdLevel lvl : all_levels()) {
            FastBoundaryStore::Options fo;
            fo.simd = lvl;
            fo.stage1 = stage1;
            fo.subgrid = G;
            fo.subgrid_min_edges = min_edges;
            idx.reflatten(fo);
            ASSERT_GT(idx.fast_store().memory().sub_cells, 0u);
            for (BatchMode bm : {BatchMode::Simple, BatchMode::Staged})
              for (bool with_paths : {false, true}) {
                idx.set_batch_mode(bm);
                std::vector<std::uint8_t> out(pts.size(), 7);
                std::vector<QueryPath> paths(pts.size(), QueryPath::Miss);
                idx.contains_batch(pts.data(), pts.size(), out.data(), with_paths ? paths.data() : nullptr);
                std::size_t bad = 0, viol = 0;
                for (std::size_t i = 0; i < pts.size(); ++i) {
                  bad += out[i] != truth[i];
                  viol += paths[i] == QueryPath::BoxViolation;
                }
                ASSERT_EQ(bad, 0u) << (dense ? "dày" : "thưa") << " G=" << G << " min=" << min_edges << " stage1=" << static_cast<int>(stage1)
                                   << " " << s2::name(lvl) << (bm == BatchMode::Staged ? " staged" : " simple") << (with_paths ? " paths" : "");
                ASSERT_EQ(viol, 0u);
                ++configs;
              }
          }
    const auto m = idx.fast_store().memory();
    std::printf("[subgrid-index] %s: %zu cấu hình × %zu điểm bằng ground truth; cấu hình cuối: %zu/%zu ô có lưới con, %zu khe ô con\n",
                dense ? "dày" : "thưa", configs, pts.size(), m.sub_cells, m.cells, m.sub_slots);
  }
}

// Mọi tổ hợp cấu hình cho kết quả bằng ground truth trên điểm đều + điểm bám biên + đỉnh.
//   dày  : nhiều cạnh/ô, hầu hết ô dùng SoA + kernel SIMD;
//   thưa : ít cạnh/ô (≈ dữ liệu thật), hầu hết ô là ô nhúng => đường Stage 2 không rẽ nhánh với cạnh lính canh.
class AllConfigs : public ::testing::TestWithParam<int> {};

TEST_P(AllConfigs, AgreeWithGroundTruth) {
  const bool sparse = GetParam() == 1;
  const Polygon poly = sparse ? gen::make_star_polygon(400, 29, 105.8, 21.0, 0.2, 0.4, 2)
                              : gen::make_star_polygon(scaled(2500), 17, 105.8, 21.0, 0.2, 0.4, 3);
  const int res = sparse ? 10 : 9;
  const std::vector<Point> pts = make_points(poly, static_cast<std::size_t>(scaled(40000)), static_cast<std::size_t>(scaled(30000)), 9);
  std::vector<std::uint8_t> truth(pts.size());
  for (std::size_t i = 0; i < pts.size(); ++i) truth[i] = point_in_polygon_exact(poly, pts[i]) ? 1 : 0;

  TriStateOptions opt;
  opt.retain_reference = true;
  TriStateIndex idx = TriStateIndex::build(poly, res, opt);
  std::size_t configs = 0;
  for (StoreLayout layout : {StoreLayout::Compact, StoreLayout::Fast})
    for (s2::SimdLevel lvl : all_levels())
      for (Stage1Mode stage1 : {Stage1Mode::On, Stage1Mode::Off, Stage1Mode::Auto}) {
        if (layout == StoreLayout::Fast) {
          FastBoundaryStore::Options fo;
          fo.simd = lvl;
          fo.stage1 = stage1;
          idx.reflatten(fo);
        } else {
          if (stage1 == Stage1Mode::Auto) continue;  // Compact chỉ có bật/tắt
          BoundaryStore::Options so;
          so.simd = lvl;
          so.stage1 = stage1 == Stage1Mode::On;
          idx.reflatten(so);
        }
        for (BatchMode bm : {BatchMode::Simple, BatchMode::Staged})
          for (bool vec_enc : {true, false}) {
            idx.set_batch_mode(bm);
            std::vector<std::uint8_t> out(pts.size(), 7);
            std::vector<QueryPath> paths(pts.size());
            idx.contains_batch(pts.data(), pts.size(), out.data(), paths.data(), vec_enc);
            std::size_t bad = 0, box_violation = 0;
            for (std::size_t i = 0; i < pts.size(); ++i) {
              bad += out[i] != truth[i];
              box_violation += paths[i] == QueryPath::BoxViolation;
            }
            ASSERT_EQ(bad, 0u) << describe(layout, bm, lvl, vec_enc, stage1);
            ASSERT_EQ(box_violation, 0u) << describe(layout, bm, lvl, vec_enc, stage1);
            ++configs;
          }
      }
  const auto mem = idx.memory_report();
  std::printf("[simd-index] %s: %zu cấu hình × %zu điểm, tất cả bằng ground truth (%zu ô biên)\n", sparse ? "thưa" : "dày", configs,
              pts.size(), idx.stats().n_boundary);
  (void)mem;
}

INSTANTIATE_TEST_SUITE_P(DenseAndSparse, AllConfigs, ::testing::Values(0, 1));

// Chế độ đường chính xác (s2::ExactFallback) chỉ đổi tốc độ: Tri-State Fast / Compact ở mọi mức SIMD bằng ground truth ở cả hai chế độ,
// trên điểm bám biên (10% điểm trùng đỉnh ⇒ 2 lane «không chắc» mỗi điểm) — cả ô nhúng ≤ 2 cạnh lẫn ô quét SoA.
TEST(SimdIndex, ExactFallbackModesMatchGroundTruth) {
  struct Restore {
    ~Restore() { s2::set_exact_fallback(s2::ExactFallback::Adaptive); }
  } restore;
  const Polygon poly = gen::make_fractal_polygon(3000, 91, 105.85, 21.03, 0.05, 0.12, 2, 120);
  const std::vector<Point> pts = make_points(poly, static_cast<std::size_t>(scaled(4000)), static_cast<std::size_t>(scaled(20000)), 92);
  std::vector<std::uint8_t> truth(pts.size());
  for (std::size_t i = 0; i < pts.size(); ++i) truth[i] = point_in_polygon_exact(poly, pts[i]) ? 1 : 0;
  TriStateOptions opt;
  opt.retain_reference = true;
  opt.layout = StoreLayout::Fast;
  for (int res : {8, 10}) {  // res 8: nhiều ô quét SoA; res 10: hầu hết ô nhúng
    TriStateIndex idx = TriStateIndex::build(poly, res, opt);
    for (s2::ExactFallback mode : {s2::ExactFallback::Expansion, s2::ExactFallback::Adaptive}) {
      s2::set_exact_fallback(mode);
      for (s2::SimdLevel lvl : all_levels())
        for (int layout = 0; layout < 2; ++layout) {
          if (layout == 0) {
            FastBoundaryStore::Options fo;
            fo.simd = lvl;
            idx.reflatten(fo);
          } else {
            BoundaryStore::Options so;
            so.simd = lvl;
            idx.reflatten(so);
          }
          std::vector<std::uint8_t> out(pts.size());
          idx.contains_batch(pts.data(), pts.size(), out.data());
          std::size_t bad = 0;
          for (std::size_t i = 0; i < pts.size(); ++i) bad += out[i] != truth[i];
          ASSERT_EQ(bad, 0u) << s2::name(mode) << " res " << res << " " << s2::name(lvl) << (layout == 0 ? " fast" : " compact");
        }
    }
  }
}

// Độ phân giải thô + đa giác dày => hầu hết ô biên có rất nhiều cạnh (K >> 8): kernel SIMD chạy nhiều vòng, đuôi không chia hết.
TEST(SimdIndex, DenseBoundaryCellsExerciseSimdKernel) {
  // Số đỉnh cố định (độ phức tạp hình học là chủ đích của test); chỉ số điểm kiểm thử co giãn theo chế độ quick.
  const Polygon poly = gen::make_star_polygon(12000, 77, 105.8, 21.0, 0.3, 0.45, 2);
  const std::vector<Point> pts = make_points(poly, static_cast<std::size_t>(scaled(12000)), static_cast<std::size_t>(scaled(12000)), 21);
  std::vector<std::uint8_t> truth(pts.size());
  for (std::size_t i = 0; i < pts.size(); ++i) truth[i] = point_in_polygon_exact(poly, pts[i]) ? 1 : 0;

  TriStateOptions opt;
  opt.retain_reference = true;
  opt.layout = StoreLayout::Fast;
  TriStateIndex idx = TriStateIndex::build(poly, 6, opt);
  const auto mem = idx.memory_report();
  const double ext_frac = static_cast<double>(mem.fast.ext_cells) / static_cast<double>(mem.fast.cells);
  const double mean_k = static_cast<double>(mem.fast.real_edges + mem.fast.pseudo_edges) / static_cast<double>(mem.fast.cells);
  std::printf("[dense] res 6: %zu ô biên, trung bình %.1f cạnh/ô, %.1f%% ô dùng SoA/SIMD\n", mem.fast.cells, mean_k, 100.0 * ext_frac);
  ASSERT_GT(mean_k, 20.0);
  ASSERT_GT(ext_frac, 0.9);

  // Bố cục: 0 = Fast không lưới con (danh sách dài: kernel chạy nhiều vòng), 1 = Fast mặc định (ô > 64 cạnh có lưới con), 2 = Compact.
  const char* const names[] = {"fast, không lưới con", "fast mặc định", "compact"};
  for (s2::SimdLevel lvl : all_levels())
    for (int layout = 0; layout < 3; ++layout) {
      if (layout == 2) {
        BoundaryStore::Options so;
        so.simd = lvl;
        idx.reflatten(so);
      } else {
        FastBoundaryStore::Options fo;
        fo.simd = lvl;
        if (layout == 0) fo.subgrid = 0;
        idx.reflatten(fo);
        if (layout == 1) ASSERT_GT(idx.fast_store().memory().sub_cells, 0u) << "mặc định phải chia lưới con các ô > 64 cạnh";
        else ASSERT_EQ(idx.fast_store().memory().sub_cells, 0u);
      }
      std::vector<std::uint8_t> out(pts.size());
      idx.contains_batch(pts.data(), pts.size(), out.data());
      std::size_t bad = 0;
      for (std::size_t i = 0; i < pts.size(); ++i) bad += out[i] != truth[i];
      ASSERT_EQ(bad, 0u) << "mức " << s2::name(lvl) << ", " << names[layout];
    }
}

// Bản có đo tầng (§12.3, tools/cost_breakdown) cho kết quả giống hệt bản thường, có và không có cell id sẵn; bộ đếm khớp nhau; Juhász
// cũng vậy. Chỉ mục dày ở res 6 với cấu hình mặc định (có lưới con) nên mọi tầng A–D đều có việc. Bố cục Compact bị từ chối.
TEST(SimdIndex, ProfiledBatchMatchesPlain) {
  const Polygon poly = gen::make_star_polygon(12000, 77, 105.8, 21.0, 0.3, 0.45, 2);
  const std::vector<Point> pts = make_points(poly, static_cast<std::size_t>(scaled(20000)), static_cast<std::size_t>(scaled(20000)), 41);
  const std::size_t n = pts.size();
  std::vector<double> lon(n), lat(n);
  for (std::size_t i = 0; i < n; ++i) {
    lon[i] = pts[i].x;
    lat[i] = pts[i].y;
  }
  TriStateOptions opt;
  opt.layout = StoreLayout::Fast;
  const TriStateIndex idx = TriStateIndex::build(poly, 6, opt);
  ASSERT_GT(idx.fast_store().memory().sub_cells, 0u);

  std::vector<std::uint8_t> plain(n), prof_out(n, 7), pre_out(n, 7);
  idx.contains_batch(lon.data(), lat.data(), n, plain.data());
  StageProfile prof;
  idx.contains_batch_profiled(lon.data(), lat.data(), n, prof_out.data(), prof);
  ASSERT_EQ(prof_out, plain);
  EXPECT_EQ(prof.points, n);
  EXPECT_GT(prof.boundary, 0u);
  EXPECT_LE(prof.boundary, prof.points);
  EXPECT_GT(prof.ext, 0u);
  EXPECT_LE(prof.ext, prof.boundary);
  EXPECT_GE(prof.ext_slots, prof.ext);  // lát cắt tầng D không bao giờ rỗng (ô con rỗng trả parity ở tầng C)
  for (int st : {StageProfile::kEnc, StageProfile::kProbe, StageProfile::kTable, StageProfile::kHead, StageProfile::kScan})
    EXPECT_GT(prof.acc[st][0], 0u) << "tầng " << st;

  std::vector<CellId> cells(n);
  idx.encoder().encode(lon.data(), lat.data(), n, cells.data());
  StageProfile pre;
  idx.contains_batch_profiled(lon.data(), lat.data(), n, pre_out.data(), pre, cells.data());
  ASSERT_EQ(pre_out, plain);
  EXPECT_EQ(pre.points, n);
  EXPECT_EQ(pre.boundary, prof.boundary);
  EXPECT_EQ(pre.ext, prof.ext);
  EXPECT_EQ(pre.ext_slots, prof.ext_slots);

  const JuhaszBaseline juh(idx, 6);
  std::vector<std::uint8_t> jp(n), jq(n, 7);
  juh.contains_batch(lon.data(), lat.data(), n, jp.data());
  StageProfile pj;
  juh.contains_batch_profiled(lon.data(), lat.data(), n, jq.data(), pj);
  ASSERT_EQ(jq, jp);
  EXPECT_EQ(pj.points, n);
  EXPECT_GT(pj.acc[StageProfile::kEnc][0], 0u);
  EXPECT_GT(pj.acc[StageProfile::kTable][0], 0u);
  EXPECT_EQ(pj.acc[StageProfile::kHead][0], 0u);

  TriStateOptions oc;
  oc.layout = StoreLayout::Compact;
  const TriStateIndex compact = TriStateIndex::build(poly, 6, oc);
  StageProfile pc;
  EXPECT_THROW(compact.contains_batch_profiled(lon.data(), lat.data(), n, prof_out.data(), pc), std::logic_error);
}

// Hướng 2 (§12.4), toàn chỉ mục: mọi tổ hợp đường tầng C (Call / Inline / Lean) × kernel quét (Skip / Hybrid) × Stage 1 × lưới con (tắt /
// G = 4 cho ô > 8 cạnh) × mức SIMD × cách xử lý lô × có / không thống kê đường đi bằng ground truth trên điểm đều + bám biên + đỉnh, đa
// giác dày và thưa; không vi phạm hộp. Công tắc đổi tại chỗ (set_head_path / set_scan_kernel) có hiệu lực ngay; bản có đo tầng cũng đúng.
TEST(SimdIndex, LeanHeadAndHybridScanMatchGroundTruth) {
  for (int dense = 0; dense < 2; ++dense) {
    const Polygon poly = dense ? gen::make_star_polygon(scaled(8000), 77, 105.8, 21.0, 0.3, 0.45, 2)
                               : gen::make_fractal_polygon(static_cast<std::size_t>(scaled(20000)), 21, 105.85, 21.03, 0.05, 0.12, 2, 200);
    const int res = dense ? 7 : 10;
    const std::vector<Point> pts = make_points(poly, static_cast<std::size_t>(scaled(15000)), static_cast<std::size_t>(scaled(25000)), 33);
    const std::size_t n = pts.size();
    std::vector<double> lon(n), lat(n);
    for (std::size_t i = 0; i < n; ++i) {
      lon[i] = pts[i].x;
      lat[i] = pts[i].y;
    }
    std::vector<std::uint8_t> truth(n);
    const AcceleratedPip exact(poly);
    for (std::size_t i = 0; i < n; ++i) truth[i] = exact.contains(pts[i]) ? 1 : 0;
    TriStateOptions opt;
    opt.retain_reference = true;
    opt.layout = StoreLayout::Fast;
    TriStateIndex idx = TriStateIndex::build(poly, res, opt);
    std::size_t configs = 0;
    for (int G : {0, 4})
      for (Stage1Mode stage1 : {Stage1Mode::Off, Stage1Mode::Auto, Stage1Mode::On})
        for (s2::SimdLevel lvl : all_levels()) {
          FastBoundaryStore::Options fo;
          fo.simd = lvl;
          fo.stage1 = stage1;
          fo.subgrid = G;
          fo.subgrid_min_edges = 8;
          idx.reflatten(fo);
          for (HeadPath head : {HeadPath::Call, HeadPath::Inline, HeadPath::Lean})
            for (s2::ScanKernel kern : {s2::ScanKernel::Skip, s2::ScanKernel::Hybrid}) {
              idx.set_head_path(head);
              idx.set_scan_kernel(kern);
              ASSERT_EQ(idx.options().fast.head, head);
              ASSERT_EQ(idx.fast_store().options().head, head);
              ASSERT_EQ(idx.fast_store().options().scan, kern);
              const std::string tag = std::string(dense ? "dày" : "thưa") + " G=" + std::to_string(G) + " stage1=" +
                                      std::to_string(static_cast<int>(stage1)) + " " + s2::name(lvl) + " " + name(head) + "/" +
                                      s2::name(kern);
              for (BatchMode bm : {BatchMode::Simple, BatchMode::Staged})
                for (bool with_paths : {false, true}) {
                  idx.set_batch_mode(bm);
                  std::vector<std::uint8_t> out(n, 7);
                  std::vector<QueryPath> paths(n, QueryPath::Miss);
                  idx.contains_batch(lon.data(), lat.data(), n, out.data(), with_paths ? paths.data() : nullptr);
                  std::size_t bad = 0, viol = 0;
                  for (std::size_t i = 0; i < n; ++i) {
                    bad += out[i] != truth[i];
                    viol += paths[i] == QueryPath::BoxViolation;
                  }
                  ASSERT_EQ(bad, 0u) << tag << (bm == BatchMode::Staged ? " staged" : " simple") << (with_paths ? " paths" : "");
                  ASSERT_EQ(viol, 0u) << tag;
                  ++configs;
                }
              idx.set_batch_mode(BatchMode::Staged);
              StageProfile prof;
              std::vector<std::uint8_t> out(n, 7);
              idx.contains_batch_profiled(lon.data(), lat.data(), n, out.data(), prof);
              ASSERT_EQ(out, truth) << tag << " (có đo tầng)";
              ASSERT_EQ(prof.points, n);
            }
        }
    std::printf("[lean+hybrid] %s: %zu cấu hình × %zu điểm bằng ground truth\n", dense ? "dày" : "thưa", configs, n);
  }
}
