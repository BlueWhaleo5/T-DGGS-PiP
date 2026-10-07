// Báo cáo Pha 4: SIMD. Ba mục:
//   enc    — phân rã chi phí encoder H3 (front end / vòng chữ số vector / hoàn tất ô) và so với Pha 2, libh3.
//   stage2 — kernel Stage 2 (scalar / AVX2 / AVX-512*) theo số cạnh K của ô. (*AVX-512 chỉ chạy được nếu CPU có)
//   e2e    — đầu-cuối trên đa giác thật: Compact (Pha 3) vs Fast (Pha 4), scalar vs SIMD, điểm đều vs điểm bám biên.
//   stage1 — giá trị của mặt nạ Stage 1: tỉ lệ phân định và thông lượng BẬT / TỰ ĐỘNG / TẮT theo số cạnh K của ô.
//   diag   — tách chi phí phần chỉ-mục (bảng khối: dò tuyến tính Pha 3 vs nhóm 16 ô + thẻ Pha 4).  micro — sincos.
//
//   phase4_report enc    [n_points=2000000] [res,res,...] [csv_out]
//   phase4_report stage2 [csv_out]
//   phase4_report e2e    <polygon.txt> <res> [n_points=1000000] [seed=1] [csv_out]
//   phase4_report stage1 <polygon.txt|star:N> <res> [n_points=1000000]
//
// Quy ước đo: lấy lần nhanh nhất của vài lượt; mọi so sánh dùng đường cơ sở đo TRONG CÙNG PHIÊN (xung nhịp CPU laptop
// thay đổi giữa các phiên nên số tuyệt đối không so được giữa phiên này với phiên khác).
#include <h3api.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <string>
#include <vector>

#include "data_generator.hpp"
#include "pip/core/accelerated_pip.hpp"
#include "pip/dggs/h3_encoder.hpp"
#include "pip/dggs/h3_encoder_internal.hpp"
#include "pip/dggs/h3_encoder_kernel.hpp"
#include "pip/dggs/h3_encoder_testing.hpp"
#include "pip/dggs/tri_state_grid.hpp"
#include "pip/index/stage2_kernel.hpp"
#include "linear_block_table.hpp"
#include "polygon_io.hpp"

using namespace pip;
using clk = std::chrono::steady_clock;

namespace {
constexpr double kPi = 3.14159265358979323846;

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

struct CsvRow {
  std::string section, stage, backend, dist;
  int res;
  std::size_t n;
  double seconds;
  std::size_t mismatches;
};
std::vector<CsvRow> g_rows;

void write_csv(const char* path) {
  if (!path) return;
  FILE* fp = std::fopen(path, "w");
  if (!fp) return;
  std::fprintf(fp, "section,stage,backend,dist,res,n,seconds,ns_per_point,mpts_per_s,mismatches\n");
  for (const CsvRow& r : g_rows)
    std::fprintf(fp, "%s,%s,%s,%s,%d,%zu,%.6f,%.3f,%.3f,%zu\n", r.section.c_str(), r.stage.c_str(), r.backend.c_str(),
                 r.dist.c_str(), r.res, r.n, r.seconds, r.seconds / static_cast<double>(r.n) * 1e9,
                 static_cast<double>(r.n) / r.seconds / 1e6, r.mismatches);
  std::fclose(fp);
  std::printf("CSV: %s\n", path);
}

void fill_sphere(std::vector<double>& lon, std::vector<double>& lat, std::size_t n, std::uint64_t seed) {
  std::mt19937_64 rng(seed);
  std::uniform_real_distribution<double> u(0.0, 1.0);
  lon.resize(n);
  lat.resize(n);
  for (std::size_t i = 0; i < n; ++i) {
    lat[i] = std::asin(2.0 * u(rng) - 1.0) * (180.0 / kPi);
    lon[i] = (2.0 * u(rng) - 1.0) * 180.0;
  }
}
void fill_region(std::vector<double>& lon, std::vector<double>& lat, std::size_t n, std::uint64_t seed) {
  std::mt19937_64 rng(seed);  // hộp quanh Việt Nam
  std::uniform_real_distribution<double> ux(102.0, 110.0), uy(8.0, 23.0);
  lon.resize(n);
  lat.resize(n);
  for (std::size_t i = 0; i < n; ++i) {
    lon[i] = ux(rng);
    lat[i] = uy(rng);
  }
}

std::vector<int> parse_list(const char* s) {
  std::vector<int> v;
  for (const char* p = s; *p;) {
    v.push_back(std::atoi(p));
    while (*p && *p != ',') ++p;
    if (*p == ',') ++p;
  }
  return v;
}

const char* backend_name(EncoderBackend b) {
  switch (b) {
    case EncoderBackend::Scalar: return "scalar";
    case EncoderBackend::ScalarFma: return "scalar_fma";
    case EncoderBackend::Avx2: return "avx2";
    case EncoderBackend::Avx512: return "avx512";
    default: return "auto";
  }
}

// ======================================================================== mục enc
int run_enc(int argc, char** argv) {
  const std::size_t n = argc > 2 ? static_cast<std::size_t>(std::atoll(argv[2])) : 2000000;
  const std::vector<int> ress = argc > 3 ? parse_list(argv[3]) : std::vector<int>{3, 6, 9, 12, 15};
  const char* csv = argc > 4 ? argv[4] : nullptr;
  const int reps = 5;
  const std::size_t np = (n + 15) / 16 * 16;
  std::vector<EncoderBackend> backends{EncoderBackend::Scalar};
  if (H3VecEncoder::scalar_fma_available()) backends.push_back(EncoderBackend::ScalarFma);
  if (H3VecEncoder::avx2_available()) backends.push_back(EncoderBackend::Avx2);
  if (H3VecEncoder::avx512_available()) backends.push_back(EncoderBackend::Avx512);

  std::printf("== Phân rã chi phí encoder (ns/điểm; n = %zu; tốt nhất của %d lượt) ==\n", n, reps);
  std::printf("Backend khả dụng:");
  for (EncoderBackend b : backends) std::printf(" %s", backend_name(b));
  std::printf("\n\n");

  std::size_t total_mismatch = 0;
  for (const char* dist : {"sphere", "region"}) {
    std::vector<double> lon, lat;
    if (std::strcmp(dist, "sphere") == 0) fill_sphere(lon, lat, n, 11);
    else fill_region(lon, lat, n, 12);
    std::printf("-- phân phối điểm: %s --\n", dist);
    std::printf("%-3s | %-44s | %9s %9s | %s\n", "res", "giai đoạn", "ns/điểm", "Mpts/s", "ghi chú");
    for (int res : ress) {
      std::vector<CellId> ref(n), mine(n);
      std::vector<LatLng> ll(n);
      for (std::size_t i = 0; i < n; ++i) ll[i] = {lat[i] * enc::kDeg2Rad, lon[i] * enc::kDeg2Rad};
      auto line = [&](const char* name, double sec, const char* note) {
        std::printf("%-3d | %-44s | %9.1f %9.2f | %s\n", res, name, sec / static_cast<double>(n) * 1e9,
                    static_cast<double>(n) / sec / 1e6, note);
      };
      auto record = [&](const char* stage, const char* be, double sec, std::size_t mism) {
        g_rows.push_back({"enc", stage, be, dist, res, n, sec, mism});
      };

      const double t_lib = best_seconds(reps, [&] {
        for (std::size_t i = 0; i < n; ++i) {
          H3Index h = 0;
          latLngToCell(&ll[i], res, &h);
          ref[i] = h;
        }
      });
      line("libh3 latLngToCell (toàn bộ)", t_lib, "");
      record("libh3_total", "libh3", t_lib, 0);

      for (EncoderBackend be : backends) {
        const char* bn = backend_name(be);
        H3VecEncoder ev(res, be, DigitAssembly::Vector);
        // front end riêng
        std::vector<std::int32_t> face(np), I(np, 0), J(np, 0), a0(np), b0(np);
        std::vector<std::uint8_t> fl(np);
        std::vector<std::uint32_t> dlo(np), dhi(np);
        const double t_front = best_seconds(reps, [&] { ev.front_end(lon.data(), lat.data(), n, face.data(), I.data(), J.data(), fl.data()); });
        // vòng chữ số riêng (np là bội của 16)
        const double t_dig = best_seconds(reps, [&] { enc::digits_backend(be, res, I.data(), J.data(), np, dlo.data(), dhi.data(), a0.data(), b0.data()); });
        // hoàn tất ô riêng
        std::uint64_t acc = 0;
        const double t_fin = best_seconds(reps, [&] {
          std::uint64_t x = 0;
          const enc::FinishCtx fin(res);
          for (std::size_t i = 0; i < n; ++i) x ^= enc::finish_cell(fin, face[i], a0[i], b0[i], dlo[i], dhi[i]);
          acc ^= x;
          asm volatile("" : : "r"(acc) : "memory");
        });
        char nm[96];
        std::snprintf(nm, sizeof nm, "[%s] front end (lượng giác+chiếu+làm tròn)", bn);
        line(nm, t_front, "");
        std::snprintf(nm, sizeof nm, "[%s] vòng chữ số vector", bn);
        line(nm, t_dig, "");
        std::snprintf(nm, sizeof nm, "[%s] hoàn tất ô (ô gốc + xoay)", bn);
        line(nm, t_fin, "");
        record("front_end", bn, t_front, 0);
        record("digits_kernel", bn, t_dig, 0);
        record("finish_cell", bn, t_fin, 0);

        // toàn bộ: ba cách ghép chữ số
        struct V { DigitAssembly da; const char* label; const char* tag; };
        const V variants[] = {{DigitAssembly::Libh3, "chữ số libh3", "total_libh3_digits"},
                              {DigitAssembly::Fast, "chữ số nhanh vô hướng (Pha 2)", "total_fast_digits"},
                              {DigitAssembly::Vector, "chữ số VECTOR (Pha 4)", "total_vector_digits"}};
        double t_fast = 0;
        for (const V& v : variants) {
          if (v.da == DigitAssembly::Libh3 && be != EncoderBackend::Avx2) continue;  // chỉ cần một dòng tham chiếu
          H3VecEncoder e(res, be, v.da);
          EncodeStats st;
          const double t = best_seconds(reps, [&] { st = EncodeStats{}; e.encode(lon.data(), lat.data(), n, mine.data(), &st); });
          std::size_t mism = 0;
          for (std::size_t i = 0; i < n; ++i) mism += mine[i] != ref[i];
          total_mismatch += mism;
          if (v.da == DigitAssembly::Fast) t_fast = t;
          char note[160];
          if (v.da == DigitAssembly::Vector && t_fast > 0)
            std::snprintf(note, sizeof note, "so libh3 %.1fx | so Pha 2 (chữ số nhanh) %.2fx | fallback %.1e | lệch libh3 %zu", t_lib / t,
                          t_fast / t, st.fallback_rate(), mism);
          else
            std::snprintf(note, sizeof note, "so libh3 %.1fx | fallback %.1e | lệch libh3 %zu", t_lib / t, st.fallback_rate(), mism);
          std::snprintf(nm, sizeof nm, "[%s] encode toàn bộ, %s", bn, v.label);
          line(nm, t, note);
          record(v.tag, bn, t, mism);
        }
      }
      std::printf("\n");
    }
  }
  std::printf("TỔNG số điểm lệch libh3 trên mọi cấu hình: %zu\n", total_mismatch);
  write_csv(csv);
  return total_mismatch == 0 ? 0 : 1;
}

// ======================================================================== mục stage2
// Một "ô" giả: K cạnh trong hộp [0,1]². Hai họ:
//   chain  — chuỗi cạnh nối tiếp theo x (như biên đa giác thật xuyên qua ô): mỗi điểm chỉ nằm trong khoảng x của 1–2 cạnh;
//   bundle — mọi cạnh phủ gần hết hộp theo x (xấu nhất cho kernel: lane nào cũng phải tính định hướng).
struct FakeCells {
  int K = 0;
  std::size_t n_cells = 0;
  std::vector<double> x0, y0, x1, y1;  // n_cells * K, cộng đệm cuối
};

FakeCells make_fake_cells(int K, std::size_t n_cells, bool bundle, std::uint64_t seed) {
  std::mt19937_64 rng(seed);
  std::uniform_real_distribution<double> u(0.0, 1.0);
  FakeCells f;
  f.K = K;
  f.n_cells = n_cells;
  const std::size_t total = n_cells * static_cast<std::size_t>(K) + s2::kSimdSlack;
  f.x0.assign(total, 0.0);
  f.y0.assign(total, 0.0);
  f.x1.assign(total, 0.0);
  f.y1.assign(total, 0.0);
  for (std::size_t c = 0; c < n_cells; ++c) {
    double y = 0.3 + 0.4 * u(rng);
    for (int i = 0; i < K; ++i) {
      const std::size_t j = c * static_cast<std::size_t>(K) + static_cast<std::size_t>(i);
      if (bundle) {
        f.x0[j] = 0.1 * u(rng);
        f.x1[j] = 0.9 + 0.1 * u(rng);
        f.y0[j] = u(rng);
        f.y1[j] = u(rng);
      } else {
        f.x0[j] = static_cast<double>(i) / K;
        f.x1[j] = static_cast<double>(i + 1) / K;
        f.y0[j] = y;
        y = std::clamp(y + (u(rng) - 0.5) * 0.3, 0.05, 0.95);
        f.y1[j] = y;
      }
    }
  }
  return f;
}

int run_stage2(int argc, char** argv) {
  const char* csv = argc > 2 ? argv[2] : nullptr;
  struct Impl {
    std::string name;
    s2::ScanFn fn;
  };
  std::vector<Impl> impls{{"Pha3-exact", &s2::scan_scalar}, {"scalar", &s2::scan_filtered}};
  if (s2::avx2_supported()) impls.push_back({"avx2", s2::scan_fn(s2::SimdLevel::Avx2)});
  if (s2::avx512_supported()) impls.push_back({"avx512", s2::scan_fn(s2::SimdLevel::Avx512)});
  const int Ks[] = {1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 128, 256, 512, 1024};
  constexpr std::size_t kQueries = 400000;
  std::printf("== Kernel Stage 2 theo số cạnh K của ô (ns/truy vấn; %zu truy vấn; tốt nhất của 5 lượt) ==\n", kQueries);
  std::printf("Pha3-exact = orient2d chính xác cho mọi cạnh x-active (Pha 3); scalar = bộ lọc nội tuyến + exact khi không chắc;\n"
              "avx2/avx512 = bộ lọc SIMD + exact theo lane. Mọi bản cho kết quả giống hệt.\n\n");
  std::printf("%-6s %-7s", "K", "họ");
  for (const Impl& m : impls) std::printf(" | %10s", m.name.c_str());
  std::printf(" | %9s", "scalar/Pha3");
  for (std::size_t i = 2; i < impls.size(); ++i) std::printf(" | %5s/scal", impls[i].name.c_str());
  std::printf("\n");

  std::size_t total_mismatch = 0;
  for (int K : Ks)
    for (bool bundle : {false, true}) {
      const std::size_t n_cells = std::clamp<std::size_t>(262144 / static_cast<std::size_t>(K), 16, 512);
      const FakeCells f = make_fake_cells(K, n_cells, bundle, 100 + static_cast<std::uint64_t>(K));
      std::mt19937_64 rng(7);
      std::uniform_real_distribution<double> u(0.0, 1.0);
      std::vector<double> qx(kQueries), qy(kQueries);
      std::vector<std::uint32_t> qc(kQueries);
      for (std::size_t i = 0; i < kQueries; ++i) {
        qx[i] = u(rng);
        qy[i] = u(rng);
        qc[i] = static_cast<std::uint32_t>(rng() % n_cells);
      }
      std::vector<double> secs;
      std::vector<std::uint64_t> sums;
      for (const Impl& m : impls) {
        std::uint64_t sum = 0;
        const double t = best_seconds(5, [&] {
          std::uint64_t acc = 0;
          for (std::size_t i = 0; i < kQueries; ++i) {
            const std::size_t o = static_cast<std::size_t>(qc[i]) * static_cast<std::size_t>(K);
            acc += m.fn(f.x0.data() + o, f.y0.data() + o, f.x1.data() + o, f.y1.data() + o, static_cast<std::size_t>(K), qx[i], qy[i],
                        false)
                       ? 1U
                       : 0U;
          }
          sum = acc;
          asm volatile("" : : "r"(acc) : "memory");
        });
        secs.push_back(t);
        sums.push_back(sum);
        g_rows.push_back({"stage2", std::string(bundle ? "bundle" : "chain") + "_K" + std::to_string(K), m.name, bundle ? "bundle" : "chain",
                          K, kQueries, t, 0});
      }
      std::size_t mism = 0;
      for (std::size_t i = 1; i < sums.size(); ++i) mism += sums[i] != sums[0];
      total_mismatch += mism;
      std::printf("%-6d %-7s", K, bundle ? "bundle" : "chain");
      for (double t : secs) std::printf(" | %10.1f", t / static_cast<double>(kQueries) * 1e9);
      std::printf(" | %8.2fx ", secs[0] / secs[1]);
      for (std::size_t i = 2; i < secs.size(); ++i) std::printf(" | %8.2fx", secs[1] / secs[i]);
      if (mism) std::printf("   <-- LỆCH KẾT QUẢ");
      std::printf("\n");
    }
  std::printf("\nSố truy vấn lệch giữa các cài đặt: %zu\n", total_mismatch);
  write_csv(csv);
  return total_mismatch == 0 ? 0 : 1;
}

// ======================================================================== mục e2e
struct Config {
  const char* name;
  StoreLayout layout;
  BatchMode batch;
  DigitAssembly digits;
  s2::SimdLevel simd;
  Stage1Mode stage1;
  EncoderBackend backend = EncoderBackend::Auto;
};

struct Workload {
  const char* name;
  std::vector<double> lon, lat;
  std::vector<CellId> cells;
};

int run_e2e(int argc, char** argv) {
  if (argc < 4) {
    std::fprintf(stderr, "usage: phase4_report e2e <polygon.txt> <res> [n_points=1000000] [seed=1] [csv_out]\n");
    return 2;
  }
  // "star:N" = đa giác sao tổng hợp N đỉnh có 2 lỗ (chế độ K lớn: nhiều trăm cạnh/ô ở độ phân giải thô); ngược lại là tệp polygon.txt
  const bool synth = std::strncmp(argv[2], "star:", 5) == 0;
  const Polygon poly = synth ? gen::make_star_polygon(static_cast<std::size_t>(std::atoll(argv[2] + 5)), 42, 105.8, 21.0, 0.3, 0.45, 2)
                             : load_polygon_txt(argv[2]);
  const int res = std::atoi(argv[3]);
  const std::size_t n = argc > 4 ? static_cast<std::size_t>(std::atoll(argv[4])) : 1000000;
  const std::uint64_t seed = argc > 5 ? static_cast<std::uint64_t>(std::atoll(argv[5])) : 1;
  const char* csv = argc > 6 ? argv[6] : nullptr;
  const std::string name = std::string(argv[2]).substr(std::string(argv[2]).find_last_of("/\\") + 1);
  const int reps = 3;

  std::printf("== %s | res=%d | đỉnh=%zu | %zu điểm/khối lượng | SIMD khả dụng: avx2=%d avx512=%d ==\n", name.c_str(), res,
              poly.num_vertices(), n, s2::avx2_supported() ? 1 : 0, s2::avx512_supported() ? 1 : 0);
  TriStateOptions topt;
  topt.retain_reference = true;
  topt.batch = BatchMode::Simple;
  topt.encoder_digits = DigitAssembly::Fast;
  TriStateIndex idx = TriStateIndex::build(poly, res, topt);
  {
    const BuildStats& st = idx.stats();
    std::printf("Build %.2fs | Cin=%zu Cbound=%zu Fallback=%zu\n", st.build_seconds, st.n_interior, st.n_boundary, st.n_fallback);
  }

  // khối lượng: điểm đều trong MBR; điểm bám biên (88–93% qua Stage 2)
  std::vector<Workload> works(2);
  works[0].name = "đều";
  works[1].name = "bám biên";
  {
    const auto uni = gen::make_uniform_points(poly.bbox(), n, seed);
    auto hard = gen::make_boundary_points(poly, std::max<std::size_t>(n / 2, 1), seed + 1);
    hard.erase(std::remove_if(hard.begin(), hard.end(), [](const Point& p) { return std::fabs(p.x) > 180.0 || std::fabs(p.y) > 90.0; }),
               hard.end());
    auto fill = [](Workload& w, const std::vector<Point>& v) {
      w.lon.resize(v.size());
      w.lat.resize(v.size());
      for (std::size_t i = 0; i < v.size(); ++i) {
        w.lon[i] = v[i].x;
        w.lat[i] = v[i].y;
      }
      w.cells.resize(v.size());
    };
    fill(works[0], uni);
    fill(works[1], hard);
  }
  const H3VecEncoder cell_enc(res);
  for (Workload& w : works) cell_enc.encode(w.lon.data(), w.lat.data(), w.lon.size(), w.cells.data());

  // ground truth (mẫu): mọi cấu hình phải bằng nhau và bằng PiP chính xác
  AcceleratedPip exact(poly);
  std::vector<std::vector<std::uint8_t>> truth(works.size());
  for (std::size_t wi = 0; wi < works.size(); ++wi) {
    const std::size_t m = works[wi].lon.size();
    truth[wi].resize(m);
    for (std::size_t i = 0; i < m; ++i) truth[wi][i] = exact.contains({works[wi].lon[i], works[wi].lat[i]}) ? 1 : 0;
  }

  using L = StoreLayout;
  using B = BatchMode;
  using D = DigitAssembly;
  using S = s2::SimdLevel;
  using M = Stage1Mode;
  using E = EncoderBackend;
  const E enc_simd = H3VecEncoder::avx512_available() ? E::Avx512 : (H3VecEncoder::avx2_available() ? E::Avx2 : E::Scalar);
  std::vector<Config> cfgs = {
      {"Pha 3 (Compact, đơn giản, chữ số vô hướng, Stage 2 vô hướng)", L::Compact, B::Simple, D::Fast, S::Scalar, M::On, enc_simd},
      {"+ chữ số vector hóa (encoder Pha 4)", L::Compact, B::Simple, D::Vector, S::Scalar, M::On, enc_simd},
      {"+ pipeline nhiều tầng không rẽ nhánh", L::Compact, B::Staged, D::Vector, S::Scalar, M::On, enc_simd},
      {"+ kho Fast, Stage 1 luôn bật, Stage 2 vô hướng", L::Fast, B::Staged, D::Vector, S::Scalar, M::On, enc_simd},
      {"  Fast, Stage 1 tự động (chỉ ô nhiều cạnh), Stage 2 vô hướng", L::Fast, B::Staged, D::Vector, S::Scalar, M::Auto, enc_simd},
  };
  if (s2::avx2_supported())
    cfgs.push_back({"  Fast, Stage 1 tự động, Stage 2 SIMD AVX2", L::Fast, B::Staged, D::Vector, S::Avx2, M::Auto, enc_simd});
  if (s2::avx512_supported())
    cfgs.push_back({"  Fast, Stage 1 tự động, Stage 2 SIMD AVX-512", L::Fast, B::Staged, D::Vector, S::Avx512, M::Auto, enc_simd});
  cfgs.push_back({"  Fast, tắt hẳn Stage 1 (ablation)", L::Fast, B::Staged, D::Vector, S::Auto, M::Off, enc_simd});
  cfgs.push_back({"Compact, SIMD tự chọn, pipeline (bộ nhớ nhỏ nhất)", L::Compact, B::Staged, D::Vector, S::Auto, M::On, enc_simd});
  // scalar -> SIMD đầu-cuối: cùng bố cục Fast + pipeline, chỉ đổi backend của encoder và Stage 2
  cfgs.push_back({"TOÀN BỘ SCALAR (encoder scalar, fma qua libm + Fast + Stage 2 vô hướng)", L::Fast, B::Staged, D::Vector, S::Scalar, M::Auto, E::Scalar});
  if (H3VecEncoder::scalar_fma_available())
    cfgs.push_back({"TOÀN BỘ SCALAR+FMA (encoder scalar FMA phần cứng + Fast + Stage 2 vô hướng)", L::Fast, B::Staged, D::Vector, S::Scalar, M::Auto, E::ScalarFma});
  cfgs.push_back({"TOÀN BỘ SIMD (encoder SIMD + Fast + Stage 2 SIMD)", L::Fast, B::Staged, D::Vector, S::Auto, M::Auto, enc_simd});

  std::printf("\n%-62s | %s\n", "cấu hình", "Mpts/s: [đều: đầu-cuối, chỉ-mục] [bám biên: đầu-cuối, chỉ-mục]  | bộ nhớ chỉ mục MB");
  std::size_t total_mismatch = 0;
  for (const Config& c : cfgs) {
    if (c.layout == StoreLayout::Fast) {
      FastBoundaryStore::Options fo;
      fo.subgrid = 0;  // engine Pha 4 (chưa có lưới con §12.2, hướng 2 §12.4): giữ để tái lập số đo §8
      fo.head = HeadPath::Call;
      fo.scan = s2::ScanKernel::Skip;
      fo.simd = c.simd;
      fo.stage1 = c.stage1;
      idx.reflatten(fo);
    } else {
      BoundaryStore::Options so;
      so.simd = c.simd;
      so.stage1 = c.stage1 != Stage1Mode::Off;
      idx.reflatten(so);
    }
    idx.set_batch_mode(c.batch);
    idx.set_encoder(c.backend, c.digits);
    double rate[2][2] = {{0, 0}, {0, 0}};
    std::size_t mism = 0;
    for (std::size_t wi = 0; wi < works.size(); ++wi) {
      const Workload& w = works[wi];
      const std::size_t m = w.lon.size();
      std::vector<std::uint8_t> out(m);
      const double t_e2e = best_seconds(reps, [&] { idx.contains_batch(w.lon.data(), w.lat.data(), m, out.data()); });
      for (std::size_t i = 0; i < m; ++i) mism += out[i] != truth[wi][i];
      const double t_idx = best_seconds(reps, [&] { idx.contains_batch_cells(w.lon.data(), w.lat.data(), w.cells.data(), m, out.data()); });
      for (std::size_t i = 0; i < m; ++i) mism += out[i] != truth[wi][i];
      rate[wi][0] = static_cast<double>(m) / t_e2e / 1e6;
      rate[wi][1] = static_cast<double>(m) / t_idx / 1e6;
      g_rows.push_back({"e2e", std::string(c.name) + " | e2e", s2::name(s2::resolve(c.simd)), w.name, res, m, t_e2e, mism});
      g_rows.push_back({"e2e", std::string(c.name) + " | index", s2::name(s2::resolve(c.simd)), w.name, res, m, t_idx, mism});
    }
    total_mismatch += mism;
    const TriStateMemory mem = idx.memory_report();
    std::printf("%-62s | [%6.2f %6.2f] [%6.2f %6.2f] | %7.2f%s\n", c.name, rate[0][0], rate[0][1], rate[1][0], rate[1][1],
                static_cast<double>(mem.total()) / 1e6, mism ? "  <-- LỆCH ground truth" : "");
  }

  // thống kê đường đi (cấu hình Fast, Stage 1 bật)
  {
    FastBoundaryStore::Options fo;
    fo.subgrid = 0;  // engine Pha 4 (chưa có lưới con §12.2, hướng 2 §12.4): giữ để tái lập số đo §8
    fo.head = HeadPath::Call;
    fo.scan = s2::ScanKernel::Skip;
    idx.reflatten(fo);
    idx.set_batch_mode(BatchMode::Staged);
    std::printf("\nĐường đi của truy vấn (bố cục Fast):\n");
    for (const Workload& w : works) {
      std::vector<QueryPath> paths(w.lon.size());
      std::vector<std::uint8_t> out(w.lon.size());
      idx.contains_batch_cells(w.lon.data(), w.lat.data(), w.cells.data(), w.lon.size(), out.data(), paths.data());
      std::size_t cnt[8] = {0};
      for (QueryPath p : paths) ++cnt[static_cast<int>(p)];
      const double tot = static_cast<double>(paths.size());
      std::printf("  %-9s: Cout %.1f%% | Cin %.1f%% | Stage1-in %.2f%% | Stage1-out %.2f%% | Stage2 %.2f%% | fallback %.3f%% | box-violation %zu\n",
                  w.name, 100.0 * cnt[static_cast<int>(QueryPath::Miss)] / tot, 100.0 * cnt[static_cast<int>(QueryPath::Interior)] / tot,
                  100.0 * cnt[static_cast<int>(QueryPath::Stage1In)] / tot, 100.0 * cnt[static_cast<int>(QueryPath::Stage1Out)] / tot,
                  100.0 * cnt[static_cast<int>(QueryPath::Stage2)] / tot, 100.0 * cnt[static_cast<int>(QueryPath::Fallback)] / tot,
                  cnt[static_cast<int>(QueryPath::BoxViolation)]);
    }
    const TriStateMemory mem = idx.memory_report();
    std::printf("Kho Fast: %zu ô biên, %zu nhúng (%.1f%%), %zu dùng SoA; %zu cạnh thật + %zu cạnh giả; bản ghi %.2f MB, SoA %.2f MB\n",
                mem.fast.cells, mem.fast.inline_cells, 100.0 * static_cast<double>(mem.fast.inline_cells) / static_cast<double>(std::max<std::size_t>(mem.fast.cells, 1)),
                mem.fast.ext_cells, mem.fast.real_edges, mem.fast.pseudo_edges, mem.fast.recs / 1e6, mem.fast.edges / 1e6);
  }
  std::printf("\nTổng số kết quả lệch ground truth trên mọi cấu hình: %zu\n", total_mismatch);
  write_csv(csv);
  return total_mismatch == 0 ? 0 : 1;
}

// ======================================================================== mục diag
// Tách chi phí của phần chỉ-mục cho điểm đều: tra bảng khối thuần, có/không prefetch, so với pipeline.
int run_diag(int argc, char** argv) {
  if (argc < 4) {
    std::fprintf(stderr, "usage: phase4_report diag <polygon.txt> <res> [n_points=1000000] [csv_out]\n");
    return 2;
  }
  const Polygon poly = load_polygon_txt(argv[2]);
  const int res = std::atoi(argv[3]);
  const std::size_t n = argc > 4 ? static_cast<std::size_t>(std::atoll(argv[4])) : 1000000;
  TriStateOptions topt;
  topt.layout = StoreLayout::Fast;
  topt.fast.subgrid = 0;  // engine Pha 4 (chưa có lưới con §12.2, hướng 2 §12.4)
  topt.fast.head = HeadPath::Call;
  topt.fast.scan = s2::ScanKernel::Skip;
  TriStateIndex idx = TriStateIndex::build(poly, res, topt);
  const auto uni = gen::make_uniform_points(poly.bbox(), n, 1);
  std::vector<double> lon(n), lat(n);
  std::vector<CellId> cells(n);
  for (std::size_t i = 0; i < n; ++i) {
    lon[i] = uni[i].x;
    lat[i] = uni[i].y;
  }
  H3VecEncoder(res).encode(lon.data(), lat.data(), n, cells.data());
  std::vector<std::uint8_t> out(n);
  auto ns = [&](double t) { return t / static_cast<double>(n) * 1e9; };
  std::printf("== diag %s res=%d | %zu điểm đều | khối=%zu ==\n", argv[2], res, n, idx.stats().n_blocks);

  std::size_t acc = 0;
  const double t_nopf = best_seconds(5, [&] {
    std::size_t a = 0;
    for (std::size_t i = 0; i < n; ++i) a += static_cast<std::size_t>(idx.state_of(cells[i]));
    acc += a;
    asm volatile("" : : "r"(acc) : "memory");
  });
  const double t_pf = best_seconds(5, [&] {
    std::size_t a = 0;
    constexpr std::size_t kAhead = 16;
    for (std::size_t i = 0; i < n; ++i) {
      if (i + kAhead < n) idx.prefetch_cell(cells[i + kAhead]);
      a += static_cast<std::size_t>(idx.state_of(cells[i]));
    }
    acc += a;
    asm volatile("" : : "r"(acc) : "memory");
  });
  // tách theo kết quả tra bảng: khóa có trong bảng (Cin/ô biên) và khóa vắng (Cout)
  {
    std::vector<CellId> present, absent;
    for (CellId c : cells) (idx.state_of(c) == CellState::Out ? absent : present).push_back(c);
    auto time_set = [&](const std::vector<CellId>& v) {
      if (v.empty()) return 0.0;
      const double t = best_seconds(5, [&] {
        std::size_t a = 0;
        for (CellId c : v) a += static_cast<std::size_t>(idx.state_of(c));
        acc += a;
        asm volatile("" : : "r"(acc) : "memory");
      });
      return t / static_cast<double>(v.size()) * 1e9;
    };
    std::printf("state_of chỉ ô CÓ trong bảng (%zu)    : %7.1f ns/lần\n", present.size(), time_set(present));
    std::printf("state_of chỉ ô VẮNG trong bảng (%zu)  : %7.1f ns/lần\n", absent.size(), time_set(absent));
  }
  // ---- A/B bảng khối: dò tuyến tính (Pha 3) vs nhóm 16 ô + thẻ 16 bit (Pha 4), cùng khóa, cùng điểm truy vấn ----
  {
    LinearBlockTable lin;
    idx.for_each_block([&](const CellBlockTable::Entry& e) { lin.get_or_insert(e.key) = e; });
    lin.compact(0.55);
    CellBlockTable tag;
    idx.for_each_block([&](const CellBlockTable::Entry& e) { tag.get_or_insert(e.key) = e; });
    tag.compact(0.7);
    std::vector<CellId> keys(n);
    for (std::size_t i = 0; i < n; ++i) keys[i] = idx.block_key(cells[i]);
    std::vector<CellId> kp, ka;
    for (CellId k : keys) (lin.find(k) ? kp : ka).push_back(k);
    auto run_lin = [&](const std::vector<CellId>& v, bool pf) {
      if (v.empty()) return 0.0;
      return best_seconds(5, [&] {
        std::size_t a = 0;
        for (std::size_t i = 0; i < v.size(); ++i) {
          if (pf && i + 16 < v.size()) lin.prefetch(v[i + 16]);
          const auto* e = lin.find(v[i]);
          a += e ? static_cast<std::size_t>(e->in_mask & 1U) + 1 : 0;
        }
        acc += a;
        asm volatile("" : : "r"(acc) : "memory");
      }) / static_cast<double>(v.size()) * 1e9;
    };
    auto run_tag = [&](const std::vector<CellId>& v, bool pf) {
      if (v.empty()) return 0.0;
      return best_seconds(5, [&] {
        std::size_t a = 0;
        for (std::size_t i = 0; i < v.size(); ++i) {
          if (pf && i + 16 < v.size()) tag.prefetch(v[i + 16]);
          const auto* e = tag.find(v[i]);
          a += e ? static_cast<std::size_t>(e->in_mask & 1U) + 1 : 0;
        }
        acc += a;
        asm volatile("" : : "r"(acc) : "memory");
      }) / static_cast<double>(v.size()) * 1e9;
    };
    std::size_t mism = 0;
    for (CellId k : keys) mism += (lin.find(k) == nullptr) != (tag.find(k) == nullptr);
    std::printf("\nA/B bảng khối (%zu khối; khóa có mặt %zu / vắng %zu): lệch kết quả tra %zu\n", lin.size(), kp.size(), ka.size(), mism);
    std::printf("  dò tuyến tính (Pha 3), %.2f MB : có mặt %6.1f | vắng %6.1f | tất cả %6.1f ns/lần (không prefetch) ; tất cả %6.1f (prefetch 16)\n",
                static_cast<double>(lin.bytes()) / 1e6, run_lin(kp, false), run_lin(ka, false), run_lin(keys, false), run_lin(keys, true));
    std::printf("  nhóm 16 + thẻ 16 bit (Pha 4), %.2f MB : có mặt %6.1f | vắng %6.1f | tất cả %6.1f ns/lần (không prefetch) ; tất cả %6.1f (prefetch 16)\n",
                static_cast<double>(tag.bytes()) / 1e6, run_tag(kp, false), run_tag(ka, false), run_tag(keys, false), run_tag(keys, true));
    g_rows.push_back({"diag", "block_table_linear_all", "scalar", "uniform", res, n, run_lin(keys, false) * static_cast<double>(n) * 1e-9, mism});
    g_rows.push_back({"diag", "block_table_tagged_all", "sse2", "uniform", res, n, run_tag(keys, false) * static_cast<double>(n) * 1e-9, mism});
  }
  idx.set_batch_mode(BatchMode::Simple);
  const double t_simple = best_seconds(5, [&] { idx.contains_batch_cells(lon.data(), lat.data(), cells.data(), n, out.data()); });
  idx.set_batch_mode(BatchMode::Staged);
  const double t_staged = best_seconds(5, [&] { idx.contains_batch_cells(lon.data(), lat.data(), cells.data(), n, out.data()); });
  std::printf("state_of từng điểm, không prefetch   : %7.1f ns/điểm\n", ns(t_nopf));
  std::printf("state_of từng điểm, prefetch trước 16: %7.1f ns/điểm\n", ns(t_pf));
  std::printf("contains_batch_cells Simple          : %7.1f ns/điểm\n", ns(t_simple));
  std::printf("contains_batch_cells Staged          : %7.1f ns/điểm\n", ns(t_staged));
  write_csv(argc > 5 ? argv[5] : nullptr);
  return 0;
}

// ======================================================================== mục micro
// Đo riêng sincos (2 lần/điểm trong front end) giữa các backend: tìm nơi đường scalar tốn thời gian.
int run_micro() {
  const std::size_t n = 4000000;
  std::mt19937_64 rng(5);
  std::uniform_real_distribution<double> u(-3.14, 3.14);
  std::vector<double> x(n), s(n), c(n);
  for (double& v : x) v = u(rng);
  auto ns = [&](double t) { return t / static_cast<double>(n) * 1e9; };
  std::printf("== sincos (ns/giá trị; %zu giá trị) ==\n", n);
  std::printf("scalar     : %7.1f\n", ns(best_seconds(5, [&] { enc::sincos_scalar(x.data(), s.data(), c.data(), n); })));
  if (enc::sincos_scalar_fma(x.data(), s.data(), c.data(), 4))
    std::printf("scalar_fma : %7.1f\n", ns(best_seconds(5, [&] { enc::sincos_scalar_fma(x.data(), s.data(), c.data(), n); })));
  if (enc::sincos_avx2(x.data(), s.data(), c.data(), 4))
    std::printf("avx2 (4)   : %7.1f\n", ns(best_seconds(5, [&] { enc::sincos_avx2(x.data(), s.data(), c.data(), n); })));
  return 0;
}

// ======================================================================== mục stage1
// Giá trị của Stage 1 (mặt nạ 8x8 trong hộp của ô). Trên CÙNG một chỉ mục (reflatten, không dựng lại) đo:
//   (1) tỉ lệ điểm trong ô biên được Stage 1 phân định (bật cho MỌI ô, đúng như bài báo; bài báo nêu 88–92%);
//   (2) thông lượng phần chỉ-mục với Stage 1 BẬT / TỰ ĐỘNG / TẮT.
// Nhóm điểm: "đều" (đều trong MBR, hầu hết rơi ngoài ô biên), "bám biên" (sát đường biên: đối kháng với mặt nạ), và
// "đều trong ô biên" (điểm phân bố đều trong lòng các ô biên — đúng đối tượng mà con số 88–92% của bài báo mô tả), chia theo
// số cạnh K của ô để tìm ngưỡng K mà từ đó Stage 1 có lợi.
int run_stage1(int argc, char** argv) {
  if (argc < 4) {
    std::fprintf(stderr, "usage: phase4_report stage1 <polygon.txt|star:N> <res> [n_points=1000000]\n");
    return 2;
  }
  const bool synth = std::strncmp(argv[2], "star:", 5) == 0;
  const Polygon poly = synth ? gen::make_star_polygon(static_cast<std::size_t>(std::atoll(argv[2] + 5)), 42, 105.8, 21.0, 0.3, 0.45, 2)
                             : load_polygon_txt(argv[2]);
  const int res = std::atoi(argv[3]);
  const std::size_t n = argc > 4 ? static_cast<std::size_t>(std::atoll(argv[4])) : 1000000;
  TriStateOptions topt;
  topt.layout = StoreLayout::Fast;
  topt.fast.subgrid = 0;  // engine Pha 4 (chưa có lưới con §12.2, hướng 2 §12.4)
  topt.fast.head = HeadPath::Call;
  topt.fast.scan = s2::ScanKernel::Skip;
  topt.retain_reference = true;  // reflatten cần bản tham chiếu
  TriStateIndex idx = TriStateIndex::build(poly, res, topt);
  idx.set_batch_mode(BatchMode::Staged);
  const H3VecEncoder enc(res);
  const std::string name = std::string(argv[2]).substr(std::string(argv[2]).find_last_of("/\\") + 1);
  const auto mem = idx.memory_report();
  const double mean_k = static_cast<double>(mem.fast.real_edges + mem.fast.pseudo_edges) / static_cast<double>(std::max<std::size_t>(mem.fast.cells, 1));
  std::printf("== stage1 %s res=%d | ô biên %zu, %.1f cạnh/ô (%.0f%% ô nhúng) | %zu điểm/nhóm ==\n", name.c_str(), res, mem.fast.cells, mean_k,
              100.0 * static_cast<double>(mem.fast.inline_cells) / static_cast<double>(std::max<std::size_t>(mem.fast.cells, 1)), n);

  struct Set {
    std::string name;
    std::vector<double> lon, lat;
    std::vector<CellId> cells;
    std::vector<std::uint8_t> truth;
  };
  std::vector<Set> sets;
  auto finish = [&](Set& s) {
    s.cells.resize(s.lon.size());
    enc.encode(s.lon.data(), s.lat.data(), s.lon.size(), s.cells.data());
    s.truth.resize(s.lon.size());
    for (std::size_t i = 0; i < s.lon.size(); ++i) s.truth[i] = idx.exact().contains({s.lon[i], s.lat[i]}) ? 1 : 0;
  };
  auto from_points = [&](const char* nm, const std::vector<Point>& v) {
    Set s;
    s.name = nm;
    s.lon.resize(v.size());
    s.lat.resize(v.size());
    for (std::size_t i = 0; i < v.size(); ++i) {
      s.lon[i] = v[i].x;
      s.lat[i] = v[i].y;
    }
    finish(s);
    sets.push_back(std::move(s));
  };
  from_points("đều trong MBR", gen::make_uniform_points(poly.bbox(), n, 1));
  {
    auto hard = gen::make_boundary_points(poly, std::max<std::size_t>(n / 2, 1), 2);
    hard.erase(std::remove_if(hard.begin(), hard.end(), [](const Point& p) { return std::fabs(p.x) > 180.0 || std::fabs(p.y) > 90.0; }), hard.end());
    from_points("bám biên", hard);
  }

  // điểm đều trong lòng ô biên, chia theo số cạnh K của ô (gồm cạnh giả)
  struct CellBox {
    CellId id;
    double lo0, lo1, la0, la1;  // hộp bao theo độ
  };
  constexpr std::uint32_t kHi[] = {2, 4, 8, 16, 64, 0xFFFFFFFFu};
  const char* const kName[] = {"K<=2", "K 3-4", "K 5-8", "K 9-16", "K 17-64", "K>64"};
  constexpr int kClasses = 6;
  std::vector<CellBox> boxes[kClasses];
  idx.for_each_boundary_cell([&](CellId c, std::size_t k) {
    const std::uint32_t K = idx.fast_store().rec(k).n_edges;
    int cls = 0;
    while (K > kHi[cls]) ++cls;
    CellBoundary cb;
    if (cellToBoundary(c, &cb) != E_SUCCESS) return;
    CellBox b{c, 1e9, -1e9, 1e9, -1e9};
    for (int v = 0; v < cb.numVerts; ++v) {
      const double lo = cb.verts[v].lng * (180.0 / kPi), la = cb.verts[v].lat * (180.0 / kPi);
      b.lo0 = std::min(b.lo0, lo);
      b.lo1 = std::max(b.lo1, lo);
      b.la0 = std::min(b.la0, la);
      b.la1 = std::max(b.la1, la);
    }
    if (b.lo1 - b.lo0 > 1.0) return;  // ô cắt antimeridian: bỏ qua
    boxes[cls].push_back(b);
  });
  const std::size_t n_cls = std::min<std::size_t>(n, 300000);
  for (int cls = 0; cls < kClasses; ++cls) {
    if (boxes[cls].size() < 30) continue;  // quá ít ô: không đại diện
    Set s;
    s.name = std::string("đều trong ô biên, ") + kName[cls] + " (" + std::to_string(boxes[cls].size()) + " ô)";
    std::mt19937_64 rng(100 + cls);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    constexpr std::size_t B = 4096;
    std::vector<double> cl(B), ca(B);
    std::vector<CellId> want(B), got(B);
    while (s.lon.size() < n_cls) {  // lấy mẫu loại trừ trong hộp bao; giữ điểm nếu H3 mã hóa lại đúng ô đã chọn
      for (std::size_t i = 0; i < B; ++i) {
        const CellBox& b = boxes[cls][rng() % boxes[cls].size()];
        cl[i] = b.lo0 + (b.lo1 - b.lo0) * U(rng);
        ca[i] = b.la0 + (b.la1 - b.la0) * U(rng);
        want[i] = b.id;
      }
      enc.encode(cl.data(), ca.data(), B, got.data());
      for (std::size_t i = 0; i < B && s.lon.size() < n_cls; ++i)
        if (got[i] == want[i]) {
          s.lon.push_back(cl[i]);
          s.lat.push_back(ca[i]);
        }
    }
    finish(s);
    sets.push_back(std::move(s));
  }

  // đo: mỗi chế độ reflatten đúng một lần
  const Stage1Mode modes[3] = {Stage1Mode::On, Stage1Mode::Auto, Stage1Mode::Off};
  std::vector<std::array<double, 3>> ns_pt(sets.size());
  std::vector<std::size_t> mism(sets.size(), 0), in_bnd(sets.size(), 0), s1in(sets.size(), 0), s1out(sets.size(), 0);
  for (int mi = 0; mi < 3; ++mi) {
    FastBoundaryStore::Options fo;
    fo.subgrid = 0;  // engine Pha 4 (chưa có lưới con §12.2, hướng 2 §12.4): giữ để tái lập số đo §8
    fo.head = HeadPath::Call;
    fo.scan = s2::ScanKernel::Skip;
    fo.stage1 = modes[mi];
    idx.reflatten(fo);
    for (std::size_t si = 0; si < sets.size(); ++si) {
      const Set& s = sets[si];
      const std::size_t m = s.lon.size();
      std::vector<std::uint8_t> out(m);
      if (mi == 0) {  // thống kê đường đi với Stage 1 bật cho mọi ô
        std::vector<QueryPath> paths(m);
        idx.contains_batch_cells(s.lon.data(), s.lat.data(), s.cells.data(), m, out.data(), paths.data());
        for (QueryPath p : paths) {
          s1in[si] += p == QueryPath::Stage1In;
          s1out[si] += p == QueryPath::Stage1Out;
          in_bnd[si] += p == QueryPath::Stage1In || p == QueryPath::Stage1Out || p == QueryPath::Stage2;
        }
        for (std::size_t i = 0; i < m; ++i) mism[si] += out[i] != s.truth[i];
      }
      const double t = best_seconds(5, [&] { idx.contains_batch_cells(s.lon.data(), s.lat.data(), s.cells.data(), m, out.data()); });
      for (std::size_t i = 0; i < m; ++i) mism[si] += out[i] != s.truth[i];
      ns_pt[si][mi] = t / static_cast<double>(m) * 1e9;
    }
  }
  // printf căn lề theo byte nên lệch với chữ có dấu: tự đệm theo số ký tự UTF-8
  auto pad = [](std::string s, std::size_t w) {
    std::size_t cp = 0;
    for (unsigned char ch : s) cp += (ch & 0xC0) != 0x80;
    if (cp < w) s.append(w - cp, ' ');
    return s;
  };
  std::printf("%s | %8s | %s | %s | %s\n", pad("nhóm điểm", 44).c_str(), "điểm", pad("trong ô biên", 12).c_str(),
              pad("Stage 1 phân định (vào+ra)", 26).c_str(), "ns/điểm chỉ-mục: BẬT / TỰ ĐỘNG / TẮT  (BẬT/TẮT)");
  std::size_t total_mismatch = 0;
  for (std::size_t si = 0; si < sets.size(); ++si) {
    const double m = static_cast<double>(sets[si].lon.size()), b = static_cast<double>(in_bnd[si]);
    char frac[64];
    if (b > 0)
      std::snprintf(frac, sizeof frac, "%5.1f%% (%4.1f+%4.1f)", 100.0 * static_cast<double>(s1in[si] + s1out[si]) / b, 100.0 * static_cast<double>(s1in[si]) / b,
                    100.0 * static_cast<double>(s1out[si]) / b);
    else
      std::snprintf(frac, sizeof frac, "%s", "-");
    std::printf("%s | %8zu | %11.2f%% | %-26s | %7.1f / %7.1f / %7.1f  (%.2fx)%s\n", pad(sets[si].name, 44).c_str(), sets[si].lon.size(), 100.0 * b / m,
                frac, ns_pt[si][0], ns_pt[si][1], ns_pt[si][2], ns_pt[si][0] / ns_pt[si][2], mism[si] ? "  <-- LỆCH ground truth" : "");
    total_mismatch += mism[si];
  }
  std::printf("Tổng số kết quả lệch ground truth: %zu\n\n", total_mismatch);
  return total_mismatch == 0 ? 0 : 1;
}

}  // namespace

int main(int argc, char** argv) {
  const std::string mode = argc > 1 ? argv[1] : "enc";
  if (mode == "enc") return run_enc(argc, argv);
  if (mode == "stage2") return run_stage2(argc, argv);
  if (mode == "e2e") return run_e2e(argc, argv);
  if (mode == "diag") return run_diag(argc, argv);
  if (mode == "micro") return run_micro();
  if (mode == "stage1") return run_stage1(argc, argv);
  std::fprintf(stderr, "Mục không hợp lệ: %s (enc | stage2 | e2e | stage1 | diag | micro)\n", mode.c_str());
  return 2;
}
