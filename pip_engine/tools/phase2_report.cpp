// Báo cáo Pha 2: encoder H3 vector hóa so với libh3 — độ đúng, tỉ lệ fallback, thông lượng, và
// phân rã chi phí (lượng giác/chiếu của libh3 vs kernel của ta vs ghép chữ số số nguyên).
//   phase2_report [n_points=4000000] [res,res,...] [fallback_sample=20000000] [csv_out]
#include <h3api.h>
#include <x86intrin.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <string>
#include <vector>

#include "pip/dggs/h3_encoder.hpp"
#include "pip/dggs/h3_encoder_kernel.hpp"
#include "pip/dggs/h3_encoder_testing.hpp"

extern "C" {
#include "faceijk.h"
#include "h3Index.h"
}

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

struct Row {
  std::string stage, backend, dist;
  int res;
  std::size_t n;
  double seconds, fallback_rate;
  std::size_t mismatches;
};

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
  std::mt19937_64 rng(seed);  // hộp bao Việt Nam
  std::uniform_real_distribution<double> ux(102.1, 109.5), uy(8.4, 23.4);
  lon.resize(n);
  lat.resize(n);
  for (std::size_t i = 0; i < n; ++i) {
    lon[i] = ux(rng);
    lat[i] = uy(rng);
  }
}
}  // namespace

int main(int argc, char** argv) {
  const std::size_t n = argc > 1 ? static_cast<std::size_t>(std::atoll(argv[1])) : 2000000;
  std::vector<int> resolutions = {3, 6, 9, 12, 15};
  if (argc > 2) {
    resolutions.clear();
    for (char* tok = std::strtok(argv[2], ","); tok; tok = std::strtok(nullptr, ",")) resolutions.push_back(std::atoi(tok));
  }
  const std::size_t fb_sample = argc > 3 ? static_cast<std::size_t>(std::atoll(argv[3])) : 20000000;
  const char* csv_path = argc > 4 ? argv[4] : nullptr;
  const int reps = 2;

  std::printf("CPU: avx2+fma %s | n=%zu | reps=%d (lấy thời gian tốt nhất)\n\n",
              H3VecEncoder::avx2_available() ? "CÓ" : "KHÔNG", n, reps);

  std::vector<Row> rows;
  std::size_t total_mismatch = 0;

  for (const char* dist : {"sphere", "region"}) {
    std::vector<double> lon, lat;
    if (std::strcmp(dist, "sphere") == 0) fill_sphere(lon, lat, n, 11);
    else fill_region(lon, lat, n, 12);

    std::printf("== Phân phối điểm: %s ==\n", dist);
    std::printf("%-4s | %-34s | %9s %9s | %s\n", "res", "giai đoạn", "ns/điểm", "Mpts/s", "ghi chú");
    for (int res : resolutions) {
      std::vector<CellId> ref(n), mine(n);
      std::vector<FaceIJK> fijk(n);
      std::vector<LatLng> ll(n);
      for (std::size_t i = 0; i < n; ++i) ll[i] = {lat[i] * enc::kDeg2Rad, lon[i] * enc::kDeg2Rad};

      // ---- libh3 ----
      const double t_lib_total = best_seconds(reps, [&] {
        for (std::size_t i = 0; i < n; ++i) { H3Index h = 0; latLngToCell(&ll[i], res, &h); ref[i] = h; }
      });
      const double t_lib_front = best_seconds(reps, [&] {
        for (std::size_t i = 0; i < n; ++i) _geoToFaceIjk(&ll[i], res, &fijk[i]);
      });
      const double t_lib_back = best_seconds(reps, [&] {
        H3Index acc = 0;
        for (std::size_t i = 0; i < n; ++i) acc ^= _faceIjkToH3(&fijk[i], res);
        asm volatile("" : : "r"(acc) : "memory");  // chặn trình biên dịch loại bỏ vòng lặp
      });

      const double t_fast_back = best_seconds(reps, [&] {
        std::uint64_t acc = 0;
        for (std::size_t i = 0; i < n; ++i)
          acc ^= enc::fast_face_ijk_to_h3(fijk[i].face, fijk[i].coord.i, fijk[i].coord.j, fijk[i].coord.k, res);
        asm volatile("" : : "r"(acc) : "memory");
      });

      auto line = [&](const char* name, double sec, const char* note) {
        std::printf("%-4d | %-34s | %9.1f %9.2f | %s\n", res, name, sec / static_cast<double>(n) * 1e9,
                    static_cast<double>(n) / sec / 1e6, note);
      };
      line("libh3 latLngToCell (toàn bộ)", t_lib_total, "");
      line("  libh3 phần lượng giác+chiếu", t_lib_front, "_geoToFaceIjk: acos/atan2/tan/sin/cos");
      line("  libh3 phần ghép chữ số", t_lib_back, "_faceIjkToH3 (số nguyên)");
      {
        char note[96];
        std::snprintf(note, sizeof note, "tăng tốc phần ghép chữ số: %.1fx", t_lib_back / t_fast_back);
        line("  ta: ghép chữ số số nguyên thuần", t_fast_back, note);
      }
      rows.push_back({"libh3_total", "libh3", dist, res, n, t_lib_total, 0, 0});
      rows.push_back({"libh3_trig_projection", "libh3", dist, res, n, t_lib_front, 0, 0});
      rows.push_back({"libh3_digits", "libh3", dist, res, n, t_lib_back, 0, 0});
      rows.push_back({"fast_digits", "scalar", dist, res, n, t_fast_back, 0, 0});

      // ---- encoder của ta ----
      std::vector<std::int32_t> fa(n), ia(n), ja(n);
      std::vector<std::uint8_t> fl(n);
      for (EncoderBackend be : {EncoderBackend::Scalar, EncoderBackend::Avx2}) {
        if (be == EncoderBackend::Avx2 && !H3VecEncoder::avx2_available()) continue;
        const char* bname = be == EncoderBackend::Scalar ? "scalar" : "avx2";
        H3VecEncoder e(res, be);
        const double t_front = best_seconds(reps, [&] { e.front_end(lon.data(), lat.data(), n, fa.data(), ia.data(), ja.data(), fl.data()); });
        char nm[96], note[160];
        std::snprintf(nm, sizeof nm, "  ta (%s) kernel lượng giác+chiếu", bname);
        std::snprintf(note, sizeof note, "tăng tốc phần lượng giác: %.1fx", t_lib_front / t_front);
        line(nm, t_front, note);
        rows.push_back({"vec_front_end", bname, dist, res, n, t_front, 0, 0});
      }
      struct Variant { EncoderBackend be; DigitAssembly da; const char* label; };
      const Variant variants[] = {{EncoderBackend::Avx2, DigitAssembly::Libh3, "avx2 + chữ số libh3"},
                                  {EncoderBackend::Avx2, DigitAssembly::Fast, "avx2 + chữ số nhanh"},
                                  {EncoderBackend::Scalar, DigitAssembly::Fast, "scalar + chữ số nhanh"},
                                  {EncoderBackend::Avx2, DigitAssembly::Vector, "avx2 + chữ số VECTOR (Pha 4)"},
                                  {EncoderBackend::Scalar, DigitAssembly::Vector, "scalar + chữ số vector"}};
      for (const Variant& v : variants) {
        if (v.be == EncoderBackend::Avx2 && !H3VecEncoder::avx2_available()) continue;
        H3VecEncoder e(res, v.be, v.da);
        EncodeStats st;
        const double t_total = best_seconds(reps, [&] { st = EncodeStats{}; e.encode(lon.data(), lat.data(), n, mine.data(), &st); });
        std::size_t mism = 0;
        for (std::size_t i = 0; i < n; ++i) mism += (mine[i] != ref[i]);
        total_mismatch += mism;
        char nm[96], note[160];
        std::snprintf(nm, sizeof nm, "ta encode: %s", v.label);
        std::snprintf(note, sizeof note, "TĂNG TỐC TOÀN BỘ %.2fx | fallback %.2e | lệch libh3: %zu", t_lib_total / t_total,
                      st.fallback_rate(), mism);
        line(nm, t_total, note);
        rows.push_back({std::string("vec_total_digits_") + (v.da == DigitAssembly::Fast ? "fast" : (v.da == DigitAssembly::Vector ? "vector" : "libh3")),
                        v.be == EncoderBackend::Scalar ? "scalar" : "avx2", dist, res, n, t_total, st.fallback_rate(), mism});
      }
      std::printf("\n");
    }
  }

  // ---- Tỉ lệ fallback trên mẫu lớn (chỉ chạy front end) ----
  std::printf("== Tỉ lệ fallback trên %zu điểm ngẫu nhiên đều trên cầu (chỉ front end) ==\n", fb_sample);
  {
    std::mt19937_64 rng(2025);
    std::uniform_real_distribution<double> u(0.0, 1.0);
    constexpr std::size_t kChunk = 1 << 20;
    std::vector<double> lon(kChunk), lat(kChunk);
    std::vector<std::int32_t> f(kChunk), i(kChunk), j(kChunk);
    std::vector<std::uint8_t> fl(kChunk);
    for (int res = 0; res <= 15; ++res) {
      H3VecEncoder e(res);
      std::uint64_t hex = 0, tie = 0, dom = 0, total = 0;
      for (std::size_t done = 0; done < fb_sample; done += kChunk) {
        const std::size_t m = std::min(kChunk, fb_sample - done);
        for (std::size_t k = 0; k < m; ++k) {
          lat[k] = std::asin(2.0 * u(rng) - 1.0) * (180.0 / kPi);
          lon[k] = (2.0 * u(rng) - 1.0) * 180.0;
        }
        e.front_end(lon.data(), lat.data(), m, f.data(), i.data(), j.data(), fl.data());
        for (std::size_t k = 0; k < m; ++k) {
          hex += (fl[k] & enc::kFlagHexBoundary) != 0;
          tie += (fl[k] & enc::kFlagFaceTie) != 0;
          dom += (fl[k] & enc::kFlagDomain) != 0;
          total += (fl[k] & enc::kFlagFallbackMask) != 0;
        }
      }
      std::printf("res=%2d | fallback %llu / %zu = %.3e | (biên ô hex %llu, hòa mặt %llu, miền %llu)\n", res,
                  (unsigned long long)total, fb_sample, static_cast<double>(total) / static_cast<double>(fb_sample),
                  (unsigned long long)hex, (unsigned long long)tie, (unsigned long long)dom);
    }
  }

  if (csv_path) {
    FILE* fp = std::fopen(csv_path, "w");
    if (fp) {
      std::fprintf(fp, "stage,backend,dist,res,n,seconds,ns_per_point,mpts_per_s,fallback_rate,mismatches\n");
      for (const Row& r : rows)
        std::fprintf(fp, "%s,%s,%s,%d,%zu,%.6f,%.3f,%.3f,%.3e,%zu\n", r.stage.c_str(), r.backend.c_str(), r.dist.c_str(),
                     r.res, r.n, r.seconds, r.seconds / static_cast<double>(r.n) * 1e9,
                     static_cast<double>(r.n) / r.seconds / 1e6, r.fallback_rate, r.mismatches);
      std::fclose(fp);
      std::printf("\nđã ghi %s\n", csv_path);
    }
  }
  std::printf("\n%s: tổng số điểm lệch libh3 = %zu\n", total_mismatch == 0 ? "OK" : "LỖI", total_mismatch);
  return total_mismatch == 0 ? 0 : 1;
}
