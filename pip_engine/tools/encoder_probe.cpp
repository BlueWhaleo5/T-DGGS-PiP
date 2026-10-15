// Chẩn đoán encoder trong đường truy vấn lô (§16.3): trả lời ba câu hỏi trước khi tối ưu «cache encoder» / batch_simple / batch_staged.
//
//   encoder_probe [--data ~/pip_data] [--reps 5] [POLY:res ...]
//
// Với mỗi (đa giác, res) và hai khối lượng (điểm đều trong hộp bao, 4M; lưới Fibonacci toàn cầu, 4M):
//   enc_1call   = H3VecEncoder::encode một lần cho cả mảng (ns/điểm)
//   enc_256     = encode theo khúc 256 điểm như batch_staged gọi (chênh lệch = chi phí cố định mỗi lần gọi)
//   staged      = contains_batch (BatchMode::Staged, mặc định)   simple = contains_batch (BatchMode::Simple, Pha 3)
//   cells_only  = contains_batch_cells với cell id có sẵn (phần chỉ mục, không encoder)
//   in_bbox     = tỉ lệ điểm nằm trong hộp bao của đa giác (điểm ngoài hộp bao không cần mã hóa)
//   --stages: thay bảng trên bằng phân rã encoder theo pha (ns/điểm, khúc 512): front end (lượng giác + chiếu + làm tròn lục giác),
//   vòng chữ số vector, hoàn tất ô (ô gốc + xoay, phần vô hướng) và tổng encode(); pha = hiệu của các phép đo tích lũy.
// Lấy lượt nhanh nhất của `reps` lượt, các biến thể xoay vòng trong mỗi lượt. Canary xung nhịp đầu / cuối.
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include "data_generator.hpp"
#include "pip/dggs/h3_encoder_testing.hpp"
#include "pip/dggs/tri_state_grid.hpp"
#include "pmu.hpp"
#include "polygon_io.hpp"

using namespace pip;

namespace {

double now_s() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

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

BBox bbox_of(const Polygon& p) {
  BBox b{1e300, 1e300, -1e300, -1e300};
  for (const auto& r : p.rings)
    for (const Point& q : r) {
      b.xmin = std::min(b.xmin, q.x);
      b.xmax = std::max(b.xmax, q.x);
      b.ymin = std::min(b.ymin, q.y);
      b.ymax = std::max(b.ymax, q.y);
    }
  return b;
}

// Phân rã encoder theo pha trên khúc 512 (như H3VecEncoder::encode): đo tích lũy front → front+digits → encode đầy đủ.
int stage_split(const std::string& data, const std::vector<std::pair<std::string, int>>& cfg, int reps) {
  constexpr std::size_t N = 2'000'000, K = 512;
  std::vector<double> lon(N), lat(N);
  std::vector<CellId> cells(N);
  std::printf("%-10s %3s %-8s | %7s %7s %7s | %7s  (ns/điểm; digits = front+digits − front; finish = encode − front − digits)\n", "polygon",
              "res", "workload", "front", "digits", "finish", "encode");
  for (const auto& [name, res] : cfg) {
    const Polygon poly = load_polygon_txt(data + "/" + name + ".txt");
    const BBox bb = bbox_of(poly);
    H3VecEncoder enc(res);
    for (int w = 0; w < 2; ++w) {
      if (w == 0) gen::fill_uniform_soa(bb, N, 101, lon.data(), lat.data());
      else gen::fill_fibonacci_soa(N, lon.data(), lat.data());
      alignas(64) std::int32_t face[K], I[K + 16], J[K + 16], a0[K + 16], b0[K + 16];
      alignas(64) std::uint32_t dlo[K + 16], dhi[K + 16];
      std::uint8_t fl[K];
      double t[3] = {1e300, 1e300, 1e300};
      std::uint64_t pm0[5] = {}, pm1[5] = {};
      std::uint64_t best_cyc[3] = {~0ULL, ~0ULL, ~0ULL}, ins[3] = {}, brm[3] = {};
      for (int r = 0; r < reps + 1; ++r)
        for (int v = 0; v < 3; ++v) {
          if (pmu::g_state.ok) pmu::sample(pm0);
          const double t0 = now_s();
          for (std::size_t b = 0; b < N; b += K) {
            const std::size_t m = std::min(K, N - b);
            if (v == 2) {
              enc.encode(lon.data() + b, lat.data() + b, m, cells.data() + b);
              continue;
            }
            enc.front_end(lon.data() + b, lat.data() + b, m, face, I, J, fl);
            if (v == 1) {
              const std::size_t mp = (m + 15) / 16 * 16;
              for (std::size_t k = m; k < mp; ++k) I[k] = J[k] = 0;
              enc::digits_backend(enc.backend(), res, I, J, mp, dlo, dhi, a0, b0);
              g_sink = g_sink + dlo[0] + dhi[m - 1] + static_cast<unsigned>(a0[0]);
            } else {
              g_sink = g_sink + static_cast<unsigned>(face[0] + I[m - 1]) + fl[0];
            }
          }
          if (r > 0) t[v] = std::min(t[v], now_s() - t0);
          if (pmu::g_state.ok) {
            pmu::sample(pm1);
            if (r > 0 && pm1[1] - pm0[1] < best_cyc[v]) {
              best_cyc[v] = pm1[1] - pm0[1];
              ins[v] = pm1[2] - pm0[2];
              brm[v] = pm1[3] - pm0[3];
            }
          }
        }
      auto ns = [&](double s) { return s / N * 1e9; };
      std::printf("%-10s %3d %-8s | %7.2f %7.2f %7.2f | %7.2f\n", name.c_str(), res, w == 0 ? "uniform" : "global", ns(t[0]),
                  ns(t[1]) - ns(t[0]), ns(t[2]) - ns(t[1]), ns(t[2]));
      if (pmu::g_state.ok)
        std::printf("%-10s %3s %-8s | chu kỳ/điểm: front %.1f digits %.1f finish %.1f | lệnh/điểm: front %.1f digits %.1f finish %.1f | nhánh sai/điểm: front %.3f digits %.3f finish %.3f\n", "", "", "",
                    double(best_cyc[0]) / N, double(best_cyc[1] - best_cyc[0]) / N, double(best_cyc[2] - best_cyc[1]) / N, double(ins[0]) / N,
                    double(ins[1] - ins[0]) / N, double(ins[2] - ins[1]) / N, double(brm[0]) / N, (double(brm[1]) - double(brm[0])) / N,
                    (double(brm[2]) - double(brm[1])) / N);
    }
  }
  return 0;
}

}  // namespace

int main(int argc, char** argv) {
  std::string data = std::string(std::getenv("HOME") ? std::getenv("HOME") : ".") + "/pip_data";
  int reps = 5;
  bool stages = false;
  std::vector<std::pair<std::string, int>> cfg;
  for (int i = 1; i < argc; ++i) {
    const std::string a = argv[i];
    if (a == "--data" && i + 1 < argc) data = argv[++i];
    else if (a == "--reps" && i + 1 < argc) reps = std::atoi(argv[++i]);
    else if (a == "--stages") stages = true;
    else {
      const auto c = a.find(':');
      cfg.emplace_back(a.substr(0, c), std::atoi(a.c_str() + c + 1));
    }
  }
  if (cfg.empty()) cfg = {{"VNM", 9}, {"USA", 6}, {"CAN", 8}, {"LON_URBAN", 9}, {"BRA", 5}, {"ZAF", 6}};

  if (stages) {
    const std::string why = pmu::open();
    if (!why.empty()) std::printf("(không có PMU: %s)\n", why.c_str());
    return stage_split(data, cfg, reps);
  }
  constexpr std::size_t N = 4'000'000;
  std::vector<double> lon(N), lat(N);
  std::vector<CellId> cells(N);
  std::vector<std::uint8_t> out(N);
  std::printf("%-10s %3s %-8s | %8s %8s %8s %8s %8s | %7s %6s  GHz\n", "polygon", "res", "workload", "enc_1call", "enc_256", "staged",
              "simple", "cellsonly", "in_bbox", "enc%");
  for (const auto& [name, res] : cfg) {
    const Polygon poly = load_polygon_txt(data + "/" + name + ".txt");
    const BBox bb = bbox_of(poly);
    TriStateOptions opt;
    opt.layout = StoreLayout::Fast;
    TriStateIndex idx = TriStateIndex::build(poly, res, opt);
    const H3VecEncoder& enc = idx.encoder();
    for (int w = 0; w < 2; ++w) {
      if (w == 0) gen::fill_uniform_soa(bb, N, 101, lon.data(), lat.data());
      else gen::fill_fibonacci_soa(N, lon.data(), lat.data());
      std::size_t inb = 0;
      for (std::size_t i = 0; i < N; ++i) inb += lon[i] >= bb.xmin && lon[i] <= bb.xmax && lat[i] >= bb.ymin && lat[i] <= bb.ymax;
      enc.encode(lon.data(), lat.data(), N, cells.data());  // làm nóng + cell id cho cells_only
      const double c0 = canary_ghz();
      double t[5] = {1e300, 1e300, 1e300, 1e300, 1e300};
      for (int r = 0; r < reps; ++r)
        for (int k = 0; k < 5; ++k) {
          const int v = (k + r) % 5;
          std::vector<CellId> tmp;
          const double t0 = now_s();
          switch (v) {
            case 0: enc.encode(lon.data(), lat.data(), N, cells.data()); break;
            case 1:
              for (std::size_t b = 0; b < N; b += 256) enc.encode(lon.data() + b, lat.data() + b, std::min<std::size_t>(256, N - b), cells.data() + b);
              break;
            case 2: idx.set_batch_mode(BatchMode::Staged); idx.contains_batch(lon.data(), lat.data(), N, out.data()); break;
            case 3: idx.set_batch_mode(BatchMode::Simple); idx.contains_batch(lon.data(), lat.data(), N, out.data()); break;
            case 4: idx.set_batch_mode(BatchMode::Staged); idx.contains_batch_cells(lon.data(), lat.data(), cells.data(), N, out.data()); break;
          }
          t[v] = std::min(t[v], now_s() - t0);
        }
      idx.set_batch_mode(BatchMode::Staged);
      const double ghz = 0.5 * (c0 + canary_ghz());
      auto ns = [&](double s) { return s / N * 1e9; };
      std::printf("%-10s %3d %-8s | %8.2f %8.2f %8.2f %8.2f %8.2f | %6.2f%% %5.0f%%  %.2f\n", name.c_str(), res, w == 0 ? "uniform" : "global",
                  ns(t[0]), ns(t[1]), ns(t[2]), ns(t[3]), ns(t[4]), 100.0 * inb / N, 100.0 * t[1] / t[2], ghz);
      std::fflush(stdout);
    }
  }
  return 0;
}
