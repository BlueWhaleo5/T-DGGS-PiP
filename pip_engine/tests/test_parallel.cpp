// §14: truy vấn đa luồng. parallel_chunks phải xử lý mọi phần tử đúng một lần với mọi tổ hợp (n, khúc, số luồng), ném lại ngoại lệ ở
// luồng gọi, và TriStateIndex::contains_batch_mt phải cho kết quả giống hệt contains_batch (cũng chính là ground truth).
#include <gtest/gtest.h>

#include <atomic>
#include <cstddef>
#include <map>
#include <mutex>
#include <stdexcept>
#include <thread>
#include <vector>

#include "data_generator.hpp"
#include "pip/core/accelerated_pip.hpp"
#include "pip/core/parallel.hpp"
#include "pip/dggs/tri_state_grid.hpp"
#include "test_util.hpp"

using namespace pip;
using pip_test::scaled;

TEST(Parallel, EveryIndexExactlyOnce) {
  for (std::size_t n : {0U, 1U, 7U, 100U, 1000U, 12345U})
    for (std::size_t chunk : {1U, 3U, 64U, 1000U, 100000U})
      for (unsigned threads : {0U, 1U, 2U, 3U, 8U, 64U}) {
        std::vector<std::atomic<int>> hits(n);
        std::atomic<unsigned> max_worker{0};
        std::atomic<std::size_t> calls{0};
        parallel_chunks(n, chunk, threads, [&](unsigned w, std::size_t a, std::size_t b) {
          ASSERT_LT(a, b);
          ASSERT_LE(b, n);
          for (std::size_t i = a; i < b; ++i) hits[i].fetch_add(1);
          unsigned m = max_worker.load();
          while (w > m && !max_worker.compare_exchange_weak(m, w)) {
          }
          calls.fetch_add(1);
        });
        for (std::size_t i = 0; i < n; ++i) ASSERT_EQ(hits[i].load(), 1) << "n=" << n << " chunk=" << chunk << " threads=" << threads;
        const std::size_t n_chunks = n == 0 ? 0 : (n - 1) / chunk + 1;
        const std::size_t want = std::min<std::size_t>(resolve_threads(threads), std::max<std::size_t>(n_chunks, 1));
        EXPECT_LT(max_worker.load(), want) << "chỉ số worker phải nhỏ hơn số luồng thực dùng";
        if (n_chunks <= 1 || want == 1) {
          EXPECT_EQ(calls.load(), n == 0 ? 0U : 1U) << "một luồng: đúng một lời gọi f(0, 0, n)";
        }
      }
}

TEST(Parallel, SingleThreadRunsOnCaller) {
  const std::thread::id me = std::this_thread::get_id();
  std::size_t calls = 0;
  parallel_chunks(100000, 1000, 1, [&](unsigned w, std::size_t a, std::size_t b) {
    EXPECT_EQ(std::this_thread::get_id(), me);
    EXPECT_EQ(w, 0U);
    EXPECT_EQ(a, 0U);
    EXPECT_EQ(b, 100000U);
    ++calls;
  });
  EXPECT_EQ(calls, 1U);
  parallel_chunks(500, 1000, 8, [&](unsigned, std::size_t, std::size_t) { EXPECT_EQ(std::this_thread::get_id(), me); });  // một khúc
}

TEST(Parallel, WorkerIdIsBoundToOneThread) {
  std::mutex mu;
  std::map<unsigned, std::thread::id> owner;
  parallel_chunks(1 << 16, 64, 6, [&](unsigned w, std::size_t, std::size_t) {
    std::lock_guard<std::mutex> lk(mu);
    auto [it, fresh] = owner.emplace(w, std::this_thread::get_id());
    EXPECT_EQ(it->second, std::this_thread::get_id()) << "worker " << w << " chạy trên hai luồng";
    (void)fresh;
  });
  EXPECT_LE(owner.size(), 6U);
}

TEST(Parallel, RethrowsOnCaller) {
  std::atomic<std::size_t> done{0};
  EXPECT_THROW(parallel_chunks(100000, 100, 4,
                               [&](unsigned, std::size_t a, std::size_t b) {
                                 if (a <= 5000 && 5000 < b) throw std::runtime_error("khúc hỏng");
                                 done.fetch_add(b - a);
                               }),
               std::runtime_error);
  EXPECT_LT(done.load(), 100000U) << "khúc hỏng không được tính là xong";
  EXPECT_THROW(parallel_chunks(10, 100, 4, [&](unsigned, std::size_t, std::size_t) { throw std::logic_error("một luồng"); }),
               std::logic_error);
}

TEST(TriStateMt, MatchesSingleThreadAndGroundTruth) {
  const Polygon poly = gen::make_fractal_polygon(3000, 7, 105.8, 21.0, 0.6, 0.12, 2, 40);
  TriStateOptions opt;
  opt.layout = StoreLayout::Fast;
  const TriStateIndex idx = TriStateIndex::build(poly, 9, opt);
  std::vector<double> lon, lat;
  for (const auto& pts : {gen::make_uniform_points(poly.bbox(), static_cast<std::size_t>(scaled(200000)), 3),
                          gen::make_boundary_points_k(poly, static_cast<std::size_t>(scaled(50000)), 4, 3, 9)})
    for (const Point& p : pts) {
      lon.push_back(p.x);
      lat.push_back(p.y);
    }
  const std::size_t n = lon.size();
  std::vector<std::uint8_t> ref(n), got(n);
  idx.contains_batch(lon.data(), lat.data(), n, ref.data());
  const AcceleratedPip gt(poly);
  std::size_t wrong = 0;
  for (std::size_t i = 0; i < n; ++i) wrong += ref[i] != (gt.contains({lon[i], lat[i]}) ? 1 : 0);
  ASSERT_EQ(wrong, 0U);
  for (unsigned threads : {0U, 1U, 2U, 5U, 12U})
    for (std::size_t chunk : {std::size_t{300}, std::size_t{4096}, kParallelChunk}) {
      std::fill(got.begin(), got.end(), 2);
      idx.contains_batch_mt(lon.data(), lat.data(), n, got.data(), threads, chunk);
      EXPECT_EQ(got, ref) << "threads=" << threads << " chunk=" << chunk;
    }
  idx.contains_batch_mt(lon.data(), lat.data(), 0, got.data(), 4);  // lô rỗng: không làm gì
}
