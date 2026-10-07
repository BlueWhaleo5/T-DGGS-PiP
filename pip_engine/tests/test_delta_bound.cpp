#include <gtest/gtest.h>

#include <cstdio>

#include "pip/dggs/delta_bound.hpp"

TEST(DeltaBound, PositiveAndShrinksWithResolution) {
  double prev = 1e9;
  for (int res = 6; res <= 10; ++res) {
    const double d = pip::estimate_delta_deg(res, 3000, 1);
    std::printf("[delta] res=%d delta=%.3e deg (~%.3f m)\n", res, d, d * 111320.0);
    EXPECT_GT(d, 0.0);
    EXPECT_LT(d, prev);  // ô nhỏ hơn => độ lệch nhỏ hơn
    prev = d;
  }
}
