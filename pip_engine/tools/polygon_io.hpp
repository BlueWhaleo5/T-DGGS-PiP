#pragma once
// Đọc đa giác từ file text: "<n_rings>\n" rồi mỗi vòng "<n>\n" + n dòng "x y" (độ, x = lon).
#include <fstream>
#include <stdexcept>
#include <string>

#include "pip/core/types.hpp"

inline pip::Polygon load_polygon_txt(const std::string& path) {
  std::ifstream in(path);
  if (!in) throw std::runtime_error("không mở được " + path);
  pip::Polygon poly;
  std::size_t nr = 0;
  in >> nr;
  poly.rings.resize(nr);
  for (auto& ring : poly.rings) {
    std::size_t n = 0;
    in >> n;
    ring.resize(n);
    for (auto& p : ring) in >> p.x >> p.y;
  }
  if (!in) throw std::runtime_error("file đa giác lỗi: " + path);
  return poly;
}
