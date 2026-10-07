#pragma once
// Baseline GEOS (Pha 5): hình học đa giác được "prepare" một lần (GEOS dựng chỉ mục đoạn cạnh kiểu monotone-chain/interval-tree
// ở truy vấn đầu tiên), rồi mỗi điểm gọi GEOSPreparedIntersectsXY_r (C API, GEOS >= 3.12, không cấp phát Point). `intersects` trên
// một vùng đóng = điểm nằm TRONG hoặc TRÊN BIÊN, đúng ngữ nghĩa của engine (shapely.covers cho cùng kết quả).
// Đây là cấu hình GEOS thực dụng nhất (PostGIS/Shapely dùng đúng đường này), cũng là oracle ĐỘC LẬP với ground truth tự viết.
//
// Tập vòng của engine (quy tắc chẵn-lẻ, gồm multipolygon và lỗ) được đổi sang hình học vùng bằng GEOSBuildArea_r trên đường biên
// của mọi vòng: vòng lồng nhau thành lỗ, vòng rời nhau thành các phần của MultiPolygon.
#include <cstddef>
#include <cstdint>
#include <string>

#include "pip/core/types.hpp"

namespace pip {

class GeosBaseline {
 public:
  explicit GeosBaseline(const Polygon& poly);
  ~GeosBaseline();
  GeosBaseline(const GeosBaseline&) = delete;
  GeosBaseline& operator=(const GeosBaseline&) = delete;

  bool contains(Point p) const;
  void contains_batch(const double* lon, const double* lat, std::size_t n, std::uint8_t* out) const;

  bool valid() const { return valid_; }            // GEOSisValid của hình học vùng đã dựng
  const std::string& type_name() const { return type_; }
  static std::string version();

 private:
  struct Impl;
  Impl* impl_ = nullptr;
  bool valid_ = false;
  std::string type_;
};

}  // namespace pip
