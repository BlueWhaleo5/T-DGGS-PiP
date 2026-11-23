#pragma once
// Dữ liệu NYC của tools/export_nyc.py (spec §26) và vị từ exact phẳng làm chuẩn — dùng chung cho tools/nyc_bench và tools/nesting_probe.
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iterator>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "pip/core/accelerated_pip.hpp"
#include "pip/core/types.hpp"

namespace nyc {

// <lớp>.polys: "<số đa giác>" rồi mỗi đa giác "<số vòng>", mỗi vòng "<n>" + n cặp "lon lat" (độ).
inline std::vector<pip::Polygon> load_polys(const std::string& path) {
  std::ifstream in(path);
  if (!in) throw std::runtime_error("không mở được " + path);
  std::size_t np = 0;
  in >> np;
  std::vector<pip::Polygon> polys(np);
  for (pip::Polygon& p : polys) {
    std::size_t nr = 0;
    in >> nr;
    p.rings.resize(nr);
    for (auto& ring : p.rings) {
      std::size_t n = 0;
      in >> n;
      ring.resize(n);
      for (pip::Point& v : ring) in >> v.x >> v.y;
    }
  }
  if (!in) throw std::runtime_error("tệp đa giác lỗi: " + path);
  return polys;
}

// points.f64: uint64 n, rồi n kinh độ, rồi n vĩ độ (double). limit = 0: đọc hết.
inline void load_points(const std::string& path, std::size_t limit, std::vector<double>& lon, std::vector<double>& lat) {
  std::ifstream in(path, std::ios::binary);
  if (!in) throw std::runtime_error("không mở được " + path);
  std::uint64_t n = 0;
  in.read(reinterpret_cast<char*>(&n), 8);
  const std::size_t m = limit ? std::min<std::size_t>(limit, n) : n;
  lon.resize(m), lat.resize(m);
  in.read(reinterpret_cast<char*>(lon.data()), static_cast<std::streamsize>(8 * m));
  in.seekg(static_cast<std::streamoff>(8 + 8 * n));
  in.read(reinterpret_cast<char*>(lat.data()), static_cast<std::streamsize>(8 * m));
  if (!in) throw std::runtime_error("tệp điểm lỗi: " + path);
}

using Keys = std::vector<std::uint64_t>;  // (chỉ số điểm << 20) | chỉ số đa giác, đã sắp

inline std::uint64_t key(std::size_t point, std::size_t poly) { return (static_cast<std::uint64_t>(point) << 20) | static_cast<std::uint32_t>(poly); }

// Lưới đều trên hộp bao hợp của các đa giác: mỗi ô lưới giữ các đa giác có hộp bao chạm ô.
struct BoxGrid {
  static constexpr double kCell = 0.002;
  pip::BBox all{1e300, 1e300, -1e300, -1e300};
  std::vector<pip::BBox> box;
  std::size_t nx = 0, ny = 0;
  std::vector<std::vector<std::uint32_t>> cells;

  explicit BoxGrid(const std::vector<pip::Polygon>& polys) : box(polys.size()) {
    for (std::size_t i = 0; i < polys.size(); ++i) {
      box[i] = polys[i].bbox();
      all = {std::min(all.xmin, box[i].xmin), std::min(all.ymin, box[i].ymin), std::max(all.xmax, box[i].xmax), std::max(all.ymax, box[i].ymax)};
    }
    nx = static_cast<std::size_t>((all.xmax - all.xmin) / kCell) + 1, ny = static_cast<std::size_t>((all.ymax - all.ymin) / kCell) + 1;
    cells.resize(nx * ny);
    for (std::size_t i = 0; i < polys.size(); ++i)
      for (std::size_t iy = iy_of(box[i].ymin); iy <= iy_of(box[i].ymax); ++iy)
        for (std::size_t ix = ix_of(box[i].xmin); ix <= ix_of(box[i].xmax); ++ix) cells[iy * nx + ix].push_back(static_cast<std::uint32_t>(i));
  }
  std::size_t ix_of(double x) const { return static_cast<std::size_t>((std::clamp(x, all.xmin, all.xmax) - all.xmin) / kCell); }
  std::size_t iy_of(double y) const { return static_cast<std::size_t>((std::clamp(y, all.ymin, all.ymax) - all.ymin) / kCell); }
  const std::vector<std::uint32_t>& at(pip::Point p) const { return cells[iy_of(p.y) * nx + ix_of(p.x)]; }
};

// Vị từ exact phẳng cho n điểm đầu: lưới đều lọc hộp bao rồi AcceleratedPip từng ứng viên.
inline Keys planar_truth(const std::vector<pip::Polygon>& polys, const double* lon, const double* lat, std::size_t n) {
  std::vector<std::unique_ptr<pip::AcceleratedPip>> pip(polys.size());
  for (std::size_t i = 0; i < polys.size(); ++i) pip[i] = std::make_unique<pip::AcceleratedPip>(polys[i]);
  const BoxGrid grid(polys);
  Keys keys;
  for (std::size_t k = 0; k < n; ++k) {
    const pip::Point p{lon[k], lat[k]};
    if (!grid.all.contains(p)) continue;
    for (std::uint32_t i : grid.at(p))
      if (grid.box[i].contains(p) && pip[i]->contains(p)) keys.push_back(key(k, i));
  }
  std::sort(keys.begin(), keys.end());
  return keys;
}

inline std::size_t sym_diff(const Keys& a, const Keys& b) {
  Keys d;
  std::set_symmetric_difference(a.begin(), a.end(), b.begin(), b.end(), std::back_inserter(d));
  return d.size();
}

}  // namespace nyc
