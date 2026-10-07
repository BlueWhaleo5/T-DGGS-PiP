// CLI ground truth để đối chiếu với shapely/GEOS (xem tools/validate_ground_truth.py).
//   gt_cli <polygon.txt> <points.f64> <out.u8>
// polygon.txt: "<n_rings>\n" rồi mỗi vòng: "<n>\n" + n dòng "x y".
// points.f64 : x0 y0 x1 y1 ... (double little-endian). out.u8: 1 byte/điểm (1 = inside).
#include <cstdio>
#include <fstream>
#include <iostream>
#include <vector>

#include "pip/core/exact_predicates.hpp"

int main(int argc, char** argv) {
  if (argc != 4) {
    std::cerr << "usage: gt_cli <polygon.txt> <points.f64> <out.u8>\n";
    return 2;
  }
  pip::Polygon poly;
  {
    std::ifstream in(argv[1]);
    std::size_t nr = 0;
    in >> nr;
    poly.rings.resize(nr);
    for (auto& ring : poly.rings) {
      std::size_t n = 0;
      in >> n;
      ring.resize(n);
      for (auto& p : ring) in >> p.x >> p.y;
    }
    if (!in) {
      std::cerr << "bad polygon file\n";
      return 1;
    }
  }
  std::ifstream pf(argv[2], std::ios::binary | std::ios::ate);
  const std::streamsize bytes = pf.tellg();
  pf.seekg(0);
  std::vector<pip::Point> pts(static_cast<std::size_t>(bytes) / sizeof(pip::Point));
  pf.read(reinterpret_cast<char*>(pts.data()), static_cast<std::streamsize>(pts.size() * sizeof(pip::Point)));
  std::vector<unsigned char> out(pts.size());
  for (std::size_t i = 0; i < pts.size(); ++i) out[i] = pip::point_in_polygon_exact(poly, pts[i]) ? 1 : 0;
  std::ofstream of(argv[3], std::ios::binary);
  of.write(reinterpret_cast<const char*>(out.data()), static_cast<std::streamsize>(out.size()));
  return 0;
}
