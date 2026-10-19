#include "pip/engine/juhasz_baseline.hpp"

#include <h3api.h>

#include <algorithm>
#include <cstdint>
#include <stdexcept>
#include <vector>

#include "pip/core/stage_profile.hpp"

namespace pip {

bool JuhaszBaseline::contains(Point p) const {
  constexpr double kDeg2Rad = 3.14159265358979323846 / 180.0;
  LatLng ll{p.y * kDeg2Rad, p.x * kDeg2Rad};
  H3Index c = 0;
  if (latLngToCell(&ll, res_, &c) != E_SUCCESS) return false;
  return lookup(c);
}

void JuhaszBaseline::contains_batch(const double* lon, const double* lat, std::size_t n, std::uint8_t* out,
                                    bool use_vec_encoder) const {
  batch<false>(lon, lat, n, out, use_vec_encoder, nullptr);
}

void JuhaszBaseline::contains_batch_cells(const CellId* cells, std::size_t n, std::uint8_t* out) const {
  if (table_ == JuhaszTable::Tuned) {
    set_.contains_batch(cells, n, out);
    return;
  }
  for (std::size_t i = 0; i < n; ++i) out[i] = cells[i] != 0 && cells_.contains(cells[i]);
}

namespace {
// Chẵn-lẻ trên MỘT vòng (dùng để xác định độ lồng giữa các vòng).
bool ring_contains(const std::vector<Point>& r, Point p) {
  bool in = false;
  for (std::size_t i = 0, j = r.size() - 1; i < r.size(); j = i++)
    if ((r[i].y > p.y) != (r[j].y > p.y) && p.x < r[i].x + (p.y - r[i].y) * (r[j].x - r[i].x) / (r[j].y - r[i].y)) in = !in;
  return in;
}
}  // namespace

std::vector<CellId> JuhaszBaseline::h3_cover(const Polygon& poly, int res) {
  constexpr double kDeg2Rad = 3.14159265358979323846 / 180.0;
  const std::size_t nr = poly.rings.size();
  // Độ lồng của vòng i = số vòng khác chứa một điểm của nó (trung điểm cạnh đầu, ít khi trùng biên vòng khác). Chẵn = vòng ngoài,
  // lẻ = lỗ; cha của lỗ = vòng chứa nó có độ lồng lớn nhất.
  std::vector<int> depth(nr, 0), parent(nr, -1);
  for (std::size_t i = 0; i < nr; ++i) {
    const auto& r = poly.rings[i];
    const Point p{0.5 * (r[0].x + r[1].x), 0.5 * (r[0].y + r[1].y)};
    for (std::size_t j = 0; j < nr; ++j)
      if (j != i && ring_contains(poly.rings[j], p)) ++depth[i];
  }
  for (std::size_t i = 0; i < nr; ++i) {
    if (depth[i] % 2 == 0) continue;
    const auto& r = poly.rings[i];
    const Point p{0.5 * (r[0].x + r[1].x), 0.5 * (r[0].y + r[1].y)};
    for (std::size_t j = 0; j < nr; ++j)
      if (j != i && depth[j] == depth[i] - 1 && ring_contains(poly.rings[j], p)) parent[i] = static_cast<int>(j);
  }
  auto loop = [&](const std::vector<Point>& r, std::vector<LatLng>& buf) {
    buf.resize(r.size());
    for (std::size_t k = 0; k < r.size(); ++k) buf[k] = {r[k].y * kDeg2Rad, r[k].x * kDeg2Rad};
    return GeoLoop{static_cast<int>(buf.size()), buf.data()};
  };
  std::vector<CellId> out;
  for (std::size_t i = 0; i < nr; ++i) {
    if (depth[i] % 2 != 0) continue;
    std::vector<std::vector<LatLng>> bufs(1);
    std::vector<GeoLoop> holes;
    for (std::size_t h = 0; h < nr; ++h)
      if (parent[h] == static_cast<int>(i)) bufs.emplace_back();
    GeoPolygon gp{};
    gp.geoloop = loop(poly.rings[i], bufs[0]);
    std::size_t b = 1;
    for (std::size_t h = 0; h < nr; ++h)
      if (parent[h] == static_cast<int>(i)) holes.push_back(loop(poly.rings[h], bufs[b++]));
    gp.numHoles = static_cast<int>(holes.size());
    gp.holes = holes.data();
    std::int64_t cap = 0;
    if (maxPolygonToCellsSize(&gp, res, 0, &cap) != E_SUCCESS) throw std::runtime_error("maxPolygonToCellsSize lỗi");
    std::vector<H3Index> cells(static_cast<std::size_t>(cap), 0);
    if (polygonToCells(&gp, res, 0, cells.data()) != E_SUCCESS) throw std::runtime_error("polygonToCells lỗi");
    for (H3Index c : cells)
      if (c != 0) out.push_back(c);
  }
  return out;
}

void JuhaszBaseline::contains_batch_profiled(const double* lon, const double* lat, std::size_t n, std::uint8_t* out,
                                             StageProfile& prof) const {
  batch<true>(lon, lat, n, out, true, &prof);
}

// kProf (chỉ dùng để đo, §12.3): đọc bộ đếm quanh hai tầng và cộng dồn vào *prof; bản thường (kProf = false) không đổi.
template <bool kProf>
void JuhaszBaseline::batch(const double* lon, const double* lat, std::size_t n, std::uint8_t* out, bool use_vec_encoder,
                           StageProfile* prof) const {
  constexpr std::size_t kBlock = 1024;
  CellId cells[kBlock];
  for (std::size_t base = 0; base < n; base += kBlock) {
    const std::size_t m = std::min(kBlock, n - base);
    [[maybe_unused]] std::uint64_t mark[StageProfile::kCounters] = {};
    if constexpr (kProf) stage_mark(prof, mark);
    if (use_vec_encoder) {
      enc_.encode(lon + base, lat + base, m, cells);
    } else {
      constexpr double kDeg2Rad = 3.14159265358979323846 / 180.0;
      for (std::size_t k = 0; k < m; ++k) {
        LatLng ll{lat[base + k] * kDeg2Rad, lon[base + k] * kDeg2Rad};
        H3Index c = 0;
        if (latLngToCell(&ll, res_, &c) != E_SUCCESS) c = 0;
        cells[k] = c;
      }
    }
    if constexpr (kProf) stage_lap(prof, mark, StageProfile::kEnc);
    contains_batch_cells(cells, m, out + base);
    if constexpr (kProf) {
      stage_lap(prof, mark, StageProfile::kTable);
      prof->points += m;
    }
  }
}

}  // namespace pip
