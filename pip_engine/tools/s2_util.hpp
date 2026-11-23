#pragma once
// Baseline Google S2 dùng chung cho tools/nyc_bench (nhiều đa giác, spec §26) và tools/phase5_bench (một đa giác quốc gia, spec §30) —
// chỉ có khi build với -DPIP_WITH_S2=ON. Đa giác phẳng lon/lat được đưa sang S2 bằng S2Builder (cạnh UNDIRECTED, IdentitySnap, không gộp
// đỉnh): cạnh S2 là cung trắc địa nối CÙNG các đỉnh, nên S2 trả lời theo mô hình khác (cầu) — điểm sát cạnh có thể khác vị từ phẳng.
#include <memory>

#include "pip/core/types.hpp"
#include "s2/mutable_s2shape_index.h"
#include "s2/s2builder.h"
#include "s2/s2builderutil_s2polygon_layer.h"
#include "s2/s2builderutil_snap_functions.h"
#include "s2/s2contains_point_query.h"
#include "s2/s2latlng.h"
#include "s2/s2polygon.h"

namespace s2util {

// S2Polygon từ các vòng của một đa giác phẳng (quy tắc chẵn-lẻ như pip::Polygon). Dựng lỗi: trả đa giác rỗng và ok = false (giữ chỉ số hình
// = chỉ số đa giác khi thêm vào một chỉ mục chung).
inline std::unique_ptr<S2Polygon> make_polygon(const pip::Polygon& p, bool& ok) {
  auto poly = std::make_unique<S2Polygon>();
  S2Builder builder{S2Builder::Options(s2builderutil::IdentitySnapFunction(S1Angle::Zero()))};
  builder.StartLayer(std::make_unique<s2builderutil::S2PolygonLayer>(poly.get(),
                                                                     s2builderutil::S2PolygonLayer::Options(S2Builder::EdgeType::UNDIRECTED)));
  for (const auto& ring : p.rings)
    for (std::size_t i = 0; i < ring.size(); ++i) {
      const pip::Point& a = ring[i];
      const pip::Point& b = ring[(i + 1) % ring.size()];
      builder.AddEdge(S2LatLng::FromDegrees(a.y, a.x).ToPoint(), S2LatLng::FromDegrees(b.y, b.x).ToPoint());
    }
  S2Error err;
  ok = builder.Build(&err);
  if (!ok) poly = std::make_unique<S2Polygon>();
  return poly;
}

inline S2Point to_point(double lon_deg, double lat_deg) { return S2LatLng::FromDegrees(lat_deg, lon_deg).ToPoint(); }

}  // namespace s2util
