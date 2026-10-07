#include "pip/engine/geos_baseline.hpp"

#include <geos_c.h>

#include <stdexcept>
#include <vector>

namespace pip {

struct GeosBaseline::Impl {
  GEOSContextHandle_t ctx = nullptr;
  GEOSGeometry* geom = nullptr;
  const GEOSPreparedGeometry* prep = nullptr;
};

namespace {
thread_local std::string g_last_error;  // không ném ngoại lệ xuyên qua khung C++ của GEOS: ghi lại rồi kiểm sau lời gọi
void notice_handler(const char*, void*) {}
void error_handler(const char* msg, void*) { g_last_error = msg; }
}  // namespace

GeosBaseline::GeosBaseline(const Polygon& poly) : impl_(new Impl) {
  impl_->ctx = GEOS_init_r();
  GEOSContext_setNoticeMessageHandler_r(impl_->ctx, notice_handler, nullptr);
  GEOSContext_setErrorMessageHandler_r(impl_->ctx, error_handler, nullptr);
  GEOSContextHandle_t h = impl_->ctx;

  // Mỗi vòng thành một LineString đóng, gom thành MultiLineString rồi dựng vùng.
  std::vector<GEOSGeometry*> lines;
  std::vector<double> buf;
  for (const auto& ring : poly.rings) {
    if (ring.size() < 3) continue;
    buf.clear();
    buf.reserve((ring.size() + 1) * 2);
    for (const Point& p : ring) {
      buf.push_back(p.x);
      buf.push_back(p.y);
    }
    buf.push_back(ring[0].x);
    buf.push_back(ring[0].y);
    GEOSCoordSequence* cs = GEOSCoordSeq_copyFromBuffer_r(h, buf.data(), static_cast<unsigned>(ring.size() + 1), 0, 0);
    lines.push_back(GEOSGeom_createLineString_r(h, cs));
  }
  GEOSGeometry* mls = GEOSGeom_createCollection_r(h, GEOS_MULTILINESTRING, lines.data(), static_cast<unsigned>(lines.size()));
  impl_->geom = GEOSBuildArea_r(h, mls);
  GEOSGeom_destroy_r(h, mls);
  if (impl_->geom == nullptr) {
    GEOS_finish_r(h);
    delete impl_;
    impl_ = nullptr;
    throw std::runtime_error("GEOSBuildArea trả về null: " + g_last_error);
  }
  valid_ = GEOSisValid_r(h, impl_->geom) == 1;
  char* t = GEOSGeomType_r(h, impl_->geom);
  if (t != nullptr) {
    type_ = t;
    GEOSFree_r(h, t);
  }
  impl_->prep = GEOSPrepare_r(h, impl_->geom);
  // Ép GEOS dựng chỉ mục điểm-trong-vùng ngay (lazy ở truy vấn đầu tiên), để thời gian dựng không lẫn vào phép đo truy vấn.
  if (!poly.rings.empty() && !poly.rings[0].empty())  // điểm nằm trong hộp bao => GEOS phải dựng bộ định vị thật
    GEOSPreparedIntersectsXY_r(h, impl_->prep, poly.rings[0][0].x, poly.rings[0][0].y);
}

GeosBaseline::~GeosBaseline() {
  if (impl_ == nullptr) return;
  if (impl_->prep) GEOSPreparedGeom_destroy_r(impl_->ctx, impl_->prep);
  if (impl_->geom) GEOSGeom_destroy_r(impl_->ctx, impl_->geom);
  if (impl_->ctx) GEOS_finish_r(impl_->ctx);
  delete impl_;
}

bool GeosBaseline::contains(Point p) const { return GEOSPreparedIntersectsXY_r(impl_->ctx, impl_->prep, p.x, p.y) == 1; }

void GeosBaseline::contains_batch(const double* lon, const double* lat, std::size_t n, std::uint8_t* out) const {
  GEOSContextHandle_t h = impl_->ctx;
  const GEOSPreparedGeometry* prep = impl_->prep;
  for (std::size_t i = 0; i < n; ++i) out[i] = GEOSPreparedIntersectsXY_r(h, prep, lon[i], lat[i]) == 1 ? 1 : 0;
}

std::string GeosBaseline::version() { return GEOSversion(); }

}  // namespace pip
