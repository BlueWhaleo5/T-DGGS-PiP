// Module Python pip_engine._core (Pha 6): pybind11 bọc PolygonJoin.
//   - lon/lat: numpy float64 1 chiều, liên tục => dùng TRỰC TIẾP vùng nhớ, không sao chép (kiểu khác / không liên tục thì
//     pybind11 chuyển đổi một lần — có sao chép; xem docs/spec.md §11);
//   - nhả GIL trong mọi phần chạy C++ (dựng chỉ mục, join, contains) => nhiều luồng Python join song song được;
//   - kết quả trả về là numpy bọc lấy std::vector (capsule giữ vùng nhớ), cũng không sao chép.
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <h3api.h>

#include <cmath>
#include <memory>
#include <mutex>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "pip/dggs/resolution_advisor.hpp"
#include "pip/engine/polygon_join.hpp"

namespace py = pybind11;
using namespace pip;

namespace {

using F64 = py::array_t<double, py::array::c_style | py::array::forcecast>;

template <class T>
py::array_t<T> to_numpy(std::vector<T>&& v) {
  auto* heap = new std::vector<T>(std::move(v));
  py::capsule owner(heap, [](void* p) { delete static_cast<std::vector<T>*>(p); });
  return py::array_t<T>(static_cast<py::ssize_t>(heap->size()), heap->data(), owner);
}

std::pair<const double*, std::size_t> vec1d(const F64& a, const char* what) {
  if (a.ndim() != 1) throw py::value_error(std::string(what) + " phải là mảng 1 chiều");
  return {a.data(), static_cast<std::size_t>(a.size())};
}

// Đa giác Python = dãy vòng; vòng = mảng (k, 2) [lon, lat] độ. Vòng đóng ngầm: nếu đỉnh cuối trùng đỉnh đầu thì bỏ đỉnh cuối.
Polygon to_polygon(const std::vector<F64>& rings, std::size_t which) {
  Polygon poly;
  for (const F64& r : rings) {
    if (r.ndim() != 2 || r.shape(1) != 2)
      throw py::value_error("đa giác " + std::to_string(which) + ": mỗi vòng phải có dạng (k, 2) = [lon, lat]");
    const auto a = r.unchecked<2>();
    std::vector<Point> ring;
    ring.reserve(static_cast<std::size_t>(a.shape(0)));
    for (py::ssize_t i = 0; i < a.shape(0); ++i) ring.push_back({a(i, 0), a(i, 1)});
    if (ring.size() > 1 && ring.front().x == ring.back().x && ring.front().y == ring.back().y) ring.pop_back();
    poly.rings.push_back(std::move(ring));
  }
  return poly;
}

template <class E>
E parse_enum(const std::string& s, std::initializer_list<std::pair<const char*, E>> table, const char* what) {
  for (const auto& [k, v] : table)
    if (s == k) return v;
  throw py::value_error(std::string("giá trị không hợp lệ cho ") + what + ": " + s);
}

const char* path_names[] = {"miss", "interior", "stage1_in", "stage1_out", "stage2", "fallback", "box_violation"};

py::dict metrics_dict(const JoinMetrics& m) {
  py::dict d;
  d["calls"] = m.calls;
  d["points"] = m.points;
  d["points_invalid"] = m.points_invalid;
  d["candidates"] = m.candidates;
  d["pairs"] = m.pairs;
  d["encoded"] = m.encoded;
  d["encode_fallback"] = m.encode_fallback;
  d["sampled"] = m.sampled;
  d["sample_mismatch"] = m.sample_mismatch;
  py::dict paths;
  for (std::size_t i = 0; i < m.path.size(); ++i) paths[path_names[i]] = m.path[i];
  d["paths"] = paths;
  d["seconds_total"] = m.seconds_total;
  d["seconds_filter"] = m.seconds_filter;
  d["seconds_encode"] = m.seconds_encode;
  d["seconds_query"] = m.seconds_query;
  d["seconds_sample"] = m.seconds_sample;
  d["stage1_ratio"] = m.stage1_ratio();
  d["fallback_ratio"] = m.fallback_ratio();
  d["encode_fallback_ratio"] = m.encode_fallback_ratio();
  d["throughput_mpts"] = m.throughput_mpts();
  return d;
}

class PolygonIndex {
 public:
  static std::unique_ptr<PolygonIndex> build(const std::vector<std::vector<F64>>& polygons, std::optional<int> res, const std::string& layout,
                                             const std::string& stage1, const std::string& simd, std::size_t chunk,
                                             unsigned stats_sample_every, double grid_deg, unsigned build_threads,
                                             unsigned query_threads, std::vector<std::string> names, double expected_points,
                                             std::size_t ram_budget_bytes, bool shared) {
    if (polygons.empty()) throw py::value_error("cần ít nhất một đa giác");
    if (!names.empty() && names.size() != polygons.size()) throw py::value_error("names phải có cùng số phần tử với polygons");
    PolygonJoin::Options opt;
    opt.layout = parse_enum<StoreLayout>(layout, {{"fast", StoreLayout::Fast}, {"compact", StoreLayout::Compact}, {"succinct", StoreLayout::Succinct}},
                                         "layout");
    opt.stage1 = parse_enum<Stage1Mode>(stage1, {{"auto", Stage1Mode::Auto}, {"on", Stage1Mode::On}, {"off", Stage1Mode::Off}}, "stage1");
    opt.simd = parse_enum<s2::SimdLevel>(simd,
                                         {{"auto", s2::SimdLevel::Auto},
                                          {"scalar", s2::SimdLevel::Scalar},
                                          {"avx2", s2::SimdLevel::Avx2},
                                          {"avx512", s2::SimdLevel::Avx512}},
                                         "simd");
    opt.chunk = chunk;
    opt.stats_sample_every = stats_sample_every;
    opt.grid_deg = grid_deg;
    opt.build_threads = build_threads;
    opt.query_threads = query_threads;
    opt.auto_expected_points = expected_points;
    opt.auto_ram_budget_bytes = ram_budget_bytes;
    opt.shared = shared;
    if (res && (*res < 0 || *res > 15)) throw py::value_error("res phải là None (tự chọn) hoặc trong [0, 15]");
    std::vector<Polygon> polys;
    polys.reserve(polygons.size());
    for (std::size_t i = 0; i < polygons.size(); ++i) polys.push_back(to_polygon(polygons[i], i));
    auto out = std::make_unique<PolygonIndex>();
    if (names.empty())
      for (std::size_t i = 0; i < polygons.size(); ++i) names.push_back(std::to_string(i));
    out->names_ = std::move(names);
    {
      py::gil_scoped_release nogil;
      (void)s2::resolve(opt.simd);  // ném lỗi sớm nếu mức SIMD yêu cầu không có trên CPU này
      out->j_ = std::make_unique<PolygonJoin>(std::move(polys), res.value_or(-1), opt);
    }
    return out;
  }

  py::tuple join(const F64& lon, const F64& lat, std::optional<unsigned> threads,
                 const std::optional<py::array_t<std::uint64_t, py::array::c_style | py::array::forcecast>>& cells) {
    const auto [x, n] = vec1d(lon, "lon");
    const auto [y, m] = vec1d(lat, "lat");
    if (n != m) throw py::value_error("lon và lat phải cùng độ dài");
    const std::uint64_t* pre = nullptr;
    if (cells) {
      if (cells->ndim() != 1 || static_cast<std::size_t>(cells->shape(0)) != n) throw py::value_error("cells phải 1-D và cùng độ dài với lon / lat");
      pre = cells->data();
      for (std::size_t i = 0; i < n; ++i)  // ô mã sẵn phải ở đúng độ phân giải của chỉ mục (bit 52–55 của mã H3)
        if (static_cast<int>((pre[i] >> 52) & 0xF) != j_->res() && x[i] >= -180.0 && x[i] <= 180.0 && y[i] >= -90.0 && y[i] <= 90.0)
          throw py::value_error("cells[" + std::to_string(i) + "] không ở độ phân giải " + std::to_string(j_->res()) + " của chỉ mục");
    }
    PolygonJoin::Pairs pairs;
    JoinMetrics jm;
    {
      py::gil_scoped_release nogil;
      j_->join(x, y, n, pairs, &jm, threads, pre);
      std::lock_guard<std::mutex> lk(mu_);
      total_.merge(jm);
    }
    return py::make_tuple(to_numpy(std::move(pairs.point)), to_numpy(std::move(pairs.poly)));
  }

  py::object contains(std::size_t poly, const F64& lon, const F64& lat, const std::string& method, std::optional<unsigned> threads) const {
    const auto [x, n] = vec1d(lon, "lon");
    const auto [y, m] = vec1d(lat, "lat");
    if (n != m) throw py::value_error("lon và lat phải cùng độ dài");
    if (poly >= j_->size()) throw py::index_error("chỉ số đa giác ngoài phạm vi");
    const auto meth = parse_enum<PolygonJoin::Method>(
        method, {{"tristate", PolygonJoin::Method::TriState}, {"exact", PolygonJoin::Method::Exact}, {"juhasz", PolygonJoin::Method::Juhasz}},
        "method");
    std::vector<std::uint8_t> out(n);
    {
      py::gil_scoped_release nogil;
      j_->contains(poly, x, y, n, out.data(), meth, threads);
    }
    return to_numpy(std::move(out)).attr("view")("bool");
  }

  py::dict stats() const {
    std::lock_guard<std::mutex> lk(mu_);
    return metrics_dict(total_);
  }
  void reset_stats() {
    std::lock_guard<std::mutex> lk(mu_);
    total_ = JoinMetrics{};
  }

  py::dict info(std::size_t i) const {
    if (i >= j_->size()) throw py::index_error("chỉ số đa giác ngoài phạm vi");
    const BuildStats& s = j_->stats(i);
    const BBox& b = j_->bbox(i);
    py::dict d;
    d["name"] = names_[i];
    d["n_rings"] = j_->polygon(i).rings.size();
    d["n_vertices"] = j_->polygon(i).num_vertices();
    d["bbox"] = py::make_tuple(b.xmin, b.ymin, b.xmax, b.ymax);
    d["res"] = s.res;
    d["delta_deg"] = s.delta_deg;
    d["n_interior"] = s.n_interior;
    d["n_boundary"] = s.n_boundary;
    d["n_fallback"] = s.n_fallback;
    d["n_blocks"] = s.n_blocks;
    d["build_seconds"] = s.build_seconds;
    d["memory_bytes"] = j_->index_bytes(i);
    return d;
  }

  // Ô Cin (trạng thái 1) và Cbound (trạng thái 2) của một đa giác; Cout không lưu (mọi ô còn lại).
  py::tuple cells(std::size_t i) const {
    if (i >= j_->size()) throw py::index_error("chỉ số đa giác ngoài phạm vi");
    std::vector<std::uint64_t> c;
    std::vector<std::uint8_t> st;
    {
      py::gil_scoped_release nogil;
      j_->for_each_cell_of(i, [&](CellId x, std::uint8_t s) {
        c.push_back(x);
        st.push_back(s);
      });
    }
    return py::make_tuple(to_numpy(std::move(c)), to_numpy(std::move(st)));
  }

  std::size_t size() const { return j_->size(); }
  int res() const { return j_->res(); }
  const std::vector<std::string>& names() const { return names_; }
  double build_seconds() const { return j_->build_seconds(); }
  unsigned query_threads() const { return j_->options().query_threads; }
  std::size_t memory_bytes() const { return j_->memory_bytes(); }
  bool shared() const { return j_->shared_enabled(); }
  std::string simd() const {
    const auto& o = j_->options();
    return s2::name(s2::resolve(o.simd));
  }

 private:
  std::unique_ptr<PolygonJoin> j_;
  std::vector<std::string> names_;
  mutable std::mutex mu_;
  JoinMetrics total_;
};

}  // namespace

PYBIND11_MODULE(_core, m) {
  m.doc() = "pip_engine: join điểm-trong-đa-giác chính xác trên chỉ mục Tri-State H3 (C++20, AVX2/AVX-512)";

  py::class_<PolygonIndex>(m, "PolygonIndex")
      .def_static("build", &PolygonIndex::build, py::arg("polygons"), py::arg("res"), py::kw_only(), py::arg("layout") = "succinct",
                  py::arg("stage1") = "auto", py::arg("simd") = "auto", py::arg("chunk") = std::size_t{1} << 13,
                  py::arg("stats_sample_every") = 32U, py::arg("grid_deg") = 1.0, py::arg("build_threads") = 0U,
                  py::arg("query_threads") = 1U, py::arg("names") = std::vector<std::string>{}, py::arg("expected_points") = 1e6,
                  py::arg("ram_budget_bytes") = std::size_t{0}, py::arg("shared") = true,
                  "Dựng chỉ mục cho danh sách đa giác; mỗi đa giác là danh sách vòng (k, 2) [lon, lat] độ (chẵn-lẻ: vòng sau là lỗ). "
                  "query_threads: số luồng mặc định của join / contains (1 = một luồng; 0 = mọi luồng phần cứng). res = None: tự chọn res "
                  "bằng mô hình chi phí (§27) cho expected_points điểm và ngân sách bộ nhớ ram_budget_bytes (0 = không giới hạn); xem .res. "
                  "shared (§28, chỉ layout succinct): join qua bảng ô dùng chung cho mọi đa giác; False = chỉ mục riêng từng đa giác + lưới lọc.")
      .def("join", &PolygonIndex::join, py::arg("lon"), py::arg("lat"), py::kw_only(), py::arg("threads") = py::none(),
           py::arg("cells") = py::none(),
           "Join mọi điểm với mọi đa giác -> (pt_idx int64, poly_id int32); điểm NaN / ngoài miền bị bỏ qua. threads: None = query_threads "
           "của chỉ mục, 0 = mọi luồng phần cứng, k = k luồng; kết quả (cả thứ tự) không phụ thuộc số luồng. cells: mã ô H3 đã tính sẵn "
           "(latlng_to_cell cùng res) của từng điểm → bỏ qua bước mã hóa (pre-indexed Level 1); kết quả giống hệt khi không truyền.")
      .def("contains", &PolygonIndex::contains, py::arg("poly_id"), py::arg("lon"), py::arg("lat"), py::arg("method") = "tristate",
           py::kw_only(), py::arg("threads") = py::none(),
           "Mặt nạ bool: điểm thuộc đa giác poly_id. method = tristate | exact (ground truth) | juhasz (tâm ô, không exact). threads: như join.")
      .def("stats", &PolygonIndex::stats, "Bộ đếm cộng dồn qua mọi lời gọi join (metrics.hpp).")
      .def("reset_stats", &PolygonIndex::reset_stats)
      .def("info", &PolygonIndex::info, py::arg("poly_id"))
      .def("cells", &PolygonIndex::cells, py::arg("poly_id"), "(cell_ids uint64, state uint8: 1 = Cin, 2 = Cbound)")
      .def_property_readonly("size", &PolygonIndex::size)
      .def_property_readonly("res", &PolygonIndex::res)
      .def_property_readonly("names", &PolygonIndex::names)
      .def_property_readonly("build_seconds", &PolygonIndex::build_seconds)
      .def_property_readonly("query_threads", &PolygonIndex::query_threads)
      .def_property_readonly("memory_bytes", &PolygonIndex::memory_bytes)
      .def_property_readonly("simd", &PolygonIndex::simd)
      .def_property_readonly("shared", &PolygonIndex::shared)
      .def("__len__", &PolygonIndex::size);

  m.def(
      "latlng_to_cell",
      [](const F64& lon, const F64& lat, int res) {
        const auto [x, n] = vec1d(lon, "lon");
        const auto [y, k] = vec1d(lat, "lat");
        if (n != k) throw py::value_error("lon và lat phải cùng độ dài");
        if (res < 0 || res > 15) throw py::value_error("res phải trong [0, 15]");
        std::vector<std::uint64_t> out(n);
        {
          py::gil_scoped_release nogil;
          const H3VecEncoder enc(res);
          enc.encode(x, y, n, out.data());
        }
        return to_numpy(std::move(out));
      },
      py::arg("lon"), py::arg("lat"), py::arg("res"), "Mã ô H3 bằng encoder vector của engine (khớp libh3 từng bit).");

  m.def(
      "cell_boundaries",
      [](const py::array_t<std::uint64_t, py::array::c_style | py::array::forcecast>& cells) {
        py::list out;
        const auto c = cells.unchecked<1>();
        for (py::ssize_t i = 0; i < c.shape(0); ++i) {
          CellBoundary cb;
          if (cellToBoundary(static_cast<H3Index>(c(i)), &cb) != E_SUCCESS) throw py::value_error("cell id H3 không hợp lệ");
          py::array_t<double> ring({static_cast<py::ssize_t>(cb.numVerts), py::ssize_t{2}});
          auto r = ring.mutable_unchecked<2>();
          for (int k = 0; k < cb.numVerts; ++k) {
            r(k, 0) = radsToDegs(cb.verts[k].lng);
            r(k, 1) = radsToDegs(cb.verts[k].lat);
          }
          out.append(ring);
        }
        return out;
      },
      py::arg("cells"), "Đỉnh biên (lon, lat) độ của từng ô H3 (libh3 cellToBoundary).");

  m.def(
      "suggest_resolution",
      [](const std::vector<std::vector<F64>>& polygons, double expected_points, unsigned build_threads, unsigned query_threads,
         std::size_t ram_budget_bytes, int min_res, int max_res) {
        if (polygons.empty()) throw py::value_error("cần ít nhất một đa giác");
        std::vector<PolygonShape> shapes;
        for (std::size_t i = 0; i < polygons.size(); ++i) shapes.push_back(measure_shape(to_polygon(polygons[i], i)));
        AdvisorOptions o;
        o.expected_points = expected_points;
        o.build_threads = build_threads;
        o.query_threads = query_threads;
        o.ram_budget_bytes = ram_budget_bytes;
        o.min_res = min_res;
        o.max_res = max_res;
        const ResolutionEstimate e = shapes.size() == 1 ? advise_resolution(shapes[0], o) : advise_resolution(shapes, o);
        py::dict d;
        d["res"] = e.res;
        d["build_seconds"] = e.build_seconds;
        d["query_seconds"] = e.query_seconds;
        d["ram_bytes"] = e.ram_bytes;
        d["n_boundary"] = e.n_boundary;
        d["n_interior"] = e.n_interior;
        return d;
      },
      py::arg("polygons"), py::kw_only(), py::arg("expected_points") = 1e6, py::arg("build_threads") = 0U, py::arg("query_threads") = 1U,
      py::arg("ram_budget_bytes") = std::size_t{0}, py::arg("min_res") = 2, py::arg("max_res") = 12,
      "res H3 cực tiểu hóa thời gian dựng + truy vấn ước lượng (§27) cho danh sách đa giác; expected_points: số điểm trong hộp bao. "
      "Trả dict (res, build_seconds, query_seconds, ram_bytes, n_boundary, n_interior) — ước lượng của mô hình, không phải số đo.");

  m.def(
      "contains_oneshot",
      [](const std::vector<F64>& polygon, const F64& lon, const F64& lat, unsigned threads) {
        const auto [x, n] = vec1d(lon, "lon");
        const auto [y, k] = vec1d(lat, "lat");
        if (n != k) throw py::value_error("lon và lat phải cùng độ dài");
        const Polygon poly = to_polygon(polygon, 0);
        std::vector<std::uint8_t> out(n);
        OneshotStats st;
        {
          py::gil_scoped_release nogil;
          contains_oneshot(poly, x, y, n, out.data(), threads, &st);
        }
        py::dict d;
        d["in_bbox"] = st.in_bbox;
        d["path"] = st.used_index ? "index" : "pip";
        d["res"] = st.res;
        d["pip_ns_per_point"] = st.pip_ns_per_point;
        d["model_total_seconds"] = st.model_total_seconds;
        return py::make_tuple(to_numpy(std::move(out)).attr("view")("bool"), d);
      },
      py::arg("polygon"), py::arg("lon"), py::arg("lat"), py::kw_only(), py::arg("threads") = 1U,
      "Truy vấn một lần chính xác cho một đa giác (không giữ chỉ mục): lọc hộp bao, rồi kiểm exact trực tiếp hoặc dựng Tri-State ở res của "
      "mô hình chi phí, tùy cái nào rẻ hơn (§27). Trả (mask bool, dict: in_bbox, path = pip | index, res, ...).");

  m.def("simd_level", [] { return std::string(s2::name(s2::resolve(s2::SimdLevel::Auto))); },
        "Mức SIMD tự chọn trên CPU này: avx512 | avx2 | scalar.");
  m.def("avx2_supported", &s2::avx2_supported);
  m.def("avx512_supported", &s2::avx512_supported);
}
