#pragma once
#include <cstddef>
#include <cstdint>

#include "pip/core/types.hpp"

namespace pip {

namespace enc {
struct KernelParams;  // h3_encoder_kernel.hpp
// Front end theo ISA: (lon, lat) -> (mặt, I, J, cờ); n là bội của số lane của backend.
using FrontFn = void (*)(const KernelParams&, const double*, const double*, std::size_t, std::int32_t*, std::int32_t*,
                         std::int32_t*, std::uint8_t*, double*, double*, double*);
// Vòng chữ số vector (h3_digits_kernel.hpp); n là bội của số lane số nguyên (1 / 8 / 16).
using DigitsFn = void (*)(int res, const std::int32_t* a, const std::int32_t* b, std::size_t n, std::uint32_t* dlo,
                          std::uint32_t* dhi, std::int32_t* a0, std::int32_t* b0);
}  // namespace enc

// Auto = backend rộng nhất CPU hỗ trợ (AVX-512 > AVX2 > Scalar). Avx512 chỉ chạy được trên CPU có
// avx512f/dq/bw/vl (máy dev Zen 3 không có: kiểm đúng bằng Intel SDE).
// ScalarFma = scalar với FMA phần cứng (chỉ để đo/kiểm thử: đường cơ sở công bằng cho tăng tốc scalar -> SIMD; Auto không chọn).
enum class EncoderBackend { Auto, Scalar, Avx2, Avx512, ScalarFma };

// Cách ghép chữ số H3 (phần số nguyên sau khi đã có mặt + ijk), cả ba cho kết quả giống hệt libh3:
//   Libh3  = _faceIjkToH3 của libh3 (gọi lroundl ở mỗi cấp, nhiều nhánh);
//   Fast   = bản số nguyên thuần vô hướng (Pha 2), từng điểm một;
//   Vector = vòng chữ số vector hóa theo nhiều điểm (Pha 4): 1 phép chia/cấp, SIMD trên 8/16 điểm.
enum class DigitAssembly { Libh3, Fast, Vector };

struct EncodeStats {
  std::uint64_t n = 0;                // số điểm đã mã hóa
  std::uint64_t fb_total = 0;         // số điểm phải gọi libh3 (một điểm chỉ đếm một lần)
  std::uint64_t fb_domain = 0;        // theo nguyên nhân (một điểm có thể thuộc nhiều nguyên nhân)
  std::uint64_t fb_face_tie = 0;
  std::uint64_t fb_hex_boundary = 0;
  std::uint64_t near_center = 0;      // chỉ thống kê: điểm gần tâm mặt icosahedron
  std::uint64_t fb_backend = 0;       // _faceIjkToH3 báo lỗi (không mong đợi)

  double fallback_rate() const { return n ? static_cast<double>(fb_total) / static_cast<double>(n) : 0.0; }
  void merge(const EncodeStats& o) {
    n += o.n; fb_total += o.fb_total; fb_domain += o.fb_domain; fb_face_tie += o.fb_face_tie;
    fb_hex_boundary += o.fb_hex_boundary; near_center += o.near_center; fb_backend += o.fb_backend;
  }
};

// Bộ mã hóa (lon, lat) độ -> H3 cell id ở một độ phân giải cố định, trả về KẾT QUẢ GIỐNG HỆT
// latLngToCell của libh3 (điểm gần biên ô / biên mặt / tâm mặt được giao cho libh3; xem
// h3_encoder_kernel.hpp). Phần lượng giác (sin/cos/acos/atan2/tan) của libh3 được thay bằng
// Cody-Waite + đa thức Chebyshev vector hóa; phần ghép chữ số số nguyên dùng lại _faceIjkToH3.
class H3VecEncoder {
 public:
  explicit H3VecEncoder(int res, EncoderBackend backend = EncoderBackend::Auto,
                        DigitAssembly digits = DigitAssembly::Vector);

  int res() const { return res_; }
  EncoderBackend backend() const { return backend_; }  // backend đã được chọn thực sự
  DigitAssembly digits() const { return digits_; }
  static bool scalar_fma_available();                  // CPU có lệnh FMA (backend ScalarFma)
  static bool avx2_available();                        // đã biên dịch kernel AVX2 và CPU hỗ trợ avx2+fma
  static bool avx512_available();                      // đã biên dịch kernel AVX-512 và CPU hỗ trợ avx512f/dq/bw/vl

  // out[i] = 0 nếu đầu vào không hợp lệ (NaN/Inf) giống latLngToCell trả lỗi.
  void encode(const double* lon_deg, const double* lat_deg, std::size_t n, CellId* out,
              EncodeStats* stats = nullptr) const;
  void encode(const Point* pts, std::size_t n, CellId* out, EncodeStats* stats = nullptr) const;
  CellId encode_one(Point p) const;

  // Chỉ phần "front end" (lượng giác + chiếu + làm tròn lục giác), không ghép chữ số: dùng cho
  // benchmark/ablation và test. n có thể bất kỳ. Mọi mảng đầu ra có n phần tử.
  void front_end(const double* lon_deg, const double* lat_deg, std::size_t n, std::int32_t* face, std::int32_t* I,
                 std::int32_t* J, std::uint8_t* flags) const;

  // Chẩn đoán: giá trị hex2d (x, y), eps, cờ... của kernel cho từng điểm.
  struct Probe {
    std::int32_t face = 0, I = 0, J = 0;
    std::uint8_t flags = 0;
    double x = 0, y = 0, eps = 0;
  };
  void probe(const double* lon_deg, const double* lat_deg, std::size_t n, Probe* out) const;

 private:
  void run_kernel(const double* lon, const double* lat, std::size_t n, std::int32_t* face, std::int32_t* I,
                  std::int32_t* J, std::uint8_t* flags, double* dx, double* dy, double* de) const;

  int res_;
  EncoderBackend backend_;
  DigitAssembly digits_;
  std::size_t lanes_ = 1;                        // số lane double của front end
  enc::FrontFn front_ = nullptr;                 // front end theo ISA đã chọn
  enc::DigitsFn digits_fn_ = nullptr;            // vòng chữ số theo ISA đã chọn
};

}  // namespace pip
