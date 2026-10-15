#pragma once
#include <algorithm>
#include <cstddef>
#include <cstdint>

#include "pip/core/types.hpp"

namespace pip {

struct CoarseView;  // lưới thô (định nghĩa bên dưới)

namespace enc {
// Hằng số theo độ phân giải của kernel front end (make_kernel_params, h3_encoder_kernel.hpp).
struct KernelParams {
  const double* tab;  // &h3tab::kTab[lop][0][0]: 9 hàng x 20 mặt (c, P, Q)
  double scale;       // S_res
  double eps_a;       // Ka·u·S
  double eps_b;       // Kb·u·S
};
// Hằng và bảng tra theo res dùng chung cho cả lô trong phần hoàn tất ô: ô gốc + xoay (h3_encoder.cpp).
struct FinishCtx {
  explicit FinishCtx(int res);
  int res;
  int first_chunk;
  std::uint64_t fill;
  std::uint64_t header;  // chế độ + độ phân giải, chữ số = 7
  const void* base;      // BaseLut
  const void* rot;       // RotLut
};
// Front end theo ISA: (lon, lat) -> (mặt, I, J, cờ); n là bội của số lane của backend.
using FrontFn = void (*)(const KernelParams&, const double*, const double*, std::size_t, std::int32_t*, std::int32_t*,
                         std::int32_t*, std::uint8_t*, double*, double*, double*);
// Lưới thô (§17): tham số của kernel float32 (make_coarse_params, h3_coarse_kernel.hpp) và res tối đa còn dùng được (đơn vị ô mịn phải lớn hơn
// sai số float của vị trí).
inline constexpr int kCoarseMaxRes = 12;
struct CoarseParams {
  const float* tab;  // bảng (c, P, Q) dạng float của lớp res, bố cục như KernelParams::tab
  float scale;       // S_(res-2) = S_res / 7
  float gap;         // ngưỡng best - second: điểm cách biên mặt icosahedron đủ xa để được tra lưới thô
};
// Đầu ra của kernel lưới thô (n điểm, n là bội của 8). Dạng «thô» (face, ib, jb, ok): mặt, ô res-2 gần nhất (I, J) và cờ tra được của từng điểm
// (ok = 0: không tra được, Ib = Jb = 0). Dạng «hợp nhất» (res, unres): kernel tra luôn lưới thô và ghi kết quả 0/1 của từng điểm (res, 8 byte mỗi
// vector; chỉ có nghĩa với điểm đã giải quyết) cùng mặt nạ lane CHƯA giải quyết (unres, 1 byte mỗi vector, bit l = lane l).
struct CoarseOut {
  std::int32_t* face = nullptr;
  std::int32_t* ib = nullptr;
  std::int32_t* jb = nullptr;
  std::uint8_t* ok = nullptr;
  std::uint8_t* res = nullptr;
  std::uint8_t* unres = nullptr;
};
using CoarseFn = void (*)(const CoarseParams&, const CoarseView*, const double*, const double*, std::size_t, const CoarseOut&);
// Vòng chữ số vector (h3_digits_kernel.hpp); n là bội của số lane số nguyên (1 / 8 / 16).
using DigitsFn = void (*)(int res, const std::int32_t* a, const std::int32_t* b, std::size_t n, std::uint32_t* dlo,
                          std::uint32_t* dhi, std::int32_t* a0, std::int32_t* b0);
}  // namespace enc

// Lưới thô (§17): nhìn KHÔNG sở hữu vào raster trạng thái của các ô res-2 (một ô thô = một khối chữ số của TriStateIndex) trên lưới hex2d
// của từng mặt icosahedron. Ô (I, J) của mặt f có trạng thái kOut (cả 7 khối quanh nó vắng mặt trong bảng khối), kIn (cả 7 khối đầy,
// 49 ô Cin) hoặc kMixed. Mỗi mặt có một cửa sổ chữ nhật (I, J) với hàng/cột ngoài cùng luôn là kOut; tọa độ ngoài cửa sổ được kẹp
// vào hàng/cột đó, nên tra cứu không rẽ nhánh. Mặt không có khối nào dùng cửa sổ 1×1 trỏ vào ô 0 (luôn kOut).
struct CoarseView {
  enum : unsigned { kOut = 0, kIn = 1, kMixed = 2 };
  struct Win {
    std::int32_t i0, j0;   // tọa độ của ô đầu tiên (góc dưới trái) của cửa sổ
    std::uint32_t w, h;    // kích thước cửa sổ (>= 1)
    std::uint32_t off;     // chỉ số ô đầu tiên trong `bits` (ô 0 của `bits` dành cho cửa sổ rỗng)
  };
  const Win* win = nullptr;              // [20]
  const std::uint32_t* bits = nullptr;   // 2 bit mỗi ô, 16 ô mỗi từ; ô (u, v) của cửa sổ ở chỉ số off + v·w + u
  // Cùng cửa sổ dưới dạng float cho kernel vector (mọi giá trị là số nguyên < 2^24 nên chính xác), 6 hàng × 24 (đệm 0): i0, j0, w-1, h-1, w, off theo mặt.
  const float* wtab = nullptr;

  unsigned state(int face, std::int32_t I, std::int32_t J) const {
    const Win& W = win[face];
    const std::uint32_t u = std::min(static_cast<std::uint32_t>(I) - static_cast<std::uint32_t>(W.i0), W.w - 1U);  // số học không dấu: ngoài cửa sổ -> kẹp
    const std::uint32_t v = std::min(static_cast<std::uint32_t>(J) - static_cast<std::uint32_t>(W.j0), W.h - 1U);
    const std::uint32_t idx = W.off + v * W.w + u;
    return (bits[idx >> 4] >> ((idx & 15U) << 1)) & 3U;
  }
};

// (mặt, I, J) của tâm ô c trên lưới hex2d của mặt chứa tâm ô, đúng quy ước của front end (ijk chuẩn hóa: I = i - k, J = j - k).
// Trả false nếu c không phải ô H3 hợp lệ. Dùng để dựng lưới thô từ các khối của bảng khối.
bool cell_face_ij(CellId c, int& face, std::int32_t& I, std::int32_t& J);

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
// latLngToCell của libh3 trên miền lon [-180, 180] × lat [-90, 90] (điểm gần biên ô / biên mặt / tâm mặt được giao cho libh3; xem
// h3_encoder_kernel.hpp). Ngoài miền (kể cả NaN / Inf) trả 0, còn latLngToCell quấn kinh độ (§19). Phần lượng giác (sin/cos/acos/atan2/tan) của libh3 được thay bằng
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

  // out[i] = 0 nếu điểm nằm ngoài lon [-180, 180] × lat [-90, 90] hoặc là NaN / Inf (§19).
  void encode(const double* lon_deg, const double* lat_deg, std::size_t n, CellId* out,
              EncodeStats* stats = nullptr) const;
  void encode(const Point* pts, std::size_t n, CellId* out, EncodeStats* stats = nullptr) const;
  CellId encode_one(Point p) const;

  // Chỉ phần "front end" (lượng giác + chiếu + làm tròn lục giác), không ghép chữ số: dùng cho
  // benchmark/ablation và test. n có thể bất kỳ. Mọi mảng đầu ra có n phần tử.
  void front_end(const double* lon_deg, const double* lat_deg, std::size_t n, std::int32_t* face, std::int32_t* I,
                 std::int32_t* J, std::uint8_t* flags) const;

  // §17: như encode(), nhưng điểm có ô thô (res-2) chắc chắn trong / ngoài trong `cv` được giải quyết NGAY bằng một pass float32 rẻ (không tính
  // front end double, chữ số H3, ô gốc, và không cần tra bảng khối): resolved[k] = 0/1 là kết quả của điểm k đó. Điểm còn lại được mã hóa chính
  // xác như encode(): chỉ số của chúng (tăng dần) ở sel[0..u) và cell id ở cells[0..u), với u là giá trị trả về. resolved cần n phần tử; sel,
  // cells cần n phần tử. Yêu cầu coarse_supported().
  std::size_t encode_coarse(const double* lon_deg, const double* lat_deg, std::size_t n, const CoarseView& cv, std::uint8_t* resolved,
                            std::uint32_t* sel, CellId* cells) const;
  // Lưới thô dùng được khi CPU có AVX2 (kernel float32 8 lane; máy AVX-512 dùng chung) và 2 ≤ res ≤ kCoarseMaxRes.
  bool coarse_supported() const { return res_ >= 2 && res_ <= enc::kCoarseMaxRes && coarse_fn_ != nullptr; }
  // Biên an toàn giữa điểm và biên mặt icosahedron (đơn vị hex2d của res) để điểm được tra lưới thô; mặc định enc::kCoarseSeamUnits.
  // Chỉ dùng để thử nghiệm / chỉnh: nhỏ hơn mức tối thiểu của §17.2 làm lưới thô trả sai.
  void set_coarse_seam_units(double units);
  // Pass lưới thô: (mặt, Ib, Jb) của ô res-2 gần nhất của điểm và ok (xem enc::CoarseFn). n bất kỳ; yêu cầu coarse_supported().
  void front_end_coarse(const double* lon_deg, const double* lat_deg, std::size_t n, std::int32_t* face, std::int32_t* Ib, std::int32_t* Jb,
                        std::uint8_t* ok) const;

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
  void run_coarse(const double* lon, const double* lat, std::size_t n, std::int32_t* face, std::int32_t* Ib, std::int32_t* Jb,
                  std::uint8_t* ok) const;
  // Như run_coarse nhưng tra luôn lưới thô cv: res[k] = kết quả 0/1 (điểm đã giải quyết), unres[g] = mặt nạ lane chưa giải quyết của nhóm 8 điểm g.
  void run_coarse_fused(const double* lon, const double* lat, std::size_t n, const CoarseView& cv, std::uint8_t* res, std::uint8_t* unres) const;
  // Phần sau front end của encode(): vòng chữ số vector + ô gốc, rơi về libh3 khi cần. kSrc: điểm k của lô là điểm src[k] của lon / lat
  // (lô đã nén bởi encode_coarse); ngược lại là điểm k. I và J phải có chỗ đệm tới bội của 16 sau phần tử m - 1.
  template <bool kSrc>
  void finish_run(const std::int32_t* face, std::int32_t* I, std::int32_t* J, const std::uint8_t* flags, const std::uint32_t* src,
                  std::size_t m, const double* lon, const double* lat, CellId* out, EncodeStats* stats, EncodeStats& st) const;

  int res_;
  EncoderBackend backend_;
  DigitAssembly digits_;
  // Hằng số theo res tính MỘT LẦN ở constructor (§16.4) thay vì mỗi lần gọi run_kernel / encode (mỗi khúc 256–512 điểm).
  enc::KernelParams kp_;
  enc::CoarseParams cp_;                         // hằng số của kernel lưới thô (§17)
  enc::FinishCtx fin_;
  std::size_t lanes_ = 1;                        // số lane double của front end
  enc::FrontFn front_ = nullptr;                 // front end theo ISA đã chọn
  enc::CoarseFn coarse_fn_ = nullptr;            // kernel lưới thô float32 dạng thô (AVX2); nullptr nếu CPU không có AVX2 (§17)
  enc::CoarseFn coarse_fused_fn_ = nullptr;      // như trên, dạng hợp nhất (tra luôn lưới thô)
  enc::DigitsFn digits_fn_ = nullptr;            // vòng chữ số theo ISA đã chọn
};

}  // namespace pip
