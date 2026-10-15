#pragma once
// Hook phục vụ kiểm thử (không dùng trong code sản xuất): sincos theo ISA, ghép chữ số tham chiếu, vòng chữ số vector.
#include <cstddef>
#include <cstdint>

#include "pip/dggs/h3_encoder.hpp"

namespace pip::enc {

// n phải là bội của 4 (AVX2) / 8 (AVX-512); bản scalar nhận n bất kỳ.
void sincos_scalar(const double* x, double* s, double* c, std::size_t n);
// Trả false nếu ISA không khả dụng (chưa biên dịch hoặc CPU thiếu).
bool sincos_avx2(const double* x, double* s, double* c, std::size_t n);
bool sincos_avx512(const double* x, double* s, double* c, std::size_t n);
bool sincos_scalar_fma(const double* x, double* s, double* c, std::size_t n);

// Ghép chữ số bản nhanh vô hướng (Pha 2) cho (mặt, ijk chuẩn hóa, res). Trả 0 nếu đầu vào không hợp lệ.
// Giữ làm tham chiếu để kiểm vòng chữ số vector (đã được kiểm giống hệt `_faceIjkToH3` của libh3).
std::uint64_t fast_face_ijk_to_h3(int face, int i, int j, int k, int res);

// Ô H3 ở độ phân giải res có tâm (I, J) trên lưới hex2d của mặt `face` (chữ ký ngược của cell_face_ij; _faceIjkToH3 của libh3). 0 nếu ngoài miền.
std::uint64_t cell_from_face_ij(int res, int face, int I, int J);

// Chạy vòng chữ số vector của backend `backend` trên n điểm (n là bội của 16). Trả false nếu backend không khả dụng.
bool digits_backend(EncoderBackend backend, int res, const std::int32_t* a, const std::int32_t* b, std::size_t n,
                    std::uint32_t* dlo, std::uint32_t* dhi, std::int32_t* a0, std::int32_t* b0);

// Kiểm phép chia 7 của lane số nguyên của backend: số giá trị sai trong `bad`; trả false nếu backend không khả dụng.
bool div7_check(EncoderBackend backend, std::int64_t limit, std::int64_t& bad);

}  // namespace pip::enc
