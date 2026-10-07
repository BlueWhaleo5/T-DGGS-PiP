//! Kernel Stage 2 (hình học chính xác trong ô biên): port của include/pip/index/stage2_kernel.hpp.
//!
//! Mỗi cạnh (x0 <= x1) đảo parity khi x0 <= px < x1, cạnh không đứng và p nằm DƯỚI đường thẳng của cạnh (orient2d < 0); p nằm trên
//! cạnh => thuộc đa giác. Đường SIMD dùng bộ lọc tĩnh của Shewchuk theo từng lane; lane «không chắc» (điểm suy biến) đi đường chính
//! xác vô hướng `orient2d_adaptive`. Mọi phép nhân/trừ là IEEE riêng lẻ (Rust không gộp FMA), nên quyết định của bộ lọc giống hệt bản C++.

use crate::exact::{orient2d_adaptive, Point, CCW_ERR_BOUND_A};
use std::arch::x86_64::*;

/// Số double đệm cuối mỗi mảng SoA (lane cuối có thể tải quá cạnh cuối, bị che bằng mặt nạ).
pub const SIMD_SLACK: usize = 8;
/// Danh sách <= HYBRID_PREFIX khe chạy không rẽ nhánh theo dữ liệu (kernel lai, §12.4 của spec C++).
pub const HYBRID_PREFIX: usize = 16;

pub type ScanFn = unsafe fn(*const f64, *const f64, *const f64, *const f64, usize, f64, f64, bool) -> bool;

/// Gợi ý nhánh hiếm cho LLVM (tương đương __builtin_expect(x, 0) của bản C++).
#[cold]
#[inline(never)]
pub fn cold() {}

#[inline(always)]
fn edge_apply(o: i32, ax: f64, ay: f64, bx: f64, by: f64, px: f64, py: f64, parity: &mut bool) -> bool {
    if o == 0 && py >= cmin(ay, by) && py <= cmax(ay, by) {
        return true; // nằm trên cạnh
    }
    if o < 0 && ax != bx && px < bx {
        *parity = !*parity; // nửa mở [x0, x1)
    }
    false
}

/// std::min / std::max của C++ (trả đối số đầu khi bằng nhau).
#[inline(always)]
pub fn cmin(a: f64, b: f64) -> f64 {
    if b < a {
        b
    } else {
        a
    }
}
#[inline(always)]
pub fn cmax(a: f64, b: f64) -> f64 {
    if a < b {
        b
    } else {
        a
    }
}

/// Cạnh mà bộ lọc tĩnh không quyết được: đường chính xác (orient2d_adaptive). Hiếm: chỉ điểm suy biến (trùng đỉnh, nằm trên cạnh).
#[cold]
#[inline(never)]
pub fn edge_unsure_pts(ax: f64, ay: f64, bx: f64, by: f64, px: f64, py: f64, parity: &mut bool) -> bool {
    if px < ax || px > bx {
        return false;
    }
    let o = orient2d_adaptive(Point { x: ax, y: ay }, Point { x: bx, y: by }, Point { x: px, y: py });
    edge_apply(o, ax, ay, bx, by, px, py, parity)
}

/// Một cạnh, bộ lọc tĩnh nội tuyến trước, chỉ khi không chắc mới gọi đường chính xác. Trả true nếu p nằm trên cạnh.
#[inline(always)]
pub fn edge_filtered(ax: f64, ay: f64, bx: f64, by: f64, px: f64, py: f64, parity: &mut bool) -> bool {
    if px < ax || px > bx {
        return false;
    }
    let dl = (ax - px) * (by - py);
    let dr = (ay - py) * (bx - px);
    let det = dl - dr;
    if det.abs() > CCW_ERR_BOUND_A * (dl.abs() + dr.abs()) {
        if det < 0.0 && ax != bx && px < bx {
            *parity = !*parity;
        }
        return false;
    }
    edge_unsure_pts(ax, ay, bx, by, px, py, parity)
}

/// Hai cạnh nhúng liền nhau e[0..4], e[4..8] cùng lúc bằng SSE2 (đường gọn §12.4): bit 0 = parity của hai bit đảo, bit 1 = có cạnh
/// KHÔNG CHẮC. Cùng dãy phép IEEE với bản C++; e phải căn 16 byte.
///
/// # Safety
/// `e` trỏ tới 8 double căn 16 byte.
#[inline(always)]
pub unsafe fn edge_flags2(e: *const f64, px: f64, py: f64) -> u32 {
    let a0 = _mm_load_pd(e);
    let a1 = _mm_load_pd(e.add(2));
    let b0 = _mm_load_pd(e.add(4));
    let b1 = _mm_load_pd(e.add(6));
    let ax = _mm_unpacklo_pd(a0, b0);
    let ay = _mm_unpackhi_pd(a0, b0);
    let bx = _mm_unpacklo_pd(a1, b1);
    let by = _mm_unpackhi_pd(a1, b1);
    let vpx = _mm_set1_pd(px);
    let vpy = _mm_set1_pd(py);
    let absm = _mm_castsi128_pd(_mm_set1_epi64x(0x7fff_ffff_ffff_ffff));
    let active = _mm_and_pd(_mm_cmpge_pd(vpx, ax), _mm_cmple_pd(vpx, bx));
    let dl = _mm_mul_pd(_mm_sub_pd(ax, vpx), _mm_sub_pd(by, vpy));
    let dr = _mm_mul_pd(_mm_sub_pd(ay, vpy), _mm_sub_pd(bx, vpx));
    let det = _mm_sub_pd(dl, dr);
    let bound = _mm_mul_pd(_mm_set1_pd(CCW_ERR_BOUND_A), _mm_add_pd(_mm_and_pd(dl, absm), _mm_and_pd(dr, absm)));
    let certain = _mm_cmpgt_pd(_mm_and_pd(det, absm), bound);
    let below = _mm_and_pd(_mm_and_pd(_mm_cmplt_pd(det, _mm_setzero_pd()), _mm_cmpneq_pd(ax, bx)), _mm_cmplt_pd(vpx, bx));
    let t = _mm_movemask_pd(_mm_and_pd(_mm_and_pd(active, certain), below)) as u32;
    let u = _mm_movemask_pd(_mm_andnot_pd(certain, active)) as u32;
    ((t ^ (t >> 1)) & 1) | if u != 0 { 2 } else { 0 }
}

/// Đường vô hướng (máy không có AVX2): bộ lọc tĩnh từng cạnh, cùng quyết định với kernel SIMD.
///
/// # Safety
/// Bốn mảng có ít nhất n phần tử.
pub unsafe fn scan_filtered(x0: *const f64, y0: *const f64, x1: *const f64, y1: *const f64, n: usize, px: f64, py: f64, parity: bool) -> bool {
    let mut parity = parity;
    for i in 0..n {
        if edge_filtered(*x0.add(i), *y0.add(i), *x1.add(i), *y1.add(i), px, py, &mut parity) {
            return true;
        }
    }
    parity
}

#[inline(always)]
unsafe fn abs4(a: __m256d) -> __m256d {
    _mm256_andnot_pd(_mm256_set1_pd(-0.0), a)
}

/// Kernel «Skip» (Pha 4): 4 cạnh / vector, bỏ qua nhóm không cạnh nào phủ px.
///
/// # Safety
/// CPU có AVX2 + FMA; bốn mảng có ít nhất n + 3 phần tử đọc được (đệm SIMD_SLACK).
#[target_feature(enable = "avx2,fma")]
#[inline]
pub unsafe fn scan_avx2(x0: *const f64, y0: *const f64, x1: *const f64, y1: *const f64, n: usize, px: f64, py: f64, parity: bool) -> bool {
    let vpx = _mm256_set1_pd(px);
    let vpy = _mm256_set1_pd(py);
    let vbound = _mm256_set1_pd(CCW_ERR_BOUND_A);
    let vzero = _mm256_set1_pd(0.0);
    let iota = _mm256_setr_pd(0.0, 1.0, 2.0, 3.0);
    let mut crossings = 0u32;
    let mut i = 0usize;
    while i < n {
        let ax = _mm256_loadu_pd(x0.add(i));
        let bx = _mm256_loadu_pd(x1.add(i));
        let mut active = _mm256_and_pd(_mm256_cmp_pd::<_CMP_GE_OQ>(vpx, ax), _mm256_cmp_pd::<_CMP_LE_OQ>(vpx, bx));
        if n - i < 4 {
            active = _mm256_and_pd(active, _mm256_cmp_pd::<_CMP_LT_OQ>(iota, _mm256_set1_pd((n - i) as f64)));
        }
        let am = _mm256_movemask_pd(active) as u32;
        if am == 0 {
            i += 4;
            continue;
        }
        let ay = _mm256_loadu_pd(y0.add(i));
        let by = _mm256_loadu_pd(y1.add(i));
        let dl = _mm256_mul_pd(_mm256_sub_pd(ax, vpx), _mm256_sub_pd(by, vpy));
        let dr = _mm256_mul_pd(_mm256_sub_pd(ay, vpy), _mm256_sub_pd(bx, vpx));
        let det = _mm256_sub_pd(dl, dr);
        let bound = _mm256_mul_pd(vbound, _mm256_add_pd(abs4(dl), abs4(dr)));
        let certain = _mm256_cmp_pd::<_CMP_GT_OQ>(abs4(det), bound);
        let below = _mm256_and_pd(
            _mm256_cmp_pd::<_CMP_LT_OQ>(det, vzero),
            _mm256_and_pd(_mm256_cmp_pd::<_CMP_NEQ_UQ>(ax, bx), _mm256_cmp_pd::<_CMP_LT_OQ>(vpx, bx)),
        );
        crossings += (_mm256_movemask_pd(_mm256_and_pd(_mm256_and_pd(active, certain), below)) as u32).count_ones();
        let mut unsure = am & !(_mm256_movemask_pd(certain) as u32) & 0xF;
        while unsure != 0 {
            let j = i + unsure.trailing_zeros() as usize;
            unsure &= unsure - 1;
            let mut flip = false;
            if edge_unsure_pts(*x0.add(j), *y0.add(j), *x1.add(j), *y1.add(j), px, py, &mut flip) {
                return true;
            }
            crossings += flip as u32;
        }
        i += 4;
    }
    parity ^ ((crossings & 1) != 0)
}

/// Kernel lai (hướng 2b, §12.4): danh sách <= HYBRID_PREFIX khe tính đủ mọi nhóm, không rẽ nhánh theo dữ liệu; dài hơn như Skip.
///
/// # Safety
/// Như `scan_avx2`.
#[target_feature(enable = "avx2,fma")]
pub unsafe fn scan_avx2_hybrid(x0: *const f64, y0: *const f64, x1: *const f64, y1: *const f64, n: usize, px: f64, py: f64, parity: bool) -> bool {
    if n > HYBRID_PREFIX {
        return scan_avx2(x0, y0, x1, y1, n, px, py, parity);
    }
    let vpx = _mm256_set1_pd(px);
    let vpy = _mm256_set1_pd(py);
    let vbound = _mm256_set1_pd(CCW_ERR_BOUND_A);
    let vzero = _mm256_set1_pd(0.0);
    let iota = _mm256_setr_pd(0.0, 1.0, 2.0, 3.0);
    let vstep = _mm256_set1_pd(4.0);
    let mut left = _mm256_set1_pd(n as f64); // lane j hợp lệ khi j < left
    let mut odd = 0u32; // XOR các mặt nạ đảo parity
    let mut i = 0usize;
    while i < n {
        let ax = _mm256_loadu_pd(x0.add(i));
        let bx = _mm256_loadu_pd(x1.add(i));
        let active = _mm256_and_pd(
            _mm256_and_pd(_mm256_cmp_pd::<_CMP_GE_OQ>(vpx, ax), _mm256_cmp_pd::<_CMP_LE_OQ>(vpx, bx)),
            _mm256_cmp_pd::<_CMP_LT_OQ>(iota, left),
        );
        left = _mm256_sub_pd(left, vstep);
        let ay = _mm256_loadu_pd(y0.add(i));
        let by = _mm256_loadu_pd(y1.add(i));
        let dl = _mm256_mul_pd(_mm256_sub_pd(ax, vpx), _mm256_sub_pd(by, vpy));
        let dr = _mm256_mul_pd(_mm256_sub_pd(ay, vpy), _mm256_sub_pd(bx, vpx));
        let det = _mm256_sub_pd(dl, dr);
        let bound = _mm256_mul_pd(vbound, _mm256_add_pd(abs4(dl), abs4(dr)));
        let certain = _mm256_cmp_pd::<_CMP_GT_OQ>(abs4(det), bound);
        let below = _mm256_and_pd(
            _mm256_cmp_pd::<_CMP_LT_OQ>(det, vzero),
            _mm256_and_pd(_mm256_cmp_pd::<_CMP_NEQ_UQ>(ax, bx), _mm256_cmp_pd::<_CMP_LT_OQ>(vpx, bx)),
        );
        odd ^= _mm256_movemask_pd(_mm256_and_pd(_mm256_and_pd(active, certain), below)) as u32;
        let mut unsure = (_mm256_movemask_pd(active) as u32) & !(_mm256_movemask_pd(certain) as u32) & 0xF;
        while unsure != 0 {
            let j = i + unsure.trailing_zeros() as usize;
            unsure &= unsure - 1;
            let mut flip = false;
            if edge_unsure_pts(*x0.add(j), *y0.add(j), *x1.add(j), *y1.add(j), px, py, &mut flip) {
                return true;
            }
            odd ^= flip as u32;
        }
        i += 4;
    }
    parity ^ ((odd.count_ones() & 1) != 0)
}
