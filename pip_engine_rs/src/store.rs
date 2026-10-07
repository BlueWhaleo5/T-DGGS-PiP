//! Kho ô biên bố cục «Fast» (port phần truy vấn của include/pip/index/fast_boundary_store.hpp).
//!
//! Bản ghi 128 byte = hai dòng cache: dòng 0 = hộp, mặt nạ Stage 1, bộ đếm; dòng 1 = tối đa 2 cạnh nhúng, hoặc (ô nhiều cạnh) thư mục
//! lưới con + nghịch đảo 8/(xmax − xmin), 8/(ymax − ymin). Ô nhiều cạnh có cạnh trong SoA X0/Y0/X1/Y1. Bố cục bản ghi giống hệt từng
//! byte bản C++ (kiểm bằng assert lúc biên dịch ở đây và static_assert phía C++), nên kho được chép nguyên khối từ chỉ mục C++.

use crate::aligned::AlignedVec;
use crate::kernel::{cmax, cold, edge_filtered, edge_flags2, ScanFn};
use std::arch::x86_64::*;
use std::mem::{align_of, offset_of, size_of};

pub const INLINE: u32 = 2;

#[repr(C)]
#[derive(Clone, Copy)]
pub struct SubDir {
    pub base: u32,      // chỉ số cạnh đầu của các danh sách ô con trong SoA
    pub par: u16,       // bit j: parity khởi đầu của ô con j = V·G + U
    pub off: [u16; 17], // CSR: ô con j quét [base + off[j], base + off[j+1])
}

#[repr(C)]
#[derive(Clone, Copy)]
pub struct ManyDir {
    pub sub: SubDir,
    pub inv_w: f64,
    pub inv_h: f64,
}

#[repr(C)]
#[derive(Clone, Copy)]
pub union Tail {
    pub inl: [f64; 8], // ô <= 2 cạnh: [x0,y0,x1,y1] × 2; khe thừa = cạnh lính canh (x0 = +inf, x1 = -inf)
    pub many: ManyDir, // ô > 2 cạnh
}

#[repr(C, align(128))]
#[derive(Clone, Copy)]
pub struct Rec {
    pub xmin: f64,
    pub ymin: f64,
    pub xmax: f64,
    pub ymax: f64,
    pub m_in: u64,
    pub m_out: u64,
    pub n_edges: u32,
    pub ext_off: u32,
    pub u0: u8,
    pub center_in: u8,
    pub sub_g: u8,
    pub reserved: [u8; 5],
    pub tail: Tail,
}

const _: () = {
    assert!(size_of::<Rec>() == 128);
    assert!(align_of::<Rec>() == 128);
    assert!(offset_of!(Rec, m_in) == 32);
    assert!(offset_of!(Rec, n_edges) == 48);
    assert!(offset_of!(Rec, u0) == 56);
    assert!(offset_of!(Rec, sub_g) == 58);
    assert!(offset_of!(Rec, tail) == 64);
    assert!(size_of::<SubDir>() == 40);
    assert!(offset_of!(ManyDir, inv_w) == 40);
    assert!(size_of::<ManyDir>() <= 64);
};

pub const STAGE1_OFF: u8 = 0;
pub const STAGE1_ON: u8 = 1;

// Kết quả bước 1 (đầu truy vấn ô biên): 0/1 dùng thẳng làm kết quả; >= 2 là ca hiếm.
pub const OUT: u32 = 0;
pub const IN: u32 = 1;
pub const BOX_VIOLATION: u32 = 2;
pub const NEED_EXT: u32 = 3;

/// Lát cắt SoA mà bước 2 phải quét: danh sách đầy đủ của ô, hoặc của ô con chứa p.
#[derive(Clone, Copy, Default)]
pub struct Scan {
    pub off: u32,
    pub n: u32,
    pub parity0: u8,
}

pub struct FastStore {
    stage1: u8,
    scan: ScanFn,
    recs: AlignedVec<Rec>,
    x0: AlignedVec<f64>,
    y0: AlignedVec<f64>,
    x1: AlignedVec<f64>,
    y1: AlignedVec<f64>,
}

#[inline(always)]
fn clamp7(v: i32) -> i32 {
    if v < 0 {
        0
    } else if v > 7 {
        7
    } else {
        v
    }
}

/// Hộp con (U, V) của lưới G×G trên hộp ô, s = 8/G: CÙNG phép tính với lúc dựng (subgrid_box_s của C++) nên ra cùng số double.
#[inline(always)]
fn subgrid_box_s(xmin: f64, ymin: f64, xmax: f64, ymax: f64, g: i32, s: i32, uu: i32, vv: i32) -> [f64; 4] {
    let w = (xmax - xmin) / 8.0;
    let h = (ymax - ymin) / 8.0;
    let m = cmax(1e-9 * cmax(xmax - xmin, ymax - ymin), 1e-12);
    let mut r = [
        xmin + ((uu * s) as f64) * w,
        ymin + ((vv * s) as f64) * h,
        xmin + (((uu + 1) * s) as f64) * w,
        ymin + (((vv + 1) * s) as f64) * h,
    ];
    r[0] = if uu == 0 { xmin } else { r[0] - m };
    r[2] = if uu == g - 1 { xmax } else { r[2] + m };
    r[1] = if vv == 0 { ymin } else { r[1] - m };
    r[3] = if vv == g - 1 { ymax } else { r[3] + m };
    r
}

/// Đường chính xác (có rẽ nhánh) cho ô nhúng: dùng khi cạnh nhúng không chắc chắn. Hiếm.
#[cold]
#[inline(never)]
fn stage2_inline_exact(r: &Rec, px: f64, py: f64) -> bool {
    let mut parity = r.u0 != 0;
    // SAFETY: ô <= 2 cạnh luôn dùng vùng inl của union.
    let inl = unsafe { &r.tail.inl };
    for i in 0..r.n_edges as usize {
        let e = &inl[4 * i..4 * i + 4];
        if edge_filtered(e[0], e[1], e[2], e[3], px, py, &mut parity) {
            return true;
        }
    }
    parity
}

impl FastStore {
    /// Chép kho từ dữ liệu đã dẹt hóa (bản ghi 128 byte + 4 mảng SoA gồm cả phần đệm SIMD).
    pub fn from_parts(recs: &[Rec], x0: &[f64], y0: &[f64], x1: &[f64], y1: &[f64], stage1: u8, scan: ScanFn) -> Self {
        Self {
            stage1,
            scan,
            recs: AlignedVec::from_slice(recs),
            x0: AlignedVec::from_slice(x0),
            y0: AlignedVec::from_slice(y0),
            x1: AlignedVec::from_slice(x1),
            y1: AlignedVec::from_slice(y1),
        }
    }

    pub fn len(&self) -> usize {
        self.recs.len()
    }

    pub fn bytes(&self) -> usize {
        self.recs.bytes() + self.x0.bytes() + self.y0.bytes() + self.x1.bytes() + self.y1.bytes()
    }

    #[inline(always)]
    pub fn prefetch(&self, k: usize) {
        // Địa chỉ có thể ngoài mảng khi kho rỗng (k = 0): prefetch không bao giờ gây lỗi trang, và wrapping_add không phải UB.
        let p = self.recs.as_ptr().wrapping_add(k) as *const i8;
        unsafe {
            _mm_prefetch::<_MM_HINT_T0>(p);
            _mm_prefetch::<_MM_HINT_T0>(p.wrapping_add(64));
        }
    }

    #[inline(always)]
    pub fn prefetch_scan(&self, s: &Scan) {
        let o = s.off as usize;
        unsafe {
            _mm_prefetch::<_MM_HINT_T0>(self.x0.as_ptr().wrapping_add(o) as *const i8);
            _mm_prefetch::<_MM_HINT_T0>(self.y0.as_ptr().wrapping_add(o) as *const i8);
            _mm_prefetch::<_MM_HINT_T0>(self.x1.as_ptr().wrapping_add(o) as *const i8);
            _mm_prefetch::<_MM_HINT_T0>(self.y1.as_ptr().wrapping_add(o) as *const i8);
        }
    }

    /// Đường gọn của bước 1 (HeadPath::Lean, §12.4): hộp, Stage 1, lưới con, Stage 2 cho ô <= 2 cạnh. Trả OUT/IN/BOX_VIOLATION/NEED_EXT.
    ///
    /// # Safety
    /// k < len().
    #[inline(always)]
    pub unsafe fn head_lean(&self, k: usize, px: f64, py: f64, scan: &mut Scan) -> u32 {
        let r = &*self.recs.as_ptr().add(k);
        let in_box = (px >= r.xmin) & (px <= r.xmax) & (py >= r.ymin) & (py <= r.ymax);
        if !in_box {
            cold();
            return BOX_VIOLATION;
        }
        let many = r.n_edges > INLINE;
        if many || self.stage1 == STAGE1_ON {
            return self.head_lean_mask(r, px, py, many, scan);
        }
        let f = edge_flags2(r.tail.inl.as_ptr(), px, py);
        if (f & 2) != 0 {
            cold();
            return if stage2_inline_exact(r, px, py) { IN } else { OUT };
        }
        ((r.u0 as u32) ^ f) & 1
    }

    #[inline(always)]
    unsafe fn head_lean_mask(&self, r: &Rec, px: f64, py: f64, many: bool, scan: &mut Scan) -> u32 {
        let mask = self.stage1 != STAGE1_OFF;
        if mask || r.sub_g != 0 {
            let (u, v) = if many {
                (clamp7(((px - r.xmin) * r.tail.many.inv_w) as i32), clamp7(((py - r.ymin) * r.tail.many.inv_h) as i32))
            } else {
                let w = (r.xmax - r.xmin) / 8.0;
                let h = (r.ymax - r.ymin) / 8.0;
                (clamp7(((px - r.xmin) / w) as i32), clamp7(((py - r.ymin) / h) as i32))
            };
            if mask {
                let bit = 1u64 << (v * 8 + u);
                if (r.m_in & bit) != 0 {
                    return IN;
                }
                if (r.m_out & bit) != 0 {
                    return OUT;
                }
            }
            if r.sub_g != 0 {
                let g = r.sub_g as i32;
                let four = g == 4;
                let sh = if four { 1 } else { 2 };
                let (uu, vv) = (u >> sh, v >> sh);
                let j = (vv * g + uu) as usize;
                let sb = subgrid_box_s(r.xmin, r.ymin, r.xmax, r.ymax, g, if four { 2 } else { 4 }, uu, vv);
                let in_sub = (px >= sb[0]) & (px <= sb[2]) & (py >= sb[1]) & (py <= sb[3]);
                if !in_sub {
                    cold();
                    return BOX_VIOLATION;
                }
                let d = &r.tail.many.sub;
                let o0 = d.off[j] as u32;
                let o1 = d.off[j + 1] as u32;
                *scan = Scan { off: d.base + o0, n: o1 - o0, parity0: ((d.par >> j) & 1) as u8 };
                return if o1 == o0 { scan.parity0 as u32 } else { NEED_EXT };
            }
        }
        if many {
            *scan = Scan { off: r.ext_off, n: r.n_edges, parity0: r.u0 };
            return NEED_EXT;
        }
        let f = edge_flags2(r.tail.inl.as_ptr(), px, py); // Stage 1 = On, ô nhúng, mặt nạ không quyết được
        if (f & 2) != 0 {
            return if stage2_inline_exact(r, px, py) { IN } else { OUT };
        }
        ((r.u0 as u32) ^ f) & 1
    }

    /// Bước 2: quét lát cắt SoA bằng kernel SIMD đã chọn.
    #[inline(always)]
    pub fn stage2_scan(&self, s: &Scan, px: f64, py: f64) -> bool {
        let o = s.off as usize;
        // SAFETY: lát cắt [o, o + n) nằm trong SoA (dựng bởi kho C++), mảng có đệm SIMD_SLACK; kernel đã chọn hợp với CPU.
        unsafe {
            (self.scan)(
                self.x0.as_ptr().add(o),
                self.y0.as_ptr().add(o),
                self.x1.as_ptr().add(o),
                self.y1.as_ptr().add(o),
                s.n as usize,
                px,
                py,
                s.parity0 != 0,
            )
        }
    }
}
