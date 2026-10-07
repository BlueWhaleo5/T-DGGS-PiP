//! Encoder H3 vector hóa (port của h3_encoder_kernel.hpp + h3_digits_kernel.hpp + h3_encoder.cpp, backend AVX2):
//! (lon, lat) độ -> id ô H3 ở một res cố định, GIỐNG HỆT latLngToCell của libh3.
//!
//! Front end (4 điểm / vector): sin/cos Cody-Waite + Chebyshev, mặt icosahedron = argmax v·c_f, chiếu gnomonic về hex2d, làm tròn về
//! tâm lục giác. Điểm cách biên ô hex < eps, hai mặt gần hòa, hoặc ngoài miền được đánh cờ và giao cho libh3 (nên kết quả luôn trùng
//! libh3). Vòng chữ số (8 điểm / vector): một phép chia 7 mỗi cấp. Phần ô gốc + xoay: vô hướng, bảng tra dựng từ chính libh3.
//! Mọi phép dấu phẩy động theo đúng thứ tự (và đúng chỗ FMA) như bản C++, nên cho cùng từng bit.

use crate::tables::{COS_P, FACE_TAB, PIO2_HI, PIO2_LO, PIO2_MID, SCALE, SIN_P, TWO_OVER_PI};
use std::arch::x86_64::*;
use std::sync::OnceLock;

// ---------------------------------------------------------------------------------------------------- libh3 (C, liên kết tĩnh)
#[repr(C)]
struct CoordIJK {
    i: i32,
    j: i32,
    k: i32,
}
#[repr(C)]
struct FaceIJK {
    face: i32,
    coord: CoordIJK,
}
#[repr(C)]
struct LatLng {
    lat: f64,
    lng: f64,
}
extern "C" {
    fn latLngToCell(g: *const LatLng, res: i32, out: *mut u64) -> u32;
    fn _faceIjkToH3(fijk: *const FaceIJK, res: i32) -> u64;
    fn _faceIjkToBaseCell(h: *const FaceIJK) -> i32;
    fn _faceIjkToBaseCellCCWrot60(h: *const FaceIJK) -> i32;
    fn _isBaseCellPentagon(base_cell: i32) -> i32;
    fn _baseCellIsCwOffset(base_cell: i32, test_face: i32) -> bool;
}

// ---------------------------------------------------------------------------------------------------- hằng của front end
/// radian = độ * (π/180), như chỗ gọi latLngToCell của engine C++.
pub const DEG2RAD: f64 = 3.14159265358979323846 / 180.0;
const UNIT_ROUNDOFF: f64 = 1.1102230246251565e-16; // 2^-53
const GUARD_KA: f64 = 256.0;
const GUARD_KB: f64 = 16.0;
const FACE_GAP: f64 = 1e-12;
const ANGLE_LIMIT: f64 = 8.0;
const INV_SQRT3: f64 = 0.57735026918962576451;
const TWO_OVER_SQRT3: f64 = 1.15470053837925152902;

const FLAG_DOMAIN: u8 = 1;
const FLAG_FACE_TIE: u8 = 2;
const FLAG_HEX_BOUNDARY: u8 = 4;
const FLAG_NEAR_CENTER: u8 = 8;
const FLAG_FALLBACK_MASK: u8 = FLAG_DOMAIN | FLAG_FACE_TIE | FLAG_HEX_BOUNDARY;

// ---------------------------------------------------------------------------------------------------- hằng của vòng chữ số
const MAX_DIGIT_COORD: i32 = 1 << 23;
const QUOT_BIAS: i32 = 1 << 22;
const DIV_BIAS: i32 = 7 * QUOT_BIAS;
#[repr(C, align(32))]
struct I32x8([i32; 8]);
static DIGIT_TAB_III: I32x8 = I32x8([1, 5, 3, 0, 4, 2, 6, 0]);
static DIGIT_TAB_II: I32x8 = I32x8([1, 3, 5, 0, 2, 4, 6, 0]);
static CORR_TAB: I32x8 = I32x8([-1 - 3 * QUOT_BIAS, -1 - 3 * QUOT_BIAS, -3 * QUOT_BIAS, -3 * QUOT_BIAS, -3 * QUOT_BIAS, 1 - 3 * QUOT_BIAS, 1 - 3 * QUOT_BIAS, 0]);

// ---------------------------------------------------------------------------------------------------- hằng của chỉ số H3
const H3_INIT: u64 = 35184372088831; // mọi chữ số = 7
const H3_MODE_OFFSET: u32 = 59;
const H3_RES_OFFSET: u32 = 52;
const H3_BC_OFFSET: u32 = 45;
const H3_CELL_MODE: u64 = 1;
const NUM_BASE_CELLS: usize = 122;
const NUM_FACES: usize = 20;
const MAX_FACE_COORD: i32 = 2;
const K_AXES_DIGIT: u32 = 1;
const JK_AXES_DIGIT: u32 = 3;
const DIGITS_MASK: u64 = (1u64 << 45) - 1;

/// Bảng (mặt, i, j, k) -> (ô gốc, số lần xoay 60°), cờ ngũ giác và cờ «lệch cw», xoay chữ số theo cụm 9 bit. Dựng một lần từ chính
/// các hàm của libh3 (như BaseLut / RotLut của C++), nên luôn khớp libh3.
struct Luts {
    cell: [[[[u8; 3]; 3]; 3]; NUM_FACES],
    rots: [[[[u8; 3]; 3]; 3]; NUM_FACES],
    pentagon: [bool; NUM_BASE_CELLS],
    cw_offset: [[bool; NUM_FACES]; NUM_BASE_CELLS],
    rot: [[u16; 512]; 6],
}

fn luts() -> &'static Luts {
    static L: OnceLock<Box<Luts>> = OnceLock::new();
    L.get_or_init(|| {
        let mut l = Box::new(Luts {
            cell: [[[[0; 3]; 3]; 3]; NUM_FACES],
            rots: [[[[0; 3]; 3]; 3]; NUM_FACES],
            pentagon: [false; NUM_BASE_CELLS],
            cw_offset: [[false; NUM_FACES]; NUM_BASE_CELLS],
            rot: [[0; 512]; 6],
        });
        for f in 0..NUM_FACES {
            for i in 0..3 {
                for j in 0..3 {
                    for k in 0..3 {
                        let fb = FaceIJK { face: f as i32, coord: CoordIJK { i: i as i32, j: j as i32, k: k as i32 } };
                        // SAFETY: hàm thuần của libh3, đối số hợp lệ.
                        unsafe {
                            l.cell[f][i][j][k] = _faceIjkToBaseCell(&fb) as u8;
                            l.rots[f][i][j][k] = _faceIjkToBaseCellCCWrot60(&fb) as u8;
                        }
                    }
                }
            }
        }
        for c in 0..NUM_BASE_CELLS {
            unsafe {
                l.pentagon[c] = _isBaseCellPentagon(c as i32) != 0;
                for f in 0..NUM_FACES {
                    l.cw_offset[c][f] = _baseCellIsCwOffset(c as i32, f as i32);
                }
            }
        }
        const PERM: [usize; 8] = [0, 5, 3, 1, 6, 4, 2, 7]; // _rotate60ccw: K->IK->I->IJ->J->JK->K
        for n in 0..6 {
            for v in 0..512usize {
                let mut out = 0usize;
                for d in 0..3 {
                    let mut digit = (v >> (3 * d)) & 7;
                    for _ in 0..n {
                        digit = PERM[digit];
                    }
                    out |= digit << (3 * d);
                }
                l.rot[n][v] = out as u16;
            }
        }
        l
    })
}

/// Xoay mọi chữ số của h `steps` bước ngược chiều kim đồng hồ, tra bảng theo cụm 9 bit; các cụm thấp (cấp > res, toàn chữ số 7) giữ nguyên.
#[inline(always)]
fn rotate_digits(h: u64, rot: &[[u16; 512]; 6], first_chunk: u32, steps: usize) -> u64 {
    let lut = &rot[steps];
    let mut out = h & (!DIGITS_MASK | ((1u64 << (9 * first_chunk)) - 1));
    for c in first_chunk..5 {
        out |= (lut[((h >> (9 * c)) & 511) as usize] as u64) << (9 * c);
    }
    out
}

/// Chữ số khác 0 đầu tiên (cấp thấp nhất) trong `res` chữ số của h; 0 nếu mọi chữ số bằng 0.
#[inline(always)]
fn leading_nonzero_digit(h: u64, res: i32) -> u32 {
    let d = (h >> (3 * (15 - res))) & ((1u64 << (3 * res)) - 1);
    let t = (d | (d >> 1) | (d >> 2)) & 0x1249249249249;
    if t == 0 {
        return 0;
    }
    ((d >> (63 - t.leading_zeros())) & 7) as u32
}

pub struct Encoder {
    res: i32,
    cls: usize,
    scale: f64,
    eps_a: f64,
    eps_b: f64,
    avx2: bool,
    first_chunk: u32,
    fill: u64,
    header: u64,
}

/// Thống kê fallback (giữ để đếm như bản C++; phần đếm có cùng chi phí).
#[derive(Default, Clone, Copy, Debug)]
pub struct EncodeStats {
    pub n: u64,
    pub fb_total: u64,
    pub fb_domain: u64,
    pub fb_face_tie: u64,
    pub fb_hex_boundary: u64,
    pub near_center: u64,
    pub fb_backend: u64,
}

pub fn avx2_available() -> bool {
    std::is_x86_feature_detected!("avx2") && std::is_x86_feature_detected!("fma")
}

const BLOCK: usize = 512;
const PAD: usize = 16;

#[repr(C, align(64))]
struct Scratch {
    face: [i32; BLOCK],
    ii: [i32; BLOCK + PAD],
    jj: [i32; BLOCK + PAD],
    a0: [i32; BLOCK + PAD],
    b0: [i32; BLOCK + PAD],
    dlo: [u32; BLOCK + PAD],
    dhi: [u32; BLOCK + PAD],
    flags: [u8; BLOCK],
}

/// Bộ đệm tạm của encoder (~15 KB). Bản C++ dùng mảng ngăn xếp không khởi tạo trong mỗi lời gọi; ở đây nơi gọi cấp MỘT lần cho cả lô
/// (điền 0 một lần) rồi dùng lại cho mọi khúc, để không tốn công xóa bộ đệm ở mỗi khúc 256 điểm.
pub struct EncodeScratch(Box<Scratch>);

impl EncodeScratch {
    pub fn new() -> Self {
        // SAFETY: Scratch chỉ gồm mảng số nguyên: toàn bit 0 là giá trị hợp lệ.
        Self(unsafe { Box::<Scratch>::new_zeroed().assume_init() })
    }
}

impl Default for EncodeScratch {
    fn default() -> Self {
        Self::new()
    }
}

impl Encoder {
    pub fn new(res: i32) -> Self {
        assert!((0..=15).contains(&res), "H3 resolution phải trong [0,15]");
        let scale = SCALE[res as usize];
        let mut header = H3_INIT;
        header = (header & !(15u64 << H3_MODE_OFFSET)) | (H3_CELL_MODE << H3_MODE_OFFSET);
        header = (header & !(15u64 << H3_RES_OFFSET)) | ((res as u64) << H3_RES_OFFSET);
        let _ = luts();
        Self {
            res,
            cls: (res & 1) as usize,
            scale,
            eps_a: GUARD_KA * UNIT_ROUNDOFF * scale,
            eps_b: GUARD_KB * UNIT_ROUNDOFF * scale,
            avx2: avx2_available(),
            first_chunk: if res == 0 { 5 } else { ((15 - res) / 3) as u32 },
            fill: if res < 15 { (1u64 << (3 * (15 - res))) - 1 } else { 0 },
            header,
        }
    }

    pub fn res(&self) -> i32 {
        self.res
    }
    pub fn uses_avx2(&self) -> bool {
        self.avx2
    }

    /// out[i] = id ô của (lon[i], lat[i]); 0 nếu đầu vào không hợp lệ (như latLngToCell trả lỗi).
    pub fn encode(&self, lon: &[f64], lat: &[f64], out: &mut [u64], stats: Option<&mut EncodeStats>) {
        self.encode_with(lon, lat, out, &mut EncodeScratch::new(), stats);
    }

    /// Như encode nhưng dùng bộ đệm tạm của nơi gọi (đường nóng của chỉ mục).
    #[inline]
    pub fn encode_with(&self, lon: &[f64], lat: &[f64], out: &mut [u64], scratch: &mut EncodeScratch, stats: Option<&mut EncodeStats>) {
        let n = lon.len();
        assert!(lat.len() == n && out.len() >= n);
        let mut st = EncodeStats::default();
        if !self.avx2 {
            for i in 0..n {
                out[i] = libh3_encode(lon[i], lat[i], self.res);
            }
            st.fb_total = n as u64;
        } else {
            let s = &mut *scratch.0;
            let mut base = 0;
            while base < n {
                let m = BLOCK.min(n - base);
                // SAFETY: CPU có AVX2 + FMA (kiểm lúc tạo encoder).
                unsafe { self.encode_block(&lon[base..base + m], &lat[base..base + m], &mut out[base..base + m], s, &mut st) };
                base += m;
            }
        }
        st.n = n as u64;
        if let Some(o) = stats {
            o.n += st.n;
            o.fb_total += st.fb_total;
            o.fb_domain += st.fb_domain;
            o.fb_face_tie += st.fb_face_tie;
            o.fb_hex_boundary += st.fb_hex_boundary;
            o.near_center += st.near_center;
            o.fb_backend += st.fb_backend;
        }
    }

    #[inline(always)]
    unsafe fn encode_block(&self, lon: &[f64], lat: &[f64], out: &mut [u64], s: &mut Scratch, st: &mut EncodeStats) {
        let m = lon.len();
        self.run_front(lon, lat, s);
        let mp = m.div_ceil(PAD) * PAD; // lô chữ số đệm 0 tới bội của 16
        for k in m..mp {
            s.ii[k] = 0;
            s.jj[k] = 0;
        }
        digits_avx2(self.res, s.ii.as_ptr(), s.jj.as_ptr(), mp, s.dlo.as_mut_ptr(), s.dhi.as_mut_ptr(), s.a0.as_mut_ptr(), s.b0.as_mut_ptr());
        let l = luts();
        for k in 0..m {
            let fl = s.flags[k];
            st.fb_domain += ((fl & FLAG_DOMAIN) != 0) as u64;
            st.fb_face_tie += ((fl & FLAG_FACE_TIE) != 0) as u64;
            st.fb_hex_boundary += ((fl & FLAG_HEX_BOUNDARY) != 0) as u64;
            st.near_center += ((fl & FLAG_NEAR_CENTER) != 0) as u64;
            if (fl & FLAG_FALLBACK_MASK) == 0 {
                let mut h = 0u64;
                if (s.ii[k] as i64).abs() < MAX_DIGIT_COORD as i64 && (s.jj[k] as i64).abs() < MAX_DIGIT_COORD as i64 {
                    h = self.finish_cell(l, s.face[k], s.a0[k], s.b0[k], s.dlo[k], s.dhi[k]);
                }
                if h == 0 {
                    h = face_ijk_to_h3_libh3(s.face[k], s.ii[k], s.jj[k], self.res);
                }
                if h != 0 {
                    out[k] = h;
                    continue;
                }
                st.fb_backend += 1;
            }
            st.fb_total += 1;
            out[k] = libh3_encode(lon[k], lat[k], self.res);
        }
    }

    /// Front end cho m điểm: phần đủ vector chạy thẳng, phần dư đệm bằng điểm cuối cho đủ 4 lane.
    #[inline(always)]
    unsafe fn run_front(&self, lon: &[f64], lat: &[f64], s: &mut Scratch) {
        let n = lon.len();
        let full = n / 4 * 4;
        let tab = FACE_TAB[self.cls].as_ptr() as *const f64;
        if full > 0 {
            front_avx2(tab, self.scale, self.eps_a, self.eps_b, lon.as_ptr(), lat.as_ptr(), full, s.face.as_mut_ptr(), s.ii.as_mut_ptr(), s.jj.as_mut_ptr(), s.flags.as_mut_ptr());
        }
        if full < n {
            let rem = n - full;
            let mut lo = [0.0f64; 4];
            let mut la = [0.0f64; 4];
            for k in 0..4 {
                lo[k] = lon[full + k.min(rem - 1)];
                la[k] = lat[full + k.min(rem - 1)];
            }
            let (mut f, mut i, mut j, mut fl) = ([0i32; 4], [0i32; 4], [0i32; 4], [0u8; 4]);
            front_avx2(tab, self.scale, self.eps_a, self.eps_b, lo.as_ptr(), la.as_ptr(), 4, f.as_mut_ptr(), i.as_mut_ptr(), j.as_mut_ptr(), fl.as_mut_ptr());
            for k in 0..rem {
                s.face[full + k] = f[k];
                s.ii[full + k] = i[k];
                s.jj[full + k] = j[k];
                s.flags[full + k] = fl[k];
            }
        }
    }

    /// Phần vô hướng sau vòng chữ số: ô gốc + xoay (finish_cell của C++). Trả 0 nếu ngoài miền (nơi gọi rơi về libh3).
    #[inline(always)]
    fn finish_cell(&self, l: &Luts, face: i32, a0: i32, b0: i32, lo: u32, hi: u32) -> u64 {
        let m = a0.min(b0).min(0);
        let (i, j, k) = (a0 - m, b0 - m, -m);
        if i > MAX_FACE_COORD || j > MAX_FACE_COORD || k > MAX_FACE_COORD {
            return 0;
        }
        let f = face as usize;
        let base_cell = l.cell[f][i as usize][j as usize][k as usize] as usize;
        if base_cell >= NUM_BASE_CELLS {
            return 0;
        }
        let mut h = (self.header & !(127u64 << H3_BC_OFFSET)) | ((base_cell as u64) << H3_BC_OFFSET);
        h = (h & !DIGITS_MASK) | (((hi as u64) << 30) | lo as u64 | self.fill);
        if self.res == 0 {
            return h;
        }
        let num_rots = l.rots[f][i as usize][j as usize][k as usize] as usize;
        if l.pentagon[base_cell] {
            crate::kernel::cold();
            if leading_nonzero_digit(h, self.res) == K_AXES_DIGIT {
                h = rotate_digits(h, &l.rot, self.first_chunk, if l.cw_offset[base_cell][f] { 5 } else { 1 });
            }
            for _ in 0..num_rots {
                let steps = if leading_nonzero_digit(h, self.res) == JK_AXES_DIGIT { 2 } else { 1 };
                h = rotate_digits(h, &l.rot, self.first_chunk, steps);
            }
        } else if num_rots != 0 {
            h = rotate_digits(h, &l.rot, self.first_chunk, num_rots % 6);
        }
        h
    }
}

#[cold]
#[inline(never)]
fn libh3_encode(lon_deg: f64, lat_deg: f64, res: i32) -> u64 {
    let ll = LatLng { lat: lat_deg * DEG2RAD, lng: lon_deg * DEG2RAD };
    let mut h = 0u64;
    // SAFETY: con trỏ hợp lệ; libh3 không giữ lại.
    if unsafe { latLngToCell(&ll, res, &mut h) } != 0 {
        return 0;
    }
    h
}

#[cold]
#[inline(never)]
fn face_ijk_to_h3_libh3(face: i32, ii: i32, jj: i32, res: i32) -> u64 {
    let mn = ii.min(jj).min(0);
    let f = FaceIJK { face, coord: CoordIJK { i: ii - mn, j: jj - mn, k: -mn } };
    unsafe { _faceIjkToH3(&f, res) }
}

// ---------------------------------------------------------------------------------------------------- kernel AVX2
#[inline(always)]
unsafe fn set1(x: f64) -> __m256d {
    _mm256_set1_pd(x)
}
#[inline(always)]
unsafe fn abs4(a: __m256d) -> __m256d {
    _mm256_andnot_pd(_mm256_set1_pd(-0.0), a)
}
#[inline(always)]
unsafe fn neg4(a: __m256d) -> __m256d {
    _mm256_xor_pd(a, _mm256_set1_pd(-0.0))
}
#[inline(always)]
unsafe fn not4(a: __m256d) -> __m256d {
    _mm256_xor_pd(a, _mm256_castsi256_pd(_mm256_set1_epi64x(-1)))
}
/// m ? a : b
#[inline(always)]
unsafe fn sel(m: __m256d, a: __m256d, b: __m256d) -> __m256d {
    _mm256_blendv_pd(b, a, m)
}
#[inline(always)]
unsafe fn round4(v: __m256d) -> __m256d {
    _mm256_round_pd::<{ _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC }>(v)
}

/// sin/cos của x (rad): Cody-Waite 3 phần + Chebyshev, quay về góc phần tư k mod 4. Không rẽ nhánh.
#[inline(always)]
unsafe fn sincos_cw(x: __m256d) -> (__m256d, __m256d) {
    let kf = _mm256_round_pd::<{ _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC }>(_mm256_mul_pd(x, set1(TWO_OVER_PI)));
    let mut r = _mm256_fnmadd_pd(kf, set1(PIO2_HI), x);
    r = _mm256_fnmadd_pd(kf, set1(PIO2_MID), r);
    r = _mm256_fnmadd_pd(kf, set1(PIO2_LO), r);
    let t = _mm256_mul_pd(r, r);

    let mut ps = set1(SIN_P[5]);
    for j in (0..5).rev() {
        ps = _mm256_fmadd_pd(ps, t, set1(SIN_P[j]));
    }
    let s = _mm256_fmadd_pd(_mm256_mul_pd(r, t), ps, r);

    let mut pc = set1(COS_P[5]);
    for j in (0..5).rev() {
        pc = _mm256_fmadd_pd(pc, t, set1(COS_P[j]));
    }
    let c = _mm256_fmadd_pd(_mm256_mul_pd(t, t), pc, _mm256_fnmadd_pd(t, set1(0.5), set1(1.0)));

    let q = _mm256_fnmadd_pd(set1(4.0), _mm256_floor_pd(_mm256_mul_pd(kf, set1(0.25))), kf);
    let swap = _mm256_or_pd(_mm256_cmp_pd::<_CMP_EQ_OQ>(q, set1(1.0)), _mm256_cmp_pd::<_CMP_EQ_OQ>(q, set1(3.0)));
    let neg_s = _mm256_cmp_pd::<_CMP_GE_OQ>(q, set1(2.0));
    let neg_c = _mm256_or_pd(_mm256_cmp_pd::<_CMP_EQ_OQ>(q, set1(1.0)), _mm256_cmp_pd::<_CMP_EQ_OQ>(q, set1(2.0)));
    let sx = sel(swap, c, s);
    let cx = sel(swap, s, c);
    (sel(neg_s, neg4(sx), sx), sel(neg_c, neg4(cx), cx))
}

/// Front end cho n điểm (n bội của 4): (mặt, I, J, cờ). `tab` = FACE_TAB[lớp] (9 hàng × 20 mặt).
#[target_feature(enable = "avx2,fma")]
#[allow(clippy::too_many_arguments)]
unsafe fn front_avx2(tab: *const f64, scale: f64, eps_a: f64, eps_b: f64, lon_deg: *const f64, lat_deg: *const f64, n: usize, face_out: *mut i32, i_out: *mut i32, j_out: *mut i32, flags_out: *mut u8) {
    let c_x = tab;
    let c_y = tab.add(20);
    let c_z = tab.add(40);
    let mut i = 0;
    while i < n {
        let lat = _mm256_mul_pd(_mm256_loadu_pd(lat_deg.add(i)), set1(DEG2RAD));
        let lng = _mm256_mul_pd(_mm256_loadu_pd(lon_deg.add(i)), set1(DEG2RAD));
        let in_domain = _mm256_and_pd(_mm256_cmp_pd::<_CMP_LE_OQ>(abs4(lat), set1(ANGLE_LIMIT)), _mm256_cmp_pd::<_CMP_LE_OQ>(abs4(lng), set1(ANGLE_LIMIT)));

        let (slat, clat) = sincos_cw(lat);
        let (slng, clng) = sincos_cw(lng);
        let vx = _mm256_mul_pd(clng, clat);
        let vy = _mm256_mul_pd(slng, clat);
        let vz = slat;

        // mặt gần nhất = argmax v·c_f, kèm khoảng cách tới mặt tốt thứ hai
        let mut best = set1(-2.0);
        let mut second = set1(-2.0);
        let mut fidx = set1(0.0);
        for f in 0..20 {
            let d = _mm256_fmadd_pd(vz, set1(*c_z.add(f)), _mm256_fmadd_pd(vy, set1(*c_y.add(f)), _mm256_mul_pd(vx, set1(*c_x.add(f)))));
            let gt = _mm256_cmp_pd::<_CMP_GT_OQ>(d, best);
            second = _mm256_max_pd(second, _mm256_min_pd(best, d));
            best = _mm256_max_pd(best, d);
            fidx = sel(gt, set1(f as f64), fidx);
        }

        // chiếu gnomonic về hệ hex2d của mặt đó
        let fi = _mm256_cvttpd_epi32(fidx);
        let px = _mm256_i32gather_pd::<8>(tab.add(60), fi);
        let py = _mm256_i32gather_pd::<8>(tab.add(80), fi);
        let pz = _mm256_i32gather_pd::<8>(tab.add(100), fi);
        let qx = _mm256_i32gather_pd::<8>(tab.add(120), fi);
        let qy = _mm256_i32gather_pd::<8>(tab.add(140), fi);
        let qz = _mm256_i32gather_pd::<8>(tab.add(160), fi);
        let a = _mm256_fmadd_pd(vz, pz, _mm256_fmadd_pd(vy, py, _mm256_mul_pd(vx, px)));
        let b = _mm256_fmadd_pd(vz, qz, _mm256_fmadd_pd(vy, qy, _mm256_mul_pd(vx, qx)));
        let inv = _mm256_div_pd(set1(scale), best);
        let x = _mm256_mul_pd(a, inv);
        let y = _mm256_mul_pd(b, inv);
        let sinr = _mm256_sqrt_pd(_mm256_fmadd_pd(a, a, _mm256_mul_pd(b, b)));
        let eps = _mm256_add_pd(set1(eps_a), _mm256_div_pd(set1(eps_b), sinr));

        // làm tròn về tâm lục giác gần nhất (tọa độ lập phương)
        let q = _mm256_fmadd_pd(y, set1(INV_SQRT3), x);
        let jjv = _mm256_mul_pd(y, set1(TWO_OVER_SQRT3));
        let r = neg4(jjv);
        let s = _mm256_sub_pd(jjv, q);
        let mut rq = round4(q);
        let mut rr = round4(r);
        let rs = round4(s);
        let dq = abs4(_mm256_sub_pd(rq, q));
        let dr = abs4(_mm256_sub_pd(rr, r));
        let ds = abs4(_mm256_sub_pd(rs, s));
        let fix_q = _mm256_and_pd(_mm256_cmp_pd::<_CMP_GT_OQ>(dq, dr), _mm256_cmp_pd::<_CMP_GT_OQ>(dq, ds));
        let fix_r = _mm256_and_pd(not4(fix_q), _mm256_cmp_pd::<_CMP_GT_OQ>(dr, ds));
        let rq2 = sel(fix_q, neg4(_mm256_add_pd(rr, rs)), rq);
        let rr2 = sel(fix_r, neg4(_mm256_add_pd(rq, rs)), rr);
        rq = rq2;
        rr = rr2;

        // khoảng cách tới biên lục giác
        let dqq = _mm256_sub_pd(q, rq);
        let drr = _mm256_sub_pd(r, rr);
        let u1 = _mm256_sub_pd(dqq, drr);
        let u2 = _mm256_add_pd(dqq, _mm256_add_pd(drr, drr));
        let u3 = neg4(_mm256_add_pd(dqq, _mm256_add_pd(dqq, drr)));
        let um = _mm256_max_pd(abs4(u1), _mm256_max_pd(abs4(u2), abs4(u3)));
        let hex_flag = _mm256_cmp_pd::<_CMP_GT_OQ>(um, _mm256_sub_pd(set1(1.0), _mm256_add_pd(eps, eps)));

        let tie_flag = _mm256_cmp_pd::<_CMP_LT_OQ>(_mm256_sub_pd(best, second), set1(FACE_GAP));
        let near_center = _mm256_cmp_pd::<_CMP_LT_OQ>(sinr, set1(1e-3));
        let rj = neg4(rr);
        let sane = _mm256_and_pd(_mm256_cmp_pd::<_CMP_LE_OQ>(abs4(rq), set1(1e9)), _mm256_cmp_pd::<_CMP_LE_OQ>(abs4(rj), set1(1e9)));
        let dom_flag = _mm256_or_pd(not4(in_domain), not4(sane));

        let mut t_face = [0.0f64; 4];
        let mut t_i = [0.0f64; 4];
        let mut t_j = [0.0f64; 4];
        _mm256_storeu_pd(t_face.as_mut_ptr(), fidx);
        _mm256_storeu_pd(t_i.as_mut_ptr(), sel(sane, rq, set1(0.0)));
        _mm256_storeu_pd(t_j.as_mut_ptr(), sel(sane, rj, set1(0.0)));
        let m_dom = _mm256_movemask_pd(dom_flag) as u32;
        let m_tie = _mm256_movemask_pd(tie_flag) as u32;
        let m_hex = _mm256_movemask_pd(hex_flag) as u32;
        let m_nc = _mm256_movemask_pd(near_center) as u32;
        for l in 0..4 {
            *face_out.add(i + l) = t_face[l] as i32;
            *i_out.add(i + l) = t_i[l] as i32;
            *j_out.add(i + l) = t_j[l] as i32;
            *flags_out.add(i + l) = (((m_dom >> l) & 1) as u8) * FLAG_DOMAIN
                | (((m_tie >> l) & 1) as u8) * FLAG_FACE_TIE
                | (((m_hex >> l) & 1) as u8) * FLAG_HEX_BOUNDARY
                | (((m_nc >> l) & 1) as u8) * FLAG_NEAR_CENTER;
        }
        i += 4;
    }
}

/// floor(y / 7), 0 <= y < 1.4e9: nhân với ceil(2^32/7) rồi lấy nửa cao 32 bit, cho lane chẵn và lẻ.
#[inline(always)]
unsafe fn div7(y: __m256i) -> __m256i {
    let m = _mm256_set1_epi32(613566757);
    let even = _mm256_mul_epu32(y, m);
    let odd = _mm256_mul_epu32(_mm256_srli_epi64::<32>(y), m);
    _mm256_blend_epi32::<0xAA>(_mm256_srli_epi64::<32>(even), odd)
}

#[inline(always)]
unsafe fn mul7(a: __m256i) -> __m256i {
    _mm256_sub_epi32(_mm256_slli_epi32::<3>(a), a)
}

/// Vòng chữ số H3 theo nhiều điểm (8 / vector): mỗi cấp một phép chia 7, hai phép tra bảng 7 phần tử (vpermd).
#[target_feature(enable = "avx2,fma")]
#[allow(clippy::too_many_arguments)]
unsafe fn digits_avx2(res: i32, a_in: *const i32, b_in: *const i32, n: usize, dlo: *mut u32, dhi: *mut u32, a_out: *mut i32, b_out: *mut i32) {
    let t3 = _mm256_load_si256(DIGIT_TAB_III.0.as_ptr() as *const __m256i);
    let t2 = _mm256_load_si256(DIGIT_TAB_II.0.as_ptr() as *const __m256i);
    let tc = _mm256_load_si256(CORR_TAB.0.as_ptr() as *const __m256i);
    let bias = _mm256_set1_epi32(DIV_BIAS + 3);
    let qbias = _mm256_set1_epi32(QUOT_BIAS);
    let mut i = 0;
    while i < n {
        let mut a = _mm256_loadu_si256(a_in.add(i) as *const __m256i);
        let mut b = _mm256_loadu_si256(b_in.add(i) as *const __m256i);
        let mut lo = _mm256_setzero_si256();
        let mut hi = _mm256_setzero_si256();
        let mut lvl = res;
        while lvl >= 1 {
            let dig;
            if (lvl & 1) != 0 {
                // cấp con lớp III
                let y = _mm256_add_epi32(_mm256_add_epi32(a, _mm256_add_epi32(b, b)), bias);
                let q = div7(y);
                let t = _mm256_sub_epi32(y, mul7(q));
                dig = _mm256_permutevar8x32_epi32(t3, t);
                let na = _mm256_add_epi32(_mm256_sub_epi32(_mm256_add_epi32(_mm256_add_epi32(q, q), q), b), _mm256_permutevar8x32_epi32(tc, t));
                b = _mm256_sub_epi32(q, qbias);
                a = na;
            } else {
                // cấp con lớp II
                let y = _mm256_add_epi32(_mm256_add_epi32(_mm256_add_epi32(a, a), b), bias);
                let q = div7(y);
                let t = _mm256_sub_epi32(y, mul7(q));
                dig = _mm256_permutevar8x32_epi32(t2, t);
                let nb = _mm256_add_epi32(_mm256_sub_epi32(_mm256_add_epi32(_mm256_add_epi32(q, q), q), a), _mm256_permutevar8x32_epi32(tc, t));
                a = _mm256_sub_epi32(q, qbias);
                b = nb;
            }
            let shift = 3 * (15 - lvl);
            if shift < 30 {
                lo = _mm256_or_si256(lo, _mm256_sll_epi32(dig, _mm_cvtsi32_si128(shift)));
            } else {
                hi = _mm256_or_si256(hi, _mm256_sll_epi32(dig, _mm_cvtsi32_si128(shift - 30)));
            }
            lvl -= 1;
        }
        _mm256_storeu_si256(dlo.add(i) as *mut __m256i, lo);
        _mm256_storeu_si256(dhi.add(i) as *mut __m256i, hi);
        _mm256_storeu_si256(a_out.add(i) as *mut __m256i, a);
        _mm256_storeu_si256(b_out.add(i) as *mut __m256i, b);
        i += 8;
    }
}
