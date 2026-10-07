//! pip_rs — thử nghiệm TÁCH BIỆT khỏi pip_engine: lõi truy vấn Tri-State viết lại bằng Rust (std::arch AVX2, std::thread), để đo
//! xem đổi ngôn ngữ có làm hệ thống nhanh hơn không.
//!
//! Phạm vi: đường TRUY VẤN (encoder H3 vector, bảng khối, kho ô biên Fast, kernel Stage 2, đường chính xác dự phòng). Bộ DỰNG chỉ mục
//! vẫn là của C++: bộ so sánh (bench/compare.cpp) dựng TriStateIndex rồi chép nguyên các mảng phẳng sang đây qua `pip_rs_index_new`,
//! nên hai bên truy vấn trên CÙNG một chỉ mục, cùng điểm, cùng tiến trình. libh3 (C) chỉ dùng cho đường hiếm của encoder.

pub mod aligned;
pub mod block_table;
pub mod cell_hash;
pub mod encoder;
pub mod exact;
pub mod index;
pub mod kernel;
pub mod par;
pub mod store;
pub mod tables;

use block_table::{BlockTable, Entry};
use cell_hash::CellSet;
use exact::{AcceleratedPip, Point};
use index::TriIndex;
use std::ffi::c_char;
use store::{FastStore, Rec};

/// Mô tả chỉ mục đã dẹt hóa (con trỏ vào bộ nhớ của chỉ mục C++; được CHÉP sang bộ nhớ của Rust).
#[repr(C)]
pub struct PipRsIndexDesc {
    pub res: i32,
    pub stage1: u8, // 0 = Off, 1 = On, 2 = Auto
    pub n_blocks: usize,
    pub blocks: *const Entry, // các khối theo thứ tự khe của bảng C++
    pub n_groups: usize,      // số nhóm 16 khe của bảng C++
    pub n_fallback: usize,
    pub fallback: *const u64,
    pub n_recs: usize,
    pub rec_size: usize, // phải bằng 128
    pub recs: *const Rec,
    pub n_soa: usize, // độ dài mỗi mảng SoA, gồm cả phần đệm SIMD
    pub x0: *const f64,
    pub y0: *const f64,
    pub x1: *const f64,
    pub y1: *const f64,
    pub n_rings: usize,
    pub ring_len: *const usize,
    pub ring_xy: *const f64, // x, y xen kẽ, các vòng nối tiếp nhau
}

unsafe fn slice<'a, T>(p: *const T, n: usize) -> &'a [T] {
    if n == 0 {
        &[]
    } else {
        std::slice::from_raw_parts(p, n)
    }
}

/// Dựng chỉ mục Rust từ mô tả. Trả null nếu bố cục bản ghi không khớp.
///
/// # Safety
/// Mọi con trỏ trong `d` trỏ tới đủ số phần tử đã khai báo.
#[no_mangle]
pub unsafe extern "C" fn pip_rs_index_new(d: *const PipRsIndexDesc) -> *mut TriIndex {
    let d = &*d;
    if d.rec_size != std::mem::size_of::<Rec>() {
        return std::ptr::null_mut();
    }
    let blocks = BlockTable::from_entries(slice(d.blocks, d.n_blocks), d.n_groups);
    let fallback = CellSet::new(slice(d.fallback, d.n_fallback));
    let scan: kernel::ScanFn = if encoder::avx2_available() { kernel::scan_avx2_hybrid } else { kernel::scan_filtered };
    let store = FastStore::from_parts(
        slice(d.recs, d.n_recs),
        slice(d.x0, d.n_soa),
        slice(d.y0, d.n_soa),
        slice(d.x1, d.n_soa),
        slice(d.y1, d.n_soa),
        d.stage1,
        scan,
    );
    let lens = slice(d.ring_len, d.n_rings);
    let total: usize = lens.iter().sum();
    let xy = slice(d.ring_xy, 2 * total);
    let mut rings = Vec::with_capacity(lens.len());
    let mut o = 0;
    for &l in lens {
        rings.push((0..l).map(|i| Point { x: xy[2 * (o + i)], y: xy[2 * (o + i) + 1] }).collect::<Vec<_>>());
        o += l;
    }
    let pip = AcceleratedPip::new(&rings);
    Box::into_raw(Box::new(TriIndex::new(d.res, blocks, fallback, store, pip)))
}

/// # Safety
/// `p` do pip_rs_index_new trả về (hoặc null), chưa giải phóng.
#[no_mangle]
pub unsafe extern "C" fn pip_rs_index_free(p: *mut TriIndex) {
    if !p.is_null() {
        drop(Box::from_raw(p));
    }
}

/// Một luồng. out[i] = 1 nếu điểm i thuộc đa giác.
///
/// # Safety
/// lon, lat, out có ít nhất n phần tử; p hợp lệ.
#[no_mangle]
pub unsafe extern "C" fn pip_rs_contains_batch(p: *const TriIndex, lon: *const f64, lat: *const f64, n: usize, out: *mut u8) {
    if n == 0 {
        return;
    }
    (*p).contains_batch(slice(lon, n), slice(lat, n), std::slice::from_raw_parts_mut(out, n));
}

/// `threads` luồng (std::thread::scope), cân tải động theo khúc `chunk` điểm.
///
/// # Safety
/// Như pip_rs_contains_batch.
#[no_mangle]
pub unsafe extern "C" fn pip_rs_contains_batch_mt(p: *const TriIndex, lon: *const f64, lat: *const f64, n: usize, out: *mut u8, threads: u32, chunk: usize) {
    if n == 0 {
        return;
    }
    par::contains_batch_mt(&*p, slice(lon, n), slice(lat, n), std::slice::from_raw_parts_mut(out, n), threads as usize, chunk);
}

/// Chỉ encoder (để kiểm từng bit so với encoder C++).
///
/// # Safety
/// lon, lat, cells có ít nhất n phần tử; p hợp lệ.
#[no_mangle]
pub unsafe extern "C" fn pip_rs_encode(p: *const TriIndex, lon: *const f64, lat: *const f64, n: usize, cells: *mut u64) {
    if n == 0 {
        return;
    }
    (*p).encoder().encode(slice(lon, n), slice(lat, n), std::slice::from_raw_parts_mut(cells, n), None);
}

/// # Safety
/// p hợp lệ.
#[no_mangle]
pub unsafe extern "C" fn pip_rs_memory_bytes(p: *const TriIndex) -> usize {
    (*p).memory_bytes()
}

/// Ghi (khe, khóa) của tối đa `cap` khối theo thứ tự khe; trả số khối. Dùng để kiểm bố cục bảng khối so với bảng C++.
///
/// # Safety
/// slots, keys có ít nhất cap phần tử; p hợp lệ.
#[no_mangle]
pub unsafe extern "C" fn pip_rs_block_layout(p: *const TriIndex, slots: *mut u64, keys: *mut u64, cap: usize) -> usize {
    let mut n = 0;
    (*p).block_table().for_each(|slot, e| {
        if n < cap {
            *slots.add(n) = slot as u64;
            *keys.add(n) = e.key;
        }
        n += 1;
    });
    n
}

#[no_mangle]
pub extern "C" fn pip_rs_avx2() -> i32 {
    encoder::avx2_available() as i32
}

/// Chuỗi phiên bản, gồm rustc / LLVM lúc biên dịch.
#[no_mangle]
pub extern "C" fn pip_rs_version() -> *const c_char {
    concat!("pip_rs ", env!("CARGO_PKG_VERSION"), " (", env!("PIP_RS_RUSTC"), ")\0").as_ptr() as *const c_char
}
