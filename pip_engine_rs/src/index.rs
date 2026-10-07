//! Chỉ mục Tri-State (port đường truy vấn mặc định của TriStateIndex: layout Fast, BatchMode::Staged, HeadPath::Lean,
//! ScanKernel::Hybrid, lưới con, ExactFallback::Adaptive).
//!
//! Pipeline theo khúc 256 điểm, mỗi tầng chạy hết khúc rồi mới sang tầng sau để mọi prefetch của tầng trước được phát liên tiếp:
//!   0 encode cả khúc -> A băm + prefetch bảng khối -> B tra bảng (Cin/Cout xong; ô biên: prefetch bản ghi)
//!   -> C đầu truy vấn ô biên (hộp, Stage 1, lưới con, Stage 2 cho ô <= 2 cạnh; ô nhiều cạnh: prefetch SoA) -> D quét SIMD.
//! Tầng B và C không rẽ nhánh theo dữ liệu (kết quả 0/1 dùng trực tiếp, danh sách ô biên nén bằng `np += is_boundary`).

use crate::block_table::{BlockTable, Codec, Entry, Probe, FALLBACK_BIT};
use crate::cell_hash::CellSet;
use crate::encoder::{EncodeScratch, Encoder};
use crate::exact::{AcceleratedPip, Point};
use crate::kernel::cold;
use crate::store::{FastStore, Scan, BOX_VIOLATION};

pub const CHUNK: usize = 256;

#[derive(Clone, Copy, Default)]
struct Pend {
    i: u32,
    k: u32,
}

#[derive(Clone, Copy, Default)]
struct PendScan {
    i: u32,
    s: Scan,
}

/// Bộ đệm làm việc của MỘT luồng: cấp một lần cho mỗi lời gọi lô (bản C++ dùng mảng ngăn xếp không khởi tạo).
pub struct Work {
    cells: [u64; CHUNK],
    probes: [Probe; CHUNK],
    pend: [Pend; CHUNK],
    pend2: [PendScan; CHUNK],
    enc: EncodeScratch,
}

impl Work {
    pub fn new() -> Box<Self> {
        Box::new(Self {
            cells: [0; CHUNK],
            probes: [Probe::default(); CHUNK],
            pend: [Pend::default(); CHUNK],
            pend2: [PendScan::default(); CHUNK],
            enc: EncodeScratch::new(),
        })
    }
}

/// Khối rỗng: ô không có trong bảng trả về khối này thay vì None, để tầng B không rẽ nhánh.
static EMPTY: Entry = Entry { key: 0, in_mask: 0, bnd_mask: 0, rank_base: 0, reserved: 0 };

pub struct TriIndex {
    pub(crate) codec: Codec,
    pub(crate) blocks: BlockTable,
    pub(crate) fallback: CellSet,
    pub(crate) store: FastStore,
    pub(crate) pip: AcceleratedPip,
    pub(crate) enc: Encoder,
}

impl TriIndex {
    pub fn new(res: i32, blocks: BlockTable, fallback: CellSet, store: FastStore, pip: AcceleratedPip) -> Self {
        Self { codec: Codec::new(res), blocks, fallback, store, pip, enc: Encoder::new(res) }
    }

    pub fn encoder(&self) -> &Encoder {
        &self.enc
    }

    /// Bộ nhớ chỉ mục, cùng cách tính với TriStateIndex::memory_report().total() của C++ (bảng khối + tập Fallback + kho ô biên).
    pub fn memory_bytes(&self) -> usize {
        self.blocks.bytes() + self.fallback.bytes() + self.store.bytes()
    }

    pub fn block_table(&self) -> &BlockTable {
        &self.blocks
    }

    /// out[i] = 1 nếu (lon[i], lat[i]) thuộc đa giác (boundary-inclusive, chính xác).
    pub fn contains_batch(&self, lon: &[f64], lat: &[f64], out: &mut [u8]) {
        let mut w = Work::new();
        self.contains_batch_with(lon, lat, out, &mut w);
    }

    pub fn contains_batch_with(&self, lon: &[f64], lat: &[f64], out: &mut [u8], w: &mut Work) {
        let n = lon.len();
        assert!(lat.len() == n && out.len() >= n);
        let mut base = 0;
        while base < n {
            let m = CHUNK.min(n - base);
            self.chunk(&lon[base..base + m], &lat[base..base + m], &mut out[base..base + m], w);
            base += m;
        }
    }

    #[inline(always)]
    fn chunk(&self, lo: &[f64], la: &[f64], o: &mut [u8], w: &mut Work) {
        let m = lo.len();
        debug_assert!(m <= CHUNK && la.len() == m && o.len() == m);
        let codec = self.codec;

        // 0: encode cả khúc
        self.enc.encode_with(lo, la, &mut w.cells[..m], &mut w.enc, None);

        // A: băm một lần và prefetch nhóm điều khiển của bảng khối cho cả khúc
        for i in 0..m {
            let pr = self.blocks.probe_of(codec.key(w.cells[i])); // id 0 -> khóa 0: vô hại
            w.probes[i] = pr;
            self.blocks.prefetch(pr);
        }

        // B: tra bảng khối
        let mut np = 0usize;
        for i in 0..m {
            let c = w.cells[i];
            let e = self.blocks.find(w.probes[i], codec.key(c)).unwrap_or(&EMPTY);
            let bit = 1u64 << codec.local(c);
            let inn = (e.in_mask & bit) != 0;
            let bnd = (e.bnd_mask & bit) != 0;
            let k = e.rank_base as usize + (e.bnd_mask & bit.wrapping_sub(1)).count_ones() as usize;
            o[i] = inn as u8;
            self.store.prefetch(if bnd { k } else { 0 }); // ô không biên: prefetch bản ghi 0 (luôn nằm trong cache)
            // SAFETY: np <= i < m <= CHUNK.
            unsafe { *w.pend.get_unchecked_mut(np) = Pend { i: i as u32, k: k as u32 } };
            np += bnd as usize;
            if c == 0 || (e.in_mask & FALLBACK_BIT) != 0 {
                cold(); // hiếm: encode lỗi hoặc khối có ô Fallback
                if c == 0 || (!inn && !bnd && self.fallback.contains(c)) {
                    o[i] = self.pip.contains(Point { x: lo[i], y: la[i] }) as u8;
                }
            }
        }

        // C: đầu truy vấn ô biên. Kết quả 0/1 dùng trực tiếp; >= 2 là trường hợp hiếm.
        let mut n2 = 0usize;
        for j in 0..np {
            // SAFETY: j < np <= CHUNK; i < m (ghi ở tầng B); k < số ô biên (bảng khối dựng từ cùng kho).
            unsafe {
                let Pend { i, k } = *w.pend.get_unchecked(j);
                let i = i as usize;
                let (px, py) = (*lo.get_unchecked(i), *la.get_unchecked(i));
                let mut sc = Scan::default();
                let step = self.store.head_lean(k as usize, px, py, &mut sc);
                if step < 2 {
                    *o.get_unchecked_mut(i) = step as u8;
                } else if step == BOX_VIOLATION {
                    *o.get_unchecked_mut(i) = self.pip.contains(Point { x: px, y: py }) as u8;
                } else {
                    // NeedExt: ô nhiều cạnh
                    self.store.prefetch_scan(&sc);
                    *w.pend2.get_unchecked_mut(n2) = PendScan { i: i as u32, s: sc };
                    n2 += 1;
                }
            }
        }

        // D: Stage 2 SIMD cho các ô nhiều cạnh (lát cắt đã chọn ở C)
        for j in 0..n2 {
            // SAFETY: như trên.
            unsafe {
                let ps = *w.pend2.get_unchecked(j);
                let i = ps.i as usize;
                *o.get_unchecked_mut(i) = self.store.stage2_scan(&ps.s, *lo.get_unchecked(i), *la.get_unchecked(i)) as u8;
            }
        }
    }
}
