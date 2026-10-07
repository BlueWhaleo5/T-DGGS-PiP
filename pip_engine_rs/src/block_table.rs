//! Bảng «khối chữ số H3» (port của include/pip/index/cell_block_table.hpp): một bản ghi 32 byte cho mỗi khối 7×7 = 49 ô con cùng
//! «ông» ở cấp res-2; địa chỉ mở theo NHÓM 16 ô với thẻ 16 bit kiểu Swiss table, so 16 thẻ cùng lúc bằng SSE2.

use crate::aligned::AlignedVec;
use std::arch::x86_64::*;

/// Tách id H3 thành khóa khối (xóa hai chữ số cuối) và chỉ số ô con trong khối.
#[derive(Clone, Copy)]
pub struct Codec {
    digits: u32,
    low: u32,
    mask: u64,
}

impl Codec {
    pub fn new(res: i32) -> Self {
        let digits = res.min(2) as u32;
        let low = ((15 - res) * 3) as u32;
        let mask = if digits == 0 { 0 } else { ((1u64 << (3 * digits)) - 1) << low };
        Self { digits, low, mask }
    }
    #[inline(always)]
    pub fn key(&self, c: u64) -> u64 {
        c & !self.mask
    }
    #[inline(always)]
    pub fn local(&self, c: u64) -> u32 {
        match self.digits {
            2 => (((c >> (self.low + 3)) & 7) as u32) * 7 + ((c >> self.low) & 7) as u32,
            1 => ((c >> self.low) & 7) as u32,
            _ => 0,
        }
    }
}

#[repr(C, align(32))]
#[derive(Clone, Copy, Default, Debug, PartialEq)]
pub struct Entry {
    pub key: u64, // 0 = ô trống
    pub in_mask: u64,
    pub bnd_mask: u64,
    pub rank_base: u32,
    pub reserved: u32,
}
const _: () = assert!(std::mem::size_of::<Entry>() == 32);

pub const FALLBACK_BIT: u64 = 1u64 << 63;
const GROUP: usize = 16;

/// Đích của lựa chọn «không có ứng viên» (khóa không bao giờ khớp).
static NO_KEY: Entry = Entry { key: !0u64, in_mask: 0, bnd_mask: 0, rank_base: 0, reserved: 0 };

#[derive(Clone, Copy, Default)]
pub struct Probe {
    pub group: u32,
    pub tag: u16,
}

pub struct BlockTable {
    ctrl: AlignedVec<u16>,
    entries: AlignedVec<Entry>,
    n_groups: usize,
    size: usize,
}

#[inline(always)]
fn mix(mut x: u64) -> u64 {
    // splitmix64 finalizer
    x = x.wrapping_add(0x9e37_79b9_7f4a_7c15);
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

/// Mặt nạ 16 bit: bit i bật khi thẻ thứ i của nhóm bằng `tag` (tag = 0: ô trống).
#[inline(always)]
unsafe fn match_tags(c: *const u16, tag: u16) -> u32 {
    let v = _mm_set1_epi16(tag as i16);
    let a = _mm_load_si128(c as *const __m128i);
    let b = _mm_load_si128(c.add(8) as *const __m128i);
    _mm_movemask_epi8(_mm_packs_epi16(_mm_cmpeq_epi16(a, v), _mm_cmpeq_epi16(b, v))) as u32
}

impl BlockTable {
    /// Dựng từ các khối của bảng C++ theo THỨ TỰ KHE của nó (for_each_block), cùng số nhóm: chèn theo thứ tự khe vào bảng cùng kích
    /// thước cho lại đúng bố cục khe của bảng gốc (mọi khóa của các nhóm trước đã chèn xong khi tới lượt nhóm sau).
    pub fn from_entries(entries: &[Entry], n_groups: usize) -> Self {
        let n_groups = n_groups.max(1);
        let mut t = Self {
            ctrl: AlignedVec::zeroed(n_groups * GROUP),
            entries: AlignedVec::zeroed(n_groups * GROUP),
            n_groups,
            size: 0,
        };
        assert!(entries.len() < n_groups * GROUP, "bảng khối không đủ chỗ");
        for e in entries {
            let pr = t.probe_of(e.key);
            let mut g = pr.group as usize;
            loop {
                // SAFETY: g < n_groups; nhóm 16 thẻ u16 căn 32 byte trong mảng căn 64.
                let empty = unsafe { match_tags(t.ctrl.as_ptr().add(g * GROUP), 0) };
                if empty != 0 {
                    let i = g * GROUP + empty.trailing_zeros() as usize;
                    t.ctrl[i] = pr.tag;
                    t.entries[i] = *e;
                    t.size += 1;
                    break;
                }
                g += 1;
                if g == n_groups {
                    g = 0;
                }
            }
        }
        t
    }

    pub fn size(&self) -> usize {
        self.size
    }
    pub fn bytes(&self) -> usize {
        self.ctrl.bytes() + self.entries.bytes()
    }

    #[inline(always)]
    pub fn probe_of(&self, key: u64) -> Probe {
        let h = mix(key);
        let tag = (h >> 48) as u16;
        Probe {
            group: (((h & 0xffff_ffff).wrapping_mul(self.n_groups as u64)) >> 32) as u32,
            tag: tag | (tag == 0) as u16,
        }
    }

    #[inline(always)]
    pub fn prefetch(&self, p: Probe) {
        unsafe { _mm_prefetch::<_MM_HINT_T0>(self.ctrl.as_ptr().add(p.group as usize * GROUP) as *const i8) }
    }

    /// Tìm khối theo key; None nếu không có. Đường thường dùng không rẽ nhánh theo dữ liệu.
    #[inline(always)]
    pub fn find(&self, pr: Probe, key: u64) -> Option<&Entry> {
        let g = pr.group as usize;
        // SAFETY: group < n_groups (phép nhân lấy nửa cao), mỗi nhóm GROUP thẻ / GROUP entry.
        unsafe {
            let c = self.ctrl.as_ptr().add(g * GROUP);
            let m = match_tags(c, pr.tag);
            let empty = match_tags(c, 0);
            let first = (m | 0x10000).trailing_zeros() as usize; // 16 nếu không có ứng viên
            let cand: *const Entry = if m != 0 { self.entries.as_ptr().add(g * GROUP + first) } else { &NO_KEY };
            let hit = (*cand).key == key;
            if hit || ((m & m.wrapping_sub(1)) == 0 && empty != 0) {
                return if hit { Some(&*cand) } else { None };
            }
        }
        self.find_slow(pr, key)
    }

    /// Đường chậm (hiếm): nhiều ứng viên trùng thẻ trong nhóm, hoặc nhóm đầy mà chưa thấy khóa.
    #[cold]
    #[inline(never)]
    fn find_slow(&self, pr: Probe, key: u64) -> Option<&Entry> {
        let mut g = pr.group as usize;
        loop {
            unsafe {
                let c = self.ctrl.as_ptr().add(g * GROUP);
                let mut m = match_tags(c, pr.tag);
                while m != 0 {
                    let e = &*self.entries.as_ptr().add(g * GROUP + m.trailing_zeros() as usize);
                    if e.key == key {
                        return Some(e);
                    }
                    m &= m - 1;
                }
                if match_tags(c, 0) != 0 {
                    return None;
                }
            }
            g += 1;
            if g == self.n_groups {
                g = 0;
            }
        }
    }

    /// Duyệt các khối theo thứ tự khe (để kiểm bố cục so với bảng C++).
    pub fn for_each(&self, mut f: impl FnMut(usize, &Entry)) {
        for i in 0..self.n_groups * GROUP {
            if self.ctrl[i] != 0 {
                f(i, &self.entries[i]);
            }
        }
    }
}
