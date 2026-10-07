//! Tập ô Fallback (port của CellHash: địa chỉ mở tuyến tính, khóa 0 = ô trống). Chỉ dùng ở đường hiếm.

pub struct CellSet {
    keys: Vec<u64>,
    mask: usize,
}

#[inline(always)]
fn mix(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9e37_79b9_7f4a_7c15);
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

impl CellSet {
    /// Cùng sức chứa với `CellHash fallback_{16}` của C++ sau khi chèn từng ô (32 khe ban đầu, gấp đôi khi tải vượt 0.7).
    pub fn new(cells: &[u64]) -> Self {
        let mut cap = 16usize;
        while cap * 7 < 16 * 10 {
            cap *= 2;
        }
        let mut size = 0usize;
        for &c in cells {
            if c != 0 {
                if (size + 1) * 10 > cap * 7 {
                    cap *= 2;
                }
                size += 1;
            }
        }
        let mut s = Self { keys: vec![0; cap], mask: cap - 1 };
        for &c in cells {
            if c == 0 {
                continue;
            }
            let mut i = mix(c) as usize & s.mask;
            while s.keys[i] != 0 && s.keys[i] != c {
                i = (i + 1) & s.mask;
            }
            s.keys[i] = c;
        }
        s
    }

    pub fn contains(&self, c: u64) -> bool {
        let mut i = mix(c) as usize & self.mask;
        while self.keys[i] != 0 {
            if self.keys[i] == c {
                return true;
            }
            i = (i + 1) & self.mask;
        }
        false
    }

    pub fn bytes(&self) -> usize {
        self.keys.len() * 12 // như CellHash của C++: khóa 8 byte + giá trị 4 byte
    }
}
