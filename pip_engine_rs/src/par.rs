//! Truy vấn song song: T luồng lấy dần từng khúc `chunk` điểm qua một bộ đếm nguyên tử (cân tải động). Chỉ mục chỉ đọc nên dùng chung
//! không khóa; mỗi luồng có bộ đệm làm việc riêng. Bộ so sánh C++ dùng ĐÚNG sơ đồ này cho engine C++ (std::thread + std::atomic).

use crate::index::{TriIndex, Work};
use std::sync::atomic::{AtomicUsize, Ordering};

struct OutPtr(*mut u8);
// Mỗi luồng chỉ ghi vào các khoảng [a, b) rời nhau mà nó nhận từ bộ đếm nguyên tử.
unsafe impl Send for OutPtr {}
unsafe impl Sync for OutPtr {}

pub fn contains_batch_mt(idx: &TriIndex, lon: &[f64], lat: &[f64], out: &mut [u8], threads: usize, chunk: usize) {
    let n = lon.len();
    assert!(lat.len() == n && out.len() >= n);
    if threads <= 1 {
        idx.contains_batch(lon, lat, out);
        return;
    }
    let chunk = chunk.max(super::index::CHUNK);
    let next = AtomicUsize::new(0);
    let dst = OutPtr(out.as_mut_ptr());
    std::thread::scope(|s| {
        for _ in 0..threads {
            s.spawn(|| {
                let dst = &dst;
                let mut w = Work::new();
                loop {
                    let a = next.fetch_add(chunk, Ordering::Relaxed);
                    if a >= n {
                        break;
                    }
                    let b = (a + chunk).min(n);
                    // SAFETY: [a, b) chỉ được cấp cho đúng một luồng (fetch_add), nằm trong out.
                    let o = unsafe { std::slice::from_raw_parts_mut(dst.0.add(a), b - a) };
                    idx.contains_batch_with(&lon[a..b], &lat[a..b], o, &mut w);
                }
            });
        }
    });
}
