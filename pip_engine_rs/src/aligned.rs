//! Mảng căn lề dòng cache (như `AlignedArray` của C++): cấp phát một lần, điền 0, độ dài byte làm tròn lên bội của căn lề.

use std::alloc::{alloc_zeroed, dealloc, Layout};
use std::ops::{Deref, DerefMut};
use std::ptr::NonNull;

pub struct AlignedVec<T: Copy> {
    ptr: NonNull<T>,
    len: usize,
    layout: Option<Layout>,
}

// AlignedVec sở hữu vùng nhớ của nó như Vec<T>.
unsafe impl<T: Copy + Send> Send for AlignedVec<T> {}
unsafe impl<T: Copy + Sync> Sync for AlignedVec<T> {}

impl<T: Copy> AlignedVec<T> {
    /// `len` phần tử toàn bit 0 (mọi kiểu dùng ở đây — số, bản ghi số — đều hợp lệ khi toàn 0). Căn 64 byte, hoặc theo kiểu nếu lớn hơn.
    pub fn zeroed(len: usize) -> Self {
        let align = std::mem::align_of::<T>().max(64);
        let bytes = (len * std::mem::size_of::<T>()).div_ceil(align) * align;
        if bytes == 0 {
            return Self { ptr: NonNull::dangling(), len: 0, layout: None };
        }
        let layout = Layout::from_size_align(bytes, align).expect("layout");
        // SAFETY: layout có kích thước khác 0.
        let p = unsafe { alloc_zeroed(layout) } as *mut T;
        let ptr = NonNull::new(p).unwrap_or_else(|| std::alloc::handle_alloc_error(layout));
        Self { ptr, len, layout: Some(layout) }
    }

    pub fn from_slice(s: &[T]) -> Self {
        let mut v = Self::zeroed(s.len());
        v.copy_from_slice(s);
        v
    }

    /// Số byte đã cấp phát (như AlignedArray::bytes của C++).
    pub fn bytes(&self) -> usize {
        self.layout.map_or(0, |l| l.size())
    }
}

impl<T: Copy> Deref for AlignedVec<T> {
    type Target = [T];
    fn deref(&self) -> &[T] {
        // SAFETY: ptr trỏ tới len phần tử đã khởi tạo (hoặc dangling với len = 0).
        unsafe { std::slice::from_raw_parts(self.ptr.as_ptr(), self.len) }
    }
}

impl<T: Copy> DerefMut for AlignedVec<T> {
    fn deref_mut(&mut self) -> &mut [T] {
        // SAFETY: như trên, và &mut self bảo đảm truy cập độc quyền.
        unsafe { std::slice::from_raw_parts_mut(self.ptr.as_ptr(), self.len) }
    }
}

impl<T: Copy> Drop for AlignedVec<T> {
    fn drop(&mut self) {
        if let Some(l) = self.layout {
            // SAFETY: cấp phát bằng alloc_zeroed với đúng layout này.
            unsafe { dealloc(self.ptr.as_ptr() as *mut u8, l) }
        }
    }
}
