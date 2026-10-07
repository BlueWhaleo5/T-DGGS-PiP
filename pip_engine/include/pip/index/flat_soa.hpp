#pragma once
// Mảng căn dòng cache 64 byte, không con trỏ lồng nhau — nền của bố cục SoA phẳng (Pha 3).
#include <cstddef>
#include <cstring>
#include <new>
#include <utility>

namespace pip {

template <class T>
class AlignedArray {
 public:
  // Căn dòng cache 64 byte; kiểu cần căn lớn hơn (vd. bản ghi 128 byte của FastBoundaryStore) thì lấy theo kiểu.
  static constexpr std::size_t kAlign = alignof(T) > 64 ? alignof(T) : 64;

  AlignedArray() = default;
  explicit AlignedArray(std::size_t n) { allocate(n); }
  AlignedArray(const AlignedArray&) = delete;
  AlignedArray& operator=(const AlignedArray&) = delete;
  AlignedArray(AlignedArray&& o) noexcept : p_(o.p_), n_(o.n_), bytes_(o.bytes_) {
    o.p_ = nullptr;
    o.n_ = 0;
    o.bytes_ = 0;
  }
  AlignedArray& operator=(AlignedArray&& o) noexcept {
    if (this != &o) {
      release();
      p_ = std::exchange(o.p_, nullptr);
      n_ = std::exchange(o.n_, 0);
      bytes_ = std::exchange(o.bytes_, 0);
    }
    return *this;
  }
  ~AlignedArray() { release(); }

  // Cấp phát n phần tử, độ dài byte làm tròn lên bội của 64, điền 0.
  void allocate(std::size_t n) {
    release();
    n_ = n;
    bytes_ = (n * sizeof(T) + kAlign - 1) / kAlign * kAlign;
    if (bytes_ != 0) {
      p_ = static_cast<T*>(::operator new(bytes_, std::align_val_t(kAlign)));
      std::memset(static_cast<void*>(p_), 0, bytes_);
    }
  }

  T* data() { return p_; }
  const T* data() const { return p_; }
  std::size_t size() const { return n_; }
  std::size_t bytes() const { return bytes_; }
  T& operator[](std::size_t i) { return p_[i]; }
  const T& operator[](std::size_t i) const { return p_[i]; }

 private:
  void release() {
    if (p_) ::operator delete(p_, std::align_val_t(kAlign));
    p_ = nullptr;
    n_ = 0;
    bytes_ = 0;
  }
  T* p_ = nullptr;
  std::size_t n_ = 0;
  std::size_t bytes_ = 0;
};

}  // namespace pip
