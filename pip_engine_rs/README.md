# pip_engine_rs — thử nghiệm: lõi truy vấn Tri-State bằng Rust

**Mục đích.** Trả lời câu hỏi: viết engine bằng Rust (hay ngôn ngữ khác) có làm hệ thống nhanh hơn bản C++ hiện tại không.
Cách làm: viết lại đường truy vấn bằng Rust, rồi đo cạnh bản C++ trên cùng chỉ mục, cùng điểm, trong cùng một tiến trình.

Thư mục này **tách biệt** khỏi `pip_engine` và không sửa gì trong dự án chính.
- Mã nguồn `pip_engine` chỉ được đọc khi biên dịch bộ so sánh.
- Bản build của nó nằm trong thư mục riêng ở đây (`build_*`).

**Kết quả và kết luận:** xem [`results/README.md`](results/README.md).

## Cấu trúc

| Đường dẫn | Nội dung |
|---|---|
| `src/` | Crate Rust `pip_rs` (chỉ dùng `std`, không crate ngoài). Mỗi tệp port một phần của C++ (xem bảng dưới). |
| `src/tables.rs` | Bảng mặt icosahedron H3 và hệ số sin/cos. Sinh tự động từ header C++ bằng `tools/gen_tables.py`, nên hai bên dùng cùng các số double. |
| `bench/compare.cpp`, `bench/CMakeLists.txt` | Bộ so sánh. Một tiến trình liên kết cả engine C++ (biên dịch từ mã nguồn `pip_engine`) lẫn thư viện Rust. Nó kiểm tính đúng rồi đo xoay vòng. |
| `scripts/sync_to_wsl.sh` | Đồng bộ sang `~/pip_engine_rs` trong WSL. Không đụng `~/pip_engine`. |
| `scripts/build.sh` | Build thư viện Rust và năm biến thể bộ so sánh (xem dưới). |
| `scripts/run_compare.sh` | Đo trên benchmark chuẩn v1 rồi sinh báo cáo vào `results/`. |
| `python/report.py` | Sinh `results/README.md`, các hình trong `results/figures/` và các bảng trong `results/tables/` (Pandas + Matplotlib). |

### Tương ứng Rust ↔ C++

| Rust | Port từ (pip_engine) |
|---|---|
| `encoder.rs` | `h3_encoder_kernel.hpp`, `h3_digits_kernel.hpp`, `h3_encoder.cpp`: encoder H3 vector hóa AVX2 |
| `block_table.rs` | `cell_block_table.hpp`: bảng khối chữ số, nhóm 16 thẻ SSE2 |
| `store.rs` | `fast_boundary_store.hpp`: bản ghi 128 byte, lưới con, đường gọn Lean |
| `kernel.rs` | `stage2_kernel.hpp`: hai cạnh nhúng SSE2, kernel quét AVX2 Hybrid / Skip |
| `exact.rs` | `exact_predicates.cpp`, `accelerated_pip.hpp`, `edge_x_index.hpp` |
| `index.rs` | `TriStateIndex::batch_staged`: pipeline 4 tầng có prefetch |
| `par.rs` | (mới) truy vấn đa luồng, chia khúc động. Bộ so sánh dùng cùng sơ đồ này cho engine C++. |
| `lib.rs` | Giao diện C (FFI) cho bộ so sánh |

**Phạm vi.** Chỉ port đường **truy vấn**; bộ **dựng** chỉ mục vẫn là của C++.
- Bộ so sánh dựng `TriStateIndex` bằng C++ rồi chép các mảng phẳng sang Rust. Nhờ vậy hai bên truy vấn trên đúng một chỉ mục.
- libh3 (C) vẫn dùng cho đường hiếm của encoder (điểm rất sát biên ô H3), giống bản C++.

## Năm biến thể biên dịch

Mỗi biến thể đổi đúng **một** yếu tố so với `gcc`, để tách nguồn gốc khoảng chênh khỏi bản thân ngôn ngữ.

| Biến thể | Engine C++ | Engine Rust | Câu hỏi nó trả lời |
|---|---|---|---|
| `gcc` | g++ 13, cờ của dự án: `-O3 -ffp-contract=off -mpopcnt`; TU kernel thêm `-mavx2 -mfma`. Đúng như bản chính. | rustc 1.99, `opt-level=3`, LTO fat, 1 codegen unit, `+popcnt`; kernel AVX2 qua `#[target_feature]` | Rust so với bản build hiện tại |
| `clang` | clang++ 17 (LLVM), cùng cờ | như `gcc` | khác biệt có phải do GCC ↔ LLVM? |
| `lto` | g++ 13 thêm `-flto` | như `gcc` | khác biệt có phải do tối ưu xuyên tệp? |
| `rsnolto` | như `gcc` | hồ sơ release mặc định của cargo (không LTO, 16 codegen unit) | LTO của Rust có phải nguồn gốc? |
| `native` | g++ 13 thêm `-march=native` | `target-cpu=native` | cờ theo đúng CPU này giúp bao nhiêu? |

Đa luồng (1–12 luồng) chỉ đo với `gcc`. libh3 (C) giữ cờ mặc định ở mọi biến thể.

## Tái lập

Chạy trong WSL. Điều kiện: dự án chính đã đồng bộ và build ở `~/pip_engine`.

```bash
# cài Rust một lần, vào thư mục người dùng (không cần sudo, không sửa .bashrc)
curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh -s -- -y --no-modify-path --profile minimal

bash /mnt/d/Code/T-DGGS-PiP/pip_engine_rs/scripts/run_compare.sh full build   # đồng bộ, build 5 biến thể (~3 phút), đo (~8 phút), sinh báo cáo
bash /mnt/d/Code/T-DGGS-PiP/pip_engine_rs/scripts/run_compare.sh quick        # chạy thử nhanh (2 quốc gia, ít điểm)
```

**Gỡ hoàn toàn:**
- `rustup self uninstall`;
- xóa `~/pip_engine_rs` trong WSL;
- xóa thư mục này.
