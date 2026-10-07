# Thử nghiệm: lõi truy vấn Tri-State viết lại bằng Rust

Thư mục này **tách biệt** khỏi `pip_engine` (C++): không sửa gì trong dự án chính. Máy: AMD Ryzen 5 PRO 7530U with Radeon Graphics (12 luồng phần cứng), WSL2 (Linux 6.6.87.2-microsoft-standard-WSL2). Thời gian đo: 2026-10-06 04:28:35 UTC → 2026-10-06 04:36:48 UTC. Sinh tự động bởi `python/report.py` từ `results/`.

## Câu hỏi và trả lời ngắn

**Viết bằng Rust có làm hệ thống nhanh hơn không?** Bản Rust nhanh hơn một chút, và cho kết quả giống hệt (0 điểm sai).

- **Một luồng, cùng thuật toán, cùng chỉ mục, cùng điểm**: Rust ÷ C++ (bản build hiện tại, g++ 13) trung vị **×1.03** — điểm đều ×1.03 (×1.00–×1.07), sát biên ×1.03 (×1.01–×1.10) (Bảng 1, Hình R1a).
- **Phần chênh đó đến từ cách biên dịch, không phải ngôn ngữ.** Chỉ bật LTO (`-flto`) cho bản C++: chính bản C++ nhanh thêm +6% (trung vị) và Rust ÷ C++ còn **×0.98** — điểm đều ×0.97 (×0.95–×1.00), sát biên ×0.99 (×0.97–×1.04) — tức C++ nhỉnh hơn Rust. Giải thích phù hợp với số đo (chưa tách riêng từng chỗ inline): rustc luôn tối ưu xuyên suốt cả crate (kể cả hồ sơ mặc định của cargo vẫn tối ưu chéo giữa các phần của crate), còn C++ biên dịch từng tệp riêng — đường nóng `TriStateIndex::batch_staged` gọi encoder ở tệp khác (`h3_encoder.cpp`) — nên chỉ được tối ưu chéo như vậy khi bật LTO.
- Các yếu tố khác (Bảng 2, Hình R1b): tắt LTO phía Rust: Rust +3% (không chậm đi — LTO của Rust không phải nguồn gốc phần hơn); đổi C++ sang clang++ 17: C++ +2%, Rust ÷ C++ ×1.01; biên dịch native cho cả hai: C++ +1%, Rust +4%, Rust ÷ C++ ×1.03.
- Kiểm chéo: CÙNG một thư viện Rust, đo trong tiến trình của biến thể khác, lệch trung vị +0.2% (C++ đổi sang clang++ 17), +0.0% (C++ bật LTO) so với trong tiến trình g++, nên so sánh tuyệt đối giữa các biến thể tin được ở mức trung vị (từng nước riêng lẻ dao động tới ±10% giữa các tiến trình).
- Không có phép màu ngôn ngữ ở đây: C++ và Rust đều ra mã máy gốc, dùng cùng lệnh SIMD (AVX2) và cùng bố cục bộ nhớ. Những gì làm engine nhanh (pipeline có prefetch, kernel SIMD, bố cục 128 byte) đã có sẵn trong C++ và được port nguyên sang Rust.
- **Đòn bẩy thật để «tận dụng tối đa» máy là đa luồng**: cùng engine, dùng tới 12 luồng trên CPU 6 lõi cho ×3.5–×6.4 thông lượng so với một luồng (Bảng 3, Hình R3), lớn hơn mọi khác biệt ngôn ngữ hay trình biên dịch. Hai engine mở rộng như nhau trong sai số đo (Rust ÷ C++ theo số luồng: trung vị ×0.99–×1.04). Benchmark chuẩn của dự án hiện đo một luồng.
- Ngôn ngữ khác: C, C++, Rust, Zig cùng một hạng (mã máy gốc, điều khiển trực tiếp SIMD và bố cục bộ nhớ). Go, Java, C# có bộ gom rác và ít quyền điều khiển SIMD hơn, nên với lõi kiểu này khó bằng chứ không thể vượt; Python chỉ nên làm lớp bọc (dự án đã có module Python gọi lõi C++). GPU là hướng khác hẳn, cần phần cứng riêng.
- **Khuyến nghị**: nếu mục tiêu là tốc độ thì không cần viết lại engine bằng Rust; hai thay đổi trong chính bản C++ cho lợi ích bằng hoặc lớn hơn nhiều: bật LTO cho bản build C++ (+6% một luồng, chỉ đổi cờ biên dịch) và thêm truy vấn đa luồng (tới ×6.4 trên máy này). Rust đáng cân nhắc vì lý do khác (an toàn bộ nhớ, công cụ), không phải vì tốc độ.

## Phạm vi port

- **Đã port sang Rust** (2,201 dòng, chỉ dùng `std`, không crate ngoài): toàn bộ **đường truy vấn** mặc định — encoder H3 vector hóa AVX2 (lượng giác Cody-Waite, chiếu gnomonic, vòng chữ số, ô gốc + xoay), bảng khối kiểu Swiss table (SSE2), kho ô biên Fast (bản ghi 128 byte, lưới con, đường gọn Lean), kernel quét cạnh AVX2 (Hybrid / Skip), vị từ chính xác (orient2d, orient2d_adaptive) và ground truth dự phòng; pipeline lô 4 tầng có prefetch; truy vấn đa luồng (`std::thread::scope`).
- **Chưa port**: bộ **dựng** chỉ mục. Bộ so sánh dựng `TriStateIndex` bằng C++ rồi chép nguyên các mảng phẳng sang Rust, nên hai bên truy vấn trên **cùng một chỉ mục**. libh3 (C) vẫn dùng cho đường hiếm của encoder (điểm sát biên ô H3), giống hệt bản C++.
- Bộ so sánh `bench/compare.cpp` (492 dòng) liên kết engine C++ (biên dịch từ mã nguồn `pip_engine`, chỉ đọc) và thư viện Rust vào **một tiến trình**, đo xoay vòng như benchmark chuẩn.

## Kiểm tính đúng

Mỗi biến thể biên dịch (5) × mỗi quốc gia × cả hai khối lượng — tổng 385,000,000 lần kiểm điểm:

- encoder Rust khác encoder C++: **0** ô (khớp từng bit);
- sai so với ground truth chính xác: C++ **0**, Rust **0**; Rust khác C++: **0** điểm;
- bố cục bảng khối trùng thứ tự khe với C++: **có**; bộ nhớ chỉ mục bằng nhau từng byte: **có**.

## Bảng 1 — Một luồng, bản build hiện tại: thông lượng (Mpts/s) và Rust ÷ C++

Benchmark chuẩn v1: 10M điểm đều (seed 101), 1M điểm sát biên (seed 102), 5 lượt xoay vòng, lấy lượt nhanh nhất của mỗi bên. «÷» > 1: Rust nhanh hơn. `*` = xung nhịp đổi > 15% trong phép đo (bỏ khỏi trung vị / khoảng).

| Quốc gia | res | Khối lượng | C++ (g++) | Rust | Rust ÷ C++ |
|---|---|---|---|---|---|
| VNM | 9 | điểm đều | 24.5 | 24.4 | ×1.00 |
| VNM | 9 | sát biên | 17.1 | 17.3 | ×1.01 |
| NOR | 9 | điểm đều | 22.6 | 24.1 | ×1.07 |
| NOR | 9 | sát biên | 11.4 | 11.5 | ×1.01 |
| IDN | 8 | điểm đều | 23.0 | 23.4 | ×1.02 |
| IDN | 8 | sát biên | 15.5 | 16.2 | ×1.04 |
| CHL | 8 | điểm đều | 26.1 | 26.5 | ×1.01 |
| CHL | 8 | sát biên | 16.3 | 16.8 | ×1.03 |
| USA | 6 | điểm đều | 26.5 | 27.2 | ×1.03 |
| USA | 6 | sát biên | 14.0 | 14.4 | ×1.03 |
| RUS | 6 | điểm đều | 24.2 | 25.2 | ×1.04 |
| RUS | 6 | sát biên | 14.5 | 14.8 | ×1.02 |
| CAN | 8 | điểm đều | 14.8 | 15.6 | ×1.05 |
| CAN | 8 | sát biên | 10.7 | 11.8 | ×1.10 |
| **trung vị** |  | điểm đều | 24.2 | 24.4 | **×1.03** |
| **trung vị** |  | sát biên | 14.5 | 14.8 | **×1.03** |

## Bảng 2 — Tách nguyên nhân: mỗi biến thể đổi đúng một yếu tố biên dịch

Rust ÷ C++ trong cùng tiến trình, trung vị trên 7 nước (khoảng min–max). Các biến thể chạy xen kẽ theo quốc gia trong cùng phiên; thông lượng tuyệt đối của mọi biến thể nằm trong `tables/table1_st.csv`.

| Biến thể | điểm đều | sát biên | chung |
|---|---|---|---|
| bản build hiện tại: C++ g++ 13 ↔ Rust (LTO) | ×1.03 (×1.00–×1.07) | ×1.03 (×1.01–×1.10) | **×1.03** |
| C++ đổi sang clang++ 17 (LLVM) | ×1.02 (×0.98–×1.12) | ×1.00 (×0.93–×1.08) | **×1.01** |
| C++ bật LTO (-flto) | ×0.97 (×0.95–×1.00) | ×0.99 (×0.97–×1.04) | **×0.98** |
| Rust tắt LTO (hồ sơ cargo mặc định) | ×1.04 (×1.02–×1.19) | ×1.06 (×1.04–×1.12) | **×1.06** |
| cả hai biên dịch cho đúng CPU này (native) | ×1.02 (×0.99–×1.08) | ×1.03 (×1.01–×1.11) | **×1.03** |

## Bảng 3 — Đa luồng (bản build hiện tại): trung vị trên 7 quốc gia

Cùng sơ đồ chia khúc động cho cả hai engine (khúc 16384 điểm, bộ đếm nguyên tử), mỗi số luồng đo xoay vòng 5 lượt. «×1 luồng» = thông lượng ÷ thông lượng 1 luồng của chính engine đó.

| Luồng | điểm đều: C++ | điểm đều: Rust | sát biên: C++ | sát biên: Rust |
|---|---|---|---|---|
| 1 | 24.3 (×1.00) | 24.5 (×1.00) | 14.3 (×1.00) | 14.6 (×1.00) |
| 2 | 47.4 (×1.98) | 50.2 (×2.01) | 27.5 (×1.97) | 29.3 (×2.00) |
| 4 | 90.1 (×3.68) | 92.9 (×3.66) | 47.5 (×3.55) | 48.9 (×3.53) |
| 6 | 109.3 (×4.48) | 111.6 (×4.40) | 63.4 (×4.96) | 58.5 (×4.31) |
| 8 | 123.1 (×5.01) | 122.0 (×4.90) | 59.0 (×4.90) | 59.3 (×4.54) |
| 12 | 142.5 (×5.75) | 135.6 (×5.23) | 65.9 (×4.79) | 64.0 (×4.75) |

Ô ghi «Mpts/s (×1 luồng)». Dưới tải toàn lõi, laptop hạ xung nhịp: canary trước và sau phép đo 12 luồng lệch 1–25%, và 10 phép đo nhiều luồng mang cờ đổi xung nhịp > 15%. Bảng giữ cả các phép đo đó (chúng phản ánh đúng máy khi chạy hết lõi); tỉ số C++ ↔ Rust vẫn công bằng vì hai bên chạy xen kẽ trong cùng phép đo.

## Biểu đồ

**Hình R1 — Rust ÷ C++: (a) theo quốc gia, bản build hiện tại; (b) theo từng yếu tố biên dịch.**

![Hình R1](figures/fig_r1_ratio.png)

**Hình R2 — Thông lượng một luồng theo quốc gia (bản build hiện tại).**

![Hình R2](figures/fig_r2_throughput.png)

**Hình R3 — Thông lượng theo số luồng.**

![Hình R3](figures/fig_r3_scaling.png)

Mỗi hình có bản nền tối (`*_dark.png`); số liệu của mọi hình nằm trong `tables/`.

## Giới hạn

- Một máy (laptop 15 W), WSL2. Xung nhịp lõi ước lượng (canary) trong các phép đo một luồng 3.94 GHz, khoảng 3.79–4.02. Canary chỉ đo một lõi lúc rảnh, không phản ánh xung nhịp toàn lõi khi chạy nhiều luồng.
- Mỗi biến thể là một tiến trình riêng (xen kẽ theo quốc gia, thứ tự xoay). Chỉ so tỉ số **trong** cùng tiến trình.
- clang++ 17 dùng LLVM 17, rustc 1.99 dùng LLVM 23: cùng họ LLVM chứ không cùng phiên bản backend.
- Bộ dựng chỉ mục chưa port; thời gian dựng không thuộc phép đo này.
- Biến thể native chỉ chạy được trên CPU cùng tập lệnh (Zen 3, AVX2); bản phát hành phải giữ cờ mặc định + chọn kernel lúc chạy như hiện nay.

## Tái lập

```bash
# trong WSL; cần pip_engine đã đồng bộ và build ở ~/pip_engine (scripts/sync_to_wsl.sh của dự án chính)
curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh -s -- -y --no-modify-path --profile minimal   # một lần
bash /mnt/d/Code/T-DGGS-PiP/pip_engine_rs/scripts/run_compare.sh full build   # đồng bộ, build 5 biến thể, đo, sinh báo cáo
```
