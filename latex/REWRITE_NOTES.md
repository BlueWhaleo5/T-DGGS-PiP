# Ghi chú viết lại bài báo

Đối chiếu từng khẳng định của bản thảo gốc (`archive/main_v0.tex`) với số đo của dự án. Cột «Nguồn» trỏ vào `pip_engine/docs/spec.md` (§) hoặc
khóa số liệu `\R{...}` trong `generated/results.tex` (sinh từ benchmark chuẩn, lượt 2026-10-19).

Hành động: **Giữ** = có bằng chứng, chỉ cần thêm số; **Sửa** = ý đúng một phần hoặc mô tả khác cài đặt; **Bỏ** = sai hoặc không có số đo.

## 1. Đối chiếu khẳng định

### Tóm tắt và Mở đầu (`sections/00_abstract.tex`, `sections/01_introduction.tex`)

| # | Bản thảo nói | Thực tế | Nguồn | Hành động |
|---|---|---|---|---|
| C1 | «Juhász và cộng sự (SIGSPATIAL 2024)» | Bài demo 4 trang, **một tác giả**, SIGSPATIAL '26. Trọng tâm của bài đó là chi phí mã hóa on-the-fly và lợi ích của dữ liệu đã đánh chỉ mục sẵn trên 4 DGGS trong DuckDB | trang 1 của bài Juhász; `refs.bib` | Sửa trích dẫn và mô tả |
| C2 | Lọc 88–92% điểm ô biên ở O(1) «trong 2 chu kỳ CPU» | 83.9–89.5% với điểm đều, chỉ 5.6–7.7% với điểm sát biên, giảm dần theo số cạnh K của ô. Bật Stage 1 **chậm hơn** 25–56% ở ô ≤ 2 cạnh; ảnh hưởng đầu-cuối ≈ 0. «2 chu kỳ» chưa từng đo được (có 2 phép chia và nhánh phụ thuộc dữ liệu) | §3, §8.7, §9.9 | Sửa con số, bỏ «2 chu kỳ» |
| C3 | AVX-512 kiểm «8 nửa mặt phẳng trong đúng 1 chu kỳ» | Đổi riêng Stage 2 từ AVX2 sang AVX-512: thông lượng đầu-cuối ×0.99–1.12. Lượt chuẩn chạy AVX2 | §8.11, §10.4, §10.6 | Bỏ |
| C4 | Slab đơn điệu với mảng hệ số góc M, `y_eval = m·(px−x0)+y0`, xoay ε = 1e-7 rad khi dựng | Cài đặt dùng vị từ định hướng có bộ lọc tĩnh + `orient2d` chính xác cho lane không chắc; **không** có mảng M. Xoay ε làm đổi hình học nên mâu thuẫn với «exact» | §2, §8.2, §8.11, §12.1 | Viết lại theo cài đặt |
| C5 | Jacobson cho Rank **và** Select O(1), phụ trợ ≤ 0.05L | Jacobson chỉ cho Rank; Select cần mẫu riêng. Phụ trợ đo được 2.1–3.5% (vẫn < 5%), nhưng offset Rank/Select chỉ chiếm 0.2–0.3% bộ nhớ. Bố cục mặc định hiện tại là Succinct của dự án (bản ghi 32 B + bảng cạnh chung, §21), không phải dòng bit Euler | §7.7, §21 | Sửa: Rank/Select chỉ còn là biến thể ablation |
| C6 | SoA 32L byte, nạp stride-1, 8 double = 1 dòng cache | 40 B/cạnh (cần Y1). K trung bình chỉ 1.2–1.5 nên SoA chạm nhiều dòng cache hơn AoS; SoA chỉ có lợi khi K ≥ 8 | §7.7, §8.11, §21 | Sửa |
| C7 | «Triệt tiêu hoàn toàn» đánh đổi độ phân giải / bùng nổ số ô | Bộ nhớ nhỏ hơn bảng ô của Juhász ở res mịn (VNM res 9: 4.57 MB so với 33.6 MB), nhưng đổi res vẫn là đánh đổi: res thô thì nhiều cạnh mỗi ô, res mịn thì nhiều ô | §20.3, §22.4 | Sửa, bỏ «hoàn toàn» |
| C8 | Mã hóa: Chebyshev bậc 7 đạt < 1e-11, tăng tốc 4–6× | Bậc 7 chỉ đạt 1.0e-8; cần bậc 13 (sin) và 14 (cos). Ô res 15 cách nhau ≈ 8e-8 rad (không phải 1e-6). Phần lượng giác nhanh 12–21×; cả encoder nhanh 19–40× so với libh3, chủ yếu nhờ viết lại vòng ghép chữ số. Cell ID trùng libh3 100% là nhờ dải bảo vệ + đường dự phòng, không phải nhờ biên sai số | §6.2, §6.3, §6.6, §8.1, §8.11 | Sửa (đây là đóng góp thật, viết đúng) |
| C9 | Tích hợp mô-đun C++20 vào nhân DuckDB | **Chưa làm** (ngoài phạm vi). Có module Python, pipeline ETL, dashboard Streamlit | §11 | Bỏ hoặc chuyển sang «hướng tiếp» |
| C10 | Hơn 300 triệu điểm thật (AIS, NYC Taxi), đa giác tới 120.000 đỉnh | Benchmark dùng `\R{points_distinct_m}`M điểm khác nhau (`\R{points_eval_m}`M lượt đánh giá), tổng hợp có seed: đều trong hộp bao, đều trong đa giác, sát biên. Đa giác là 7 quốc gia Natural Earth (4K–68K đỉnh), London đô thị và BRA/ZAF toàn cầu. Đa giác sao 100K–300K đỉnh chỉ có ở Pha 4–5 | §9.3, §22, `benchmark/README.md` | Sửa theo dữ liệu thật |
| C11 | «Vượt trội SOTA cả về thông lượng và tính toàn vẹn» | Đúng với GEOS (×`\R{tri_div_geos.boundary.med}`–`\R{tri_div_geos.bbox.med}`) và slab. Với Juhász bảng tối ưu: nhanh hơn trên điểm đều (×`\R{tri_div_juh_t.bbox.med}` hộp bao, ×`\R{tri_div_juh_t.inside.med}` trong đa giác), nhưng **chậm hơn trên điểm sát biên ở `\R{tri_div_juh_t.boundary.below1}`/`\R{countries}` nước** (×`\R{tri_div_juh_t.boundary.med}`) | §22.3–22.4 | Sửa |

### Kiến trúc và thuật toán (`sections/02_tristate_grid.tex`, `sections/03_predicate.tex`)

| # | Bản thảo nói | Thực tế | Nguồn | Hành động |
|---|---|---|---|---|
| C12 | Phân loại ô bằng Bresenham + flood fill | Raster cạnh + loang vùng theo khối (`FloodMode::Blocks`). Phần bản thảo bỏ sót: **ô H3 là lục giác trắc địa, còn đa giác là phẳng**, nên cần hộp ô chứng minh được để phân loại đúng (§19); lon/lat ngoài miền đi đường chính xác | §4, §16.5–16.6, §19 | Sửa và thêm |
| C13 | Ngữ nghĩa «trong hoặc trên biên» | Đúng; cài đặt định nghĩa ở §1 (biên tính là trong, quy tắc chẵn-lẻ) | §1 | Giữ, viết chính xác |
| C14 | Thiếu: lưới thô theo khối | Lưới thô (§17) là nguồn chính của lợi thế trên điểm đều: ×`\R{tri_div_flat.bbox.med}` (hộp bao), ×`\R{tri_div_flat.inside.med}` (trong đa giác), ×`\R{tri_div_flat.boundary.med}` (sát biên). Tắt lưới thô thì Tri-State chỉ ngang Juhász tối ưu (×`\R{flat_div_juh_t.bbox.med}`) | §17, §22.4 | **Thêm**: phải có trong bài, kèm số khi tắt |
| C15 | Thiếu: bảng khối chữ số, pipeline lô, bố cục Succinct, dựng song song | Đây là các thành phần thật của engine hiện tại | §7.4, §8.4–8.5, §18, §21 | Thêm |

### Phân tích (`sections/05_analysis.tex`, `tables/tab_complexity.tex`)

| # | Bản thảo nói | Thực tế | Nguồn | Hành động |
|---|---|---|---|---|
| C16 | Chứng minh exact, trường hợp 3 dựa trên `y_eval` và nửa khoảng | Phải chứng minh lại theo vị từ định hướng chính xác (`orient2d` thích nghi), cộng hộp ô chứng minh được cho trường hợp 1–2 | §1, §2, §12.1, §19 | Viết lại |
| C17 | E[T] với T_stage1 = 2 chu kỳ, T_stage2 ≤ 4 chu kỳ | Đo thực: điểm sát biên ~63–77 ns/điểm (mã hóa ~22, bảng khối ~9, bản ghi + hộp ~8, quét cạnh ~24 ở USA) | §23.1 | Thay bằng phân rã đo được |
| C18 | `Space_idx = L·log₂|C| + o(L)` | Không có nghĩa; bộ nhớ thật nằm ở bảng ô, bản ghi ô biên và mảng cạnh | §7.7 | Bỏ, dùng bộ nhớ đo (Hình 4) |
| C19 | Bảng 1 có «Simba (TKDE'20)» | Dự án không so với Simba; baseline `slab` chỉ **giống ý tưởng** Simba. Thông tin trích dẫn Simba cũng nghi sai (`refs.bib`) | §9.2 | Sửa tên, bỏ Simba nếu không đo |

### Thực nghiệm và Kết luận (`sections/06_experiments.tex`, `sections/07_conclusion.tex`)

| # | Bản thảo nói | Thực tế | Nguồn | Hành động |
|---|---|---|---|---|
| C20 | Xeon Platinum 8375C, 32 nhân, 256 GB, `-mavx512*`, DuckDB v1.0.0 | Lượt chuẩn: AMD Ryzen 5 PRO 7530U (Zen 3), WSL2, AVX2, g++-13 -O3 + LTO, cắm sạc, canary `\R{canary_ghz}` GHz. Phần AVX-512 đo trên AWS c6i (8375C, 4 vCPU) và c7i, **với engine cũ** (trước §16–§21) | `benchmark/phase5_env.txt`, §10 | Sửa; hoặc đo lại trên Xeon |
| C21 | RQ1 «vượt R-tree, GEOS, Juhász, Simba bao nhiêu lần» | Xem C11. R-tree không còn trong benchmark chuẩn | §9.12, §22 | Sửa |
| C22 | RQ2 FPR/FNR | Tri-State `\R{exact_errors}` điểm sai, `\R{geos_mismatch}` khác GEOS trên `\R{geos_rows}` hàng. Juhász sai `\R{juh_err.boundary.med}`% điểm sát biên (trung vị), `\R{juh_err.inside.med}`% điểm trong đa giác | §22, Bảng 1–2 | Giữ, điền số |
| C23 | RQ3 tiết kiệm RAM so với R-tree và bảng băm DGGS | So với bảng ô của Juhász: nhỏ hơn ở res mịn. So với R-tree: số đo cũ (§9.8) cho R-tree **nhỏ hơn** 1.05–12× với ≤ 100K đỉnh, đo trên bố cục Fast trước §21 | §9.8, §21, §22.4 | Đo lại nếu giữ RQ này |
| C24 | RQ4 ablation (Stage 1, Stage 2 AVX-512, encoder) | Stage 1: trong nhiễu. Stage 2 SIMD: +25–33% trên điểm sát biên. Encoder: là đóng góp lớn nhất. Lưới thô: xem C14. Số ablation cũ (E6) đo trên engine Pha 4–5; nếu đưa vào bài cần chạy lại E6 với engine hiện tại | §9.9, §10.4, §17 | Chạy lại E6 |
| C25 | On-the-fly | GEOS nhanh hơn ở `\R{otf.geos_wins_split.1}`/`\R{otf.configs.1}` cấu hình khi dựng chỉ mục tách riêng (1 luồng); gọi một lệnh: `\R{otf.geos_wins_onecall.1}`/14 (1 luồng), `\R{otf.geos_wins_onecall.mt}`/14 (12 luồng) | §20.1, Bảng 4 | Thêm (giới hạn quan trọng) |
| C26 | Kết luận: «giải quyết triệt để», «duy trì toàn bộ ưu thế tốc độ của Hash-Join» | Sai trên điểm sát biên (C11). Kết luận đúng: exact với chi phí đo được; nhanh hơn hash-join khi phần lớn điểm ở xa biên; chậm hơn khi điểm dồn quanh biên | §22.4, §23 | Viết lại |

## 2. Đóng góp có bằng chứng (khung cho phần Đóng góp mới)

1. **Join PiP chính xác trên lưới H3:** `\R{exact_errors}` điểm sai và `\R{geos_mismatch}` khác GEOS trên `\R{points_distinct_m}`M điểm. Lập luận
   đúng nhờ hộp ô chứng minh được (lục giác trắc địa so với đa giác phẳng) và vị từ định hướng chính xác (§1, §2, §19).
2. **Encoder H3 vector hóa trùng từng bit với libh3,** nhanh 19–40× (§6, §8.1). Mọi phương pháp dựa trên DGGS đều dùng được, Juhász cũng vậy.
3. **Tri-State phân cấp (lưới thô theo khối):** trả lời phần lớn điểm ở xa biên mà không cần mã hóa đầy đủ (§17).
4. **Đánh giá công bằng với hash-join của Juhász** (cùng tập ô, cùng encoder, bảng như bài và bảng tối ưu), ba loại điểm. Kết quả hai chiều:
   nhanh hơn ×`\R{tri_div_juh_t.bbox.med}` trên điểm đều, chậm hơn ×`\R{tri_div_juh_t.boundary.med}` trên điểm sát biên. Khoảng chênh trên
   điểm sát biên chính là chi phí của tính chính xác: đúng những điểm mà Juhász sai `\R{juh_err.boundary.med}`%.
5. **Kết quả âm có số đo:** Stage 1 88–92%, AVX-512 «1 chu kỳ», sin bậc 7, Rank/Select là mấu chốt bộ nhớ, gom điểm theo ô (§23). Các kết quả
   này có giá trị cho người đọc muốn tái lập.

## 3. Tài liệu tham khảo (R)

Chi tiết trong `refs.bib`. Tóm tắt:

| Khóa v0 | Vấn đề |
|---|---|
| `juhasz2024accelerating` | Sai năm, sai nơi đăng, sai số tác giả → `juhasz2026accelerating` |
| `raasveldt2024duckdb` | Sai năm và trang → `raasveldt2019duckdb` |
| `xie2020simba` | Tác giả, tiêu đề, nơi đăng không khớp với bài Simba đã biết (SIGMOD 2016) — cần tra |
| `grossi2021succinct` | Không xác minh được, nghi không tồn tại |
| `kipf2021radixspline` | Nghi sai nơi đăng (aiDM 2020); không liên quan tới câu trích dẫn |
| `sahr2021hexagonal` | Chưa kiểm chứng; nên dùng `sahr2003geodesic` |

Phải tra DOI cho **mọi** mục trước khi nộp. Không trích dẫn mục nào chưa đọc được bản gốc.

## 4. Quyết định của nhóm (2026-10-23) và cách bản viết lại xử lý

1. **Tiếng Anh, khuôn IEEE** (`IEEEtran`, conference): đã viết lại toàn bộ.
2. **Định vị:** phương pháp mới **kèm phân tích chi phí trung thực**: chính xác tuyệt đối, nhanh hơn GEOS một bậc, nhanh hơn hash-join
   trên điểm đều, chậm hơn hash-join trên điểm sát biên và đo đúng phần chênh đó là giá của tính chính xác. Lý do chọn: mọi đóng góp ở
   mục 2 đều có số đo, còn hướng «bài tái lập/phản biện» sẽ bỏ phí encoder, hộp ô chứng minh được và lưới thô, vốn là phần mới thật.
   Các khẳng định sai của bản gốc được đưa vào mục «Design claims that did not hold» (VII-I) thay vì giấu đi.
3. **Tiêu đề giữ nguyên.** Phần «Succinct Bitwise Boundary Encoding» được gắn vào bảng khối: chỉ số ô biên = rank trên mặt nạ 49 bit
   (III-C). Cần xem lại tiêu đề sau.
4. **Tên nhóm và email giữ nguyên** (`frontmatter/title.tex`).
5. **Phần cứng:** giữ kết quả laptop AVX2, nêu rõ giới hạn (VIII), đề xuất Xeon AVX-512 thế hệ 4–5, EPYC 9004 (Zen 4), tùy chọn Graviton4.

## 5. Bản viết lại đã xử lý C1–C26 thế nào

| Nhóm | Cách xử lý |
|---|---|
| C1, R | Trích dẫn đúng Juhász 2026 (1 tác giả, demo), DuckDB 2019; bỏ mọi trích dẫn chưa xác minh của v0; thêm Žalik 2001, ACT, Raster Intervals, S2, Shewchuk, Jacobson, GEOS (cần tra trang trước khi nộp) |
| C2, C3, C5, C6, C8 | Viết lại theo cài đặt; con số gốc của v0 chỉ còn trong VII-I, kèm số đo |
| C4, C16 | Stage 2 mô tả theo `orient2d` có bộ lọc; chứng minh viết lại (Định lý 1) |
| C7, C17, C18 | Bỏ công thức không gian và số chu kỳ; thay bằng bộ nhớ và phân rã thời gian đo được |
| C9, C10, C20 | Bỏ DuckDB, AIS/NYC, Xeon 32 nhân; mô tả đúng máy, dữ liệu, khối lượng |
| C11, C21, C26 | Kết quả hai chiều với hash-join tối ưu, nêu ngay trong tóm tắt và mở đầu |
| C12–C15 | Thêm hộp ô chứng minh được, lưới thô, bảng khối, bố cục ô biên, pipeline |
| C19, C23, C24 | Bỏ Simba và R-tree (không có trong benchmark chuẩn); ablation chỉ dùng số đã đo |
| C25 | Bảng on-the-fly / L2 (Bảng III) |

## 6. Việc còn lại trước khi nộp

- Biên dịch thử (Overleaf hoặc TeX Live) và sửa lỗi dàn trang; Bảng I rộng 16 cột cần kiểm có vừa trang không.
- Tra DOI và số trang của mọi mục trong `refs.bib` (đánh dấu VERIFY).
- Xem lại tiêu đề (quyết định 3).
- Nếu có điều kiện: đo lại trên phần cứng đề xuất ở mục VIII và ghi độ phân tán.
