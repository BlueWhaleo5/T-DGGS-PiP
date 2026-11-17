# Sổ nghiên cứu: T-DGGS-PiP

Nhãn bằng chứng: **[A]** tài liệu đã công bố · **[B]** suy dẫn toán học của dự án · **[C]** đã kiểm bằng code chạy được ·
**[D]** giả thuyết chờ kiểm · **[E]** ý tưởng suy đoán. Nguồn [C]: `pip_engine/docs/spec.md` (§) và `pip_engine/docs/results/`.

## 1. Sổ quyết định

| Ngày | Quyết định | Lý do | Trạng thái |
|---|---|---|---|
| 2026-10-19 | Benchmark chuẩn v2: thêm điểm đều trong đa giác, Tri-State tắt lưới thô, Juhász bảng tối ưu | Kiểm tra công bằng (§22) | Xong [C] |
| 2026-10-19 | Không tích hợp gom điểm theo ô | Dưới ngưỡng ×1.3 ở 7/7 nước (§23) | Xong [C] |
| 2026-10-23 | Viết lại bài bằng tiếng Anh, khuôn IEEE; giữ tiêu đề và tác giả giả định | Yêu cầu của người dùng | Xong, chưa biên dịch |
| 2026-11-14 | Coi bản thảo gốc (`latex/archive/main_v0.tex`) là đề xuất, không phải kết quả | Audit giai đoạn I: nhiều lỗi nền tảng | Xong |
| 2026-11-14 | **Đề xuất** đổi trọng tâm bài: từ «tri-state + succinct» sang «mã hóa theo nhu cầu của phép join + tính chính xác có chứng nhận» | Tri-state đã có trong ACT, IDEAL, S2, RI/APRIL; đóng góp có số đo nằm ở encoder và lưới thô | **Đã duyệt 2026-11-14** |
| 2026-11-14 | Không đưa tích hợp DuckDB vào phạm vi | Quyết định của người dùng | Chốt: bài định vị là thư viện, không phải toán tử trong DBMS |
| 2026-11-14 | Không dùng AWS cho phép đo trên máy chủ | Quyết định của người dùng | Chốt: giữ laptop AVX2, nêu rõ là giới hạn |
| 2026-11-14 | Nới hộp ô thêm `16·u / (sin r_min · cos φ)` quanh tâm mặt icosahedron (§25) | `exactness_probe` tìm ra phản ví dụ thật: 77 227 điểm ngoài hộp, test đầu-cuối 112/112 kết quả sai ở res 15 | Xong [C]: 138 test qua |
| 2026-11-15 | Không báo hiện tượng libh3 cho dự án H3 gốc | Quyết định của người dùng | Chốt; phát hiện chỉ nằm trong bài báo và spec §25 |
| 2026-11-15 | Cài TeX Live vào `~/texlive` trong WSL; biên dịch bằng `latex/scripts/build_wsl.sh` | Người dùng cho phép | Xong: bài 9 trang, 0 lỗi |
| 2026-11-15 | Chưa chọn hội nghị | Quyết định của người dùng | Giữ khuôn IEEE; chọn nơi nộp sau vòng 2 của tổng quan tài liệu |
| 2026-11-15 | Thêm kịch bản NYC nhiều đa giác và baseline S2ShapeIndex (spec §26) | Người dùng duyệt tải dữ liệu và S2 | Xong lần đo đầu: thắng S2 ở 5 đa giác lớn, ngang ở 195, thua ×2.7 ở 38 797 đa giác nhỏ |

## 2. Sổ rủi ro

| # | Rủi ro | Mức | Bằng chứng hiện có | Việc cần làm |
|---|---|---|---|---|
| R1 | Chuỗi chứng minh tính chính xác có mắt xích chỉ kiểm thực nghiệm: hằng số dải bảo vệ `Ka=256, Kb=16`, và độ nhất quán `cellToBoundary` / `latLngToCell` của libh3. **Mắt xích thứ hai đã gãy và đã sửa (§25)**: sai số acos của libh3 quanh tâm mặt nay có luật `u / sin r` suy từ mã nguồn và đo được (K ≤ 0.44 theo cung, dùng 16). Còn lại: cận sai số hình thức cho dải bảo vệ | Lớn (trước: nghiêm trọng) | Ô biên tự chứng nhận lúc chạy (kiểm hộp, `BoxViolation`); ô trong / ngoài thì không. Đo: lệch tối đa nằm trong dải 16–31 lần [C] | Chứng minh cận sai số của encoder; hoặc dựng hộp từ đỉnh tự tính có cận; kiểm phản chứng dọc mọi cạnh ô |
| R2 | Tính mới: phân loại ba trạng thái và «cạnh gốc ở ô biên» đã có từ trước | Nghiêm trọng → **lớn** sau vòng 1 | `LITERATURE_REVIEW.md`: ba đóng góp của hướng B chưa thấy công trình trước (mã hóa theo nhu cầu, encoder H3 vector hóa, tính chính xác có kiểm chứng), nhưng nhiều nguồn mới đọc ở mức tóm tắt | Vòng 2: đọc toàn văn các nguồn còn lại; mọi tuyên bố viết kèm «theo hiểu biết của chúng tôi» |
| R3 | Thiếu baseline gần nhất: S2ShapeIndex (bắt buộc), ACT, IDEAL; encoder thiếu h3o và bản fork SIMD của H3. Thiếu dữ liệu chuẩn của cộng đồng: taxi NYC × boroughs / neighborhoods / census; thiếu kịch bản nhiều đa giác | Nghiêm trọng | Benchmark chuẩn chỉ có GEOS, slab, hai bản Juhász [C] | Thêm baseline, cùng ngữ nghĩa hoặc nêu rõ khác biệt |
| R4 | Chậm hơn hash-join tối ưu trên điểm sát biên (×0.64, 7/7 nước) | Lớn | §22, §23 [C] | Trình bày như giá của tính chính xác; không tuyên bố «vượt trội» |
| R5 | Một laptop, WSL2, AVX2; không ghi độ phân tán; dữ liệu điểm tổng hợp; mỗi truy vấn một đa giác | Lớn | `benchmark/README.md` mục Giới hạn [C] | Máy chủ, ≥ 10 lần lặp, NYC taxi + ranh giới thật, join nhiều đa giác |
| R6 | Chưa tích hợp DuckDB | Lớn với hội nghị CSDL | Ngoài phạm vi từ đầu | Extension DuckDB hoặc nêu rõ là thư viện |
| R7 | `refs.bib` còn mục đánh dấu VERIFY (bài đã biên dịch được 2026-11-15) | Thấp | `latex/README.md` | Tra DOI |
| R8 | Join nhiều đa giác nhỏ: chậm hơn S2ShapeIndex ×2.7 và tốn 650+ MB, vì mỗi đa giác một chỉ mục riêng và lưới lọc phủ toàn cầu | **Nghiêm trọng** | spec §26, `docs/results/nyc/` | Thiết kế bảng khối chung cho mọi đa giác (việc cài đặt lớn, cần người dùng duyệt) |

## 3. Sổ cơ hội

| # | Cơ hội | Nhãn | Ghi chú |
|---|---|---|---|
| O1 | Mã hóa theo nhu cầu của phép join: chỉ mã hóa tới độ phân giải mà phép join cần (lượt thô float32 trả lời trước khi mã hóa mịn) | [C] cho H3 + PiP; [D] cho tổng quát | Lưới thô ×3.23 / ×2.03; có thể áp cho group-by theo ô, lọc theo vùng |
| O2 | Encoder H3 SIMD trùng từng bit với libh3, ×25–38 | [C]; tính mới [D] | Có bản fork SIMD năm 2026 báo ~×2 và không trùng bit hoàn toàn: cần so trực tiếp |
| O3 | Tính chính xác tự chứng nhận, không phụ thuộc libh3 | [D], có bằng chứng mới [C] | §25: so với mốc 80 bit, libh3 đặt sai ô 7.8% điểm thử sát cạnh ô, kernel của dự án 0.39%. Một encoder tự nhất quán (không acos) là khả thi và chính xác hơn bản gốc; đổi lại mất tính trùng bit trong vùng ~1e-8 rad quanh 20 tâm mặt |
| O6 | Báo lỗi cho H3 upstream: `latLngToCell` không nhất quán với `cellToBoundary` quanh tâm mặt (sai tới u / sin r) | [C] hiện tượng; [D] chưa tra issue upstream | Có ca tái hiện tối thiểu trong `tests/test_delta_bound.cpp` |
| O4 | Join ba giá trị (trong / ngoài / chưa biết) cho dữ liệu chỉ lưu mã ô | [E] | Kịch bản «pre-indexed» của Juhász; cần khảo sát tài liệu |
| O5 | Mô hình chi phí của tính chính xác theo độ phân giải | [D] | Có dữ liệu VNM res 7–10; cần mô hình và kiểm trên nhiều đa giác |

## 4. Tổng kết mốc (Breakthrough Review)

### Mốc 1 — audit khoa học và kiểm phản chứng (2026-11-14)

1. **Điều quan trọng nhất học được.** `latLngToCell` của libh3 không nhất quán với `cellToBoundary` quanh 20 tâm mặt icosahedron (sai
   u / (2 sin r) do `acos`), và so với mốc 80 bit thì kernel của dự án đặt điểm đúng ô hơn libh3 (0.39% so với 7.8% điểm thử khác mốc). «Trùng
   từng bit với libh3» vì thế không phải chuẩn vàng về hình học; chuẩn đúng là nhất quán giữa hàm gán ô và vùng của ô.
2. **Khoảng trống lớn hơn khoảng trống ban đầu?** Có thể: H3 không cho bảo đảm nào về quan hệ giữa hàm gán ô và biên ô, trong khi mọi cách
   dùng ô H3 cho phép toán chính xác (join, phủ đa giác, lọc) đều ngầm giả định quan hệ đó. Chưa tra tài liệu xem đã có ai nêu.
3. **Cơ chế nền tảng hơn?** Encoder tự nhất quán có cận sai số suy được (sổ cơ hội O3), thay cho «bắt chước libh3 rồi chặn bằng độ nới».
4. **Vẫn đang theo câu hỏi giá trị nhất?** Có. Hướng B (mã hóa theo nhu cầu của phép join) giữ nguyên; O3 được nâng thành ứng viên cho đóng
   góp thứ hai (tính chính xác có chứng nhận) vì giờ có số đo ủng hộ.
5. **Tiếp tục / sửa / mở rộng / bỏ?** Tiếp tục, có sửa: câu «bit-exact với libh3» trong bài phải đi kèm phát hiện này.
6. **Cơ hội số một cho mốc sau.** Điểm kiểm 2 (tổng quan tài liệu có hệ thống + baseline S2ShapeIndex / ACT / IDEAL / h3o) chạy trước, vì nó
   quyết định bài có được tuyên bố gì; song song, suy cận sai số hình thức cho kernel (điểm kiểm 3).

Bằng chứng: `pip_engine/docs/spec.md` §25, `pip_engine/docs/results/exactness/`, `tests/test_delta_bound.cpp` (2 test mới), benchmark chuẩn
đo lại sau §25 (không kết luận nào đổi). Việc chưa xong của mốc: res 11, 13, 14 chưa nằm trong tập thử; chưa báo upstream (cần người dùng
quyết: sổ cơ hội O6).

## 5. Điểm kiểm (theo lộ trình của người dùng)

| Điểm kiểm | Bản thảo gốc v0 | Engine đã thiết kế lại |
|---|---|---|
| 1. Audit khoa học | Không đạt | **Đạt** về thực nghiệm (§25: 0 phản ví dụ sau khi sửa); còn nợ cận sai số hình thức cho dải bảo vệ (chuyển sang điểm kiểm 3) |
| 2. Tính mới | Không đạt | **Vòng 1 xong** (`LITERATURE_REVIEW.md`): có ba ứng viên đóng góp chưa thấy công trình trước; chưa đạt cho tới khi xong vòng 2 và có baseline S2ShapeIndex (R2, R3) |
| 3. Thuật toán và lý thuyết | Không đạt | Một phần: bổ đề có phác thảo, chưa có chứng minh đầy đủ |
| 4. Cài đặt | Không có | Đạt phần lõi [C]; thiếu DuckDB và baseline |
| 5. Kiểm chứng thực nghiệm | Không có | Một phần [C] (R3, R5) |
| 6. Bản thảo và phản biện | — | Có bản nháp IEEE; còn sớm |
