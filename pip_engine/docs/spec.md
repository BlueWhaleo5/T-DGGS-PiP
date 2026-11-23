# Đặc tả Pha 0 — Tri-State DGGS PiP Join (H3)

Tài liệu này chốt các điểm bài báo còn thiếu/sai. Mọi thứ ở đây có test tương ứng trong `tests/`. Kế hoạch tổng: `../../docs/implementation suggest.md`.

> **Về đường dẫn `docs/results/…` (2026-10-07).** `docs/results/` chỉ còn kết quả cuối (`benchmark/`). Mọi tệp kết quả khác nêu trong
> tài liệu này (Pha 2–6, A/B §12–§14, AVX-512 AWS, `archive/`) được nén nguyên vẹn vào `docs/results/history.zip`, giữ **đúng đường dẫn
> tương đối**. Muốn xem lại: giải nén tại `docs/results/` (vd. `unzip history.zip 'opt2_ab/*'`). Các script cũ ghi ra các đường dẫn đó
> vẫn chạy bình thường (tự tạo lại thư mục).

## 1. Ngữ nghĩa

- Hình học: **phẳng trong (lon, lat) độ**; x = lon, y = lat. Đa giác chứa antimeridian/cực phải được tách trước.
- Đa giác = tập vòng, quy tắc **chẵn-lẻ** trên mọi vòng (lỗ, multipolygon tự nhiên). Vòng đóng ngầm.
- **Boundary-inclusive:** điểm nằm trên cạnh hoặc đỉnh ⇒ inside.
- **Ground truth** (`point_in_polygon_exact`): tia +y; cạnh có đầu trái (x0,y0), đầu phải (x1,y1), x0<x1 được tính khi
  `x0 ≤ px < x1` **và** `orient2d(đầu trái, đầu phải, p) < 0` (p nằm dưới cạnh). Quy tắc nửa mở xử lý đỉnh và cạnh đứng. `orient2d` là dấu **chính xác** (bộ lọc dấu phẩy động + số học khai triển Shewchuk), không phụ thuộc FMA phần cứng.
- Cần build với `-ffp-contract=off` (đã đặt trong CMake) để a·b+c không bị gộp thành FMA.

Kiểm chứng: `test_exact_predicates` (so với số nguyên 128-bit trên 300k bộ ba, gồm gần-thẳng-hàng và thẳng-hàng tuyệt đối), `test_ground_truth` (so với crossing-number số nguyên độc lập trên 4000 đa giác ngẫu nhiên × lưới đầy đủ), `tools/validate_ground_truth.py` (so với shapely/GEOS `covers`, 1M điểm gồm điểm bám biên: **0 khác biệt**).

## 2. Quyết định tại ô biên: `BBoxEdgeSet` (thay cho "clip cạnh + top_state")

Bài báo chỉ đếm giao cắt với cạnh *trong ô*, bỏ sót các cạnh nằm trên ô. Hai phương án đã cân nhắc và bị loại:
- Clip cạnh theo bbox: tạo đầu mút mới có sai số làm tròn ⇒ mất tính exact.
- `top_state` tính từ hoành độ giao cắt cạnh trên bbox: các hoành độ này là số làm tròn ⇒ cùng vấn đề.

**Phương án chọn (chứng minh ngắn).** Cho hộp B=[xmin,xmax]×[ymin,ymax] (bbox của ô, đã nới δ, xem §4) và p∈B. Tổng parity của tia +y là parity số cạnh e thỏa `x0 ≤ px < x1` và p dưới e. Chia cạnh theo **bbox của cạnh**:

1. *Trong danh sách* — bbox cạnh giao B: lưu **nguyên tọa độ gốc**, kiểm tra đầy đủ bằng `orient2d` chính xác (không clip ⇒ không làm tròn).
2. *Ngoài danh sách* — bbox cạnh rời B. Với px∈[xmin,xmax], cạnh phải nằm hẳn **trên** B (`ey_min > ymax`; luôn tính vì y_e > ymax ≥ py) hoặc hẳn **dưới** B (`ey_max < ymin`; không bao giờ tính vì y_e < ymin ≤ py), hoặc ngoài cột x (không tính).
3. Với cạnh hẳn trên B, đóng góp tại px là `[x0 ≤ px ∧ px < x1] = [x0 ≤ px] ⊕ [x1 ≤ px]` (vì x0<x1). Do đó tổng đóng góp của mọi cạnh loại 2 là hàm bậc thang:
   `U(px) = u0 ⊕ parity(#{b ∈ breakpoints : b ≤ px})`,
   với `u0` = parity tại px = xmin và `breakpoints` = các x0, x1 ∈ (xmin, xmax] của cạnh hẳn trên B. Mọi giá trị là **tọa độ đỉnh gốc**, không có số làm tròn.

Kết quả: `contains(p) = on_boundary(p) ∨ (U(px) ⊕ parity(cạnh trong danh sách))` và bằng đúng ground truth. Điểm kiểm: `test_bbox_edge_set` (3000 đa giác số nguyên ngẫu nhiên × lưới bước 0.5 phủ cả biên hộp ⇒ >100k điểm, mọi ca hòa; và đa giác hình sao 2000 đỉnh với hộp ngẫu nhiên quanh điểm bám biên).

Hệ quả cho SIMD (Pha 4): Stage 2 gồm (a) kernel slab 8 cạnh/khối trên danh sách cạnh như bài báo, và (b) đếm `breakpoints ≤ px` (`cmp_le` + `popcnt`) cùng XOR với `u0`. Lane có `|y_eval − py| ≤ tol` rơi về `orient2d` chính xác.

### 2.4 Độ phình của breakpoints — đã giải quyết (Pha 1)

**Cận chứng minh được: sau triệt tiêu theo cặp, `#breakpoints ≤ 2K`** (K = số cạnh trong danh sách của ô).
Lý do: mỗi đỉnh V của vòng, có hoành độ v ∈ (xmin, xmax], đóng góp một toggle tại v cho *mỗi* cạnh "hẳn phía trên" không đứng liền kề V. Nếu cả hai cạnh kề V đều hẳn-phía-trên (đi tiếp đơn điệu hoặc quay đầu tại cực trị x), hai toggle cùng giá trị v tự hủy. Cạnh đứng không tạo toggle nhưng mang cùng x sang đỉnh kế tiếp nên chuỗi vẫn tự hủy. Một toggle chỉ sống sót tại đỉnh mà cạnh kia thuộc *danh sách* (đường biên đi xuống vào hộp); cạnh kia không thể là "hẳn phía dưới" (đỉnh chung không thể vừa y > ymax vừa y < ymin) và không thể bị loại vì lệch dải x (vì v ∈ (xmin,xmax]). Mỗi cạnh trong danh sách có 2 đầu mút ⇒ tối đa 2K toggle sống sót. Vòng nằm trọn phía trên hộp triệt tiêu hoàn toàn.

Hệ quả: độ phức tạp của phần đa giác nằm phía trên ô **không** ảnh hưởng đến bộ nhớ hay thời gian của ô. Kiểm chứng:
- Test tính chất `B ≤ 2K` trên 3000 đa giác số nguyên toàn ca hòa và 3000 hộp quanh điểm bám biên của đa giác 2000 đỉnh.
- Test đối kháng `AdversarialCombStaysBounded`: lược 3000 răng làm phình **11,998** breakpoint thô, sau triệt tiêu còn **0**.
- Dữ liệu thật Natural Earth 10m (xem bảng dưới): breakpoint thô trung bình lên tới 143/ô (Canada, res 6), tối đa 627; sau triệt tiêu trung bình ≤ 0.58, tối đa 5; **0% ô có > 8 breakpoint**.

| Đa giác | Đỉnh | res | Ô biên | K trung bình | BP thô TB (max) | BP sau TB (max) | Giảm | BP / bộ nhớ ô biên |
|---|---|---|---|---|---|---|---|---|
| VNM | 4,141 | 7 | 5,453 | 2.33 | 23.8 (150) | 0.40 (3) | 98.3% | 1.0% |
| VNM | 4,141 | 9 | 42,434 | 1.24 | 3.6 (36) | 0.13 (3) | 96.4% | 0.3% |
| NOR | 15,697 | 7 | 20,796 | 2.34 | 43.8 (287) | 0.44 (3) | 99.0% | 1.1% |
| NOR | 15,697 | 9 | 161,568 | 1.22 | 6.5 (82) | 0.16 (2) | 97.6% | 0.4% |
| IDN | 19,301 | 8 | 92,601 | 1.34 | 5.5 (51) | 0.19 (3) | 96.5% | 0.5% |
| CHL | 17,034 | 8 | 67,358 | 1.44 | 35.5 (189) | 0.27 (3) | 99.2% | 0.7% |
| CAN | 67,781 | 6 | 26,822 | 5.03 | 142.8 (627) | 0.58 (5) | 99.6% | 1.2% |
| CAN | 67,781 | 8 | 240,664 | 1.50 | 21.4 (129) | 0.27 (3) | 98.8% | 0.7% |
| RUS | 36,542 | 6 | 20,365 | 3.81 | — | 0.49 (4) | 98.9% | — |
| USA | 35,637 | 6 | 15,212 | 4.81 | — | 0.58 (5) | 98.9% | — |

**Nơi bộ nhớ thật sự nằm** (không phải breakpoints): (1) **bảng băm ô Cin** — Canada res 8 có 12.6M ô Cin, 403 MB, gấp ~5× toàn bộ cạnh ô biên (77 MB); (2) **nhân bản cạnh** — mỗi cạnh gốc xuất hiện trong 2–12.7 ô (tăng theo res; ở res 9, 12.6×). Hai điểm này mới là câu trả lời cho RQ3 và là hướng tối ưu (xem §5).

## 3. Stage 1 (mặt nạ 64-bit)

Lưới con 8×8 áp lên **bbox của ô** (không phải lên hexagon):
`u=⌊8(px−xmin)/(xmax−xmin)⌋`, `v=⌊8(py−ymin)/(ymax−ymin)⌋` (kẹp [0,7]), `idx=(v<<3)|u`.
`M_in`/`M_out`: hình chữ nhật con nằm hoàn toàn trong/ngoài đa giác (kiểm chính xác). Đúng với mọi điểm được gán vào ô vì không phụ thuộc hình dạng hexagon. Tỉ lệ 88–92% là giả thuyết cần đo.

**Đã đo (Pha 1):** trên điểm phân bố đều trong MBR, Stage 1 phân định **83.9–89.5%** số điểm rơi vào ô biên (VNM 86–87%, NOR 87–90%, IDN 86%, CHL 89%, CAN 84–86%) — khá sát tuyên bố 88–92% của bài. Trên điểm *bám biên* (lệch ≤ 0.1° tới 1e-14°), chỉ còn **5.6–7.5%** vì chúng cố ý rơi vào tiểu ô bị biên chạm: con số của bài chỉ đúng với phân bố điểm đều. Tiểu ô được nới một biên an toàn m = max(1e-9·cạnh hộp, 1e-12) về phía tiểu ô láng giềng (không nới ra ngoài hộp) để chịu sai số làm tròn của chỉ số u,v.

## 4. δ — chênh lệch ô H3 (geodesic) và đa giác phẳng

Cạnh ô H3 là cung tròn lớn; Build coi ô là đa giác phẳng nối các đỉnh. Cần δ(res) để phân loại bảo thủ: `Cin` chỉ khi hexagon **nới δ** nằm hoàn toàn trong đa giác; `Cout` chỉ khi hexagon nới δ không giao; còn lại `Cbound`. `estimate_delta_deg` (đã có) đo trên ô ngẫu nhiên, nhân hệ số an toàn 2:

| res | δ (độ) | ≈ mét |
|---|---|---|
| 6 | 4.4e-4 | 49.5 |
| 7 | 6.5e-5 | 7.2 |
| 8 | 9.1e-6 | 1.0 |
| 9 | 1.3e-6 | 0.15 |
| 10 | 1.8e-7 | 0.021 |

Giới hạn đã biết: lấy mẫu ngẫu nhiên ít chạm ô cắt cạnh khối nhị thập diện (cạnh ô có đỉnh phụ) và ô ngũ giác, ô gần cực. Kiểm chứng cuối cùng ở Pha 1: phân loại Tri-State so với `latLngToCell` của libh3 trên hàng triệu điểm (mọi điểm thuộc ô `Cin` phải inside, `Cout` phải outside theo ground truth).

## 5. Còn mở cho các pha sau

- ~~Rasterization bảo toàn và gán nhãn thành phần liên thông (Pha 1)~~ — đã làm; xem `TriStateIndex::build`.
- ~~Giảm bảng băm Cin~~ — đã làm bằng bảng khối chữ số (§7.4, 14–26×); nhân bản cạnh 5–12× là vốn có (§7.7).
- ~~Encoder vector hóa: đa thức bậc 13, guard band, fallback libh3 (Pha 2)~~ — đã làm; xem §6.
- ~~Vector hóa vòng lặp chữ số H3 theo nhiều điểm~~ — đã làm (§8.1): ~1 ns/cấp/điểm thay vì ~8; kernel mặt/gather chưa tối ưu thêm (front end 34 ns/điểm là điểm nghẽn còn lại).
- ~~Rank/Select + SoA pad (Pha 3)~~ — đã làm; xem §7.
- ~~SIMD AVX2/AVX-512 cho Stage 2 trên SoA, nhúng ≤ 2 cạnh vào bản ghi ô, pipeline prefetch (Pha 4)~~ — đã làm (§8.2–8.5); AVX-512 chỉ kiểm đúng bằng SDE.
- ~~Đo AVX-512 trên máy Intel thật (Pha 5b); benchmark RQ1–RQ4 đầy đủ gồm R-tree/GEOS (Pha 5)~~ — đã làm (§9, §10); còn lại: đa luồng.

## 6. Encoder H3 vector hóa (Pha 2)

Mã: `include/pip/dggs/h3_encoder{,_kernel,_testing}.hpp`, `src/h3_encoder{,_avx2}.cpp`, `include/pip/core/simd_{scalar,avx2}.hpp`. Hằng số sinh tự động bởi `tools/gen_poly_coeffs.py` (Chebyshev) và `tools/gen_h3_tables.py` (bảng mặt, đọc thẳng từ `faceijk.c` của libh3). **Kết quả luôn trùng `latLngToCell` của libh3 từng bit**; mỗi điểm hoặc được kernel quyết định chắc chắn, hoặc được giao cho libh3.

### 6.1 Rút gọn toán học: bỏ acos / atan2 / tan
libh3 tính: mặt gần nhất `f` (20 khoảng cách), `r = acos(1 − sqd/2)`, `θ = α' − atan2(cos φ₂ sin Δλ, …)`, `R = tan r / U · √7^res`, `x = R cos θ`, `y = R sin θ`. Với `v = (cos φ cos λ, cos φ sin λ, sin φ)`, `d = v·c_f`, `h = sin r` và `A = atan2(v·e_f, v·n_f)` (bắc `n_f`, đông `e_f` tại tâm mặt), ta có `cos A = (v·n)/h`, `sin A = (v·e)/h`, `tan r = h/d`, nên

```
x = S_res · (v·P_f) / (v·c_f)        P_f = cos α' · n_f + sin α' · e_f
y = S_res · (v·Q_f) / (v·c_f)        Q_f = sin α' · n_f − cos α' · e_f      (α' = α_f, hoặc α_f − AP7 khi res lẻ)
S_res = √7^res / RES0_U_GNOMONIC
```
Chỉ còn lượng giác ở bước `v` (sin/cos của φ và λ) → Cody-Waite + đa thức Chebyshev. `P_f, Q_f` sinh bằng mpmath (60 chữ số) từ bảng của libh3; kiểm tra `|c·P|, |c·Q|, |P·Q| ≤ 1.1e-16`. Sau đó làm tròn về tâm lục giác bằng tọa độ lập phương (không rẽ nhánh) và tính khoảng cách tới biên lục giác `(1 − max|uᵢ|)/2` với `u₁ = Δq−Δr, u₂ = Δr−Δs, u₃ = Δs−Δq`.

### 6.2 sin/cos: Cody-Waite + Chebyshev
`x = k·π/2 + r`, `k = round(2x/π)`, `r = x − k·Hi − k·Mid − k·Lo` (ba hằng số double của π/2, dùng FMA; sai số biểu diễn 5.6e-50), `t = r²`, `sin r = r + r·t·P(t)`, `cos r = 1 − t/2 + t²·P(t)`, rồi quay về góc phần tư `k mod 4` bằng blend (không rẽ nhánh). Sai số cắt cụt trên |r| ≤ 0.79 theo số hệ số của P(t) (đo bằng mpmath với hệ số đã làm tròn về double):

| bậc theo r | sin | cos |
|---|---|---|
| 7 (**bài báo**) | 1.0e-8 | 8.1e-10 (bậc 8) |
| 9 / 10 | 1.4e-11 | 9.5e-13 |
| 11 / 12 | 1.4e-14 | 8.2e-16 |
| **13 / 14 (dùng)** | **1.5e-17** | **9.3e-19** |

Sàn thực tế 4.5e-18 là do làm tròn hệ số về double. Đo thực trên 3,000,452 góc (gồm sát bội π/2, ±π/4, giá trị rất nhỏ) so với `sinl/cosl`: **max |lỗi| = 1.698e-16 = 1.53 u**; backend scalar và AVX2 **giống nhau từng bit**.

### 6.3 Biên bảo vệ (guard band) — tại sao kết quả luôn trùng libh3
Điểm có hex2d cách biên ô hex nhỏ hơn `ε` bị đánh cờ và giao cho libh3, với
`ε = u·S·(Ka + Kb / sin r)`, `u = 2⁻⁵³`, `Ka = 256`, `Kb = 16`, `S = S_res`.
- **Ka** phủ sai số của hai bên: đa thức, tích vô hướng, `√7` nhân lặp `res` lần của libh3, làm tròn trong `_hex2dToCoordIJK` (dùng `long double` ở vài chỗ).
- **Kb/sin r** phủ việc libh3 tính `r = acos(1 − sqd/2)`: `1 − sqd/2` làm tròn về 1.0 nên sai số tuyệt đối của r là `~u/sin r` (gần tâm mặt libh3 còn trả (0,0) khi r < 1e-16 hoặc r lượng tử theo bước 1.5e-8 rad). Kernel của ta không bị khuếch đại này.
- Hai mặt có `v·c` chênh nhau < 1e-12 coi là hòa → libh3. Góc ngoài |8| rad hoặc không hữu hạn → libh3.

**Đo thực tế biên an toàn** (so `hex2d` của ta với `_geoToHex2d` của libh3, 1.9M điểm mỗi res ∈ {0,1,2,5,6,8,9,12,14,15}, có 40% quanh tâm mặt tới 1e-13 rad):

| vùng | max lệch / ε | an toàn |
|---|---|---|
| gần tâm mặt (cơ chế Kb) | 0.0625 | **16×** (đúng bằng Kb: lệch tối đa = 1 u của acos) |
| xa tâm mặt (cơ chế Ka) | 0.032–0.041 | **25–31×** (lệch ≈ 8–10 u·S) |
| mọi điểm khác mặt libh3 | — | 0 điểm mà không bị cờ "hòa mặt" |

**Tỉ lệ fallback** (20M điểm đều trên cầu, chỉ front end): **0** từ res 0 đến 11; res 12: 5e-8, res 13: 1e-7, res 14: 3e-7, res 15: 7e-7 — tăng theo `S_res` (×√7 mỗi cấp) đúng mô hình.

### 6.4 Ghép chữ số bằng số nguyên thuần
Sau khi có (mặt, i, j, k), `_faceIjkToH3` của libh3 dựng chữ số từng cấp bằng `lroundl((3i−j)/7.0L)` rồi chuẩn hóa nhiều nhánh: **đây là 55–72% thời gian `latLngToCell`** (bài báo không nhắc tới). Bản viết lại (`fast_face_ijk_to_h3`) dùng:
- `lround(x/7.0)` = `floor((x+3)/7)` cho x nguyên (x/7 không bao giờ rơi đúng .5 vì 7 lẻ → không cần quy tắc làm tròn nửa);
- chuẩn hóa ijk = trừ min(i,j,k) (mỗi bước chuẩn hóa của libh3 là dịch cả ba thành phần); chữ số = `4i + 2j + k` của vector đơn vị;
- xoay ô gốc bằng bảng tra 9 bit (3 chữ số) × 6; **ô gốc ngũ giác dùng nguyên các hàm xoay của libh3** (`_h3RotatePent60ccw`, …) để giữ đúng ngữ nghĩa "k-axes bị xóa".
Kiểm chứng: **6,048,000** phép ghép (điểm ngẫu nhiên, quanh 12 ô ngũ giác, quanh tâm mặt, đầu vào tổng hợp cả ngoài miền) giống hệt `_faceIjkToH3`.

### 6.5 Kết quả hiệu năng (AMD Ryzen 5 PRO 7530U, WSL2, g++-13 -O3, 2M điểm, tốt nhất của 2 lượt)
Điểm phân bố đều trên cầu (`docs/results/phase2_encoder.csv`, `…_report.txt`); mọi dòng **0 điểm lệch libh3**.

| res | libh3 toàn bộ | libh3 lượng giác+chiếu | kernel AVX2 của ta | ×  | libh3 ghép chữ số | ghép số nhanh | ×  | **encode toàn bộ (AVX2 + số nhanh)** | **tăng tốc** |
|---|---|---|---|---|---|---|---|---|---|
| 3  | 515 ns | 291 ns | 16.4 ns | 17.8× | 204 ns | 35.6 ns | 5.7× | **54.8 ns (18.3 Mpts/s)** | **9.4×** |
| 6  | 729 ns | 295 ns | 16.9 ns | 17.5× | 407 ns | 59.8 ns | 6.8× | **80.5 ns (12.4 Mpts/s)** | **9.1×** |
| 9  | 948 ns | 325 ns | 16.1 ns | 20.1× | 620 ns | 85.9 ns | 7.2× | **112 ns (8.9 Mpts/s)** | **8.4×** |
| 12 | 1163 ns | 335 ns | 16.2 ns | 20.7× | 792 ns | 110 ns | 7.2× | **134 ns (7.5 Mpts/s)** | **8.7×** |
| 15 | 1382 ns | 351 ns | 16.6 ns | 21.2× | 994 ns | 138 ns | 7.2× | **161 ns (6.2 Mpts/s)** | **8.6×** |

- Chỉ thay lượng giác (giữ chữ số libh3): tăng tốc toàn bộ chỉ **1.4–2.3×** — bằng chứng nút thắt thật là ghép chữ số.
- Điểm trong hộp Việt Nam (cùng mặt, ít sai nhánh): 7.2–8.4×. Backend scalar + số nhanh: 1.6–3.5× (std::fma mềm khi không có -mfma; chỉ là đường dự phòng).
- **Tuyên bố "gấp 4–6× so với libm" của bài báo** chỉ liên quan phần lượng giác; ở đây phần đó nhanh **12–21×** (AVX2, 4 lane), nhưng nếu không viết lại phần ghép chữ số thì lợi ích toàn bộ chỉ 1.4–2.3×.
- Còn lại sau tối ưu: chữ số 70–85% thời gian encode (≈8 ns/cấp, chuỗi phụ thuộc theo cấp) → vector hóa theo nhiều điểm là việc của Pha 4.

**Đầu-cuối trên đa giác Natural Earth** (`phase1_report`, theo lô, 1M điểm đều trong MBR; kết quả của hai encoder lệch 0):

| đa giác | res | Tri-State libh3 → vec | tăng tốc | Juhász libh3 → vec | tăng tốc |
|---|---|---|---|---|---|
| VNM | 9 | 1.01 → 4.33 Mpts/s | 4.3× | 1.06 → 5.01 | 4.7× |
| NOR | 9 | 1.00 → 4.68 | 4.7× | 1.00 → 4.80 | 4.8× |
| IDN | 8 | 1.11 → 5.23 | 4.7× | 1.14 → 5.84 | 5.1× |

Trên điểm bám biên Tri-State chỉ đạt 1.5–2.2 Mpts/s vì 88–93% điểm phải qua Stage 2 (hình học chính xác) — chi phí đã chuyển từ encoder sang Stage 2.

### 6.6 Đính chính so với bài báo (mục 4)
| Bài báo | Thực tế |
|---|---|
| sin bậc 7 đạt sai số < 1e-11 | bậc 7 chỉ đạt **1.0e-8**; cần bậc 13 (sin) / 14 (cos) để ≤ 1.5e-17 |
| thu hẹp `k = round(4θ/π)`, `r ∈ [−π/4, π/4]` | với `k·π/4` thì |r| ≤ π/8; ta dùng phần tư `k·π/2` (|r| ≤ π/4) cho gọn |
| ô H3 res 15 cách nhau ≈ 1e-6 rad | 0.5 m ≈ 8e-8 rad |
| `_mm512_reduce_max_pd` + blend chọn mặt | dùng vòng 20 mặt với max/blend và theo dõi mặt thứ hai để phát hiện hòa |
| tăng tốc 4–6× nhờ bỏ libm | phần lượng giác 12–21×, nhưng bỏ sót chi phí ghép chữ số (55–72% libh3) |

## 7. Chỉ mục phẳng: Rank/Select, SoA, bảng khối chữ số (Pha 3)

Mã: `include/pip/index/{succinct_bitvec,boundary_store,flat_soa,cell_block_table,boundary_cell}.hpp`, `src/{succinct_bitvec,boundary_store}.cpp`, `include/pip/dggs/{tri_state_grid,query_types}.hpp`. Công cụ đo: `tools/phase3_report.cpp`; số liệu thô: `docs/results/phase3_flat_index*.{csv,txt}`. **Kết quả join không đổi** (ô Cin/Cbound giữ nguyên tuyệt đối so với Pha 1, 0 điểm lệch ground truth ở mọi bố cục).

### 7.1 Bitvector Rank/Select (`SuccinctBitVector`)
- **Rank1**: thư mục hai cấp kiểu Jacobson: u32 cộng dồn mỗi siêu khối 8192 bit + u16 tương đối mỗi khối 1024 bit (1.95% độ dài), rồi popcount tối đa 16 từ. O(1).
- **Select1**: mẫu mỗi 2048 bit 1 (u32 chỉ số khối, ≤ 1.56%) + tìm nhị phân trên các khối giữa hai mẫu + chọn bit trong từ (`pdep` khi có BMI2, nếu không SWAR + bảng tra, không rẽ nhánh). **Jacobson chỉ cho Rank; Select O(1) thật sự cần cấu trúc riêng** (Clark/Vigna). Bản này là O(log số khối giữa hai mẫu) — thực tế ≤ 3–4 bước khi mật độ bit 1 không quá thưa — nên "Select O(1)" trong bài báo chỉ đúng theo nghĩa đó.
- **Phụ trợ đo thực**: 2.1% (mật độ bit 1 = 0.11), 2.4%, 2.7%, 3.5% (toàn bit 1) độ dài trong test; **2.5–3.0%** trên chỉ mục thật (Natural Earth) — dưới ngưỡng 5% (o(L) ≤ 0.05L) của bài.
- Kiểm chứng: 957,763 phép chọn bit trong từ (portable = BMI2 = ngây thơ); rank1 cho **mọi** i và select1 cho **mọi** k trên 16 độ dài × 7 mật độ (kể cả biên 0, 63..65, 1023..1025, 8191..8193); vùng thưa xen cụm; tổng tiền tố khớp giữa hai sơ đồ (`RunOffsets`).

### 7.2 Dòng bit Euler B và offset
Mỗi ô biên k có `P_k` khe cạnh (sau đệm). `B = 1 0^{P_0} 1 0^{P_1} … 1 0^{P_{n-1}} 1`, nên `offset(k) = select1(B, k) − k = P_0 + … + P_{k−1}` trỏ thẳng vào mảng SoA. Cùng cách cho mảng breakpoints. Chỉ tốn **một** phép select mỗi truy vấn Stage 2 (số cạnh thật K nằm trong bản ghi ô, và breakpoints chỉ tra khi `n_bp > 0`, ~85% ô không có). Biến thể `RunOffsets::Scheme::Csr` (mảng u32) dùng để so sánh.

### 7.3 Kho phẳng `BoundaryStore`
- `BoundaryRec` **64 byte** (một dòng cache) cho mỗi ô: hộp (4 double), mặt nạ Stage 1 (2×u64), K, số breakpoint, u0, center_in.
- **SoA 5 mảng căn 64 byte**: `X0, Y0, X1, Y1, M`. Năm mảng của bài báo là `X0, Y0, Xstart, Xend, M` với `Xstart ≡ X0` (đầu trái) — mảng thừa này được thay bằng `Y1` vì vị từ chính xác phải dùng **đúng** tọa độ gốc đầu mút phải (`y0 + m·(x1−x0)` bị làm tròn nên không thay được). Vẫn 5 double = **40 byte/cạnh** (không phải 32 byte như Định lý 2 của bài).
- Khe đệm (khi `slot_pad > 1`) có sentinel `x0 = +∞, x1 = −∞` để mặt nạ hợp lệ `x0 ≤ px < x1` luôn sai; mỗi ô bắt đầu ở khe bội của `slot_pad` (căn 64 byte khi `slot_pad = 8`).
- Không còn con trỏ: bản cũ mỗi ô có hai `std::vector` (con trỏ heap, +16 byte quản lý mỗi khối cấp phát).
- **Danh sách cạnh của ô** nay là các cạnh **giao đoạn–hộp chính xác** (trước: bbox cạnh giao hộp). Cạnh không chạm hộp nằm hẳn trên hoặc hẳn dưới hộp trong dải x (đoạn thẳng liên thông tránh hộp lồi nên không đổi phía; phía xác định bằng một `orient2d` với điểm `(max(x0, xmin), ymax)`), nên chứng minh ở §2 và cận `B ≤ 2K` vẫn đúng. Hiệu quả: tổng danh sách giảm **1.5–7%** trên dữ liệu thật (cạnh ngắn hơn ô nên ít khác biệt), nhưng 2.4× trên test tổng hợp có hộp lớn.

### 7.4 Bảng khối chữ số (thay bảng băm từng ô)
Id H3 gồm các chữ số 3 bit (0..6). Hai chữ số cuối xác định một ô trong khối 7×7 = 49 ô cùng "ông" ở res−2. Một bản ghi 32 byte cho cả khối: `key` (id bỏ hai chữ số cuối), `in_mask` (49 bit Cin; bit 63 = khối có ô Fallback), `bnd_mask` (49 bit ô biên), `rank_base` (số ô biên ở các khối trước theo thứ tự id).
- **Một lần tra bảng** cho cả trạng thái lẫn chỉ số ô biên: `k = rank_base + popcount(bnd_mask & ((1 << i) − 1))` (Rank trên mặt nạ). Sắp xếp id tăng dần ⇒ các ô cùng khối liền nhau và theo thứ tự ô con ⇒ k đúng thứ tự.
- Vùng trong gần như đặc (**41–47 ô Cin mỗi khối**) nên tốn **~1.3 byte/ô Cin** (bản ghi 32 byte / tải 0.55 / ~46 ô mỗi khối) thay vì ~32 byte/ô (bảng băm 12 byte/ô, tải ≤ 0.7, kích thước lũy thừa của hai ⇒ tải thực chỉ ~38%; Canada 12.6M ô → 402.65 MB, nay 15.80 MB). Bảng dùng địa chỉ mở, `fastrange` (dung lượng bất kỳ) và `compact()` về tải ~0.55 sau khi dựng.
- Dựng nhanh hơn: ghi thẳng vào bảng khối (vừa là tập "đã thăm"), bỏ cấp phát `std::vector` mỗi lần gọi `gridDisk` (12.6 triệu lần với Canada). **Thời gian dựng giảm 2.8–4.5×** (số liệu Pha 1 và Pha 3 đo ở hai phiên khác nhau): Canada res 8 36.8 s → 8.2 s; NOR 9 14.5 → 4.2 s; IDN 8 7.5 → 2.0 s; VNM 9 6.1 → 1.6 s; CHL 8 5.0 → 1.6 s; RUS 6 2.1 → 0.7 s; USA 6 1.6 → 0.6 s.
- `contains_batch` prefetch bảng khối trước 12 điểm.

### 7.5 Kết quả: bộ nhớ (MB), res như cột "res"
"Pha 2" là ước lượng từ chính dữ liệu này (bảng băm 12 byte/ô, tải ≤ 0.7, lũy thừa 2; ô biên AoS với vector heap, danh sách cạnh đã tính theo điều kiện mới).

| đa giác | res | Pha 2 | **Pha 3 (succinct, pad 1)** | giảm | pad 8 (khối SIMD) | bảng băm → bảng khối |
|---|---|---|---|---|---|---|
| VNM | 9 | 58.13 | **8.19** | 7.1× | 19.86 | 50.33 → 3.46 (14.5×) |
| NOR | 9 | 130.46 | **24.42** | 5.3× | 68.85 | 100.66 → 6.40 (15.7×) |
| IDN | 8 | 67.95 | **14.12** | 4.8× | 39.00 | 50.33 → 3.18 (15.8×) |
| CHL | 8 | 38.26 | **9.66** | 4.0× | 27.56 | 25.17 → 1.47 (17.1×) |
| USA | 6 | 10.96 | **4.28** | 2.6× | 6.99 | 6.29 → 0.34 (18.5×) |
| RUS | 6 | 18.17 | **5.05** | 3.6× | 8.95 | 12.58 → 0.60 (21.0×) |
| CAN | 8 | 449.66 | **45.43** | **9.9×** | 109.01 | 402.65 → 15.80 (25.5×) |

Thành phần của bố cục succinct/pad 1: bảng khối 8–42%, bản ghi ô 23–45%, mảng cạnh 24–67%, breakpoints ≤ 1.5%, **offset Rank/Select chỉ 0.22–0.33%**. Offset Rank/Select nhỏ hơn CSR 17× (Canada 0.11 MB so với 1.93 MB; ~3.8 bit/ô so với 64 bit/ô) nhưng đó chỉ là ~4% tổng bộ nhớ.

### 7.6 Kết quả: thông lượng (Mpts/s, 1M điểm, AVX2, một luồng)
Đầu-cuối = encoder vector hóa + chỉ mục; chỉ-mục = cell id tính sẵn. Điểm đều trong MBR / điểm bám biên (88–93% qua Stage 2).

| đa giác | đều, đầu-cuối | đều, chỉ-mục | bám biên, đầu-cuối: succinct / CSR | bám biên, chỉ-mục: succinct / CSR |
|---|---|---|---|---|
| VNM 9 | 7.72 | 37.6 | 4.01 / 5.40 | 9.5 / 12.9 |
| NOR 9 | 7.04 | 40.9 | 2.64 / 3.09 | 5.5 / 4.7 |
| IDN 8 | 8.37 | 37.7 | 3.68 / 3.48 | 5.6 / 9.6 |
| CHL 8 | 8.63 | 42.6 | 4.51 / 4.67 | 8.1 / 9.1 |
| USA 6 | 9.90 | 50.5 | 3.99 / 5.13 | 5.8 / 8.7 |
| RUS 6 | 9.17 | 42.2 | 4.43 / 4.98 | 5.9 / 9.2 |
| CAN 8 | 7.14 | 18.2 | 2.75 / 3.13 | 3.3 / 4.4 |

So với Pha 2 (cùng đa giác/res, đã có encoder vector hóa): điểm đều 4.3–5.2 → **7.0–8.4 Mpts/s (1.5–1.8×)**, điểm bám biên 1.5–2.2 → **2.6–4.5 (1.7–2.0×)**: bảng nhỏ hơn 14–25 lần, ít lần trượt cache hơn và có prefetch.

- **Succinct vs CSR**: trên workload nặng Stage 2, phần chỉ-mục của CSR nhanh hơn 12–72% ở 6/7 đa giác (select thêm vài chục phép tính và 2–3 dòng cache so với một lần đọc mảng; NOR ngược lại +17% cho succinct, nhiều khả năng là nhiễu đo) trong khi succinct tiết kiệm bộ nhớ chỉ ~4%. Trên điểm đều (ít điểm vào Stage 2) hai sơ đồ như nhau.
- **Đệm 8 khe** làm mảng cạnh phình 2–5.7× (Canada 13.6 → 77.0 MB) vì K trung bình chỉ 1.2–1.5 (hầu hết ô có 1–2 cạnh) và chậm hơn đến ~40% ở phần chỉ-mục trên điểm bám biên ở 5/7 đa giác (mỗi ô trải trên nhiều dòng cache hơn; hai đa giác không khác biệt). Mặc định dùng `slot_pad = 1` (khe liền); khối 8 khe chỉ có ý nghĩa nếu kernel SIMD (Pha 4) cần tải không mặt nạ.

### 7.7 Đính chính / điều rút ra so với bài báo
| Bài báo | Thực tế đo |
|---|---|
| Jacobson cho Rank/Select O(1), o(L) ≤ 0.05L | Jacobson chỉ cho Rank; Select cần mẫu riêng (O(log khoảng cách mẫu) ở đây). Tổng phụ trợ 2.1–3.5% (< 5%) |
| SoA 32L byte không con trỏ | 40 byte/cạnh (cần Y1 chính xác); cộng đệm (5–6× lãng phí ở khe 8 vì K nhỏ) và bản ghi ô 64 byte |
| `Space_idx = L·log₂|C| + o(L)` | không có nghĩa; chỉ mục tô-pô thực chỉ là (1 + P_k) bit/ô ≈ 6 bit/ô |
| chỉ mục tinh gọn là điểm mấu chốt về bộ nhớ | offset Rank/Select chỉ 0.2–0.3% tổng bộ nhớ; **bộ nhớ nằm ở bảng ô Cin (đã nén 14–26×), bản ghi ô và mảng cạnh**; nhân bản cạnh 5–12× vốn có (một cạnh dài nằm trong nhiều ô) |
| tốc độ nhờ cache-line SoA | với K ≈ 1–2, SoA 4–5 mảng chạm 4–5 dòng cache so với một dòng của AoS; lợi thế SoA chỉ xuất hiện khi K ≥ 8 (kernel SIMD) |

### 7.8 Việc còn lại
- ~~Nhúng ≤ 2 cạnh vào bản ghi ô~~ — đã làm ở Pha 4 (`FastBoundaryStore`, §8.3); `BoundaryRec` 64 byte của Compact giữ nguyên để làm cấu hình bộ nhớ nhỏ nhất.
- ~~Kernel Stage 2 AVX2/AVX-512 chạy trên SoA với tải có mặt nạ~~ — đã làm (§8.2).
- Cạnh nhân bản 5–12×: có thể dùng gián tiếp (id cạnh 4 byte + bảng cạnh duy nhất) đổi lấy mất liên tục bộ nhớ; chưa làm.

## 8. SIMD, chỉ mục Fast và pipeline lô (Pha 4)

Mã: `include/pip/core/simd_{scalar,avx2,avx512}.hpp` (lớp bọc lane), `include/pip/dggs/h3_digits_kernel.hpp` (vòng chữ số), `include/pip/index/{stage2_kernel,fast_boundary_store,cell_block_table}.hpp`, `src/{h3_encoder,h3_encoder_scalar,h3_encoder_scalar_fma,h3_encoder_avx2,h3_encoder_avx512,stage2_kernel,stage2_avx2,stage2_avx512,fast_boundary_store,tri_state_grid}.cpp`. Công cụ: `tools/phase4_report.cpp` (`enc` | `stage2` | `e2e` | `diag` | `stage1` | `micro`), `scripts/run_phase4_bench.sh` (gọi `scripts/run_phase4_stage1.sh`), `scripts/run_sde_tests.sh`. Số liệu thô: `docs/results/phase4_*.{csv,txt}`. **Kết quả join không đổi**: 0 điểm lệch ground truth ở mọi cấu hình đo (10 đa giác/độ phân giải × 11 cấu hình; đa giác sao 100K đỉnh res 7–10; 14 cấu hình Stage 1) và mọi test.

**Phương pháp đo và giới hạn.**
- AVX2 và scalar được **đo thật** trên máy dev (AMD Ryzen 5 PRO 7530U, Zen 3, WSL2, g++-13 `-O3`, một luồng). AVX-512 chỉ được **kiểm tính đúng** bằng Intel SDE 10.13.1 (`sde64 -skx`, tải từ mirror chính thức của Intel, không cần sudo; `scripts/run_sde_tests.sh`), **không đo hiệu năng** ở Pha 4; số AVX-512 thật được đo ở Pha 5b trên Xeon (§10).
- CPU laptop chạy ~2.0 GHz (gói nguồn Balanced) trong phiên đo này, thấp hơn các phiên Pha 2–3 (libh3 chậm gấp ~2 lần ở cùng cấu hình), nên **số tuyệt đối không so được giữa các pha**. Mọi so sánh trong mục này dùng đường cơ sở đo **trong cùng phiên**: cấu hình "Pha 3" được dựng lại bằng chính mã hiện tại với các tùy chọn tương ứng (encoder chữ số vô hướng, `BatchMode::Simple`, bố cục Compact, Stage 2 vô hướng). Lưu ý dòng này đã dùng bảng khối mới (§8.4) nên *nhanh hơn* Pha 3 thật khoảng 10% ở điểm đều; tác động riêng của bảng khối được đo ở §8.4.
- Có **ba đường cơ sở scalar** cho encoder: *libh3* (`latLngToCell`, đường cơ sở của bài báo); *scalar di động* (`EncoderBackend::Scalar`: cùng thuật toán một lane, `fma` gọi qua libm, cho CPU không có FMA); *scalar + FMA phần cứng* (`EncoderBackend::ScalarFma`, cấm tự vector hóa): đây là đường cơ sở **công bằng** cho "tăng tốc scalar → SIMD". Mọi tỉ số "×scalar" dưới đây dùng đường này.
- Độ dao động giữa các lượt đo của một ô số liệu cỡ ±10%, thỉnh thoảng có ngoại lệ (vd. một dòng "Stage 2 SIMD" của IDN res 8 cho 3.9 Mpts/s trong khi dòng "TOÀN BỘ SIMD" cùng cấu hình đo sau đó cho 6.2; hoặc thông lượng chỉ-mục điểm đều của CAN res 8 dao động 15–24 Mpts/s giữa hai lần dựng lại kho Fast — nghi do vị trí bộ nhớ của kho mới dựng, chưa xác minh); số đầu trang dùng dòng "TOÀN BỘ SIMD" và các tỉ số lặp lại nhất quán qua nhiều đa giác.

### 8.1 Vòng chữ số H3 vector hóa theo nhiều điểm

Nút thắt còn lại sau Pha 2 là vòng ghép chữ số vô hướng (55–84% thời gian encode ở res 3–15; ~18 ns/cấp/điểm trong phiên đo này, so với ~150 ns/cấp của vòng chữ số libh3). Mọi điểm trong một lô có cùng độ phân giải nên cùng số cấp và cùng lớp (II/III) ở từng cấp: luồng điều khiển đồng nhất, SIMD chạy trên 8 (AVX2) / 16 (AVX-512) điểm int32. Rút gọn toán học (vét cạn kiểm chứng trong `DigitTables.MatchOriginalFormulasExhaustively`, 1.28M cặp (a,b) × 2 lớp):

- Trạng thái mỗi cấp chỉ là `(a, b) = (i−k, j−k)`; chuẩn hóa ijk (trừ min) không đổi hiệu số nên bỏ hẳn.
- Lớp III: `u = a + 2b`, `nj = round7(u)`; lớp II: `w = 2a + b`, `ni = round7(w)`, với `round7(x) = ⌊(x+3)/7⌋`. Vì `3(a+2b) = (3a−b) + 7b` (và tương tự lớp II), dư của dạng tuyến tính thứ hai suy ra từ dư của dạng thứ nhất. Với `t = (u+3) mod 7 ∈ [0,6]`: **chữ số = `DIG[t]`**, **phần hiệu chỉnh = `COR[t]`** (`round7(3(t−3))`), và `ni = 3·nj − b + COR[t]` (lớp III) / `nj = 3·ni − a + COR[t]` (lớp II).
- Mỗi cấp **chỉ một phép chia cho 7**, làm bằng nhân với `⌈2³²/7⌉` rồi lấy nửa cao (chính xác với số chia < 1.4×10⁹ vì `7·613566757 = 2³² + 3`; vét cạn 6×10⁷ giá trị + 2×10⁵ mẫu tới 1.3×10⁹ cho mọi backend); độ lệch `7·2²²` đưa số chia có dấu về không âm; hai phép tra bảng 7 phần tử bằng một lệnh hoán vị (`vpermd`; `vpermd` 16 phần tử ở AVX-512). Miền hợp lệ `|a|,|b| < 2²³` (cực đại ở res 15 là ~4.9×10⁶); ngoài miền rơi về libh3.
- Phần vô hướng còn lại (`finish_cell`): bảng (mặt, ijk) → (ô gốc, số lần xoay) dựng từ chính hàm của libh3; xoay 60° tra bảng theo cụm 9 bit và **chỉ xoay các cụm chứa chữ số thật** (chữ số 7 của cấp > res bất biến qua phép xoay); ô gốc ngũ giác (ước ~8% điểm đều trên cầu theo diện tích) dùng dạng đóng "xoay 2 bước nếu chữ số khác 0 đầu tiên là JK, ngược lại 1 bước" (suy từ `_h3RotatePent60ccw` của libh3) thay vì gọi hàm libh3 từng chữ số.

**Kết quả** (2M điểm; ns/điểm; AVX2; tốt nhất của 5 lượt; "cầu" = đều trên cầu, gồm ~8% (ước theo diện tích) điểm rơi vào ô gốc ngũ giác; mọi dòng **0 điểm lệch libh3**):

| res | libh3 | scalar di động | scalar + FMA | AVX2 + chữ số Pha 2 | **AVX2 + chữ số vector (Pha 4)** | ×libh3 | ×Pha 2 | ×scalar+FMA |
|---|---|---|---|---|---|---|---|---|
| 3 | 1108 | 483 | 168 | 115 | **59.1** (16.9 Mpts/s) | 18.8 | 1.95 | 2.84 |
| 6 | 1566 | 492 | 182 | 169 | **61.9** (16.2) | 25.3 | 2.74 | 2.94 |
| 9 | 2045 | 507 | 199 | 221 | **66.2** (15.1) | 30.9 | 3.34 | 3.00 |
| 12 | 2433 | 531 | 221 | 277 | **72.5** (13.8) | 33.6 | 3.82 | 3.05 |
| 15 | 2934 | 552 | 247 | 329 | **73.2** (13.7) | 40.1 | 4.49 | 3.38 |

Điểm trong hộp Việt Nam (không có ô ngũ giác): 54.4 / 57.5 / 63.8 / 64.8 / 68.1 ns ở res 3/6/9/12/15 (×libh3 = 16–39). Vòng chữ số vector hóa tăng *rất chậm* theo res: 2.4 → 15.9 ns **mỗi điểm** từ res 3 đến res 15, tức ~1.1 ns/cấp/điểm (một vector 8 điểm ≈ 9 ns/cấp), so với ~6.4 ns/cấp/điểm của cùng thuật toán ở scalar + FMA, ~18 ns/cấp của vòng chữ số Pha 2 và ~150 ns/cấp của libh3 (đều đo trong phiên này).

Phân rã ở res 9 (cầu, AVX2): front end 34.1 ns | vòng chữ số 8.9 | hoàn tất ô 17.9 (13.3 với hộp Việt Nam). Cùng phần chữ số ở bản scalar+FMA: 42.8 ns (×4.8). **Tăng tốc encode scalar+FMA → AVX2 là ~2.8–3.4×** (4 lane double, 8 lane int32) — không phải 7–8× như khi so với đường scalar ngây thơ, xem §8.9. Điểm nghẽn còn lại là front end (lượng giác + 20 tích vô hướng chọn mặt + chiếu + làm tròn lục giác; 47–58% thời gian encode, 52% ở res 9) và `finish_cell` (20–29%); AVX-512 (8 lane) sẽ nhắm vào front end (Pha 5b).

Kiểm chứng: 4.29M phép ghép vét cạn (mọi mặt × mọi (a,b) ở res 0–4, gồm cả 12 ô gốc ngũ giác và đầu vào ngoài miền mặt) + 4.48M ngẫu nhiên res 0–15 khớp **cả** `fast_face_ijk_to_h3` (Pha 2) **và** `_faceIjkToH3` của libh3, ở scalar/scalar+FMA/AVX2 (native) và AVX-512 (SDE); cell id đầu-cuối của ba cách ghép × các backend giống hệt libh3. Front end scalar == scalar+FMA == AVX2 == AVX-512 **từng bit** (`x`, `y`, `eps`, cờ) và `sincos` giống hệt từng bit (sai số 1.53 ulp).

### 8.2 Kernel Stage 2 SIMD theo cạnh (`stage2_kernel.hpp`)

Bài báo tính `y_eval = fma(m, px − x0, y0)` và so với `py` với dung sai; ở đây mỗi lane dùng thẳng **vị từ định hướng** trên đầu mút gốc với bộ lọc tĩnh của Shewchuk:
`detleft = (ax−px)(by−py)`, `detright = (ay−py)(bx−px)`, `det = detleft − detright`, chắc chắn về dấu nếu `|det| > (3+16ε)ε·(|detleft|+|detright|)`. Lane chắc chắn xử lý hoàn toàn bằng SIMD (đảo parity nếu `det < 0`, cạnh không đứng, `px < x1`); lane không chắc chắn (p gần như nằm trên đường thẳng cạnh — hiếm) gọi `orient2d` **chính xác** vô hướng cho đúng cạnh đó, nên kết quả luôn bằng ground truth kể cả điểm sát cạnh/đỉnh, cạnh đứng, cạnh ngang. Mọi phép nhân/trừ là IEEE riêng lẻ (build `-ffp-contract=off`) nên bộ lọc đưa ra **cùng quyết định** với bộ lọc của `orient2d` vô hướng.

Hệ quả thiết kế: **không cần mảng độ dốc M** của bài báo (bỏ 20% bộ nhớ SoA: 4 mảng × 8 byte = **32 byte/cạnh**, đúng con số bài báo ghi dù lập luận khác — bài báo có `Xstart` thừa và `M`, ở đây `Y1` thay `Xstart` và không cần `M`). Phần dư K không chia hết số lane được che bằng mặt nạ lane (so chỉ số lane với `n − i`), không cần đệm khe; mảng chỉ cần `kSimdSlack = 8` phần tử đệm cuối để lần tải không ra ngoài vùng cấp phát. Tiền lọc: nếu không lane nào có `x0 ≤ px ≤ x1` thì bỏ qua toàn bộ phần định hướng của vector đó (biên đa giác thật chỉ có 1–2 cạnh phủ x của điểm).

**Kết quả** (ns/truy vấn; 400K truy vấn; tốt nhất của 5 lượt). Ba cài đặt cho kết quả giống hệt (0 lệch): *Pha 3 exact* = `orient2d` chính xác cho mọi cạnh x-active (đúng như Pha 3); *scalar* = bộ lọc nội tuyến + exact khi không chắc (đường cơ sở công bằng); *AVX2*. "chuỗi" = cạnh nối tiếp theo x như biên đa giác thật (1–2 cạnh phủ x của điểm); "bó" = mọi cạnh phủ gần hết hộp theo x (xấu nhất).

| K | chuỗi: Pha 3 exact | scalar | AVX2 | ×scalar | bó: Pha 3 exact | scalar | AVX2 | ×scalar | ×Pha 3 |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 31.8 | 24.3 | 14.1 | 1.7 | 39.5 | 24.5 | 16.5 | 1.5 | 2.4 |
| 4 | 51.4 | 46.7 | 15.1 | 3.1 | 108.9 | 66.5 | 15.8 | 4.2 | 6.9 |
| 16 | 75.0 | 68.8 | 44.0 | 1.6 | 371.0 | 220.0 | 40.1 | 5.5 | 9.3 |
| 64 | 171.1 | 168.1 | 93.3 | 1.8 | 1388.9 | 811.6 | 154.3 | 5.3 | 9.0 |
| 256 | 465.8 | 455.6 | 249.4 | 1.8 | 5462.1 | 3066.6 | 485.0 | 6.3 | 11.3 |
| 1024 | 1899.8 | 1696.9 | 799.9 | 2.1 | 21457.7 | 11908.2 | 1821.4 | 6.5 | 11.8 |

Trên biên thật ("chuỗi") AVX2 nhanh hơn scalar công bằng **1.5–2.1×** khi K ≥ 6 (đến 3.1× ở K nhỏ do chi phí gọi của bản scalar), vì phần lớn thời gian là quét tiền lọc x-active (bị chặn bởi băng thông tải: 0.8 ns/cạnh ở K = 1024). Trên "bó" (mọi cạnh phải tính định hướng, giống kịch bản slab của bài báo) AVX2 nhanh hơn **3.2–6.5×** scalar công bằng (1.8 ns/cạnh ở K = 1024 so với 11.6) và **7–12×** bản Pha 3. Bộ lọc nội tuyến một mình đã nhanh hơn Pha 3 1.6–1.8× ở "bó" nhưng chỉ ~1.1× ở "chuỗi".

Kiểm chứng (`Stage2Kernel.*`): danh sách cạnh ngẫu nhiên mọi K (0..257, gồm K bội và không bội số lane), lưới số nguyên nhỏ (hàng chục nghìn cặp cạnh–điểm hòa chính xác: đồng tuyến, đỉnh trùng, cạnh đứng/ngang), điểm cách đường thẳng 0–3 ulp (hàng chục nghìn cặp phải dùng `orient2d` chính xác — test khẳng định > 1000 cặp), cạnh ngắn tọa độ thực; vùng đệm hai bên chứa dữ liệu rác để bắt lỗi đọc nhầm; mọi ISA == chuẩn exact, AVX-512 qua SDE.

### 8.3 Bố cục Fast: bản ghi 128 byte, 2 cạnh nhúng, cạnh giả cho breakpoint (`fast_boundary_store.hpp`)

Truy vấn Stage 2 trên bố cục Compact (Pha 3) chạm ~10 dòng cache phụ thuộc nhau (bản ghi → offset Rank/Select → 4–5 mảng SoA) trong khi 87–98% ô ở độ phân giải mịn (res 8–9) chỉ có ≤ 2 cạnh. Bố cục Fast:

- **Bản ghi 128 byte = hai dòng cache liền kề, căn 128**: dòng 0 = hộp, mặt nạ Stage 1, bộ đếm; dòng 1 = **2 cạnh nhúng** `(x0,y0,x1,y1)×2`. Ô ≤ 2 cạnh xử lý xong chỉ với hai dòng này (đã prefetch ở tầng trước). Khe nhúng thừa chứa cạnh "lính canh" `(x0=+∞, x1=−∞)` không bao giờ phủ x của điểm.
- **Ô > 2 cạnh**: toàn bộ cạnh trong SoA 4 mảng, vị trí đầu lấy **thẳng** từ `ext_off` trong bản ghi (không qua Rank/Select), quét bằng kernel §8.2.
- **Breakpoint → cạnh giả**: hàm bậc thang của các cạnh nằm trên ô (spec §2) được mã hóa thành đoạn ngang `(b, ymax+1)–(xmax+1, ymax+1)`; với p ∈ hộp, p luôn dưới đoạn này nên nó đảo parity đúng khi `b ≤ px`, và dấu `orient2d` luôn chắc chắn (hai tích trái dấu) nên không bao giờ rơi về đường chính xác. Nhờ vậy chỉ còn một loại dữ liệu (cạnh), bỏ mảng breakpoint và phép `upper_bound`.
- **Stage 2 nhúng không rẽ nhánh** (`edge_flags`): cả hai khe luôn được tính, kết quả gom bằng phép bit; chỉ khi một lane "không chắc chắn" mới rơi về đường chính xác có rẽ nhánh.
- **Stage 1 tự động** (`Stage1Mode::Auto`): với ô ≤ 2 cạnh bỏ qua mặt nạ (xem §8.7).

Bộ nhớ chỉ mục (MB; Compact = Rank/Select + pad 1, *đã* bỏ mảng M và dùng bảng khối mới):

| | VNM 9 | NOR 9 | IDN 8 | CHL 8 | USA 6 | RUS 6 | CAN 8 | NOR 6 | CHL 6 | IDN 6 |
|---|---|---|---|---|---|---|---|---|---|---|
| Pha 3 (số báo cáo Pha 3) | 8.19 | 24.42 | 14.12 | 9.66 | 4.28 | 5.05 | 45.43 | — | — | — |
| Compact (Pha 4) | 7.23 | 21.88 | 12.63 | 8.68 | 3.64 | 4.34 | 40.09 | 1.46 | 1.67 | 2.24 |
| Fast | 8.39 | 26.34 | 15.05 | 10.51 | 4.58 | 5.50 | 47.16 | 1.87 | 2.16 | 2.90 |
| Fast / Compact | +16% | +20% | +19% | +21% | +26% | +27% | +18% | +28% | +29% | +29% |
| ô nhúng (≤ 2 cạnh) | 98.3% | 98.0% | 94.0% | 90.0% | 26.8% | 32.5% | 87.0% | 22.2% | 20.0% | 33.2% |

Compact nhỏ hơn số Pha 3 10–15% (bỏ mảng M: −20% mảng cạnh; bảng khối mới tải 0.7 thay 0.55). Fast tốn thêm 16–29% so với Compact (bản ghi 128 byte thay 64 + cạnh ở ô K > 2 vẫn nằm ở SoA, dòng nhúng bị bỏ trống) để đổi lấy số lần trượt cache thấp hơn nhiều.

### 8.4 Bảng khối nhóm-16 với thẻ 16 bit (`cell_block_table.hpp`)

Với bảng băm địa chỉ mở tuyến tính (tải 0.55), tra một khóa **vắng** (Cout, 53–98% điểm đều) dò trung bình ~3 ô và thoát vòng lặp ở độ dài khó đoán → dự đoán nhánh sai; prefetch **không giúp gì** (46.1 → 46.0 ns/lần ở VNM 9, 43.6 → 44.1 ở NOR 9, 32.5 → 34.3 ở USA 6, 63.5 → 63.6 ở CAN 8), kể cả khi bảng nằm gọn trong L2 (USA res 6: 0.34 MB) — chi phí là tính toán/nhánh, không phải độ trễ bộ nhớ. Bảng mới tách mảng điều khiển (16 thẻ u16 = 32 byte/nhóm) khỏi mảng `Entry` (32 byte/ô): một lần tra = băm một lần + so 16 thẻ cùng lúc (SSE2, có sẵn trên mọi x86-64) → khóa vắng gần như luôn được kết luận chỉ từ nhóm điều khiển; đường thường dùng **không rẽ nhánh** theo dữ liệu (chọn ứng viên đầu bằng `ctz` + chọn có điều kiện; chỉ khi hai khóa trùng thẻ hoặc nhóm đầy mới rẽ sang đường chậm, hiếm). Tải 0.7 → 49 byte/khối (bảng cũ 58 byte/khối).

Đối chứng A/B trên **cùng tập khóa** và cùng điểm truy vấn (1M điểm đều; ns/lần tra, không prefetch; 0 lệch kết quả tra):

| đa giác | khối | khóa vắng | dò tuyến tính: có mặt / vắng / tất cả | nhóm + thẻ: có mặt / vắng / tất cả | tăng tốc (tất cả) | MB |
|---|---|---|---|---|---|---|
| VNM 9 | 59.5K | 73% | 23.0 / 40.3 / 46.1 | 14.6 / 11.4 / 19.5 | **2.4×** | 3.46 → 2.89 |
| NOR 9 | 110K | 98% | 21.5 / 42.8 / 43.6 | 15.4 / 12.7 / 13.2 | **3.3×** | 6.40 → 5.34 |
| USA 6 | 5.9K | 93% | 19.7 / 31.3 / 32.5 | 9.0 / 11.9 / 13.7 | **2.4×** | 0.34 → 0.29 |
| CAN 8 | 271K | 51% | 28.2 / 57.3 / 63.5 | 28.4 / 14.1 / 32.8 | **1.9×** | 15.80 → 13.19 |

Khóa vắng nhanh hơn 2.6–4.1×; khóa có mặt nhanh hơn 1.0–2.2× (hòa ở CAN res 8, bảng 13 MB vượt L2, nơi dòng Entry là lần trượt phụ thuộc). Ở mức `contains_batch_cells` (chỉ-mục thuần, điểm đều, pipeline đầy đủ) kết quả cuối là 25.1 (VNM 9), 18.8 (NOR 9), 20.0 (USA 6) và 41.3 (CAN 8) ns/điểm; trước khi đổi bảng (số đo ở hai cấu hình đã đo cả hai phía) VNM 9 là 56.6 và USA 6 là 41.3 ns/điểm.

### 8.5 Pipeline lô nhiều tầng (`TriStateIndex::batch_staged`)

Khúc 256 điểm; mỗi tầng chạy hết khúc rồi mới sang tầng sau để các yêu cầu prefetch của tầng trước được phát ra liên tiếp (độ song song bộ nhớ cao): **0** encode cả khúc → **A** băm một lần + prefetch nhóm điều khiển → **B** tra bảng (Cin/Cout xong ngay; ô biên: prefetch bản ghi 2 dòng) → **C** đầu truy vấn ô biên (hộp, Stage 1, Stage 2 nhúng; ô nhiều cạnh: prefetch 4 mảng SoA) → **D** Stage 2 SIMD. Trên dữ liệu ngẫu nhiên chi phí chính là dự đoán nhánh sai (~20 chu kỳ/lần) nên tầng B và C **không rẽ nhánh theo dữ liệu**: khóa vắng trả entry rỗng thay vì `nullptr`, danh sách ô biên nén bằng `np += is_boundary`, kết quả Out/In dùng trực tiếp làm giá trị 0/1; chỉ các trường hợp hiếm (encode lỗi, ô Fallback, vi phạm hộp, ô nhiều cạnh) mới rẽ nhánh. `BatchMode::Simple` giữ nguyên vòng lặp Pha 3 để làm đối chứng. Riêng pipeline (bố cục Compact, trước khi có kho Fast; so với cùng cấu hình chạy `BatchMode::Simple`) tăng thông lượng chỉ-mục thuần +7…+57% với điểm bám biên (+9…+30% với điểm đều, trừ NOR 6 hòa) và đầu-cuối −6…+30% (thường +4…+12%; NOR 9 −6% với điểm bám biên và RUS 6 −11% với điểm đều nằm trong nhiễu đo); lợi ích lớn hơn khi ghép với kho Fast vì bản ghi và cạnh được prefetch đúng lúc.

### 8.6 Đầu-cuối trên đa giác thật (Mpts/s, 1M điểm/khối lượng, một luồng, AVX2)

"đều" = điểm đều trong MBR; "bám biên" = điểm lệch 0 hoặc ±10⁻ᵏ độ (k = 1…14) so với cạnh/đỉnh, một phần đặt đúng lên đỉnh (`gen::make_boundary_points`; 88–92% đi qua Stage 2 khi Stage 1 ở chế độ Auto) — là bộ kiểm độ chính xác, không phải khối lượng thực tế. Cột "Pha 3" = cấu hình Pha 3 dựng lại trong cùng phiên; "scalar+FMA" = encoder scalar FMA phần cứng + bố cục Fast + Stage 2 vô hướng; "SIMD" = encoder AVX2 + Fast + Stage 2 AVX2.

| đa giác | đều: Pha 3 | scalar+FMA | **SIMD** | ×Pha 3 | ×scalar | bám biên: Pha 3 | scalar+FMA | **SIMD** | ×Pha 3 | ×scalar |
|---|---|---|---|---|---|---|---|---|---|---|
| VNM 9 | 3.94 | 4.48 | **11.71** | 3.0 | 2.6 | 1.95 | 3.51 | **6.77** | 3.5 | 1.9 |
| NOR 9 | 3.91 | 4.30 | **11.13** | 2.8 | 2.6 | 1.47 | 3.04 | **5.33** | 3.6 | 1.8 |
| IDN 8 | 4.46 | 4.59 | **11.23** | 2.5 | 2.4 | 1.81 | 3.18 | **6.17** | 3.4 | 1.9 |
| CHL 8 | 4.53 | 4.76 | **12.27** | 2.7 | 2.6 | 2.18 | 3.40 | **6.63** | 3.0 | 2.0 |
| USA 6 | 5.18 | 4.87 | **12.08** | 2.3 | 2.5 | 2.11 | 2.61 | **4.88** | 2.3 | 1.9 |
| RUS 6 | 5.01 | 4.77 | **11.48** | 2.3 | 2.4 | 2.18 | 2.64 | **5.09** | 2.3 | 1.9 |
| CAN 8 | 3.77 | 4.05 | **9.01** | 2.4 | 2.2 | 1.38 | 2.91 | **5.02** | 3.6 | 1.7 |
| NOR 6 | 4.36 | 4.83 | **11.57** | 2.7 | 2.4 | 1.81 | 2.50 | **4.42** | 2.4 | 1.8 |
| CHL 6 | 5.26 | 5.01 | **12.63** | 2.4 | 2.5 | 2.26 | 2.73 | **5.19** | 2.3 | 1.9 |
| IDN 6 | 4.96 | 4.81 | **11.50** | 2.3 | 2.4 | 2.35 | 2.86 | **5.52** | 2.3 | 1.9 |

Tách theo từng thay đổi (VNM res 9 và NOR res 6; Mpts/s [đều e2e | bám biên e2e | bám biên chỉ-mục]):

| bước | VNM 9 | NOR 6 |
|---|---|---|
| Pha 3 (Compact, đơn giản, chữ số vô hướng, Stage 2 vô hướng) | 3.94 \| 1.95 \| 4.90 | 4.36 \| 1.81 \| 3.57 |
| + chữ số vector hóa | 11.26 \| 3.92 \| 5.30 | 11.38 \| 2.75 \| 3.55 |
| + pipeline nhiều tầng không rẽ nhánh | 11.94 \| 4.35 \| 6.00 | 11.58 \| 2.85 \| 3.79 |
| + kho Fast (Stage 1 luôn bật) | 11.78 \| 5.97 \| 9.61 | 11.65 \| 3.60 \| 5.00 |
| Fast, Stage 1 tự động | 11.98 \| 6.20 \| 11.61 | 11.60 \| 3.55 \| 4.55 |
| + Stage 2 AVX2 | 11.83 \| 6.86 \| 11.87 | 11.72 \| 4.40 \| 7.17 |
| Fast, tắt hẳn Stage 1 | 11.81 \| 6.85 \| 11.95 | 11.67 \| 4.66 \| 7.64 |

Đọc bảng: (i) điểm đều bị chặn bởi encoder (54–66 ns) + chỉ-mục (24 ns): chữ số vector hóa riêng cho **2.1–2.9×** đầu-cuối (VNM 9: 2.9×), phần còn lại ≤ 10% (thường 0–4%); (ii) điểm bám biên hưởng lợi từ cả encoder (×1.3–2.0 đầu-cuối) lẫn pipeline + kho Fast (×1.3–2.0 đầu-cuối, ×1.4–3.1 chỉ-mục; riêng kho Fast so với pipeline Compact: ×1.26–2.2 đầu-cuối, ×1.3–2.0 chỉ-mục); (iii) kernel SIMD Stage 2 chỉ có tác dụng khi nhiều ô có > 2 cạnh: +24–30% đầu-cuối (+37–58% chỉ-mục) ở res 6 (67–80% ô dùng SoA) và +2…+14% chỉ-mục ở res 8–9 (2–13% ô dùng SoA); (iv) Stage 1 không có lợi ở các cấu hình này: tắt hẳn nó nhanh hơn Auto 5–8% đầu-cuối (7–13% chỉ-mục) với điểm bám biên ở res 6 (xem §8.7). **Tăng tốc đầu-cuối scalar → AVX2 (encoder + Stage 2) thật là 2.2–2.6× với điểm đều và 1.7–2.0× với điểm bám biên**, thấp hơn nhiều so với tỉ số cô lập của từng kernel vì phần còn lại (bảng khối, bộ nhớ, nhánh) không phụ thuộc SIMD.

### 8.7 Stage 1 (mặt nạ 8×8): phân định được bao nhiêu và có đáng không

Pha 1 (§3) đã đo tỉ lệ phân định gộp: 83.9–89.5% với điểm đều, 5.6–7.5% với điểm bám biên; số đo Pha 4 xác nhận lại (83.0–87.4% và 5.6–7.7%). Pha 4 hỏi thêm hai câu: *tỉ lệ đó phụ thuộc số cạnh K của ô thế nào* và *Stage 1 có làm truy vấn nhanh hơn không*. Đo bằng `phase4_report stage1` (`scripts/run_phase4_stage1.sh` → `docs/results/phase4_stage1_report.txt`): bật Stage 1 cho **mọi** ô để lấy tỉ lệ phân định; thông lượng là phần chỉ-mục thuần (`contains_batch_cells`, một luồng, AVX2, tốt nhất của 5 lượt) so **BẬT / TỰ ĐỘNG / TẮT** trên cùng chỉ mục (`reflatten`, không dựng lại); 0 điểm lệch ground truth ở mọi nhóm. Ba nhóm điểm: *đều trong MBR* (hầu hết rơi ngoài ô biên), *bám biên* (bộ kiểm độ chính xác) và *đều trong lòng ô biên* — chọn ngẫu nhiên một ô biên rồi một điểm đều trong ô đó (lấy mẫu loại trừ bằng chính encoder), chia theo số cạnh K của ô (gồm cạnh giả). Nhóm thứ ba mới đúng là đối tượng mà con số 88–92% của bài báo mô tả.

**Tỉ lệ phân định và chi phí theo K** (điểm đều trong lòng ô biên, 300K điểm/nhóm; khoảng min–max; 10 đa giác thật res 6–9, và đa giác sao 100K đỉnh res 7–10 với K̄ = 702 / 240 / 89 / 33):

| K của ô | đa giác thật: phân định (vào+ra) | thời gian† | đa giác sao: phân định | thời gian† |
|---|---|---|---|---|
| ≤ 2 | **87.5–92.8%** | **1.37–1.56×** (chậm hơn) | 88.9–96.3% | **1.25–1.56×** |
| 3–4 | 84.1–88.0% | 0.91–1.16× | 77.6–92.9% | 0.69–0.99× |
| 5–8 | 79.1–81.1% | 0.82–0.86×‡ | 62.7–92.2% | 0.67–0.84× |
| 9–16 | 71.1–73.1% | 0.79–0.83× | 39.4–81.4% | 0.69–0.83× |
| 17–64 | 59.9–62.7% | 0.82–0.85× | 5.0–29.1%§ | 0.90–0.94×§ |
| > 64 | — | — | **0.1–4.8%** | 0.94–1.04× |

† Tỉ số thời gian chỉ-mục, < 1 nghĩa là Stage 1 nhanh hơn: K ≤ 2 là BẬT/TẮT, K > 2 là TỰ ĐỘNG/TẮT (khi K > 2 hai chế độ BẬT và TỰ ĐỘNG chạy cùng mã; cột BẬT chênh TỰ ĐỘNG tới ~30% ở vài ô của star res 9 là nhiễu đo, nên không dùng cột BẬT cho K > 2). ‡ Sáu đa giác; IDN 8 và CHL 8 hòa (~1.0×) vì nhóm chỉ có 31–38 ô. § res 8–10; ở res 7 nhóm này chỉ có 40 ô ngoại vi (phân định 84.2%, 0.64×).

Hai nhóm còn lại:
- *đều trong MBR* — đa giác thật: chỉ 0.06–4.8% điểm rơi vào ô biên, Stage 1 phân định 83.0–87.4% trong số đó, bật/tắt đổi thông lượng 0.88–1.04× (nhiễu; riêng CAN 8 lệch 1.9×, cùng kiểu dao động giữa các lần dựng lại kho đã nêu ở phần phương pháp đo) ⇒ **ảnh hưởng đầu-cuối bằng 0**. Đa giác sao: 66–75% điểm đều rơi vào ô biên (ô thô, biên "gai"), Stage 1 chỉ phân định 5.9–15.6% và đổi thông lượng 0.95–1.04×.
- *bám biên* — đa giác thật: Stage 1 chỉ phân định **5.6–7.7%** (điểm cách cạnh 10⁻ᵏ độ nằm đúng trong ô con 8×8 chứa biên) và bật Stage 1 chậm hơn tắt 1.07–1.28× (TỰ ĐỘNG: 0.98–1.15×); đa giác sao: 0.0–1.5%, 1.00–1.07×.

**Kết luận.**
1. Con số 88–92% **tái hiện được cho ô ít cạnh** (≤ 2 cạnh: 87.5–96.3% trên cả hai họ đa giác; đó là 87–98% số ô biên ở độ phân giải mịn) nhưng **sụp đổ theo K**: mặt nạ chỉ có 64 ô con và chỉ ô con "sạch" (không cạnh nào đi qua) mới phân định được. Đa giác thật ở K 9–64 còn 60–73%; đa giác sao ở K > 16 còn ≤ 30% (trừ 40 ô ngoại vi ở res 7) và ở K > 64 (phần lớn ô ở res 7–9) chỉ ≤ 5% vì mọi ô con đều bị chạm. Với điểm bám biên chỉ 0–8%.
2. Lợi ích thông lượng nhỏ và có "cửa sổ" hẹp. Stage 2 nhúng không rẽ nhánh cho ô ≤ 2 cạnh chỉ cỡ chục ns, rẻ hơn cả việc tính chỉ số mặt nạ (hai phép chia double + các nhánh phụ thuộc dữ liệu, mỗi lần dự đoán sai ~20 chu kỳ; 4–12% điểm không được phân định ở K ≤ 2) ⇒ bật Stage 1 **chậm hơn 25–56%**. Hòa vốn ở K ≈ 3–4; ở K = 5–16 Stage 1 tiết kiệm **~15–33%** thời gian chỉ-mục của điểm trong ô biên (cao nhất ở đa giác sao res 10, nơi 40–60% điểm được phân định); ở K ≥ 17 chỉ còn ≤ 10% và ở K > 64 bằng 0.
3. Cộng lại, ảnh hưởng đầu-cuối ≈ 0 (≤ ±9%, trong nhiễu): điểm trong ô biên chỉ chiếm 0.06–4.8% khối lượng đều của đa giác thật; với đa giác sao thì phần lớn điểm đi qua Stage 2 mà Stage 1 không phân định được. Ablation ở §8.6 cho "tắt hẳn Stage 1" ≈ "TỰ ĐỘNG" (trong nhiễu) với điểm đều và *tốt hơn* TỰ ĐỘNG 5–8% đầu-cuối (7–13% chỉ-mục) với điểm bám biên ở res 6.

→ Giữ `Stage1Mode::Auto` (mặc định: mặt nạ chỉ cho ô > 2 cạnh); `On` để tái hiện đúng bài báo, `Off` cho ablation. Hai hạn chế của phép đo: (i) các nhóm K ≥ 9 của đa giác thật chỉ có vài chục đến vài nghìn ô nên nằm gọn trong L2; khi SoA "nguội" (mỗi lần phân định tránh thêm một lần quét SoA từ bộ nhớ) lợi ích của Stage 1 có thể lớn hơn — chưa đo riêng; (ii) thứ tự đo BẬT → TỰ ĐỘNG → TẮT cố định, nên mức chênh vài chục phần trăm ở một số ô của star res 9 không đáng tin; kết luận định tính (sụp đổ theo K, âm ở K ≤ 2) nhất quán trên cả 14 cấu hình.

### 8.8 Chế độ K lớn: đa giác sao 100K đỉnh (RQ2)

Đa giác thật ở độ phân giải mịn chỉ có K̄ ≈ 1.3–1.7 cạnh/ô biên (res 6: 4–6), nên phần quét cạnh gần như không đáng kể. Để thấy chế độ mà kernel SIMD thực sự quan trọng, dùng đa giác đơn "hình sao" `gen::make_star_polygon(100000 đỉnh, seed 42, tâm 105.8°E 21.0°N, r = 0.3°, jitter 0.45, 2 lỗ)` — biên có gai nên nhiều cạnh chồng nhau theo x — ở res 7–10 (K̄ = 702 / 240 / 89 / 33; 99–97% ô biên dùng SoA). 1M điểm/khối lượng; **0 điểm lệch ground truth** ở mọi cấu hình. Thời gian dựng chỉ mục: 23.9 / 58.7 / 175.2 / 574.3 s (bộ dựng chưa được tối ưu cho đa giác cỡ này; xem §8.12).

Thông lượng đầu-cuối (Mpts/s; "Pha 3" = cấu hình Pha 3 dựng lại trong cùng phiên; "scalar+FMA" = encoder scalar FMA phần cứng + Fast + Stage 2 vô hướng; "SIMD" = encoder AVX2 + Fast + Stage 2 AVX2):

| res | ô biên | K̄ | cạnh (MB) | đều: Pha 3 | scalar+FMA | **SIMD** | ×Pha 3 | ×scalar | bám biên: Pha 3 | scalar+FMA | **SIMD** | ×Pha 3 | ×scalar |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 7 | 1 167 | 702 | 26 | 0.22 | 0.23 | **0.75** | 3.4 | 3.3 | 0.13 | 0.14 | **0.48** | 3.7 | 3.4 |
| 8 | 7 560 | 240 | 58 | 0.52 | 0.61 | **1.30** | 2.5 | 2.1 | 0.34 | 0.39 | **0.81** | 2.4 | 2.1 |
| 9 | 51 170 | 89 | 146 | 0.81 | 1.11 | **1.89** | 2.3 | 1.7 | 0.53 | 0.65 | **1.12** | 2.1 | 1.7 |
| 10 | 349 104 | 33 | 368 | 1.75 | 2.85 | **4.28** | 2.4 | 1.5 | 1.08 | 1.58 | **2.51** | 2.3 | 1.6 |

Đọc bảng:
- Mức tăng so với Pha 3 (2.1–3.7×) cùng dải với đa giác thật, nhưng **nguồn gốc đổi**: ở K̄ = 702 encoder chỉ còn ~60 ns trong ~1300 ns/điểm (đầu-cuối, điểm đều), phần quyết định là kernel quét cạnh. Tăng tốc đầu-cuối scalar+FMA → SIMD tăng theo K: 1.5–1.6× (K̄ = 33) → 3.3–3.4× (K̄ = 702).
- Riêng kernel Stage 2 (cùng kho Fast, bộ lọc vô hướng → AVX2; đầu-cuối đều / bám biên): ×3.1 / ×3.6 (K̄ = 702), ×2.0 / ×2.0 (240), ×1.4 / ×1.5 (89), ×1.3 / ×1.5 (33). Chi phí biên theo cạnh trong thực tế (hiệu thời gian chỉ-mục điểm bám biên giữa res 7 và res 8, 2 041 → 1 235 ns trên 462 cạnh): **AVX2 ≈ 1.7 ns/cạnh, scalar+FMA ≈ 10.2 ns/cạnh (×5.8)** — trùng với họ "bó" xấu nhất của micro-benchmark §8.2 (1.8 và 11.6 ns/cạnh ở K = 1024): biên gai đưa truy vấn thật vào đúng kịch bản mà bộ lọc SIMD có lợi nhất. Việc chi phí biên trong thực tế ngang với micro-benchmark (mảng cạnh nằm trong L1) cho thấy ở K này kernel vẫn gần giới hạn tính toán chứ chưa bị băng thông bộ nhớ chặn (suy luận từ số đo này, chưa đo riêng bằng bộ đếm phần cứng).
- Chi phí mỗi truy vấn biên **tăng theo K** (điểm bám biên, chỉ-mục thuần, SIMD: 373 → 901 → 1 235 → 2 041 ns ở K̄ = 33 → 89 → 240 → 702); tăng 5.5× khi K̄ tăng 21×, hệ quả của việc quét tuyến tính các cạnh trong ô (cộng một phần cố định cho tra bảng và tải bản ghi), không phải O(1) theo K.
- Stage 1 không có vai trò ở K lớn (§8.7): TỰ ĐỘNG so với tắt hẳn Stage 1 là ±9% đầu-cuối (đều: 0.74 / 1.34 / 1.81 / 4.47 so với 0.78 / 1.29 / 1.82 / 4.11; bám biên: 0.50 / 0.80 / 1.10 / 2.39 so với 0.49 / 0.80 / 1.07 / 2.36).
- Fast so với Compact (cùng SIMD + pipeline): +10…+48% đầu-cuối với điểm đều và +16…+41% với điểm bám biên (res 7: +10% / +16%; res 10: +48% / +41%), có xu hướng lớn hơn khi K̄ nhỏ và số ô biên tăng (không đơn điệu); bộ nhớ chỉ +3…+6% (25.2 → 26.4, 57.4 → 59.1, 148.4 → 153.0, 390.8 → 413.1 MB) vì ở K lớn SoA chiếm gần hết bộ nhớ.

### 8.9 Thử nghiệm KHÔNG có lợi và lỗi phát hiện khi đo (ghi lại để không lặp lại)

| Thử / phát hiện | Kết quả |
|---|---|
| Chọn mặt trong front end bằng 2 hoặc 4 chuỗi `max` độc lập rồi gộp (phá chuỗi phụ thuộc) | **chậm hơn** 25% (2 chuỗi) / 14% (4 chuỗi): chi phí gộp + áp lực thanh ghi; vòng tuần tự bị chặn bởi thông lượng, không phải độ trễ → hoàn nguyên |
| Tầng A2: quét nhóm điều khiển rồi prefetch riêng dòng Entry trước khi xác nhận khóa | không lợi: chậm hơn 12% ở VNM res 9, hòa ở CAN res 8 (thêm một lượt duyệt và dữ liệu trung gian) → bỏ |
| Stage 1 cho ô ≤ 2 cạnh | **phản tác dụng**: chậm hơn 25–56% dù phân định 87.5–96.3% điểm (§8.7) → `Stage1Mode::Auto` |
| Prefetch bảng khối kiểu Pha 3 trước 12 điểm cho bảng dò tuyến tính | không lợi (§8.4): nút thắt là nhánh, không phải bộ nhớ |
| **Lỗi ODR làm sai số đo**: `encode_kernel<ScalarD>` được khởi tạo ở hai TU với cờ khác nhau (có/không `-mfma`) nhưng cùng tên ký hiệu → trình liên kết chỉ giữ MỘT bản cho cả hai backend, nên "scalar + FMA phần cứng" chạy mã không FMA và trông *bằng* scalar thường (520 vs 516 ns) | sửa bằng `inline namespace` theo cờ biên dịch (`isa_fma` / `isa_base`) để hai kiểu lane khác tên; sau sửa front end scalar+FMA = 134 ns (so với 438 ns) |
| **Hàm `inline` dùng chung giữa TU AVX2 và TU thường** (`edge_exact_pts`, `edge_filtered`, `make_kernel_params`...) có thể bị trình liên kết chọn bản biên dịch với `-mavx2` cho cả người gọi trên CPU không có AVX2 ("illegal instruction") | đặt `static inline` (liên kết nội bộ): mỗi TU có bản riêng với đúng cờ của nó |
| Đường scalar "ngây thơ" (`bool` + `?:`, `std::fma` qua libm) | chậm gấp 3.3× scalar+FMA ở front end (438 vs 134 ns) và 2.55× ở toàn encoder (507 vs 199 ns ở res 9), làm tăng tốc scalar → SIMD trông như 7.3–8.2× thay vì 2.8–3.4×; `ScalarD` nay mô phỏng đúng một lane SSE (mặt nạ `and/andn/or`), và có thêm `ScalarFma` làm đường cơ sở công bằng |

### 8.10 Kiểm chứng

- **61/61 test pass** trên máy thật với **g++-13** (71 s) **và clang-17** (81 s): 46 test cũ + 15 test mới (`Div7`, `DigitTables`, `DigitKernel`, `Stage2Kernel`, `SimdStore`, `SimdIndex`, `DenseAndSparse/AllConfigs`...). Nhật ký tóm tắt: `docs/results/phase4_verification.txt`.
- **Dưới Intel SDE (`-skx`, giả lập AVX-512F/DQ/BW/VL): 24 test pass** (9 suite, 24 s) — `Encoder.*` (8 test; gồm `ScalarAndSimdBackendsAreBitIdentical`: scalar == AVX2 == AVX-512 từng bit), `SinCos` (giống hệt từng bit giữa ba backend, sai số 1.51 u), `Div7` (vét cạn 6×10⁷), `DigitTables`, `DigitKernel` (vét cạn res 0–4 + ngẫu nhiên + ba cách ghép × các backend), `Stage2Kernel` (6 test; gồm các cặp phải dùng `orient2d` chính xác), `SimdStore` (kho Fast ở mức scalar / AVX2 / AVX-512, 20161 mẫu mỗi mức), `SimdIndex` (200 ô biên, trung bình 248.5 cạnh/ô, 98% dùng SoA/SIMD) và `DenseAndSparse/AllConfigs` (**60 cấu hình × ~1500 điểm trên đa giác dày lẫn thưa**: Compact bật/tắt Stage 1 (24) + Fast bật/tắt/tự động (36), mỗi loại × 3 mức SIMD × 2 chế độ lô × 2 encoder (vector hóa / libh3); tất cả bằng ground truth). Chạy ở chế độ `PIP_TEST_QUICK` (số mẫu ÷ 50) vì SDE chậm hơn thật 20–100 lần; SDE chỉ cho biết kết quả **đúng**, không cho biết hiệu năng.
- **ASan + UBSan: 61/61 test pass trên toàn bộ bộ test** (`PIP_TEST_QUICK=1`, 183 s) và 28/28 trên bộ lọc các thành phần mới (đọc quá cuối mảng SoA của kernel SIMD, bảng khối, ghép chữ số, kho Fast); **0 báo cáo** AddressSanitizer / UBSan / LeakSanitizer.
- Mọi cấu hình đo — 10 đa giác/độ phân giải × 11 cấu hình × 2 khối lượng (§8.6), 4 cấu hình đa giác sao 100K đỉnh × 11 × 2 (§8.8) và 14 cấu hình Stage 1 × 6–8 nhóm điểm (§8.7) — cho **0 điểm lệch ground truth** (`AcceleratedPip`, `orient2d` chính xác).

### 8.11 Đính chính / điều rút ra so với bài báo (Pha 4)

| Bài báo | Thực tế đo |
|---|---|
| "một chu kỳ AVX-512" cho 8 cạnh | chưa thể đo AVX-512 trên máy này; **đã đo ở Pha 5b (§10.4): đổi riêng Stage 2 từ AVX2 sang AVX-512 chỉ tăng thông lượng đầu-cuối 1.00–1.12× ở điểm bám biên, nên «một chu kỳ cho 8 cạnh» không biến thành gấp đôi thông lượng**. AVX2: 4 cạnh/vector, 0.8–1.8 ns/cạnh ở K = 1024 (tiền lọc x-active / tính định hướng đầy đủ); AVX2 so với scalar công bằng chỉ **1.5–2.1× (biên thật) … 3.2–6.5× (xấu nhất)**; so với `orient2d`-mỗi-cạnh của Pha 3: 7–12× ở xấu nhất |
| `y_eval = m·(px − x0) + y0` với dung sai và mảng M | thay bằng vị từ định hướng có bộ lọc + `orient2d` chính xác theo lane: **chính xác tuyệt đối** và bỏ mảng M (−20% mảng cạnh) |
| Stage 1 phân định 88–92% điểm trong ô biên | Pha 1 (§3): 83.9–89.5% với điểm đều, 5.6–7.5% với điểm bám biên. Pha 4 (§8.7): tái hiện cho ô ≤ 2 cạnh (87.5–96.3%) nhưng **giảm theo K** (60–73% ở K 9–64 của đa giác thật; ≤ 5% khi K > 64); bật Stage 1 chậm hơn 25–56% ở ô ≤ 2 cạnh và chỉ lợi ~15–33% ở K 5–16 ⇒ ảnh hưởng đầu-cuối ≈ 0 |
| Tăng tốc encoder 4–6× nhờ bỏ libm | Pha 2 + Pha 4: **19–40× libh3** (AVX2) nhờ viết lại cả vòng chữ số; so với scalar cùng thuật toán chỉ ~3× (4 lane double) |
| Mọi cạnh của ô trong SoA đệm khối 8 | K trung bình 1.2–1.5 (độ phân giải mịn) nên đệm làm phình 2–5.7×; nhúng ≤ 2 cạnh vào bản ghi + SoA không đệm cho ô nhiều cạnh |
| Chỉ mục tinh gọn (Rank/Select) là mấu chốt hiệu năng | offset Rank/Select chỉ 0.2–0.3% bộ nhớ và nằm ngoài đường nóng; **nút thắt của đường truy vấn là bảng ô (Cin/Cout, dự đoán nhánh), encoder, và số lần trượt cache của Stage 2** |

### 8.12 Còn lại / hướng tiếp

- **Pha 5b** (đã đo, §10): AVX-512 trên Xeon thật (front end 8 lane double; vòng chữ số 16 lane; Stage 2 8 cạnh/vector). Kỳ vọng cũ «lợi nhất ở chế độ K lớn» **không đúng**: mức tăng đến từ encoder (1.32–1.38× so với AVX2 ở điểm đều), còn đổi riêng Stage 2 sang AVX-512 chỉ tăng thông lượng đầu-cuối 1.00–1.12× ở điểm bám biên (F100K res 10, K̄ lớn: 1.15× cho toàn bộ AVX-512 so với AVX2).
- Front end (34 ns, 52% encode) và `finish_cell` (13–18 ns): gom xoay/ô gốc vào SIMD; thay 6 phép `gather` bằng tải theo khối.
- Đa luồng theo lô điểm (độc lập hoàn toàn); chưa làm.
- **Chế độ K lớn** (§8.8): chi phí tuyến tính theo K (~1.7 ns/cạnh với AVX2) và Stage 1 8×8 vô dụng khi K > 64. Hai hướng chưa làm: lưới con thích nghi theo K (vd. 16×16 hoặc 32×32 khi K > 16) và sắp cạnh trong ô theo x kèm tìm nhị phân vùng x-active để cắt phạm vi quét; cả hai nằm ngoài bài báo.
- **Bộ dựng chỉ mục** cho đa giác 100K đỉnh tốn 24 s (res 7) … 574 s (res 10) (§8.8); chưa phân tích nguồn chi phí, cần khi Pha 5 đo thời gian dựng.
- Cạnh nhân bản 5–12× (một cạnh dài nằm trong nhiều ô): gián tiếp bằng id cạnh 4 byte (đổi tính liên tục của bộ nhớ lấy dung lượng).

## 9. Benchmark RQ1–RQ4 trên máy dev (Pha 5)

Mã: `tools/phase5_bench.cpp` (thí nghiệm E1–E8), `include/pip/engine/{rtree,slab,geos}_baseline.hpp` + `src/{rtree,slab,geos}_baseline.cpp` (baseline mới), `benchmark/data_generator.{hpp,cpp}` (đa giác fractal, điểm cụm, điểm bám biên), `python/visualize_results.py` (biểu đồ + `summary.md`), `scripts/{run_phase5_bench,make_figures}.sh`, `tests/test_baselines.cpp` (9 test mới: đa giác fractal là đa giác đơn, bộ sinh điểm và hồi quy «điểm luôn nằm trong miền lon/lat», R-tree / slab / GEOS khớp ground truth kể cả điểm trên biên, đa giác có lỗ và multipolygon), `scripts/run_verification.sh`. Số liệu thô: `docs/results/results.csv` (+ `results_build.csv`, `phase5_env.txt`, `phase5_bench_log.txt`); biểu đồ: `docs/results/figures/` (mỗi hình kèm bảng CSV trong `tables/`); mọi bảng của mục này sinh tự động trong `docs/results/figures/summary.md`.

**Tái lập bằng hai lệnh** (WSL, sau `scripts/sync_to_wsl.sh`; không chạy việc nặng khác song song, nếu không số đo lệch tới ~2×):

```
bash scripts/run_phase5_bench.sh full    # ≈ 1 giờ → docs/results/results.csv (+ results_build.csv, phase5_env.txt, nhật ký)
bash scripts/make_figures.sh             # mọi biểu đồ (nền sáng, nền tối, họa tiết) + bảng CSV + summary.md từ results.csv
```

`run_phase5_bench.sh quick` (≈ 5 phút, ít điểm hơn, `results_quick.csv`) kiểm lại toàn bộ đường ống; chạy một phần: `run_phase5_bench.sh full "" "" e4` (nối thêm vào CSV hiện có).

**Phạm vi và giới hạn (đọc trước khi trích số).**
- Mọi phép đo là **vị từ điểm-trong-đa-giác cho MỘT đa giác (có lỗ) × N điểm**, một luồng, trên cùng máy với Pha 2–4: AMD Ryzen 5 PRO 7530U (Zen 3, laptop cắm sạc, gói nguồn Balanced, TSC 1.998 GHz, **xung nhịp lõi ước lượng ≈ 3.95 GHz** — §9.11; số tuyệt đối của §8, đo ở lõi ~2 GHz, thấp hơn mục này ≈ 2.2× nên không so trực tiếp), WSL2, g++-13 `-O3`, **AVX2 (không có AVX-512)**. Chưa đo join nhiều đa giác × nhiều điểm; chưa đo đa luồng. AVX-512 được đo riêng ở Pha 5b trên Xeon (§10; không gộp vào CSV của mục này vì khác máy).
- Số điểm tối đa **100M** (bài báo nêu 300M): thông lượng gần như phẳng từ 1M đến 100M (§9.6, E2) nên không kỳ vọng thay đổi kết luận.
- **`slab` không phải Simba.** Simba là hệ phân tán trên Spark; dự án không chạy được nó. `slab` là đại diện đơn nút cho họ «chỉ mục không gian phẳng trên cạnh, không dùng DGGS», dùng *cùng* kernel Stage 2 chính xác của Tri-State ⇒ chỉ khác Tri-State ở cách chọn tập cạnh phải kiểm tra. Không trích con số của `slab` như số của Simba.
- R-tree là bản **tự viết** (STR bulk-load), không phải Boost.Geometry / libspatialindex; hằng số có thể khác vài chục phần trăm, thứ hạng theo số đỉnh thì không đổi.
- Độ dao động giữa các lượt đo cỡ ±10% (như §8); khác biệt nhỏ hơn mức đó không có ý nghĩa.

### 9.1 Thiết kế thí nghiệm

| Mã | RQ | Đo gì | Đa giác | Khối lượng điểm | Số điểm | res H3 |
|---|---|---|---|---|---|---|
| E1 | 1a | thông lượng theo **số đỉnh** | F1K, F10K, F100K | đều | 10M | 10, 12 |
| E2 | 1b | thông lượng theo **số điểm** | F10K | đều | 1M, 10M, 100M | 10 |
| E3 | 1c | thông lượng theo **phân phối điểm** | F1K, F10K, F100K | cụm Gaussian; bám biên | 10M | 10, 12 |
| E4 | 2 | **FPR/FNR** theo độ phân giải; GEOS làm oracle độc lập | F1K, F10K, F100K (res 7–12); VNM (7–10); NOR (7–9) | đều; cụm; bám biên | 1M | 7–12 |
| E5 | 3 | **bộ nhớ** theo số đỉnh | F1K, F3K, F10K, F30K, F100K, F300K | đều (chỉ để kiểm đúng) | 1M | 10, 12 |
| E6 | 4 | **ablation**, 11 biến thể | F10K; F100K; VNM; USA | đều; bám biên; cụm | 10M; 2M; 2M | 10; 12; 9; 6 (theo đa giác) |
| E7 | 1 | **dữ liệu thật** Natural Earth | VNM, NOR, IDN, CHL, USA, RUS, CAN | đều; bám biên | 10M; 1M | 9, 9, 8, 8, 6, 6, 8 (theo đa giác, như Pha 4) |
| E8 | – | **thời gian dựng** chỉ mục (một luồng) | F1K, F10K, F100K, F300K | – | – | 8, 10, 11, 12 |

### 9.2 Các phương pháp so sánh

| `method` | Mô tả | Exact? |
|---|---|---|
| `tristate` | Cấu hình đầy đủ của Pha 4: bố cục Fast, Stage 1 `Auto`, Stage 2 AVX2, encoder vector hóa (`encoder = vec`), pipeline lô nhiều tầng. Biến thể `encoder = libh3` dùng `latLngToCell` | có |
| `juhasz` | Baseline của bài báo gốc: polyfill đa giác thành tập ô (ô thuộc tập khi **tâm ô** nằm trong đa giác, như `polygonToCells`) rồi equi-join `pt.cell == poly.cell`; không có kiểm tra hình học. Tập ô lấy từ cùng bước liệt kê của Tri-State nên khác biệt duy nhất là xử lý ô biên. `encoder = vec` hoặc `libh3` | **không** (sai ở ô biên) |
| `geos` | GEOS 3.13.1, hình học *prepared* (`GEOSPreparedIntersectsXY_r`, API C, không cấp phát Point); `intersects` trên vùng đóng = «trong hoặc trên biên», đúng ngữ nghĩa §1. Vòng chẵn-lẻ của engine → vùng bằng `GEOSBuildArea_r`. Cấu hình thực dụng nhất (PostGIS / Shapely) và là **oracle độc lập** với ground truth tự viết | có |
| `rtree` | R-tree trên cạnh, STR bulk-load (fanout 16); truy vấn vùng {px}×[py, +∞) rồi đếm giao tia bằng vị từ chính xác (`s2::edge_filtered`: bộ lọc tĩnh Shewchuk + `orient2d`) | có |
| `slab` | Cạnh chia vào ~√L khúc theo x (16…4096), SoA; truy vấn quét các cạnh của đúng một khúc bằng kernel Stage 2 (scalar hoặc AVX2). `simd = scalar` / `avx2` | có |
| `exact_scalar` | Chính ground truth (`AcceleratedPip`: x-bucket + `orient2d` chính xác cho mọi cạnh x-active), một luồng; đo tối đa 2M điểm | có |
| `tristate_scalar` | Tri-State với **encoder scalar + FMA phần cứng và Stage 2 vô hướng** (toàn bộ SIMD tắt; cùng bố cục Fast, Stage 1 `Auto`, pipeline). Đường cơ sở scalar công bằng cho «SIMD ×» và cho so sánh scalar-với-scalar với `slab`; có trong E1, E3, E6 (`simd = scalar`, `encoder = vec_scalar`) | có |
| `tristate_*` | Biến thể ablation (E6) và các bố cục Compact (E5): `_s1_on`, `_s1_off`, `_simd_scalar`, `_enc_scalarfma`, `_enc_libh3`, `_simple_batch`, `_compact_succinct`, `_compact_csr`, `_phase3_like`, `_all_off` | có |

«Exact» được **kiểm trong chính lần chạy**: cột `fp`, `fn` so với ground truth chính xác, và `vs_geos_mismatch` = số điểm khác đầu ra GEOS (xem §9.5).

### 9.3 Đa giác và khối lượng điểm

- **Đa giác tổng hợp «bờ biển fractal»** `F<V>` (`make_fractal_polygon`): cỡ thành phố (bán kính 0.05° ≈ 5.5 km, tâm (105.85, 21.03)), vòng ngoài có *đúng* V đỉnh cộng 2 lỗ fractal nhỏ (mỗi lỗ max(16, V/50) đỉnh). Dựng dưới dạng đa giác hình sao quanh tâm với bán kính R(θ) là chuỗi fractal (dịch chuyển điểm giữa một chiều, Hurst 0.75, biên độ thô 0.12) ⇒ **luôn là đa giác đơn** và chu vi gần như không đổi khi V tăng (cạnh ngắn dần), đúng như bờ biển được số hóa mịn hơn. Cột `n_vertices` của CSV = *tổng* đỉnh các vòng (F1K = 1040, F10K = 10400, F100K = 104000). Lý do không dùng đa giác sao ngẫu nhiên của Pha 4: chu vi ∝ V (cạnh dài xuyên tâm; 100K đỉnh ⇒ chu vi ~1.1 triệu km) nên mỗi ô biên chứa hàng trăm cạnh và bộ dựng tốn 24–574 s (§8.8) — không phải hình dạng mà một bộ dữ liệu địa lý có thật sẽ có.
- **Đa giác thật**: Natural Earth 1:10m, 7 quốc gia (`~/pip_data/<mã>.txt`, nạp bằng `load_polygon_txt` như Pha 1–4).
- **Khối lượng điểm** (hạt giống cố định ⇒ tái lập được):
  - `uniform`: đều trong hộp bao của đa giác.
  - `cluster`: 16 cụm Gaussian có tâm là *đỉnh ngẫu nhiên* của đa giác (σ = 2% cạnh lớn của hộp bao ⇒ cụm vắt ngang biên), cộng 10% điểm nền đều.
  - `boundary` «bám biên 10⁻³…10⁻⁹°»: chọn ngẫu nhiên một cạnh; 10% đặt đúng một đầu mút, 10% đặt trên đoạn (nội suy), 80% lệch pháp tuyến ±10^−k độ với k ∈ [3, 9]. Là trường hợp xấu nhất cho Tri-State (mọi điểm vào Stage 2) và chủ ý khó cho Juhász.

### 9.4 Phương pháp đo

- **Thông lượng** (`throughput_mpts`) = số điểm / thời gian của lượt *nhanh nhất*; làm nóng bằng ≤ 200K điểm; số lượt thích nghi theo thời gian ước tính (< 1 s: 5 lượt; < 5 s: 3; < 30 s: 2; còn lại 1). Một luồng. Mọi baseline đo **trong cùng thí nghiệm, cùng tiến trình** với Tri-State và trên cùng mảng điểm SoA (so sánh *giữa* hai thí nghiệm chạy ở hai thời điểm chỉ đáng tin tới ±10%).
- **`cycles_per_point`** = số tick TSC (`rdtsc`, 1.998 GHz, cố định) / số điểm của lượt nhanh nhất. **Không phải chu kỳ lõi thực** (xung lõi đổi theo DVFS); chỉ dùng để so sánh tương đối trong cùng phiên.
- **`ram_bytes`** = byte của cấu trúc truy vấn: Tri-State = bảng khối + tập fallback + kho biên (`TriStateMemory::total()`); Juhász = bảng băm ô; R-tree / slab / `exact_scalar` = `bytes()`; **GEOS** = phần heap tăng thêm khi dựng hình học + prepare + bộ định vị (`mallinfo2`; GEOS không có API đo kích thước), cột `rss_delta_bytes` giữ thêm mức tăng RSS. Không tính mảng điểm và đa giác gốc.
- **`fpr` = FP / (TN + FP)**, **`fnr` = FN / (TP + FN)** so với ground truth chính xác; `tp/tn/fp/fn` ghi nguyên số đếm.
- **`stage1_resolved_ratio`** (chỉ hàng Tri-State) = Stage 1 / (Stage 1 + Stage 2) trong các điểm *đi vào ô biên* trên ≤ 2M điểm đầu. Với `Stage1Mode::Auto` (mặc định) Stage 1 chỉ chạy ở ô đủ nhiều cạnh; con số so được với «88–92%» của bài báo là của hàng `tristate_s1_on` (E6). **`fallback_ratio`** = trong các cạnh x-active mà Stage 2 phải đánh giá, tỉ lệ cạnh mà bộ lọc tĩnh không chắc dấu ⇒ gọi `orient2d` chính xác (từ §12.1 đi qua `orient2d_adaptive`, rẻ hơn ×16 ở ca suy biến). **`enc_fallback_ratio`** = tỉ lệ điểm encoder vector hóa phải rơi về libh3 (vùng bảo vệ, §6.3).
- **`build_seconds`** = thời gian dựng chỉ mục Tri-State một luồng (E8 đo riêng theo res).
- **`canary_ghz`** = xung nhịp **lõi** ước lượng ngay trước và sau mỗi phép đo (trung bình), từ một chuỗi phụ thuộc `imul + add` dài 4 chu kỳ/vòng (~10 ms; lấy lượt nhanh nhất của 3). Cần vì TSC không đổi khi CPU đổi xung (DVFS / boost) nên `cycles_per_point` không cho biết lõi chạy nhanh hay chậm. Hàng nào có canary đầu và cuối lệch > 15% được gắn `note = xung_nhip_doi_trong_phep_do`.

### 9.5 Chế độ ground truth và schema `results.csv`

Ground truth là `AcceleratedPip` (x-bucket + `orient2d` chính xác; đã kiểm với số nguyên 128-bit và với GEOS ở §1), chạy **12 luồng, ngoài vùng đo thời gian**. Cột `ground_truth_mode` ghi rõ nó phủ bao nhiêu điểm:

| `ground_truth_mode` | Khi nào | Nghĩa |
|---|---|---|
| `exact_all` | số điểm của khối lượng ≤ 10M | **mọi** điểm được so với ground truth chính xác |
| `exact_sample1M` | khối lượng > 10M (E2 với 100M) | **1M điểm đầu** (điểm i.i.d. nên là mẫu ngẫu nhiên độc lập); FP/FN/FPR/FNR tính trên mẫu này |

Theo quy ước của kế hoạch (mục 4), với 100M điểm chỉ so trên mẫu 1M điểm ngẫu nhiên; phần «toàn bộ điểm bám biên» được kiểm riêng và **đầy đủ** (`exact_all`) ở khối lượng `boundary` của E3 (10M điểm), E4 (1M), E6 (2M) và E7 (1M).

Số điểm thực sự được so của một hàng là `tp + tn + fp + fn` (≤ `n_points`); phương pháp bị giới hạn 2M điểm vì quá chậm (`libh3`, `exact_scalar`) vẫn được so trên đúng 2M điểm đó. `vs_geos_mismatch` = số điểm (trong phần đã so) mà đầu ra khác GEOS; **bắt buộc bằng 0 với mọi phương pháp exact**, còn với `juhasz` thì khác 0 là hệ quả bình thường.

`results.csv` có **14 cột bắt buộc của kế hoạch đứng đầu, đúng thứ tự** (`method, encoder, simd, res, n_vertices, n_points, throughput_mpts, cycles_per_point, fpr, fnr, ram_bytes, stage1_resolved_ratio, fallback_ratio, ground_truth_mode`), sau đó là **14 cột mở rộng** (thêm vào cuối nên tương thích ngược): `experiment`, `workload`, `polygon`, `layout`, `build_seconds`, `tp`, `tn`, `fp`, `fn`, `enc_fallback_ratio`, `vs_geos_mismatch`, `rss_delta_bytes`, `canary_ghz`, `note`. Phải mở rộng vì schema của kế hoạch không có cột khối lượng điểm: hàng `(tristate, res 10, 10400 đỉnh, 10M điểm)` của khối lượng *đều* và *bám biên* sẽ không phân biệt được. Người đọc theo đúng schema của kế hoạch chỉ cần lấy 14 cột đầu. Ô trống = không áp dụng (vd. `stage1_resolved_ratio` của baseline không phải Tri-State, hoặc `vs_geos_mismatch` của chính hàng GEOS).

### 9.6 RQ1 — thông lượng (E1, E2, E3, E7)

Mọi số trong mục này: một luồng, AVX2, lõi ≈ 3.95 GHz (§9.11), ground truth `exact_all` (riêng dòng 100M của E2 là `exact_sample1M`), **0 điểm sai và 0 điểm khác GEOS ở mọi phương pháp exact**. Bảng đầy đủ (kể cả cụm Gaussian, res 12, vô hướng-so-với-vô hướng, từng khối lượng): `docs/results/figures/summary.md`; hình 1, 1b, 3, 4, 7.

**E1 — điểm đều, 10M điểm, res 10** (Mpts/s; «÷» = Tri-State / baseline):

| đa giác (đỉnh) | Tri-State | Juhász | GEOS | R-tree | slab AVX2 | ÷ Juhász | ÷ GEOS | ÷ R-tree | ÷ slab |
|---|---|---|---|---|---|---|---|---|---|
| F1K (1 040) | 27.3 | 26.0 | 7.86 | 7.33 | 22.5 | 1.1× | 3.5× | 3.7× | 1.2× |
| F10K (10 400) | 26.8 | 26.7 | 5.14 | 2.75 | 12.5 | 1.0× | 5.2× | 9.8× | 2.1× |
| F100K (104 000) | 25.1 | 26.1 | 3.33 | 0.97 | 5.47 | 1.0× | 7.5× | 25.8× | 4.6× |

Ở res 12 gần như giống hệt: Tri-State 24.0 / 26.2 / 25.5; ÷GEOS 3.1 / 5.1 / 7.7; ÷R-tree 3.3 / 9.6 / 26.3; ÷slab 1.1 / 2.1 / 4.7 (ô Juhász F100K res 12 = 20.0 là điểm thấp bất thường: ở lần chạy 2 GHz nó bằng Tri-State, 11.3 so với 11.6 — coi là nhiễu đo).

- **Thông lượng Tri-State phẳng theo số đỉnh** (24–27 Mpts/s ≈ 72–80 tick TSC ≈ 140–160 chu kỳ lõi mỗi điểm): với điểm đều chi phí bị chặn bởi encoder + một lần tra bảng khối, không phải bởi hình học. Cả bốn baseline chậm đi khi đa giác mịn hơn 100×: GEOS 7.9 → 3.3 (÷2.4), slab 22.5 → 5.5 (÷4.1), R-tree 7.3 → 0.97 (÷7.6) ⇒ lợi thế của Tri-State tăng từ 1.1–3.7× lên 4.6–25.8×.
- **Với Juhász thì không hơn**: ÷ Juhász = 1.0–1.3× (hai phương pháp dùng chung encoder và cùng một lần tra ô; chi phí hình học của Tri-State chỉ phát sinh ở ô biên, chiếm ít điểm). Điểm khác biệt là Juhász sai (§9.7).
- **Tách đóng góp encoder khỏi thuật toán** (kế hoạch §3.6; E1, điểm đều, res 10):

| đa giác | Tri-State (encoder vector) | Tri-State (libh3) | Juhász (libh3) | GEOS | R-tree | slab AVX2 | ground truth 1 luồng |
|---|---|---|---|---|---|---|---|
| F1K | 27.3 | 1.27 | 1.28 | 7.86 | 7.33 | 22.5 | 11.1 |
| F10K | 26.8 | 1.28 | 1.30 | 5.14 | 2.75 | 12.5 | 7.60 |
| F100K | 25.1 | 1.29 | 1.27 | 3.33 | 0.97 | 5.47 | 4.89 |

  Với encoder libh3 cả Tri-State lẫn Juhász bị chặn ở **1.27–1.30 Mpts/s** (≈ 1 570 tick TSC ≈ 3 100 chu kỳ lõi mỗi điểm): **chậm hơn GEOS 6.2× / 4.0× / 2.6×** (1K / 10K / 100K đỉnh) và chậm hơn R-tree 5.8× / 2.1× ở 1K / 10K đỉnh (chỉ nhanh hơn R-tree 1.3× ở 100K). Nghĩa là phần lớn lợi thế trước GEOS / R-tree / slab đến từ **encoder vector hóa (×21 so với libh3)**, không phải riêng cấu trúc Tri-State. Ground truth một luồng của chính dự án (x-bucket + `orient2d` chính xác, không DGGS, không SIMD; đo trên 2M điểm) đã nhanh hơn GEOS 1.4–1.5× và R-tree 1.5–5.0× ở cả ba cỡ đa giác.
- **Đóng góp riêng của cấu trúc** thể hiện ở so sánh scalar-với-scalar (cùng kernel Stage 2; E1, res 10; «Tri-State scalar» = encoder scalar+FMA và Stage 2 vô hướng):

| đa giác | Tri-State AVX2 | Tri-State scalar | SIMD × | slab AVX2 | slab scalar | SIMD × | Tri-State scalar ÷ slab scalar |
|---|---|---|---|---|---|---|---|
| F1K | 27.3 | 9.91 | 2.8× | 22.5 | 14.7 | 1.5× | **0.7×** |
| F10K | 26.8 | 9.80 | 2.7× | 12.5 | 6.98 | 1.8× | 1.4× |
| F100K | 25.1 | 9.17 | 2.7× | 5.47 | 2.80 | 2.0× | 3.3× |

  Ở 1K đỉnh một slab vô hướng đơn giản **nhanh hơn** Tri-State vô hướng (14.7 so với 9.9); lợi thế cấu trúc chỉ xuất hiện từ ~10K đỉnh và tăng theo số đỉnh. SIMD cho Tri-State ×2.7–2.8 (chủ yếu ở encoder) và cho slab ×1.5–2.0.

**E2 — theo số điểm** (F10K, res 10, điểm đều; Mpts/s):

| điểm | ground truth | Tri-State | Juhász | GEOS | R-tree | slab AVX2 |
|---|---|---|---|---|---|---|
| 1M | `exact_all` | 27.1 | 26.3 | 5.31 | 2.85 | 12.6 |
| 10M | `exact_all` | 26.4 | 27.2 | 5.27 | 2.81 | 12.7 |
| 100M | `exact_sample1M` | 26.6 | 26.6 | 5.21 | 2.78 | 12.5 |

Mọi phương pháp **phẳng theo số điểm** (chênh ≤ 3% giữa 1M và 100M): không có hiệu ứng bộ nhớ đệm hay phình bộ nhớ đáng kể; kết luận không đổi khi đi tới 300M điểm của bài báo.

**E3 — phân phối điểm** (10M điểm). Cụm Gaussian vắt ngang biên gần như giống điểm đều: Tri-State 18.9–24.8 Mpts/s, ÷ baseline exact tốt nhất = 1.1–1.2× (F1K), 2.0–2.2× (F10K), 3.6–4.5× (F100K); ÷ Juhász = 0.8–1.1×. **Điểm bám biên 10⁻³…10⁻⁹°** (mọi điểm vào ô biên và Stage 2 — trường hợp xấu nhất):

| đa giác | cạnh/ô biên K̄ (res 10 / 12) | Tri-State res 10 | Tri-State res 12 | Juhász res 10 / 12 | GEOS | R-tree | slab AVX2 | Tri-State ÷ best exact (res 10 / 12) |
|---|---|---|---|---|---|---|---|---|
| F1K | 4.3 / 1.6 | 13.8 | 16.8 | 24.6 / 21.4 | 5.88 | 5.54 | 16.6 | 0.8× / 1.0× |
| F10K | 30.0 / 5.1 | 9.27 | 12.4 | 25.0 / 22.5 | 3.24 | 2.32 | 8.86 | 1.0× / 1.4× |
| F100K | 267.9 / 33.5 | 4.04 | 8.39 | 24.9 / 21.9 | 2.02 | 0.79 | 3.68 | 1.1× / 2.3× |

Thông lượng Tri-State giảm theo K̄ (số cạnh Stage 2 phải quét) nên **lưới mịn hơn (res 12) cứu được 1.2–2.1×**; ở res 10 Tri-State và slab quét cùng một tập cạnh nên **không hơn slab AVX2** (0.8–1.1×); chỉ hơn GEOS 2.0–2.9× và R-tree 2.5–5.1×. Juhász nhanh hơn Tri-State 1.3–6.2× trên khối lượng này **vì bỏ qua hình học** và sai 37–62% số điểm (§9.7). Ví dụ phản biện cho tuyên bố «giữ toàn bộ ưu thế tốc độ của hash-join»: đúng với điểm đều / cụm (0.8–1.3× Juhász), không đúng với điểm bám biên (0.16–0.79×).

**E7 — dữ liệu thật** (Natural Earth, 7 quốc gia; Mpts/s; «÷ best» = Tri-State / baseline exact tốt nhất trong GEOS, R-tree, slab AVX2):

| quốc gia (đỉnh, res) | điểm đều: Tri-State | Juhász | ÷ best | điểm bám biên (1M): Tri-State | Juhász | ÷ best |
|---|---|---|---|---|---|---|
| VNM (4 141, 9) | 25.1 | 8.41 | 2.3× | 15.2 | 11.6 | 2.1× |
| NOR (15 697, 9) | 23.9 | 8.73 | 2.4× | 11.7 | 8.69 | 3.5× |
| CHL (17 034, 8) | 26.8 | 16.6 | 3.0× | 14.3 | 18.8 | 6.8× |
| IDN (19 301, 8) | 24.4 | 10.3 | 3.3× | 13.4 | 12.6 | 2.5× |
| USA (35 637, 6) | 26.4 | 22.4 | 2.4× | 10.1 | 22.1 | 4.6× |
| RUS (36 542, 6) | 25.2 | 19.8 | 3.0× | 10.9 | 21.4 | 3.4× |
| CAN (67 781, 8) | 15.1 | 14.2 | 5.5× | 8.80 | 13.3 | 4.0× |

Trên đa giác thật Tri-State hơn baseline exact tốt nhất **2.3–5.5×** (điểm đều) và 2.1–6.8× (bám biên), và hơn cả Juhász 1.06–3.0× ở điểm đều (nhiều khả năng do bảng băm ô của Juhász lớn 25–403 MB ở CHL / IDN / VNM / CAN (6–13 MB ở USA / RUS) nên trượt cache nhiều hơn khối chữ số gọn của Tri-State — chưa kiểm chứng bằng bộ đếm phần cứng). Ở điểm bám biên Juhász vẫn nhanh hơn ở 4/7 nước (USA, RUS, CHL, CAN), kèm sai 45–51%. CAN (67K đỉnh, chỉ mục 47 MB) là ngoại lệ chậm của Tri-State (15.1 so với ~25): nghi do chỉ mục vượt bộ nhớ đệm L3, cũng chưa kiểm chứng.

### 9.7 RQ2 — độ chính xác theo độ phân giải (E4)

165 hàng (75 cấu hình {đa giác × khối lượng × res} cho mỗi trong Tri-State và Juhász, cộng 15 hàng GEOS; 1M điểm mỗi khối lượng; ground truth `exact_all`): **Tri-State 0 FP, 0 FN và 0 điểm khác GEOS ở cả 75 cấu hình**; GEOS cũng 0 sai (hai oracle độc lập đồng ý từng điểm). FPR / FNR của Juhász (%, F10K; hình 2 vẽ đủ 5 đa giác):

| res | điểm đều FPR / FNR | cụm Gaussian FPR / FNR | điểm bám biên FPR / FNR |
|---|---|---|---|
| 7 | 24.0 / 12.0 | 18.6 / 66.1 | 46.0 / 53.5 |
| 8 | 12.7 / 4.02 | 20.8 / 27.1 | 52.5 / 44.0 |
| 9 | 4.99 / 2.34 | 18.5 / 10.9 | 44.9 / 48.9 |
| 10 | 2.17 / 0.94 | 5.96 / 6.35 | 43.0 / 45.5 |
| 11 | 0.98 / 0.40 | 2.89 / 2.42 | 42.7 / 42.0 |
| 12 | 0.40 / 0.18 | 1.07 / 1.14 | 36.7 / 41.6 |

- Với điểm đều, sai số của Juhász giảm ÷2–2.5 mỗi cấp res (≈ √7, tỉ lệ với cỡ ô, tức với tỉ lệ ô biên) nhưng chỉ **tiệm cận 0, không bao giờ bằng 0**; với đa giác thật lớn, nhỏ hơn nhiều (VNM res 10: 0.015% / 0.049%; NOR res 9: 0.004% / 0.25%) vì tỉ lệ ô biên nhỏ.
- Với **điểm bám biên sai số không giảm theo res** (36.5–52.5% FPR, 38.2–62.0% FNR ở cả F1K / F10K / F100K và mọi res 7–12; 42–50% ở VNM, NOR): Juhász đoán gần như ngẫu nhiên khi điểm cách cạnh ≤ 10⁻³°. Đây là kết quả tự đo của dự án (bài của Juhász chỉ báo số điểm «extra / missed», không báo FPR / FNR).
- Hệ quả thực hành: FPR / FNR phụ thuộc mạnh vào **phân phối điểm**, không chỉ vào res; con số «0.4%» ở điểm đều res 12 che khuất 37–42% ở điểm gần biên.

### 9.8 RQ3 — bộ nhớ theo số đỉnh (E5)

`ram_bytes` (MB; §9.4). Tri-State Fast = bố cục tốc độ (mặc định); Compact = bố cục tinh gọn:

| res | đa giác | Tri-State Fast | Compact Rank/Select | Compact CSR | Juhász (bảng băm) | R-tree | slab | GEOS |
|---|---|---|---|---|---|---|---|---|
| 10 | F1K | 0.142 | 0.109 | 0.112 | 0.098 | 0.068 | 0.037 | 0.027 |
| 10 | F10K | 0.578 | 0.540 | 0.542 | 0.098 | 0.552 | 0.346 | 0.252 |
| 10 | F100K | 4.75 | 4.72 | 4.71 | 0.098 | 4.47 | 3.38 | 2.50 |
| 10 | F300K | 14.0 | 14.0 | 14.0 | 0.098 | 17.6 | 10.1 | 7.49 |
| 12 | F1K | 0.794 | 0.702 | 0.731 | 6.29 | 0.068 | 0.037 | 0.027 |
| 12 | F10K | 1.42 | 1.15 | 1.18 | 6.29 | 0.552 | 0.346 | 0.252 |
| 12 | F100K | 5.82 | 5.47 | 5.48 | 6.29 | 4.47 | 3.38 | 2.50 |
| 12 | F300K | 15.3 | 14.9 | 14.9 | 6.29 | 17.6 | 10.1 | 7.49 |

- **Bộ nhớ Tri-State ∝ số đỉnh** (mọi cấu trúc cạnh đều thế): ~45 byte/đỉnh ở 300K đỉnh. So với **R-tree** (cùng bậc): R-tree / Tri-State Fast = 0.09–1.26× — R-tree *nhỏ hơn* Tri-State với đa giác ≤ 100K đỉnh (1.05–12×), chỉ lớn hơn 15–26% ở 300K. slab và GEOS còn nhỏ hơn (3–72% của Tri-State). Tức kỳ vọng tiết kiệm RAM so với R-tree của câu hỏi RQ3 **không tái hiện**.
- So với **bảng băm DGGS** (kích thước ∝ số ô trong đa giác, không phụ thuộc số đỉnh): ở res 12 Tri-State nhỏ hơn 7.9× (1K đỉnh), 6.2×, 4.4×, 2.5×, 1.1× (100K đỉnh) rồi lớn hơn 2.4× ở 300K; ở **res 10 Tri-State lớn hơn bảng băm ở mọi cỡ** (bảng băm chỉ 0.098 MB vì đa giác chỉ có ~5 000 ô). Lợi thế chỉ có khi *đa giác thô so với cỡ ô và độ phân giải mịn*.
- **Mã hóa tinh gọn (Rank/Select) tiết kiệm ≤ 4% so với CSR** (−3.3% ở F1K res 10 … +0.4% ở 300K) và Compact tiết kiệm 0–23% so với Fast (lớn nhất ở đa giác nhỏ, nơi bản ghi 128 byte của Fast chiếm tỉ lệ cao; ~0% từ 100K đỉnh). Bộ nhớ bị chi phối bởi **tọa độ cạnh** (và bảng khối ở res mịn), không phải cấu trúc chỉ mục ô — khớp §7.5 / §8.11.

### 9.9 RQ4 — ablation (E6)

Thông lượng của từng biến thể, % so với hệ thống đầy đủ ở cùng khối lượng (đầy đủ = 100%; mọi biến thể 0 điểm sai; hình 6; bảng đầy đủ kèm cụm Gaussian trong `summary.md`). Mỗi ô: điểm đều / điểm bám biên.

| biến thể (tắt / đổi đúng một thành phần) | F10K res 10 | F100K res 12 | USA res 6 | VNM res 9 |
|---|---|---|---|---|
| *đầy đủ (Mpts/s)* | *26.5 / 9.19* | *24.9 / 7.84* | *26.3 / 9.92* | *24.9 / 14.9* |
| Stage 1 luôn bật | 100% / 100% | 100% / 107% | 100% / 101% | 101% / 89% |
| Tắt Stage 1 | 97% / 103% | 97% / 98% | 100% / 109% | 102% / 101% |
| Stage 2 vô hướng | 99% / 75% | 100% / 80% | 100% / 78% | 102% / 98% |
| Encoder vô hướng + FMA | 37% / 64% | 36% / 67% | 41% / 67% | 39% / 52% |
| **Toàn bộ vô hướng** (encoder + Stage 2) | **37% / 53%** | **36% / 54%** | **41% / 56%** | **39% / 52%** |
| Encoder libh3 | 4.8% / 13% | 4.3% / 13% | 5.5% / 14% | 4.8% / 8% |
| Không pipeline nhiều tầng | 89% / 102% | 93% / 93% | 98% / 87% | 98% / 69% |
| Kho Compact + Rank/Select | 100% / 87% | 100% / 75% | 101% / 72% | 103% / 62% |
| Kho Compact + CSR | 101% / 102% | 100% / 105% | 101% / 97% | 103% / 75% |
| Cấu hình Pha 3 (Compact, vô hướng, lô đơn giản) | 89% / 64% | 93% / 58% | 98% / 57% | 97% / 51% |
| Tắt hết (Pha 3 + encoder libh3) | 4.8% / 12% | 4.4% / 11% | 5.4% / 13% | 4.8% / 7% |

- **Encoder vector hóa là thành phần quyết định**: bỏ nó (libh3) còn 4–6% thông lượng điểm đều (chậm hơn ×18–23) và 8–14% điểm bám biên; riêng việc vector hóa so với scalar+FMA công bằng là ×2.4–2.8 (điểm đều). Đây là phần «Cody-Waite / Chebyshev» của bài báo — đóng góp lớn nhất.
- **Stage 2 SIMD** (AVX2): 0–2% ở điểm đều và cụm (hầu như không điểm nào vào Stage 2) nhưng **+25–33% ở điểm bám biên** (tắt SIMD còn 75–80% ở F10K / F100K / USA; chỉ 98% ở VNM). AVX-512 (8 cạnh / vector) **chưa đo** — Pha 5b.
- **Stage 1 (mặt nạ 8×8): trong phạm vi nhiễu** (bật / tắt / tự động chênh −3…+9%, một ô VNM bám biên: bật Stage 1 −11%). Tỉ lệ Stage 1 phân định (`stage1_resolved_ratio`) với chế độ bật cưỡng bức: 83–87% điểm đều vào ô biên (tái hiện «88–92%» của bài báo, như §8.7) nhưng chỉ 0.3–12% điểm bám biên. Hệ thống tự tắt mặt nạ ở ô ≤ 2 cạnh (`Auto`), nên với đa giác thực (VNM) chỉ còn 1.3% phân định mà thông lượng không đổi.
- **Pipeline nhiều tầng**: +2–12% ở điểm đều, tới +45% ở điểm bám biên (VNM: 69%).
- **Rank/Select so với CSR**: cùng bộ nhớ (§9.8) nhưng truy vấn chậm hơn 15–29% ở điểm bám biên (87 / 75 / 72 / 62% so với CSR 102 / 105 / 97 / 75%); Fast vượt Compact + Rank/Select 1.15–1.6× ở điểm bám biên. «Mã hóa tinh gọn» không mang lại lợi ích nào về tốc độ và chỉ ≤ 4% về bộ nhớ ở cấu hình này.
- **«Cấu hình Pha 3» của E6** giữ encoder vector hóa (chỉ đổi sang bố cục Compact, Stage 2 vô hướng, lô đơn giản) nên hệ thống đầy đủ hơn nó 1.0–1.1× (điểm đều) và 1.6–2.0× (điểm bám biên); không so trực tiếp với 2.3–3.6× của §8.6, vì cấu hình Pha 3 ở đó còn dùng cả encoder cũ. «Tắt hết» thêm libh3 vào, cho ×20 ở điểm đều.
- `fallback_ratio` (cạnh x-active mà bộ lọc tĩnh không chắc dấu ⇒ gọi `orient2d` chính xác): 0 ở điểm đều và cụm; 7–19% ở điểm bám biên (VNM 17–19%). Đo sau (§12.1): con số này đến **toàn bộ** từ điểm suy biến — p trùng đỉnh (đúng 2 cạnh/điểm) và p trên cạnh ngang/đứng — chứ không phải điểm lệch 1e-3…1e-9 độ (0 cạnh không chắc). `enc_fallback_ratio` = 0 ở mọi hàng (guard band của encoder không rơi về libh3 lần nào trong ≤ 2M điểm mỗi khối lượng).

### 9.10 Thời gian dựng chỉ mục (E8)

Bộ dựng một luồng, trạng thái 4 GHz: **0.19–0.67 s** cho 1K–100K đỉnh ở mọi res 8–12 và **1.1–1.5 s** cho 300K đỉnh (F100K res 12: 0.67 s, 231 007 ô Cin + 4 645 ô biên + 33.5 cạnh/ô; F300K res 12: 1.48 s, 94.5 cạnh/ô). Thời gian ∝ chu vi / cỡ ô: **không phải nút thắt** với đa giác có chu vi thực tế; 574 s của §8.8 là do đa giác sao có chu vi ~1.1 triệu km. (Số trước đó 0.47–3.47 s đo ở lõi 2 GHz, `archive/`.)

### 9.11 Xung nhịp CPU, độ lặp lại và các sự cố khi đo

- **Xung nhịp lõi đổi giữa phiên.** Lần chạy đầy đủ đầu tiên (lưu ở `docs/results/archive/results_2GHz_run.csv`, 586 hàng) có lõi ở ~2.0 GHz (không boost; nghi do chế độ tiết kiệm pin khi pin yếu). Trong lần chạy lại một phần E1 / E3 / E6 / E7, lõi **nhảy lên ~4 GHz giữa chừng (đúng lúc E6 / USA)** — phát hiện nhờ phép đo thuần tính toán libh3 giữ nguyên 0.51 Mpts/s ở E1 nhưng tăng 0.53 → 1.2 ở E7 — làm `results.csv` lẫn hai trạng thái chênh ×2.2–2.3 mà **không có dấu vết nào trong CSV** (TSC cố định nên `cycles_per_point` không thấy được). Vì thế harness nay ghi **`canary_ghz`** (xung lõi ước lượng) trên mọi hàng, `summary.md` đếm số hàng lệch > 10%, và mọi hình có chú thích xung nhịp. `results.csv` hiện hành là **một lần chạy `all` duy nhất** (640 hàng, 32 phút): canary trung vị 3.95 GHz, khoảng 3.35–4.06, trung vị theo từng thí nghiệm 3.95–3.96 và theo từng phương pháp 3.94–3.98 (không phương pháp nào bị đo ở xung thấp hơn do đứng ngay sau khối ground truth đa luồng). Đúng 3/640 hàng lệch > 10% so với trung vị, cũng chính là 3 hàng bị gắn cờ `xung_nhip_doi_trong_phep_do`: Tri-State của E4 (F100K, điểm bám biên, res 10) và hai hàng slab của E5 (F300K); không hàng nào thuộc E1 / E3 / E6 / E7 hay được dùng trong bảng ở trên.
- **Kết luận tương đối không phụ thuộc xung nhịp, số tuyệt đối thì có.** So E1 giữa hai trạng thái (cùng khóa): thông lượng mọi phương pháp đổi ×2.19–2.30 (trung vị), còn tỉ số Tri-State / baseline lệch ≤ 11%:

| đa giác | ÷GEOS (2 GHz / 4 GHz) | ÷R-tree | ÷slab AVX2 |
|---|---|---|---|
| F1K | 3.53 / 3.48 | 3.86 / 3.73 | 1.23 / 1.21 |
| F10K | 5.29 / 5.22 | 10.04 / 9.77 | 2.08 / 2.15 |
| F100K | 8.43 / 7.52 | 27.03 / 25.82 | 4.20 / 4.59 |

  Các con số «~12 Mpts/s» ở các báo cáo trung gian của Pha 5 thuộc trạng thái 2 GHz; số hiện hành là ~26 Mpts/s.
- **Sự cố dữ liệu thử (đã sửa, có test).** Ở lần chạy đầu, cả 11 biến thể Tri-State cùng «sai» đúng 1 điểm trong 2M điểm cụm quanh USA. Điểm đó là (lon = −180.37°, lat = 51.95°): **ngoài miền hợp lệ**; H3 gập kinh độ theo chu kỳ (≡ 179.63°, nằm trong phần Aleutian của USA) còn ground truth phẳng coi là «ngoài». Hộp bao USA rộng gần 360° nên σ = 2% của nó làm cụm tràn qua ±180°. Không phải lỗi engine (đầu vào ngoài miền nằm ngoài hợp đồng §1) mà lỗi bộ sinh: `make_cluster_points` / `make_boundary_points_k` nay chỉ sinh điểm trong [−180, 180]×[−90, 90], `make_workload` ném lỗi nếu có điểm ngoài miền, và test `PointGenerators.PointsStayInsideLonLatDomain` giữ hồi quy. (Việc engine tự xử lý đầu vào ngoài miền — chẳng hạn rơi về kiểm tra exact như khi encode lỗi — để ngỏ.)
- **Lần chạy đầu cũng lộ rằng** E3 cũ thiếu F1K và res 12, E1 / E6 thiếu hàng vô hướng; đã bổ sung (`tristate_scalar`, E3 phủ 3 cỡ × 2 res).

### 9.12 Đối chiếu với bài báo (§6.3, §7)

Bài báo (Tri-State) chỉ nêu thiết kế thí nghiệm và các câu hỏi RQ1–RQ4, không có số đo; phần so sánh dưới đây là kết quả của dự án so với kỳ vọng ngầm trong câu hỏi và trong kết luận.

| Kỳ vọng / tuyên bố của bài báo | Thực đo (AVX2, lõi ≈ 3.95 GHz) |
|---|---|
| RQ1: vượt R-tree, GEOS, Juhász, Simba «bao nhiêu lần» khi 1M → 300M điểm | Phẳng theo số điểm (≤ 3%). ÷GEOS 3.5 / 5.2 / 7.5×, ÷R-tree 3.7 / 9.8 / 25.8×, ÷slab (≈ Simba) 1.2 / 2.1 / 4.6× cho 1K / 10K / 100K đỉnh. **Không vượt Juhász** (1.0–1.1×). Với encoder libh3 Tri-State chậm hơn GEOS 2.6–6.2× (§9.6): lợi thế đến từ encoder vector hóa. |
| «duy trì toàn bộ ưu thế tốc độ của Hash-Join» (Kết luận) | Đúng cho điểm đều / cụm (0.8–1.3× Juhász) và dữ liệu thật điểm đều (1.06–3.0×); **không đúng** cho điểm bám biên (0.16–0.79× ở F-đa giác; 0.46–1.3× ở dữ liệu thật). Ở res 10 không hơn slab AVX2 khi điểm bám biên. |
| RQ2: FPR / FNR = 0% so với GEOS; Juhász lệch bao nhiêu % ở res 7–12 | **Tri-State 0 / 0 và 0 điểm khác GEOS** (75 cấu hình × 1M điểm). Juhász: điểm đều 24.0 → 0.40% FPR (res 7 → 12, F10K); điểm bám biên **36.5–52.5% FPR / 38.2–62.0% FNR ở mọi res**. |
| RQ3: tiết kiệm RAM «bao nhiêu lần» so với R-tree và bảng băm DGGS | R-tree **nhỏ hơn** Tri-State 1.05–12× khi ≤ 100K đỉnh. So bảng băm: nhỏ hơn 1.1–7.9× chỉ khi res mịn (12) và ≤ 100K đỉnh; lớn hơn ở res 10 và ở 300K đỉnh. Rank/Select ≤ 4% so với CSR. |
| RQ4: đóng góp của Stage 1 / Stage 2 AVX-512 FMA / vector hóa Cody-Waite–Chebyshev | Stage 1: trong nhiễu (−3…+9%). Stage 2 AVX2: 0–2% điểm đều, +25–33% điểm bám biên; **AVX-512 đã đo ở §10**: encoder +32–38% so với AVX2 (điểm đều), Stage 2 AVX-512 / AVX2 chỉ 0.99–1.12×. Encoder vector hóa: ×18–23 (vs libh3), ×2.4–2.8 (vs scalar+FMA) — thành phần quyết định. |

### 9.13 Kiểm chứng

- **70/70 test pass** (61 test cũ + 9 mới: `FractalPolygon` ×2, `PointGenerators` ×2 gồm hồi quy miền lon/lat, `RTreeBaseline` ×2, `SlabBaseline` ×2, `GeosBaseline` ×1) trên **g++-13** (78.6 s), **clang-17** (75.6 s) và **g++-13 + AddressSanitizer + UBSan** (`PIP_TEST_QUICK=1`, 167.9 s; **0 báo cáo sanitizer**). Nhật ký: `docs/results/phase5_verification.txt`; tái lập: `scripts/run_verification.sh phase5`.
- Intel SDE không chạy lại: Pha 5 không đổi mã engine (chỉ thêm baseline, bộ sinh dữ liệu, harness và test); 24 test SDE ở §8.10 vẫn hiệu lực.
- R-tree, slab (scalar và AVX2) và GEOS được test riêng với ground truth, kể cả điểm trên biên / đỉnh, đa giác có lỗ, multipolygon và lưới nguyên có hòa. Trong `results.csv` (640 hàng) mọi phương pháp exact đều 0 FP / FN và 0 điểm khác GEOS (`summary.md`: «dòng của phương pháp exact có FP/FN > 0: 0»).

### 9.14 Còn lại / hướng tiếp

- ~~**Pha 5b**: chạy lại `run_phase5_bench.sh full` trên instance Intel AVX-512~~ — đã làm (§10): Xeon Platinum 8488C (c7i.xlarge, Sapphire Rapids), kết quả ở `docs/results/avx512_c7i/`; lần chạy thứ hai trên Xeon Platinum 8375C (c6i.xlarge, Ice Lake — CPU mà kế hoạch nêu cho bài báo, có ghi kernel) ở §10.9, kết quả ở `docs/results/avx512_c6i/`.
- Chưa đo: join nhiều đa giác × nhiều điểm; đa luồng theo lô điểm; 300M điểm (E2 dừng ở 100M); Simba thật; R-tree của Boost.Geometry.
- Hướng cải thiện suy ra từ số đo: (1) điểm bám biên ở res 10 chỉ ngang slab ⇒ lưới con thích nghi theo K̄ hoặc chọn res theo K̄ (res 12 cứu 1.2–2.1×); (2) engine chưa tự xử lý điểm ngoài miền lon/lat; (3) `Auto` của Stage 1 đã đúng, có thể bỏ mặt nạ khỏi đường chính.

## 10. AVX-512 trên Intel Xeon thật (Pha 5b)

Mã/dữ liệu: `tools/phase5_bench.cpp` (thêm bốn phương pháp chỉ kích hoạt khi CPU có AVX-512, §10.1), `python/visualize_avx512.py` (biểu đồ + bảng), `docs/results/avx512_c7i/` (`results.csv` 746 hàng, `results_build.csv`, `phase5_env.txt`, `phase5_bench_log.txt`, `tests_native.log`, `figures/`). Dữ liệu này **tách riêng** khỏi `docs/results/results.csv` của §9 và **không** gộp vào đó: hai máy khác nhau, nên gộp sẽ trộn hai điều kiện đo (đúng loại sai lầm đã gặp ở §9.11); so sánh giữa hai máy chỉ dùng **tỉ số trong cùng phiên** (§10.5).

**Kết luận ngắn** (một luồng, 10M điểm đều, res 10, đa giác 1K / 10K / 100K đỉnh):
- Tri-State AVX-512 đạt **30.3 / 30.2 / 27.8 Mpts/s**, tức **1.33–1.37× bản AVX2 ép buộc** đo cùng phiên (22.1 / 22.0 / 21.0) và **3.3–3.4× bản toàn vô hướng** (8.9 / 8.8 / 8.5). Thông lượng phẳng từ 1M đến 100M điểm (29.8–30.0 Mpts/s, E2).
- **Toàn bộ mức tăng ở điểm đều và điểm cụm đến từ encoder H3 AVX-512** (1.27–1.38× so với encoder AVX2). Đổi riêng Stage 2 từ AVX2 sang AVX-512 (thông lượng đầu-cuối): **0.99–1.01×** ở điểm đều (gần như không điểm nào vào Stage 2) và chỉ **1.00–1.12×** ở điểm bám biên, nơi Stage 2 chiếm thời gian (so với Stage 2 vô hướng: 1.03–1.46×).
- Kỳ vọng ghi ở §8.12 / §9.14 («lợi nhất ở điểm bám biên và K̄ lớn») **không được số đo ủng hộ**: mức tăng tương đối của AVX-512 so với AVX2 lớn hơn ở điểm đều (1.31–1.37×) so với điểm bám biên (1.13–1.26×).
- **Độ chính xác không đổi**: 0 FP / 0 FN và 0 điểm khác GEOS ở mọi phương pháp exact (746 hàng, kể cả 75 cấu hình E4 × 1M điểm); 70/70 test pass **trên phần cứng AVX-512 thật**.
- Thứ hạng giữa các phương pháp **không đổi so với §9**: ÷GEOS 3.9 / 6.4 / 9.7×, ÷R-tree 4.9 / 14 / 33×, ÷slab AVX-512 1.2 / 2.4 / 4.9×; vẫn chỉ 0.99–1.16× Juhász ở điểm đều và 0.18–0.84× ở điểm bám biên (Juhász nhanh hơn nhưng không exact).

### 10.1 Điều kiện đo

| Mục | Giá trị |
|---|---|
| Máy | AWS EC2 `c7i.xlarge` On-Demand (không Spot), `ap-southeast-1a`, 4 vCPU, 8 GiB RAM (danh định), EBS gp3 40 GB |
| CPU | **Intel Xeon Platinum 8488C (Sapphire Rapids)**; cờ `avx512f/dq/cd/bw/vl/ifma/vbmi/vbmi2/vnni/bitalg/vpopcntdq/bf16/fp16`. **Không phải Xeon 8375C (Ice Lake)** mà kế hoạch nêu cho bài báo ⇒ số tuyệt đối không so trực tiếp với bài báo |
| HĐH / trình biên dịch | Ubuntu 24.04 (AMI Canonical, bản dựng 2026-09-23), g++ 13.3.0 `-O3`, GEOS 3.13.1, H3 4.1.0 |
| Xung nhịp | TSC 2.40 GHz (cố định); xung nhịp lõi ước lượng (canary) **trung vị 3.40 GHz, khoảng 3.29–3.46 (dao động 5.2%)**, cùng trạng thái ở cả bảy thí nghiệm (trung vị 3.40 ở mọi E) ⇒ không có sự cố đổi xung nhịp như ở §9.11 |
| Cách chạy | Một luồng (ground truth đa luồng 4); hồ sơ `full`, một lần chạy liền ≈ 66 phút, không việc nào khác chạy song song |

**Thay đổi harness** (`tools/phase5_bench.cpp`; không đổi engine): trên CPU có AVX-512, `SimdLevel::Auto` và `EncoderBackend::Auto` chọn AVX-512 cho cả Stage 2 lẫn encoder, nên dòng `tristate` mặc định **là AVX-512**. Để so cùng phiên, harness thêm (chỉ khi `avx512_supported()`; trên máy dev các nhánh này không chạy và `results.csv` của §9 không đổi):
- `tristate_avx2` (E1, E3, E6, E7): ép **cả** encoder lẫn Stage 2 về AVX2 (cột `encoder = vec_avx2`, `simd = avx2`);
- `tristate_s2_avx2` và `tristate_enc_avx2` (E6): ép riêng Stage 2 hoặc riêng encoder về AVX2 để tách đóng góp;
- `slab` với `simd = avx512` (mọi thí nghiệm có slab): cùng kernel Stage 2 AVX-512 của Tri-State.

Encoder vector của Juhász dùng `Auto` ⇒ cũng AVX-512. GEOS và R-tree không phụ thuộc ISA. Bảng 14+14 cột của `results.csv` (§9.5) giữ nguyên.

**Tái lập** (thủ công, chưa có script tự động hóa việc thuê máy): tạo VPC tối giản + security group chỉ mở SSH cho IP của người chạy + `c7i.xlarge` Ubuntu 24.04; trên máy đó:

```
sudo apt-get install -y build-essential g++-13 cmake git ninja-build rsync
# chép pip_engine/ và ~/pip_data (Natural Earth) lên, rồi:
cmake -S . -B build -G Ninja -DCMAKE_CXX_COMPILER=g++-13 -DCMAKE_C_COMPILER=gcc-13 && cmake --build build -j4   # ≈ 4 phút
./build/pip_tests                                                          # 70 test, kernel AVX-512 chạy thật
bash scripts/run_phase5_bench.sh full "" "$HOME/pip_engine/docs/results"   # ≈ 66 phút (tham số thứ ba BẮT BUỘC trên máy không có /mnt/d)
# về máy dev:
python python/visualize_avx512.py --csv docs/results/avx512_c6i/results.csv --out docs/results/avx512_c6i/figures   # nhãn máy đọc từ phase5_env.txt
python python/visualize_avx512.py --csv docs/results/avx512_c7i/results.csv --out docs/results/avx512_c7i/figures \n    --hw "Intel Xeon Platinum 8488C (AWS c7i.xlarge, 4 vCPU)"                                                  # env của c7i không có dòng DMI
```

Ở lần chạy c7i, kernel Linux **không được ghi lại** (kế hoạch 5b yêu cầu ghi; instance đã hủy trước khi nhận ra thiếu; `phase5_env.txt` khi đó có model CPU, cờ, TSC, canary, GEOS, trình biên dịch). Harness nay ghi thêm kernel, HĐH, loại máy (DMI), số lõi/luồng và microcode; lần chạy c6i (§10.9) có đủ. Mỗi loại máy một instance, một lần chạy.

### 10.2 Kiểm chứng

- **70/70 test pass chạy thật trên AVX-512** (`tests_native.log`, đủ cấu hình, không phải `PIP_TEST_QUICK`; 24 test chạy qua Intel SDE ở §8.10 chỉ là bản rút gọn). Gồm `Encoder.ScalarAndSimdBackendsAreBitIdentical` (scalar == AVX2 == AVX-512 từng bit), `SinCos.AccuracyAndBackendsAgree` («scalar == avx2 avx512 bit-for-bit», max|err| = 1.53 u), `Stage2Kernel.*`, `SimdStore.FastStoreMatchesReferencePerCell` (mức `avx512`) và `SimdIndex.DenseBoundaryCellsExerciseSimdKernel`.
- Trong 746 hàng của `results.csv`: mọi phương pháp exact (mọi biến thể `tristate*`, `rtree`, `slab`, `geos`, `exact_scalar`) có **FP = FN = 0** và **0 điểm khác GEOS** (`figures/summary_avx512.md`). E4: 25 cặp (đa giác, res) × 3 khối lượng × 1M điểm ⇒ Tri-State 0 / 0.
- Chỉ số không phụ thuộc ISA trùng khít giữa hai máy: tỉ lệ Stage 1 phân định (0.8283 ở F10K res 10) và kích thước chỉ mục (577,664 B) **giống hệt** máy dev ⇒ cùng chỉ mục, chỉ khác tốc độ.

### 10.3 Kết quả thông lượng (Mpts/s, một luồng, 10M điểm)

**Mức ISA của Tri-State, điểm đều** (hình `fig8_isa_tristate`):

| đa giác | res | vô hướng | AVX2 | AVX-512 | AVX2 / vô hướng | AVX-512 / AVX2 | AVX-512 / vô hướng |
|---|---|---|---|---|---|---|---|
| F1K | 10 | 8.87 | 22.09 | 30.29 | 2.49× | 1.37× | 3.42× |
| F10K | 10 | 8.84 | 21.97 | 30.20 | 2.48× | 1.37× | 3.41× |
| F100K | 10 | 8.49 | 20.97 | 27.83 | 2.47× | 1.33× | 3.28× |
| F1K | 12 | 8.34 | 21.09 | 28.93 | 2.53× | 1.37× | 3.47× |
| F10K | 12 | 8.36 | 21.14 | 28.61 | 2.53× | 1.35× | 3.42× |
| F100K | 12 | 8.23 | 20.59 | 27.84 | 2.50× | 1.35× | 3.38× |

**Điểm bám biên (1e-3…1e-9°)**, toàn bộ điểm đi qua Stage 2:

| đa giác | res | vô hướng | AVX2 | AVX-512 | AVX-512 / AVX2 | slab AVX-512 | Tri-State / slab | Juhász (không exact) |
|---|---|---|---|---|---|---|---|---|
| F1K | 10 | 5.84 | 12.17 | 15.36 | 1.26× | 18.22 | **0.84×** | 25.62 |
| F10K | 10 | 4.55 | 8.56 | 10.10 | 1.18× | 9.85 | 1.03× | 26.44 |
| F100K | 10 | 1.94 | 4.11 | 4.73 | 1.15× | 3.95 | 1.20× | 26.28 |
| F1K | 12 | 7.16 | 15.24 | 18.89 | 1.24× | 18.22 | 1.04× | 22.39 |
| F10K | 12 | 5.38 | 11.10 | 14.02 | 1.26× | 9.85 | 1.42× | 23.02 |
| F100K | 12 | 3.89 | 7.13 | 8.14 | 1.14× | 3.95 | 2.06× | 22.84 |

Điểm cụm Gaussian (E3): AVX-512 / AVX2 = 1.30–1.34× ở mọi cặp (đa giác, res).

**So với các baseline** (E1, điểm đều, res 10; số trong ngoặc là Tri-State chia baseline) — hình `fig9_avx512_baselines`:

| đa giác | Tri-State AVX-512 | GEOS | R-tree | slab AVX2 | slab AVX-512 | Juhász |
|---|---|---|---|---|---|---|
| F1K | 30.29 | 7.67 (3.95×) | 6.14 (4.94×) | 18.54 (1.63×) | 24.78 (1.22×) | 27.63 (1.10×) |
| F10K | 30.20 | 4.75 (6.35×) | 2.12 (14.3×) | 11.15 (2.71×) | 12.84 (2.35×) | 29.01 (1.04×) |
| F100K | 27.83 | 2.88 (9.67×) | 0.85 (32.8×) | 5.25 (5.30×) | 5.69 (4.90×) | 28.00 (0.99×) |

Slab cũng hưởng AVX-512 (AVX-512 / AVX2 = 1.34 / 1.15 / 1.08× cho 1K / 10K / 100K đỉnh) nên lợi thế của Tri-State trước slab thu hẹp nhẹ khi slab được dùng AVX-512 (÷slab AVX2 là 1.6 / 2.7 / 5.3×, ÷slab AVX-512 là 1.2 / 2.4 / 4.9×). Encoder vector của Juhász cũng là AVX-512, nên **khoảng cách 0.99–1.16× so với Juhász ở điểm đều vẫn nhỏ**: hai phương pháp dùng chung encoder và encoder là thành phần chi phối. Ở điểm bám biên Tri-State = **0.18–0.84× Juhász** (đa giác F; Juhász sai 37–62%, §9.7).

**Dữ liệu thật** (E7, bảy nước): AVX-512 / AVX2 = 1.23–1.36× (điểm đều) và 1.13–1.23× (bám biên). Tri-State / baseline exact tốt nhất (GEOS, R-tree hoặc slab AVX-512): **2.1–6.4× (điểm đều)** và 1.8–7.2× (bám biên). Tri-State / Juhász: 1.36–2.22× (điểm đều) và 0.50–1.21× (bám biên; thấp nhất ở USA 0.50× và RUS 0.53×).

**Theo số điểm** (E2, F10K res 10, 1M / 10M / 100M điểm): Tri-State 29.8 / 30.0 / 29.8; Juhász 29.5 / 28.9 / 29.1; GEOS 4.83 / 4.79 / 4.79; R-tree 2.12 / 2.12 / 2.11; slab AVX-512 12.9 / 12.9 / 12.9 ⇒ phẳng (chênh ≤ 2.5% giữa 1M và 100M điểm), như §9.6.

**Bộ nhớ và bộ dựng** (E5, E8): kích thước mọi cấu trúc **không phụ thuộc ISA/máy** (chỉ mục F10K res 10: 577,664 B ở cả hai máy) ⇒ kết luận RQ3 ở §9.8 giữ nguyên. Thời gian dựng trên Xeon so với máy dev (cùng cấu hình): tỉ số trung vị 0.99 (khoảng 0.89–1.04) dù xung nhịp lõi thấp hơn (3.40 so với 3.95 GHz) — bộ dựng không phải điểm nghẽn (0.19–1.36 s đến 312K đỉnh).

### 10.4 Tách đóng góp của AVX-512 (E6, ablation)

Tỉ số thông lượng giữa các biến thể (cùng phiên; bốn cấu hình: F10K res 10, F100K res 12, VNM res 9, USA res 6; khoảng min–max trên bốn cấu hình):

| So sánh (biến thể còn lại cố định) | điểm đều | điểm bám biên | điểm cụm |
|---|---|---|---|
| **Encoder** AVX-512 / AVX2 (Stage 2 = AVX-512) | 1.32–1.38× | 1.09–1.21× | 1.27–1.32× |
| **Stage 2** AVX-512 / AVX2 (encoder = AVX-512) | 0.99–1.01× | 1.00–1.12× | 0.99–1.01× |
| **Stage 2** AVX-512 / vô hướng (encoder = AVX-512) | 0.99–1.01× | 1.03–1.46× | 1.00–1.07× |
| **Encoder** AVX-512 / vô hướng + FMA (Stage 2 = AVX-512) | 3.05–3.39× | 1.65–2.34× | 2.85–3.16× |
| Đầy đủ AVX-512 / AVX2 + AVX2 | 1.31–1.36× | 1.13–1.21× | 1.26–1.32× |
| Đầy đủ AVX-512 / toàn vô hướng | 3.04–3.40× | 2.08–2.35× | 2.82–3.15× |
| Đầy đủ AVX-512 / encoder libh3 | 19.4–21.9× | 6.7–12.2× | 16.0–19.6× |

Đọc bảng: (1) ở điểm đều và điểm cụm hầu như không điểm nào vào Stage 2 (§9.9) nên kernel Stage 2 gần như không ảnh hưởng, còn encoder chi phối; (2) ở điểm bám biên Stage 2 chiếm phần lớn thời gian nhưng AVX-512 chỉ hơn AVX2 0–12%, trong khi AVX2 đã hơn vô hướng 25–33% (§9.9) — kernel 8 cạnh/vector **không** nhân đôi hiệu năng của kernel 4 cạnh/vector; (3) VNM bám biên: Stage 2 AVX-512 chỉ hơn vô hướng 1.03× vì ô biên ít cạnh (K̄ nhỏ), nên quét cạnh không phải nút thắt. **Chưa profile** nguyên nhân (giả thuyết cần kiểm: Stage 2 bị chi phối bởi tải bản ghi ô / gather và nhánh dự đoán sai chứ không phải số lane tính toán) — không khẳng định.

### 10.5 Tái lập chéo máy: tỉ số có bền không?

Tri-State **AVX2** ÷ baseline (E1, điểm đều, res 10), Xeon (3.40 GHz) so với máy dev Zen 3 (3.95 GHz):

| đa giác | ÷GEOS Xeon / dev | ÷R-tree Xeon / dev | ÷slab AVX2 Xeon / dev | AVX2 ÷ vô hướng Xeon / dev |
|---|---|---|---|---|
| F1K | 2.88 / 3.48 | 3.60 / 3.73 | 1.19 / 1.21 | 2.49 / 2.76 |
| F10K | 4.62 / 5.22 | 10.4 / 9.77 | 1.97 / 2.15 | 2.48 / 2.74 |
| F100K | 7.28 / 7.52 | 24.7 / 25.8 | 4.00 / 4.59 | 2.47 / 2.73 |

Các tỉ số lệch nhau **tối đa 17%** (÷GEOS ở F1K), thường 2–13%; thứ hạng và bậc độ lớn không đổi. Thông lượng tuyệt đối của Tri-State AVX2 trên Xeon thấp hơn máy dev (22.0 so với 26.8 Mpts/s ở F10K), nhưng theo xung nhịp lõi ước lượng gần như tương đương (6.47 so với 6.78 Mpts/s/GHz). Tri-State AVX-512 là 8.89 Mpts/s/GHz. Đây là so sánh thô giữa hai vi kiến trúc khác nhau, không phải kết luận về «AVX-512 nhanh hơn Zen 3».

### 10.6 Đối chiếu kế hoạch và bài báo

| Kỳ vọng / yêu cầu | Thực đo |
|---|---|
| Kế hoạch 5b: `/proc/cpuinfo` có `avx512f/dq/bw`; kết quả AVX-512 == AVX2 == scalar | Có đủ cờ (§10.1); 0 FP/FN, 0 khác GEOS ở cả ba mức; test bit-identical pass trên phần cứng thật |
| Kế hoạch 5b: «bổ sung dòng `simd=avx512` vào `results.csv`» | Làm **tách riêng** (`avx512_c7i/results.csv`) vì khác máy; không trộn vào CSV của §9 |
| Kế hoạch 5b: ghi loại instance, tần số, kernel | c7i: đã ghi instance, CPU, TSC, canary, trình biên dịch nhưng **thiếu kernel** (§10.1); c6i: đủ, kernel 7.0.0-1013-aws (§10.9) |
| Kế hoạch 5b: Xeon Platinum 8375C như bài báo | Lần đầu 8488C (Sapphire Rapids, c7i); **đã chạy thêm trên 8375C (c6i, §10.9)**: cùng kết luận — AVX-512 ÷ AVX2 1.27–1.31×, chỉ nhờ encoder; bài báo không có số đo nên không so tuyệt đối |
| RQ4 «Stage 2 AVX-512 FMA» | 0.99–1.01× so với AVX2 ở điểm đều; 1.00–1.12× ở bám biên (1.03–1.46× so với vô hướng); đo đầu-cuối khi đổi riêng Stage 2 |
| RQ4 «vector hóa encoder» | AVX-512 / AVX2 = 1.32–1.38× (đều); đầy đủ / libh3 = 19–22× (đều), 6.7–12× (bám biên) |
| RQ1 «vượt R-tree, GEOS, Juhász, Simba» | ÷GEOS 3.9–9.7×, ÷R-tree 4.9–33×, ÷slab (≈ Simba) AVX-512 1.2–4.9×; **không vượt Juhász** (0.99–1.16× đều; 0.18–0.84× bám biên) |
| §8.12 / §9.14: AVX-512 «lợi nhất ở điểm bám biên và K̄ lớn» | **Không được ủng hộ**: lợi hơn ở điểm đều (qua encoder); F100K bám biên res 10 (K̄ lớn) chỉ 1.15× |

### 10.7 Hạ tầng AWS, chi phí và dọn dẹp

- Tạo (đều gắn thẻ `Project=tdgg-pip-avx512`): 1 VPC (10.77.0.0/16), 1 subnet public, 1 internet gateway, 1 route table, 1 security group (chỉ cổng 22 cho IP của người chạy), 1 key pair, 1 instance `c7i.xlarge` + 1 volume gp3 40 GB. IMDSv2 bắt buộc; không Elastic IP, không NAT gateway, không Spot.
- Sự cố nhỏ: IP công khai của người chạy đổi qua lại giữa hai địa chỉ nên SSH bị chặn hai lần; xử lý bằng cách mở security group cho cả hai IP (/32). Lần chạy benchmark đầu tiên thoát ngay vì thư mục xuất mặc định là `/mnt/d` (chỉ có ở WSL của máy dev): phải truyền tham số thứ ba.
- **Đã dọn sạch** sau khi tải kết quả: instance `terminated` (07:55:08 GMT), volume tự xóa theo instance, rồi xóa security group, route table, internet gateway, subnet, VPC và key pair; khóa SSH `.pem` đã xóa ở cả máy Windows lẫn WSL. Kiểm tra lại sau đó (chỉ đọc) ở `ap-southeast-1`: không còn instance, VPC, subnet, IGW, security group, volume, snapshot, Elastic IP, key pair hay NAT gateway nào.
- Chi phí ước tính: instance chạy ≈ 1.4 giờ × 0.206 USD/giờ ≈ **0.3 USD** (+ EBS không đáng kể). Con số này là ước tính theo giá niêm yết, không phải hóa đơn.
- **Lần chạy c6i (§10.9)**, cùng cách làm: thẻ `Project=tdgg-pip-c6i`, VPC 10.78.0.0/16, security group mở cổng 22 cho **cả hai** IP của người chạy ngay từ đầu; instance chạy 04:35:52 → 05:24:07 UTC (≈ 48 phút: build, 70 test, benchmark 39 phút) ≈ 0.8 giờ × 0.196 USD/giờ ≈ **0.16 USD**. Đã terminate và xóa toàn bộ hạ tầng ngay sau khi tải kết quả; kiểm tra lại (chỉ đọc) không còn tài nguyên nào; khóa SSH đã xóa ở cả Windows lẫn WSL.

### 10.8 Giới hạn và còn lại

- Một instance, một lần chạy, một luồng; vCPU của máy chủ vật lý có thể dùng chung với khách thuê khác (bộ nhớ đệm L3, băng thông bộ nhớ) — dao động giữa các lượt đo cỡ ±10% như §8/§9; khác biệt nhỏ hơn mức đó không có ý nghĩa.
- Đã đo cả Sapphire Rapids (c7i) lẫn Ice Lake 8375C của bài báo (c6i, §10.9); hai máy cho cùng kết luận. Bài báo không công bố số đo nên không có mốc tuyệt đối để đối chiếu.
- Chưa đo: đa luồng; join nhiều đa giác × nhiều điểm; 300M điểm; Simba thật; R-tree của Boost.Geometry; ảnh hưởng của hạ xung AVX-512 (xung nhịp lõi ổn định ở 3.29–3.46 GHz suốt phiên, nhưng canary đo bằng chuỗi nhân số nguyên, không phải lệnh AVX-512 nặng).
- Hướng suy ra: vì encoder chi phối cả ở AVX-512, cải thiện tiếp nên nhắm vào front end (34 ns, §8.1) và `finish_cell`, không phải kernel Stage 2.

### 10.9 Lần chạy thứ hai: Xeon Platinum 8375C (c6i.xlarge, Ice Lake — CPU mà kế hoạch nêu cho bài báo)

**Điều kiện.** AWS `c6i.xlarge` On-Demand (`ap-southeast-1a`), Intel Xeon Platinum 8375C @ 2.90 GHz (Ice Lake-SP), 2 lõi / 4 luồng, kernel **7.0.0-1013-aws**, Ubuntu 24.04.5 (cùng AMI với c7i), microcode `0xd000433`, g++ 13.3.0, GEOS 3.13.1; cờ AVX-512 F / DQ / CD / BW / VL / IFMA / VBMI / VBMI2 / VNNI / BITALG / VPOPCNTDQ (không có BF16 / FP16 của Sapphire Rapids — mã không dùng tới). TSC 2.90 GHz; canary trung vị **3.47 GHz, khoảng 3.46–3.47 (dao động 0.4%)** — ổn định nhất trong mọi lần chạy của dự án. Cùng mã nguồn và harness với c7i; harness nay ghi thêm kernel, HĐH, loại máy (DMI: `Amazon EC2 c6i.xlarge`), số lõi/luồng và microcode vào `phase5_env.txt` (bổ sung thiếu sót ở §10.1). Dữ liệu: `docs/results/avx512_c6i/` (`results.csv` 746 hàng, `results_build.csv`, `phase5_env.txt`, `machine_info.txt`, `tests_native.log`, `figures/`).

**Kiểm chứng.** 70/70 test pass chạy thật trên Ice Lake; trong 746 hàng mọi phương pháp exact có FP = FN = 0 và 0 điểm khác GEOS; kích thước chỉ mục ở E8 **giống hệt từng byte** với c7i.

| Chỉ số (một luồng) | c6i: 8375C (Ice Lake) | c7i: 8488C (Sapphire Rapids) |
|---|---|---|
| Tri-State AVX-512, điểm đều, res 10 (1K / 10K / 100K đỉnh), Mpts/s | 26.1 / 25.7 / 24.1 | 30.3 / 30.2 / 27.8 |
| AVX-512 ÷ AVX2 ép buộc — điểm đều (E1, res 10 và 12) | **1.27–1.31×** | 1.33–1.37× |
| AVX-512 ÷ AVX2 — bám biên (E3) | 1.04–1.21× | 1.14–1.26× |
| AVX-512 ÷ toàn vô hướng — điểm đều | 3.24–3.40× | 3.28–3.47× |
| Encoder AVX-512 ÷ AVX2 (E6, điểm đều) | 1.29–1.34× | 1.32–1.38× |
| Stage 2 AVX-512 ÷ AVX2 (E6): điểm đều / bám biên | 1.00× / 1.00–1.09× | 0.99–1.01× / 1.00–1.12× |
| ÷GEOS · ÷R-tree · ÷slab AVX-512 (E1, res 10; 1K / 10K / 100K) | 3.6 / 5.6 / 8.3 · 4.3 / 11.8 / 27.3 · 1.17 / 2.18 / 5.05 | 3.9 / 6.4 / 9.7 · 4.9 / 14.3 / 32.8 · 1.22 / 2.35 / 4.90 |
| ÷Juhász: điểm đều (E1, res 10) / bám biên (E3) | 0.95–1.04 / 0.17–0.73 | 0.99–1.10 / 0.18–0.84 |
| slab AVX-512 ÷ slab AVX2 (1K / 10K / 100K) | 1.22 / 1.06 / 0.99 | 1.34 / 1.15 / 1.08 |
| Dữ liệu thật (E7): AVX-512 ÷ AVX2, điểm đều / bám biên | 1.21–1.28 / 1.11–1.17 | 1.23–1.36 / 1.13–1.23 |
| Dữ liệu thật (E7): ÷ baseline exact tốt nhất, điểm đều / bám biên | 1.95–6.73 / 1.70–6.71 | 2.13–6.38 / 1.81–7.15 |
| Theo số điểm (E2, Tri-State 1M / 10M / 100M) | 26.3 / 26.2 / 26.2 | 29.8 / 30.0 / 29.8 |
| Theo xung nhịp (Tri-State F10K res 10): AVX-512 / AVX2, Mpts/s/GHz | 7.42 / 5.73 | 8.89 / 6.46 |
| Bộ dựng (E8) | chậm hơn c7i 1.09–1.13× (trung vị 1.11×) | — |

**Đọc bảng.**
- **Mọi kết luận của §10 giữ nguyên trên đúng CPU của bài báo**: AVX-512 nhanh hơn AVX2 khoảng 1.3× và toàn bộ phần tăng đến từ encoder H3; kernel Stage 2 8 cạnh/vector gần như không hơn 4 cạnh/vector (1.00–1.09× kể cả ở điểm bám biên); thứ hạng so với GEOS / R-tree / slab không đổi; Tri-State vẫn **không** nhanh hơn Juhász (≈ 1.0× ở điểm đều, 0.17–0.73× ở điểm bám biên, nơi Juhász sai 37–62%).
- Ice Lake hưởng AVX-512 ít hơn Sapphire Rapids một chút (1.27–1.31× so với 1.33–1.37×) và có thông lượng theo xung nhịp thấp hơn (7.42 so với 8.89 Mpts/s/GHz ở AVX-512; 5.73 so với 6.46 ở AVX2), phù hợp với IPC cao hơn của Sapphire Rapids — chưa phân tích sâu hơn.
- Slab AVX-512 trên Ice Lake gần như không hơn AVX2 với đa giác lớn (0.99× ở 100K đỉnh); giả thuyết (chưa profile): quét cạnh của slab bị giới hạn bởi bộ nhớ khi K lớn.
- Bài báo không công bố số đo (§9.12) nên vẫn không có gì để so tuyệt đối; điều đo được là: trên chính CPU bài báo dùng, «Stage 2 AVX-512 FMA» không phải nguồn tăng tốc.
- Hạ tầng và chi phí: §10.7.

## 11. Module Python, pipeline ETL và giám sát (Pha 6)

Mã: `include/pip/engine/{polygon_join,metrics}.hpp` + `src/polygon_join.cpp` (join nhiều đa giác, lõi C++ của module), `bindings/bindings.cpp` (pybind11 → `pip_engine._core`), `pyproject.toml` (scikit-build-core), `python/pip_engine/{__init__,io}.py` (gói Python + đọc GeoJSON / shapely / Natural Earth / định dạng text), `python/pipeline.py` (ETL + metric Prometheus), `python/app.py` (Streamlit), `monitoring/` (docker-compose Prometheus + Grafana, datasource và dashboard cấp sẵn), `scripts/run_phase6_demo.sh`, `tools/phase6_bench.py`, test `tests/test_polygon_join.cpp` (4 test C++) và `tests/python/` (15 test pytest, gồm AppTest của Streamlit).

**Đạt tiêu chí của kế hoạch** («`import pip_engine` chạy; pipeline xử lý được file mẫu; Grafana hiển thị metric thời gian thực»): xem §11.5.

### 11.1 Kiến trúc: join nhiều đa giác trên chỉ mục Tri-State

`PolygonJoin` giữ một `TriStateIndex` cho mỗi đa giác, **cùng một độ phân giải H3**, cấu hình nhanh nhất đã đo ở Pha 5 (bố cục Fast, Stage 1 tự động, SIMD tự chọn AVX-512 / AVX2 / vô hướng lúc chạy). Một lời gọi `join(lon, lat)` xử lý theo khúc 2^13 điểm (cỡ đã đo, §11.6):
1. **Lọc hộp bao** bằng lưới đều 1° × 1° (CSR: ô lưới → danh sách đa giác có hộp bao chạm ô). Điểm NaN hoặc ngoài miền lon [-180, 180] × lat [-90, 90] bị bỏ qua và được đếm — H3 quấn kinh độ còn kiểm tra hình học phẳng thì không (bài học của §9.11), nên điểm ngoài miền không bao giờ được đưa vào encoder.
2. **Mã hóa H3 một lần** cho mỗi điểm có ít nhất một ứng viên (encoder vector, gom liên tục để đủ lane), kể cả khi điểm thuộc hộp bao của nhiều đa giác.
3. Với từng đa giác có ứng viên: gom (lon, lat, cell) rồi gọi `contains_batch_cells` — chính pipeline lô nhiều tầng của Pha 4 với cell id có sẵn.

Kết quả là các cặp (chỉ số điểm, chỉ số đa giác), một điểm có thể thuộc nhiều đa giác chồng nhau. Các đa giác được **dựng song song** (hàng đợi chỉ số nguyên tử; bộ dựng không có trạng thái toàn cục khả biến — đã kiểm). Mọi phương thức truy vấn là `const` và **an toàn khi gọi từ nhiều luồng** (lõi không có thành viên `mutable` hay `thread_local`; Juhász dựng lười dưới mutex), nên binding nhả GIL được.

**Thống kê không làm chậm đường nhanh.** Đường `contains_batch` có ghi `QueryPath` là bản rẽ nhánh (ghi chú trong mã: «không dùng khi đo tốc độ»). Vì vậy `join` chạy đường nhanh cho mọi điểm và chỉ chạy lại **mẫu 1/32** ứng viên qua đường có `QueryPath` để lấy tỉ lệ Stage 1 / fallback — đồng thời so kết quả hai đường (`sample_mismatch`, mong đợi 0: một phép tự kiểm tra liên tục khi chạy thật). Bộ đếm (`metrics.hpp`, `JoinMetrics`): số điểm, điểm không hợp lệ, ứng viên, cặp, điểm đã mã hóa, fallback của encoder, đường đi theo mẫu, thời gian lọc / mã hóa / truy vấn / lấy mẫu.

### 11.2 API Python (`import pip_engine as pe`)

| API | Ý nghĩa |
|---|---|
| `pe.PolygonIndex.build(polygons, res, *, layout="fast", stage1="auto", simd="auto", chunk=2**13, stats_sample_every=32, grid_deg=1.0, build_threads=0, names=None)` | dựng chỉ mục; đa giác = danh sách vòng `(k, 2)` [lon, lat] độ, quy tắc chẵn-lẻ trên mọi vòng (lỗ, multipolygon); GIL nhả trong lúc dựng |
| `idx.join(lon, lat) -> (pt_idx int64, poly_id int32)` | join mọi điểm × mọi đa giác; GIL nhả |
| `idx.contains(poly_id, lon, lat, method="tristate" \| "exact" \| "juhasz") -> bool[]` | một đa giác; `exact` = ground truth (x-bucket + orient2d), `juhasz` = quy tắc tâm ô (không exact, để so sánh) |
| `idx.stats()`, `idx.reset_stats()` | bộ đếm cộng dồn (`metrics.hpp`), gồm `stage1_ratio`, `fallback_ratio`, `throughput_mpts`, `sample_mismatch` |
| `idx.info(i)`, `idx.cells(i)` | thông tin chỉ mục; ô Cin (1) / Cbound (2) của một đa giác |
| `pe.cell_boundaries(cells)`, `pe.latlng_to_cell(lon, lat, res)`, `pe.simd_level()` | đỉnh ô (libh3), mã ô bằng encoder vector, mức SIMD đang dùng |
| `pe.load_natural_earth(shp, codes)`, `pe.load_geojson(path)`, `pe.from_shapely(geoms)`, `pe.load_txt(path)` | đọc đa giác |

**Không sao chép:** `lon` / `lat` kiểu float64, 1 chiều, liên tục được dùng trực tiếp vùng nhớ numpy; kiểu khác hoặc không liên tục (vd. cột của mảng 2 chiều) thì pybind11 chuyển đổi một lần (có sao chép) — kết quả không đổi (có test). Kết quả trả về là numpy bọc lấy `std::vector` của C++ qua capsule (`owndata = False`), cũng không sao chép. Cài đặt: `pip install --no-build-isolation -e .` trong venv (chỉ build target `_core`; không GEOS, không test; thư mục build cố định `build/py/`).

### 11.3 Pipeline ETL (`python/pipeline.py`)

`read` (CSV qua engine pyarrow / Parquet) → `clean` (ép lon/lat về float64; loại NaN và chuỗi không phải số, ngoài miền kể cả ±inf, rồi dòng trùng lặp — mặc định trùng trên mọi cột) → `index` → `join` theo lô cấu hình được (mảng lon/lat là view liên tục của cột nên không sao chép) → `assemble` (mỗi cặp một dòng: cột gốc + `poly_id` + `poly_name`, sắp theo điểm rồi đa giác; `--how left` giữ cả điểm không thuộc đa giác nào với `poly_id = -1`) → `write` (Parquet / CSV). Lệnh `make-sample` sinh file điểm có dòng lỗi cố ý (NaN, ngoài miền, trùng lặp) để bước làm sạch có việc làm.

Metric Prometheus (`prometheus_client`, registry riêng, HTTP cổng 8000): `pip_points_total`, `pip_pairs_total`, `pip_batches_total`, `pip_rows_dropped_total{reason}`, `pip_throughput_mpts`, `pip_latency_seconds` (histogram theo lô), `pip_stage1_ratio`, `pip_fallback_ratio`, `pip_encode_fallback_ratio`, `pip_sample_mismatch_total`, `pip_etl_step_seconds{step}` (histogram theo bước ETL), `pip_engine_seconds_total{step}` (lọc / mã hóa / truy vấn / mẫu bên trong engine — để thấy nút thắt), `pip_batch_points`, `pip_index_polygons{res,simd}`. Thời gian nghỉ giữa các lô của chế độ demo (`--sleep`) không được tính vào bước `join`.

### 11.4 Ứng dụng và giám sát

`python/app.py` (Streamlit + pydeck): chọn nước (Natural Earth 50m), res, nguồn điểm (đều trong hộp bao / bám biên với độ lệch chọn được / tải CSV-Parquet, đi qua đúng bước làm sạch của pipeline). Bản đồ vẽ ô **Cin** (xanh dương) và **Cbound** (cam) của chỉ mục — Cout là mọi ô còn lại nên không vẽ —, đường biên đa giác, điểm tô theo kết quả Tri-State (trong: xanh lục, ngoài: xám) và tùy chọn đánh dấu điểm Juhász phân loại sai. Hàng chỉ số so **Tri-State và Juhász với ground truth chính xác** trên cùng tập điểm (FP / FN), kèm thông lượng Tri-State và ground truth; đỏ chỉ dùng cho trạng thái lỗi và luôn có nhãn chữ. Giới hạn vẽ 60 000 ô / 40 000 điểm (mẫu).

**Dashboard kiểu Juhász (gộp vào cùng `python/app.py`).** Năm kịch bản theo demo SIGSPATIAL '26: On-the-Fly Global (lưới Fibonacci), On-the-Fly Urban (hỗn hợp Gauss), **Pure SQL** (một CTE DuckDB: `ST_Dump` → `h3_polygon_wkt_to_cells` → join `h3_latlng_to_cell`; `ST_Dump` bắt buộc vì hàm H3 không nhận MultiPolygon), Pre-Indexed Level 1 (điểm mã sẵn) và Level 2 (cả phần phủ ô có sẵn). Ba phương pháp trên cùng đa giác / điểm: ST_Intersects (shapely/GEOS; ở Pure SQL là DuckDB spatial), Juhász (phủ ô theo quy tắc tâm ô + hash-join `pandas.Index`) và Tri-State. Hàng chỉ số theo bài (vector matched, matched / missed / extra), telemetry thanh ngang theo pha encode / cover / join (Pure SQL chỉ có một thanh), và tab «Biên (zoom)» như Fig. 4 (ô phủ xanh dương, ô gap viền cam, điểm matched / missed / extra). Quy tắc tâm ô của app và của câu SQL đều trùng `contains(method="juhasz")` 100%. Level 1/2 của Tri-State dùng tham số mới `PolygonIndex.join(lon, lat, cells=...)` (ô H3 mã sẵn cùng res, bỏ qua bước mã hóa; kết quả giống hệt khi không truyền; sai res → `ValueError`).

`monitoring/`: Prometheus v3.5.0 lấy `host.docker.internal:8000` mỗi 2 s (`extra_hosts: host-gateway` cho Docker Engine trong WSL; Docker Desktop tự định nghĩa tên này), Grafana 12.1.0 với datasource và dashboard **cấp sẵn** (`pip_engine`, trang chủ; 10 panel: thông lượng, điểm, cặp, tự kiểm tra lệch, thông lượng theo thời gian, độ trễ p50 / p95 / p99, tỉ lệ thời gian engine theo bước, thời gian trung bình mỗi bước ETL, tỉ lệ Stage 1 / fallback / encoder fallback, dòng bị loại theo lý do). Cổng chỉ mở trên 127.0.0.1; Grafana cho xem ẩn danh (Viewer), mật khẩu admin đặt bằng `GRAFANA_ADMIN_PASSWORD` (mặc định `admin`, chỉ hợp với máy cá nhân).

### 11.5 Kiểm chứng

- **C++: 74/74 test** (70 cũ + 4 `PolygonJoin`) pass trên g++-13 (92.6 s), clang-17 (86.2 s) và g++-13 + AddressSanitizer + UBSan (`PIP_TEST_QUICK=1`, 181.5 s; **0 báo cáo sanitizer**). **Python: `pip install -e .` OK, 15/15 pytest** (10.7 s). Nhật ký: `docs/results/phase6_verification.txt`; tái lập: `scripts/run_verification.sh phase6` (đã thêm bước Python).
- `PolygonJoin` (C++): mọi cặp = ground truth chính xác (`AcceleratedPip`) trên 5 đa giác (hai đa giác fractal có lỗ chồng nhau, đa giác sao có lỗ, hình vuông nằm trong lỗ của đa giác khác, đa giác chạm kinh tuyến 180°) với điểm đều, điểm bám biên, đỉnh chính xác và 7 điểm NaN / ±inf / ngoài miền; khúc 4 099 điểm (không chia hết số điểm); cả hai bố cục Fast / Compact; res 7 và 9; thống kê lấy mẫu MỌI truy vấn khớp đường nhanh ở mọi điểm. Dựng song song cho chỉ mục giống dựng tuần tự; 4 luồng join đồng thời trên cùng đối tượng cho kết quả giống hệt; `contains` Tri-State = exact, Juhász sai ở điểm bám biên; đầu vào sai ném lỗi đúng loại.
- Python: `join` = `shapely.contains_xy` trên 300 000 điểm (đa giác có lỗ, multipolygon, đa giác chồng); `contains` = `exact`; mảng kết quả không sao chép (`owndata = False`); cột không liên tục vẫn cho kết quả đúng; 8 lời gọi join từ 4 luồng giống hệt; lỗi đầu vào → `ValueError` / `IndexError`; đọc GeoJSON (lỗ, multipolygon, đỉnh đóng) và định dạng text. Pipeline: đếm đúng từng lý do loại dòng (NaN, chuỗi, ±inf, ngoài miền, trùng lặp); kết quả pipeline (Parquet, lô 7 000) = ground truth chính xác trên dữ liệu đã làm sạch; `--how left`; metric qua HTTP thật. App: `streamlit.testing.v1.AppTest` chạy kịch bản mặc định (VNM res 6, 100 000 điểm đều) và điểm bám biên res 7 — Tri-State «0 / 0», Juhász sai > 0, không ngoại lệ; server Streamlit thật trả health «ok» sau ~2 s. (App chưa được xem bằng trình duyệt trong phiên này: không có công cụ chụp màn hình.)
- **Tiêu chí «Grafana hiển thị metric thời gian thực»**: chạy `scripts/run_phase6_demo.sh` (pipeline trong WSL, Prometheus + Grafana trên Docker Desktop): Prometheus báo target `host.docker.internal:8000` **up**; qua HTTP API của Grafana: health OK, datasource OK, dashboard `pip_engine` được cấp sẵn (10 panel, `provisioned = true`) và **cả 10 panel truy vấn ra số liệu sống** (vd. thông lượng lô 13.6 Mpts/s, 15.9M điểm, độ trễ p50 17.6 ms cho lô 250 000 điểm, tự kiểm tra lệch 0, dòng bị loại domain 8 013 / nan 4 006 / duplicate 3 981). Bản ghi: `docs/results/phase6_grafana_check.txt`.

### 11.6 Hiệu năng phía Python (máy dev, AVX2, lõi ≈ 3.93 GHz)

`tools/phase6_bench.py` (→ `docs/results/phase6_bench.json`), một luồng trừ dòng «nhiều luồng», lần nhanh nhất / 3 lượt, canary trước / sau 3.93 / 3.94 GHz. Mốc C++ trực tiếp đo cùng phiên bằng harness Pha 5 (E7 VNM, `docs/results/phase6_e7_vnm_same_session.csv`, canary ≈ 3.9 GHz).

| Phép đo | Kết quả |
|---|---|
| **Một đa giác** VNM (4 141 đỉnh), res 9, 10M điểm đều trong hộp bao: `idx.join` | **14.4 Mpts/s** = **69%** đường C++ trực tiếp (`contains_batch` của Pha 5: 21.0 Mpts/s); `idx.contains` 11.7 Mpts/s |
| — phân rã thời gian join | lọc hộp bao 16%, mã hóa H3 41%, truy vấn Tri-State 42%, mẫu thống kê 1% |
| **Nhiều luồng Python** cùng join trên một chỉ mục (VNM) | 1 / 2 / 4 luồng: 14.1 / 27.6 / 44.8 Mpts/s = ×1.00 / **×1.95 / ×3.17** ⇒ GIL được nhả thật |
| **ASEAN** 11 đa giác (8 006 đỉnh, Natural Earth 50m), res 8, 10M điểm trong hộp bao Đông Nam Á | dựng 2.5 s (12 luồng), 26 MB; **15.2 Mpts/s**; 0.80 ứng viên/điểm; lọc 28% / mã hóa 30% / truy vấn 41% |
| **Mọi nước** 242 đa giác (97 981 đỉnh), res 7, 10M điểm đều theo diện tích trên toàn cầu | dựng 14.5 s, 119 MB; **7.0 Mpts/s**; 1.86 ứng viên/điểm; lọc 34% / mã hóa 20% / truy vấn 45% |
| **Pipeline** 2 004 000 dòng Parquet (16 000 dòng lỗi cố ý), ASEAN res 8, lô 1M | read 0.11 s, **clean 0.69 s**, **index 2.29 s**, join 0.13 s, assemble 0.05 s, write 0.10 s; 1 988 000 điểm sạch → 377 625 cặp |
| Tự kiểm tra (mẫu 1/32, mọi cấu hình) | `sample_mismatch` = 0; `box_violation` = 0 |

Đọc bảng:
- **Chi phí của binding không nằm ở Python** (một lời gọi cho cả 10M điểm) mà ở cấu trúc join nhiều đa giác: lọc hộp bao + mã hóa tách riêng + gom dữ liệu theo đa giác làm mất phần lợi cache của pipeline lô Pha 4 (vốn mã hóa và truy vấn xen nhau theo khúc 256 điểm). Một đa giác đơn lẻ vẫn nhanh nhất bằng đường C++ trực tiếp; với nhiều đa giác, mã hóa mỗi điểm một lần là lợi (242 nước: 1.86 ứng viên/điểm nhưng chỉ mã hóa 1 lần).
- **Hai tối ưu đã đo trước khi giữ lại:** (1) khúc 2^13 điểm thay vì 2^18 để dữ liệu trung gian nằm trong cache: cùng phiên, VNM 15.0–15.7 Mpts/s ở 2^10–2^14 so với 13.8 ở 2^18 (ASEAN 15.6–15.7 ở 2^10–2^14 so với 14.1 ở 2^18; 242 nước 6.7–7.6 Mpts/s, chênh trong nhiễu); (2) tìm dòng trùng bằng băm từng dòng rồi chỉ so đầy đủ các dòng chung giá trị băm: kết quả giống hệt `DataFrame.duplicated()` nhưng 0.35 s thay vì 1.49 s trên 2M dòng ⇒ bước clean 1.79 → 0.69 s.
- Trong pipeline thật, **join không còn là nút thắt** (0.13 s cho 2M điểm); thời gian nằm ở dựng chỉ mục (2.3 s, trả một lần) và làm sạch dữ liệu bằng pandas (0.7 s).
- Với 242 nước, lọc hộp bao chiếm 34%: hộp bao của nước lớn (Nga, Mỹ, Canada…) phủ rộng nên mỗi điểm có 1.86 ứng viên. Hướng cải thiện (chưa làm): lọc bằng ô H3 thô thay cho hộp bao.

### 11.7 Tái lập

Trong WSL (`~/pip_venv`, sau `scripts/sync_to_wsl.sh`):
```
pip install --no-build-isolation -e .                    # module pip_engine (≈ 25 s lần đầu, build/py/ giữ lại)
python -m pytest -q tests/python                         # 15 test
python python/pipeline.py make-sample --out ~/pip_phase6/sample_points.parquet --n 2000000
python python/pipeline.py run --points ~/pip_phase6/sample_points.parquet --res 8 --out ~/pip_phase6/joined.parquet
streamlit run python/app.py                              # http://localhost:8501
bash scripts/run_phase6_demo.sh 600                      # Prometheus + Grafana + pipeline lặp 10 phút -> http://localhost:3000
python tools/phase6_bench.py --out docs/results/phase6_bench.json
bash scripts/run_verification.sh phase6                  # g++ / clang / ASan + pytest
```
Docker: Docker Desktop trên Windows (WSL không cần bật tích hợp: script gọi `docker.exe` với file compose trên ổ Windows) hoặc Docker Engine trong WSL.

### 11.8 Giới hạn và còn lại

- Một chỉ mục = một độ phân giải cho mọi đa giác; join nhiều đa giác dùng lọc hộp bao 1° (đa giác rất lớn hoặc dài theo kinh độ làm tăng ứng viên). Thứ tự cặp trả về theo khúc rồi theo đa giác (không sắp theo điểm; `pipeline.assemble` sắp lại).
- `join` một luồng bên trong; song song hóa là việc của người gọi (nhiều luồng Python, GIL đã nhả — ×3.17 với 4 luồng). Chưa có đa luồng bên trong engine.
- Đo trên máy dev AVX2; module tự chọn AVX-512 trên máy có AVX-512 nhưng chưa đo phía Python ở đó.
- App Streamlit giới hạn vẽ 60 000 ô / 40 000 điểm; basemap Carto cần mạng (không có mạng vẫn chạy, chỉ thiếu nền bản đồ). Grafana mặc định mật khẩu `admin` và cho xem ẩn danh — chỉ dùng cho máy cá nhân (cổng đã giới hạn 127.0.0.1).

## 12. Tối ưu sau Pha 6: cân bằng thời gian – độ chính xác so với Juhász

**Bối cảnh.** Mục tiêu chính của bài báo là cân bằng thời gian và độ chính xác tốt hơn phương pháp của Juhász. Số đo §9–§10 cho thấy Tri-State ≈ Juhász ở điểm đều, chậm hơn ở điểm bám biên (0.16–0.84× ở đa giác tổng hợp res 10–12), trong khi ở đó Juhász sai 37–62%. Ba hướng tối ưu được đề xuất, thứ tự làm 3 → 1 → 2: (3) đường chính xác của Stage 2, (1) chia nhỏ ô biên nặng, (2) SIMD theo điểm thay vì theo cạnh. Quy ước: mỗi tối ưu là **biến thể có công tắc**, đo A/B trong **cùng một tiến trình** (xen kẽ từng lượt), và phiên bản tái hiện bài báo vẫn chạy được.

### 12.1 Hướng 3: đường chính xác dự phòng của Stage 2

**Giả thuyết ban đầu sai — đã kiểm trước khi sửa.** Đề xuất ban đầu là lưu cạnh theo tọa độ gốc tại tâm ô để «cận sai số của bộ lọc hẹp hơn, giảm số lần gọi `orient2d` (5–19%)». Đọc lại mã và đo (`tools/fallback_probe`) cho thấy:
- Bộ lọc tĩnh vốn tính trên **hiệu** tọa độ so với p và có cận **tương đối** (|det| > A·(|detleft| + |detright|)). Dời gốc tọa độ một lượng chính xác không đổi các hiệu này, nên không đổi quyết định của bộ lọc. Điểm cách đường thẳng cạnh d chỉ «không chắc» khi d ≲ 1.7·10⁻¹⁶·L (L = độ dài cạnh), tức cỡ 10⁻¹⁹ độ với cạnh 10⁻³ độ.
- Trên khối lượng bám biên của E3/E7 (`make_boundary_points_k(…, 3, 9)`: 10% điểm **đúng đỉnh**, 10% nội suy trên cạnh, 80% lệch 10⁻³…10⁻⁹ độ), số lane không chắc là **đúng 2.000/điểm ở nhóm trùng đỉnh**, 0.000 ở nhóm lệch, và 0.000 ở nhóm nội suy (VNM 0.04, do cạnh ngang/đứng). Như vậy `fallback_ratio` 5–19% của §9 đến **toàn bộ từ điểm suy biến** (det = 0 thật), nơi không bộ lọc nào quyết được.
- Phần đắt là chính đường chính xác. `orient2d` với p trùng đầu mút có detleft = detright = 0, nên luôn rơi vào khai triển đầy đủ 6 tích (`orient2d_exact`): 135–142 ns/lời gọi, so với 11–14 ns khi bộ lọc quyết (lõi ≈ 1.7 GHz). Ở phiên đo đầu (lõi 3.4–3.9 GHz), nhóm trùng đỉnh (10% số điểm) chiếm 12–28% thời gian của cả khối lượng bám biên.

Vì vậy hướng 3 được làm lại thành: **giữ nguyên bộ lọc, làm đường chính xác rẻ ở đúng các ca suy biến**.

**Cài đặt.** `orient2d_adaptive` (`exact_predicates.hpp/.cpp`) cho cùng dấu chính xác với `orient2d` trên mọi đầu vào, qua 4 nhánh:
1. **Một hiệu tọa độ so với p bằng 0** (p trùng đỉnh, cạnh ngang/đứng đi qua p). Phép trừ IEEE có underflow dần nên fl(u − v) = 0 ⇔ u = v, và fl giữ dấu. Khi đó định thức còn đúng một tích, dấu = tích các dấu, chính xác mà không cần độ lớn.
2. **Bộ lọc tĩnh** như `orient2d`.
3. **Bốn hiệu đều chính xác** (phần dư Two_Diff = 0). Điều này luôn đúng khi p và đầu mút cùng dấu và lệch nhau không quá 2 lần (bổ đề Sterbenz), tức gần như mọi ô biên. Định thức khi đó là hiệu hai tích của số double, tính chính xác bằng hai tích không sai số (FMA) và một khai triển 4 thành phần. Điều kiện |tích| ≥ 2⁻⁹⁰⁰ bảo đảm phần dư không underflow.
4. **Còn lại** (hiệu không chính xác khi ô vắt qua kinh tuyến gốc hoặc xích đạo; tích quá nhỏ): khai triển đầy đủ như cũ.

Các nơi đi qua `s2::orient_unsure` (`stage2_kernel.hpp/.cpp`):
- lane «không chắc» của kernel SIMD (mọi ISA);
- `edge_filtered` (ô nhúng ≤ 2 cạnh, kho Compact, R-tree);
- slab.

`s2::orient_unsure` chọn cài đặt theo công tắc toàn cục `s2::set_exact_fallback(ExactFallback::Adaptive | Expansion)`. Mặc định là Adaptive; Expansion giữ đúng đường của Pha 0–6 để làm ablation. Công tắc chỉ đổi tốc độ, không đổi kết quả.

Ground truth (`AcceleratedPip`, `point_in_polygon_exact`) và tham chiếu `scan_scalar` **vẫn dùng `orient2d`**, nên oracle độc lập với mã mới; GEOS vẫn là oracle độc lập thứ hai trong benchmark. Slab và R-tree cũng được hưởng, nên so sánh giữa các phương pháp chính xác vẫn công bằng. `phase5_bench` ghi chế độ đang dùng vào `phase5_env.txt`.

Đo vi mô (F10K, 10 400 cạnh, 4 biến thể xen kẽ 7 lượt):
- p trùng đầu mút: `orient2d` 141.9 ns → `orient2d_adaptive` 8.8 ns (×16);
- bộ lọc quyết được: 12.7 ns / 13.3 ns (như nhau trong nhiễu).

**Kiểm chứng.** 5 test mới (tổng 79):
- `Orient2dAdaptive.RandomMatchesInt128`: 400K bộ ba trên lưới nhị phân, so với tham chiếu số nguyên 128-bit, gồm p trùng đầu mút, cạnh ngang/đứng qua p và thẳng hàng tuyệt đối.
- `Orient2dAdaptive.LonLatDegenerateCasesMatchReference`: 300K vòng × 10 bộ ba × 2 chiều, tọa độ lon/lat mantissa đầy đủ (gồm cạnh vắt qua 0), so với `orient2d`. Test phủ cả 4 nhánh: hiệu = 0 1.46M lần, bộ lọc 0.92M, tích không sai số 0.60M, khai triển đầy đủ 22.6K.
- `Stage2Kernel.ExactFallbackModesAgree`: mọi ISA và `edge_filtered`, ở cả hai chế độ, phải bằng tham chiếu `scan_scalar` / `edge_exact_pts`.
- `SimdIndex.ExactFallbackModesMatchGroundTruth`: Tri-State Fast/Compact × mọi mức SIMD × res 8/10 × hai chế độ phải bằng ground truth.
- `RTreeAndSlab.ExactFallbackModesMatchGroundTruth`: R-tree và slab (mọi mức SIMD) ở hai chế độ phải bằng ground truth.

Các test kernel cũ (so SIMD với `scan_scalar`, vốn dùng `orient2d`) nay cũng kiểm chéo đường mới với tham chiếu trên lưới nguyên có nhiều ca hòa.

Kết quả toàn bộ suite:
- g++-13: 79/79;
- clang-17: 79/79;
- g++ + ASan/UBSan (chế độ quick): 79/79, **0 báo cáo sanitizer**;
- Intel SDE `-skx` (AVX-512, quick): 20/20 test của các nhóm Orient2d / Stage2 / SimdStore / SimdIndex / AllConfigs / RTreeAndSlab / SlabBaseline;
- Python: `pip install -e .` OK, 15/15 pytest.

Suite g++ mất 229 s thay vì 93 s của §11.5 vì máy ở xung thấp (canary 1.6–1.8 GHz); 5 test mới chỉ chiếm ~3 s. Nhật ký: `docs/results/opt3_verification.txt`.

**Kết quả** (A/B cùng phiên, `tools/fallback_probe`, dữ liệu `docs/results/opt3_fallback/`; bảng do `python/summarize_fallback_ab.py` sinh ra).

Điều kiện đo:
- Đúng cấu hình của E3 (F1K/F10K/F100K × res 10/12) và E7 (7 quốc gia ở res của E7).
- 1M điểm, một luồng, lần nhanh nhất của 5 lượt; hai chế độ xen kẽ trong từng lượt; Juhász đo cùng lượt.
- Máy dev ở trạng thái xung thấp suốt phiên (canary 1.53–1.82 GHz, ≈ ½ các phiên Pha 5). Giá trị tuyệt đối vì vậy chỉ ≈ ½ của §9, **chỉ đọc tỉ số**.
- Mọi phương pháp chính xác cho **0 điểm khác ground truth ở cả hai chế độ**.

| Đa giác | res | Tri-State bám biên trước → sau (Mpts/s) | × | ÷Juhász trước → sau | Juhász sai | Tri-State điểm đều × (đối chứng) |
|---|---|---|---|---|---|---|
| F1K | 10 | 5.75 → 6.47 | 1.13 | 0.55 → 0.62 | 43.2% | 1.06 |
| F1K | 12 | 5.84 → 6.27 | 1.07 | 0.75 → 0.81 | 37.7% | 0.99 |
| F10K | 10 | 3.80 → 3.96 | 1.04 | 0.36 → 0.38 | 44.4% | 1.07 |
| F10K | 12 | 4.71 → 5.27 | 1.12 | 0.54 → 0.60 | 39.5% | 0.99 |
| F100K | 10 | 1.67 → 1.68 | 1.01 | 0.16 → 0.16 | 44.7% | 1.06 |
| F100K | 12 | 2.87 → 3.21 | 1.12 | 0.34 → 0.38 | 40.0% | 1.01 |
| VNM | 9 | 5.62 → 6.31 | 1.12 | 1.31 → 1.47 | 45.8% | 0.95 |
| NOR | 9 | 4.01 → 4.61 | 1.15 | 1.11 → 1.28 | 46.4% | 0.98 |
| IDN | 8 | 5.52 → 6.21 | 1.13 | 1.23 → 1.39 | 48.2% | 1.02 |
| CHL | 8 | 5.47 → 5.99 | 1.10 | 1.01 → 1.10 | 48.4% | 1.04 |
| USA | 6 | 4.03 → 4.33 | 1.07 | 0.49 → 0.52 | 50.0% | 1.05 |
| RUS | 6 | 4.22 → 4.78 | 1.13 | 0.52 → 0.59 | 49.8% | 1.00 |
| CAN | 8 | 3.59 → 3.87 | 1.08 | 0.62 → 0.67 | 48.8% | 1.01 |

Theo nhóm điểm bám biên (Tri-State, các cấu hình tổng hợp và VNM):
- **Nhóm trùng đỉnh nhanh hơn ×1.29–1.98**, giảm 127–194 ns/điểm, đúng cỡ **một** lời gọi `orient2d` cũ: lane không chắc đầu tiên đã chứng minh p nằm trên biên nên phép quét dừng ngay.
- Nhóm nội suy và nhóm lệch: ×0.89–1.11. Hai nhóm này không có lane không chắc, nên đây chính là **dải nhiễu** của phép đo nhóm 100K điểm.
- Đối chứng điểm đều (không có lane không chắc): ×0.95–1.07.

**Đọc kết quả.**
- **Tác động thực trên khối lượng bám biên: ×1.01–1.15, trung vị ×1.12.** Cả 13 cấu hình đều dương, trong khi đối chứng dao động quanh 1.00. Ước lượng từ nhóm trùng đỉnh (10% × Δ) cho ×1.03–1.12, khớp trong biên nhiễu. Điểm đều và điểm cụm không đổi vì không có lane không chắc.
- **So với Juhász trên điểm bám biên: 0.16–1.31 → 0.16–1.47.** Khoảng cách lớn nhất (F100K res 10: 0.16) không đổi. Ở đó chi phí là quét ~4–6 cạnh x-active cùng nhiều cạnh khác trong ô lớn cho **mọi** điểm (≈ 600 ns/điểm ở 1.7 GHz). Đó là việc của hướng 1 (chia ô nặng) và hướng 2 (SIMD theo điểm), không phải của đường chính xác.
- **Nhận xét mới (cùng phiên):** với dữ liệu thật ở res 8–9 (VNM, NOR, IDN, CHL), Tri-State **đã nhanh hơn Juhász cả trên điểm bám biên** (1.10–1.47× sau tối ưu, 1.01–1.31× trước), và nhanh hơn 1.6–2.4× trên điểm đều. Ở res 8–9, bảng băm ô của Juhász phủ cả quốc gia (hàng triệu ô) nên mỗi lần tra đều trượt cache. Ở res 6 (USA, RUS) và ở đa giác tổng hợp res 10–12 thì ngược lại. Juhász sai 38–50% số điểm bám biên ở mọi cấu hình. *(Đính chính §22.4:
lợi thế này đến từ bảng băm của Juhász cài như bài — tra từng điểm, không prefetch; với bảng chỉ khóa tra theo lô có prefetch, Juhász nhanh
hơn Tri-State trên điểm sát biên ở cả 7 nước.)*
- Slab (×0.97–1.16) và R-tree (×0.89–1.06) cũng đi qua đường mới, nhưng chi phí của chúng bị chi phối bởi việc quét nhiều cạnh, nên tác động nằm trong nhiễu.
- **Kết luận:** đây là một tối ưu nhỏ, an toàn, không đổi kết quả. Nó đúng hướng nhưng không thay đổi bức tranh tổng thể. Các lần chạy E1/E3/E7 đầy đủ sau hướng 1 và 2 sẽ dùng mặc định Adaptive.

### 12.2 Hướng 1: lưới con trong ô biên nhiều cạnh

**Ý tưởng.** Ở ô biên có nhiều cạnh (đa giác chi tiết ở res thô), mọi điểm rơi vào ô phải quét cả K cạnh. Hộp ô được chia G×G ô con, mỗi ô con giữ danh sách cạnh riêng, nên chỉ phải quét khoảng K/G² cạnh, cộng thêm cạnh vắt qua biên ô con và cạnh giả.

**Thiết kế: lưới đều cục bộ, không dùng ô con H3.** Ô con H3 không phủ khít ô cha, nên chia theo H3 buộc mỗi điểm phải mã hoá thêm một lần ở res mịn hơn. Lưới đều trong hộp ô dùng lại đúng chỉ số u, v của mặt nạ Stage 1 nên không tốn thêm phép mã hoá nào:
- **`BBoxEdgeSet::restrict(sub)`** suy ra tập cạnh chính xác cho hộp con chỉ từ tập của ô cha. Với p ∈ sub ⊆ box: parity(p) = U_cha(px) ⊕ Σ cạnh trong danh sách. Từ đó:
  - cạnh chạm hộp con được giữ;
  - cạnh không chạm hộp con thì nằm hẳn trên hoặc hẳn dưới hộp con trong dải x của nó, nên trở thành bậc thang hoặc bằng 0 (đúng như `add_edge`);
  - hàm bậc thang của ô cha thu hẹp lại thành U_cha(sub.xmin) ⊕ #{b ∈ (sub.xmin, px]}.

  Không cần đọc lại đa giác.
- **Hộp con** dùng cùng công thức với mặt nạ (w = (xmax − xmin)/8, nới biên an toàn m về phía láng giềng). Hàm `subgrid_box` được dùng chung cho lúc dựng và lúc truy vấn, nên hai bên ra cùng một số double. Truy vấn kiểm p ∈ hộp con. Nếu p nằm ngoài (không xảy ra, vì sai số làm tròn chỉ số ~1e-16 nhỏ hơn biên m = 1e-9 cả triệu lần) thì trả `BoxViolation`, và nơi gọi kiểm chính xác trên toàn đa giác.
- **Bố cục bản ghi:** thư mục CSR 17 × uint16, parity khởi đầu 16 bit và chỉ số gốc 32 bit nằm trong vùng cạnh nhúng 64 byte của bản ghi 128 byte (ô nhiều cạnh không dùng vùng này). Vì vậy không có thêm lần truy cập bộ nhớ nào.
- **Danh sách ô con THAY danh sách đầy đủ.** Bản đầu giữ cả hai nên bộ nhớ tăng ×2 (F100K res 10: 4.75 → 9.58 MB). Bản cuối chỉ còn ×1.03 vì tổng số khe ô con gần bằng danh sách đầy đủ.
- **Ô con không có cạnh** trả thẳng parity, không cần bước quét. Trong pipeline lô, bước C chọn lát cắt cần quét và prefetch, bước D quét.
- **Tùy chọn:** `FastBoundaryStore::Options::subgrid` (0 = tắt như bài báo, 2 hoặc 4) và `subgrid_min_edges` (E: chỉ ô có hơn E cạnh, tính cả cạnh giả). Mặc định: **G = 4, E = 64** từ 2026-10-05 (xem cuối mục); `subgrid = 0` cho lại bố cục gốc.

**Kiểm chứng.** 4 test mới (tổng 83):
- `BBoxEdgeSet.RestrictToSubBoxesMatchesGroundTruth`: 317 874 phép so khớp trên đa giác lưới nguyên, gồm điểm trên biên hộp con, trên cạnh và trùng đỉnh. Có 773 hộp con nhận breakpoint mới và 4 576 hộp con bớt cạnh.
- `BBoxEdgeSet.RestrictOnFractalCoastAndRejectsOutsideBox`: bờ biển fractal 20 000 đỉnh với lưới g×g = 2, 4, 8; ném lỗi khi hộp con nằm ngoài hộp cha.
- `SimdStore.SubgridPerCellMatchesReference`: bố cục thư mục và danh sách ô con đúng bằng `restrict`. `query` và `stage2` bằng `BBoxEdgeSet` với G ∈ {2, 4} × E ∈ {2, 8} × Stage 1 {Off, Auto, On} × mọi mức SIMD. Điểm thử gồm điểm đúng trên biên ô con (± 1 ulp, ± biên m), góc chung của bốn ô con, đỉnh và breakpoint. Số khe SoA = danh sách đầy đủ của ô không có lưới con + danh sách ô con.
- `SimdIndex.SubgridMatchesGroundTruth`: toàn chỉ mục, 64 cấu hình × 50K điểm trên đa giác dày và thưa, không vi phạm hộp.

Kết quả toàn bộ suite:
- g++-13: 83/83;
- clang-17: 83/83;
- g++ + ASan/UBSan (quick): 83/83, **0 báo cáo sanitizer**;
- Intel SDE `-skx` (AVX-512, quick): 27/27 test của các nhóm liên quan;
- Python: 15/15.

Lần kiểm chứng đầu có `SubgridPerCellMatchesReference` lỗi ở chế độ quick. Lý do: test co số đỉnh đa giác theo chế độ quick (6000 → 120), nên chỉ còn 4 ô có lưới con. Đã sửa bằng cách cố định số đỉnh và chỉ thưa bớt số ô được thử. Nhật ký: `docs/results/opt1_verification.txt`.

**Kết quả** (A/B cùng phiên, `tools/subgrid_probe`, dữ liệu và mô tả các lần chạy ở `docs/results/opt1_subgrid/README.md`).
- Điều kiện: 1M điểm, một luồng, lần nhanh nhất của 9 lượt (USA, RUS: 15 lượt đo lại). Biến thể xoay vòng thứ tự giữa các lượt. `off_aa` là bản sao của `off` làm đối chứng A/A.
- Chỉ dùng cấu hình mà A/A ÷ off và các biến thể có 0% ô có lưới con nằm trong ±7%.
- Máy dao động xung nhịp (canary 2.0–3.9 GHz). Lần chạy 1 và nửa sau lần chạy cuối có các biến thể giống hệt nhau về cấu trúc mà vẫn lệch ±20–45%; chính hai lớp đối chứng này đã phát hiện ra sự cố.

| Đa giác | res | khe cạnh / ô biên (off) | ô có lưới con E16 / E64 | bám biên ×: E16 / E32 / E64 | bộ nhớ ×: E16 / E64 | ÷Juhász bám biên: off → E64 | A/A |
|---|---|---|---|---|---|---|---|
| F1K | 10 | 3.9 | 0% / 0% | 0.99 / 0.98 / 1.00 | 1.00 / 1.00 | 0.62 → 0.62 | 0.99 |
| F1K | 12 | 0.2 | 0% / 0% | 1.00 / 1.01 / 1.00 | 1.00 / 1.00 | 0.89 → 0.89 | 1.00 |
| F10K | 10 | 30 | 67% / 2% | 1.03 / 1.04 / 1.01 | 1.15 / 1.01 | 0.42 → 0.42 | 0.97 |
| F10K | 12 | 4.7 | 0% / 0% | 1.02 / 1.00 / 1.02 | 1.00 / 1.00 | 0.65 → 0.66 | 1.02 |
| **F100K** | **10** | **268** | **96% / 86%** | **1.41 / 1.44 / 1.46** | **1.03 / 1.03** | **0.20 → 0.29** | 0.93 |
| F100K | 12 | 34 | 72% / 10% | 1.05 / 1.03 / 1.00 | 1.17 / 1.04 | 0.44 → 0.45 | 1.00 |
| VNM | 9 | 0.05 | 0% / 0% | 0.99 / 0.97 / 1.00 | 1.00 / 1.00 | 1.52 → 1.52 | 0.99 |
| USA | 6 | 4.8 | 2% / 0% | 1.03 / 0.96 / 0.99 | 1.02 / 1.00 | 0.53 → 0.53 | 1.00 |
| RUS | 6 | 3.7 | 0.4% / 0% | 0.96 / 0.95 / 0.95 | 1.01 / 1.00 | 0.59 → 0.56 | 0.97 |

NOR, IDN, CHL và CAN có 0% ô có lưới con ở mọi E ≥ 8 (0.06–0.41 khe/ô: gần như mọi ô biên có ≤ 2 cạnh, nằm gọn trong bản ghi). Chúng giống hệt `off` về cấu trúc nên không có gì để đo. Điểm đều: không đổi ở mọi cấu hình (trong nhiễu). Ở mọi biến thể, Tri-State cho 0 điểm khác ground truth; Juhász sai 38–50% số điểm bám biên.

**Đọc kết quả.**
- **Lưới con chỉ có tác dụng khi ô biên có rất nhiều cạnh.** F100K res 10 (~268 khe/ô) nhanh hơn ×1.41–1.46 trên điểm bám biên, bộ nhớ chỉ ×1.03. Đây đúng là cấu hình Tri-State tệ nhất so với Juhász, và tỉ lệ ở đó cải thiện từ 0.20 lên 0.29.
- **Ở ~30–34 khe/ô (F10K res 10, F100K res 12): trong nhiễu** (×1.00–1.05). Quét 30 cạnh bằng AVX2 vốn đã rẻ so với phần còn lại của truy vấn.
- **Dữ liệu thật ở res của E7: không có gì để chia.** Gần như mọi ô biên có ≤ 2 cạnh, và ≤ 2% ô vượt E = 16. Khoảng cách còn lại với Juhász ở USA/RUS res 6 (0.53–0.59) vì vậy không nằm ở việc quét cạnh, mà nằm ở chi phí cố định cho mỗi điểm bám biên (bản ghi, Stage 2 cho ô vài cạnh, pipeline).
- **Chọn E:** E = 64 giữ gần như toàn bộ phần lợi ở F100K res 10 (×1.46) với bộ nhớ ≤ ×1.04 ở mọi cấu hình. E = 16 tốn tới ×1.17 bộ nhớ mà không nhanh hơn đo được.
  - Ghi chú sau (§12.5): quét thêm res 7–12 ở E4 cho thấy bộ nhớ lên tới ×1.07 ở F100K res 11, một res chưa đo ở đây.
- **Quyết định (người dùng duyệt 2026-10-05): bật mặc định G = 4, E = 64.** Mọi chỉ mục Fast dựng với tùy chọn mặc định (`TriStateIndex`, `PolygonJoin`, module Python, các biến thể `tristate*` của `phase5_bench`) từ nay có lưới con ở ô > 64 cạnh. `subgrid = 0` cho lại bố cục gốc như bài báo. Thay đổi kèm theo:
  - `SimdStore.FastStoreMatchesReferencePerCell` (kiểm bố cục gốc từng ô) ghim `subgrid = 0`;
  - `SimdIndex.DenseBoundaryCellsExerciseSimdKernel` chạy cả Fast không lưới con (danh sách dài: kernel chạy nhiều vòng), Fast mặc định (khẳng định có ô có lưới con) và Compact;
  - `tools/phase4_report` ghim `subgrid = 0` để vẫn tái lập số đo §8;
  - `phase5_env.txt` ghi thêm cấu hình lưới con mặc định.
  - thư mục lưới con trong bản ghi thành kiểu có tên `FastBoundaryStore::SubDir`, bố cục không đổi (clang báo `-Wnested-anon-types` cho struct vô danh trong union vô danh; cảnh báo có từ bản đầu của §12.2 nhưng chỉ lộ ra khi build mọi target bằng clang).

### 12.3 Hướng 2, bước 1: phân rã chi phí mỗi điểm theo tầng

**Mục đích.** §12.2 kết luận phần Tri-State còn thua Juhász trên dữ liệu thật là chi phí cố định cho mỗi điểm bám biên, không phải việc quét cạnh. Trước khi làm hướng 2 (SIMD theo điểm), cần biết chi phí đó nằm ở tầng nào và vì sao (chờ bộ nhớ, đoán nhánh sai hay số lệnh). Phép đo dùng ba cấu hình:
- USA res 6: Tri-State thua Juhász trên điểm bám biên;
- VNM res 9: Tri-State thắng;
- F100K res 10: ô rất nhiều cạnh, làm tham chiếu.

**Cách đo.** Mã nằm ở `tools/cost_breakdown`, `TriStateIndex::contains_batch_profiled`, `JuhaszBaseline::contains_batch_profiled` và `pip/core/stage_profile.hpp`.
- **Bản có đo của pipeline.** Đây là một bản template riêng (`kProf`); bản thường không đổi một lệnh nào. Bộ đếm được đọc ở ranh giới 5 tầng của mỗi khúc 256 điểm:
  - **mã hóa**: encoder H3 vector hóa, chung cho cả hai phương pháp;
  - **A**: băm + prefetch bảng khối;
  - **B**: tra bảng khối;
  - **C**: đầu truy vấn ô biên (hộp, Stage 1, lưới con, Stage 2 cho ô ≤ 2 cạnh);
  - **D**: quét SoA.

  Juhász chỉ có hai tầng: mã hóa và tra bảng băm.
- **Bộ đếm.** TSC (lfence + rdtsc), và PMU qua `perf_event_open` + `rdpmc`. WSL2 có PMU ảo hóa nên không cần công cụ `perf` hay quyền root. PMU đếm chu kỳ lõi, số lệnh, nhánh đoán sai và trượt L1D, chỉ trong user space. Chu kỳ lõi không phụ thuộc xung nhịp. Bản có đo chậm hơn bản không đo cùng lượt ×1.04 (trung vị); Juhász ×1.01.
- **Khối lượng.**
  - Bám biên như E3/E7, và hai phần của nó: chỉ **điểm lệch** 1e-3…1e-9° (80%, giống dữ liệu thật) và chỉ **điểm suy biến** (đúng đỉnh hoặc nội suy trên cạnh, 20%). Bộ sinh điểm có thêm tham số tùy chọn trả về loại của từng điểm, còn dãy điểm sinh ra không đổi.
  - Điểm đều.
- **Ba thứ tự điểm.**
  - **thực**: khối lượng như sinh ra;
  - **nóng**: chỉ giữ điểm của 1000 ô chọn ngẫu nhiên, nên dữ liệu nằm trong cache; thứ tự vẫn ngẫu nhiên; phân bố loại ô không đổi;
  - **xếp**: cùng tập điểm đó nhưng xếp theo ô.

  Cách đọc: thực − nóng ≈ chờ bộ nhớ; nóng − xếp ≈ đoán nhánh sai cộng locality L1; xếp ≈ tính toán thuần.
- **Điều kiện.** 1M điểm, một luồng, 7 lượt, lấy lượt nhanh nhất. Xung nhịp đứng yên ở 1.79–1.80 GHz suốt lần đo (PMU xác nhận). Mức này thấp hơn phiên §12.2 nên số ns lớn hơn; chỉ tỉ lệ và số chu kỳ là so được giữa các phiên. Ở mọi dãy, Tri-State cho 0 điểm khác ground truth.

Dữ liệu ở `docs/results/opt2_profile/` (`summary.md` do `python/summarize_cost_breakdown.py` sinh ra; `results.csv`, `stages.csv`, `env.txt`, `log.txt`).

**Kết quả** (thứ tự thực, ns mỗi điểm của dãy):

| Cấu hình | khối lượng | Tri-State | mã hóa | A+B | C | D | Juhász | mã hóa | bảng băm | Tri ÷ Juh (thông lượng) |
|---|---|---|---|---|---|---|---|---|---|---|
| USA res 6 | bám biên | 202 | 61 | 28 | 42 | 70 | 102 | 59 | 44 | 0.50 |
| VNM res 9 | bám biên | 149 | 67 | 35 | 43 | 3 | 157 | 63 | 95 | 1.06 |
| F100K res 10 | bám biên | 308 | 64 | 20 | 73 | 152 | 91 | 61 | 30 | 0.30 |
| USA res 6 | đều | 89 | 64 | 23 | 1 | 1 | 97 | 62 | 35 | 1.10 |
| VNM res 9 | đều | 91 | 60 | 28 | 1 | 0 | 210 | 67 | 142 | 2.32 |
| F100K res 10 | đều | 90 | 61 | 20 | 5 | 3 | 89 | 63 | 27 | 0.99 |

Chi phí tính trên mỗi điểm thực sự vào tầng C hoặc D (PMU, thứ tự thực):

| Cấu hình | C: chu kỳ / lệnh / IPC | D: số khe / chu kỳ / lệnh | D: nhánh sai, trượt L1D mỗi lần quét |
|---|---|---|---|
| USA res 6 | 76 / 160 / 2.1 | 9.3 / 128 / 179 | 2.1, 13 |
| VNM res 9 (chỉ điểm lệch / chỉ suy biến) | 59 / 184 / 3.1 — 112 / 239 / 2.1 | 3.1 / 89 / 159 | 0.7, 5 |
| F100K res 10 | 133 / 220 / 1.65 | 86 / 311 / 474 | 3.4, 44 |

**Đọc kết quả.**
1. **Phần Tri-State thua Juhász nằm trọn ở tầng C và D.**
   - USA: chênh +100 ns = C 42 + D 70, trừ 15 ns vì A+B của Tri-State rẻ hơn bảng băm của Juhász.
   - F100K: chênh +217 ns = C 73 + D 152 − 11.

   Bảng khối của Tri-State luôn rẻ hơn bảng băm của Juhász (A+B 20–35 ns so với 30–95 ns). Ở VNM res 9, bảng băm 50 MB của Juhász trượt cache: 103 chu kỳ chờ bộ nhớ mỗi điểm. Vì vậy Tri-State thắng ở đây, cả trên điểm bám biên (×1.06; riêng điểm lệch ×1.31). *(Đính chính §22.4: đo với bảng băm tra từng điểm; tra theo lô có prefetch thì các lần trượt cache chồng lên nhau và Juhász nhanh hơn Tri-State trên điểm sát biên ở VNM, ×0.78.)*
2. **Mã hóa H3 (chung cho cả hai phương pháp) tốn 59–67 ns.** Đó là 21–45% thời gian của Tri-State trên điểm bám biên và 67–72% trên điểm đều. Làm nhanh encoder sẽ tăng thông lượng của cả hai nhưng không thu hẹp khoảng cách tính bằng ns.
3. **Tầng C là tính toán thuần** (thực ≈ nóng ≈ xếp; IPC 1.65–3.1), tốn 160–240 lệnh mỗi điểm vào ô biên. Con số này nhiều hơn hẳn phần việc thật cần làm (kiểm hộp, mặt nạ, 2 cạnh nhúng). Mã máy của g++-13 -O3 cho thấy:
   - `FastBoundaryStore::query_head` **không được inline** vào pipeline: mỗi điểm trả một lời gọi hàm thật, ghi `Scan` qua bộ nhớ và kiểm `path`.
   - Với ô nhiều cạnh có thêm 2 phép chia (chỉ số u, v của mặt nạ).
   - Với ô có lưới con, hộp con được tính lại ở mỗi truy vấn.
4. **Tầng D: khoảng 1/3 là đoán nhánh sai và locality.** Phần nóng − xếp là 41/123 chu kỳ ở USA và 74/274 ở F100K; mỗi lần quét có 2.1–3.4 nhánh đoán sai. Nguyên nhân:
   - nhánh `am == 0` của kernel (bỏ qua 4 cạnh không phủ px) phụ thuộc dữ liệu;
   - vòng lặp có độ dài thay đổi theo ô nên lần thoát vòng lặp khó đoán.
5. **Không tầng nào của Tri-State bị giới hạn đáng kể bởi bộ nhớ** (thực − nóng ≤ 19 chu kỳ mỗi điểm, lớn nhất ở B của VNM). Prefetch của pipeline Staged làm đúng việc của nó.
6. **Điểm suy biến đắt gấp ~1.9 lần điểm lệch ở C** (VNM: 112 so với 59 chu kỳ, 1 nhánh sai mỗi điểm vì đi đường chính xác) và đắt hơn ~1.3 lần ở D (USA). Khối lượng E3/E7, với 20% điểm suy biến, vì vậy bất lợi cho Tri-State hơn dữ liệu thật.

**Kiểm chứng** (mã cuối, gồm cả việc bật lưới con mặc định ở §12.2):
- Build mọi target bằng g++, clang và ASan: không lỗi, không cảnh báo.
- Có 84 test; test mới là `SimdIndex.ProfiledBatchMatchesPlain`. Nó kiểm rằng bản có đo cho kết quả giống hệt bản thường (có và không có cell id sẵn), bộ đếm khớp nhau, và bố cục Compact bị từ chối.
- Kết quả: g++-13 84/84, clang-17 84/84, ASan + UBSan (quick) 84/84 với **0 báo cáo sanitizer**, Python 15/15, Intel SDE `-skx` 28/28.
- Nhật ký: `docs/results/opt2_verification.txt`.

**Hệ quả cho hướng 2.** «SIMD theo điểm» (4 điểm một vector, mỗi lane quét danh sách cạnh của ô mình) cần gather, vì các điểm trong một khúc gần như không bao giờ chung ô (USA có 15K ô biên). Quan trọng hơn, nó không nhắm vào hai chi phí lớn nhất đã đo được: lệnh thừa ở C và nhánh đoán sai ở D. Đề xuất thay thế (người dùng duyệt 2026-10-05; đã làm 2a và 2b, xem §12.4), mỗi mục là một công tắc và đo A/B:
- **2a. Tầng C gọn hơn.**
  - Inline đường nóng của `query_head` vào pipeline.
  - Với ô nhiều cạnh, thay 2 phép chia bằng phép nhân với nghịch đảo lưu sẵn. Vùng cạnh nhúng của các ô này đang trống. Cách này vẫn chính xác: sai số chỉ số nhỏ hơn biên an toàn m hàng triệu lần, giống lập luận ở §12.2.
  - Không tính lại hộp con hai lần.
- **2b. Tầng D không rẽ nhánh cho danh sách ngắn.** Bỏ nhánh `am == 0` (luôn tính đủ mọi lane), ít nhất với danh sách ngắn, và xử lý đuôi bằng mặt nạ.
- **2c (để sau). Xếp điểm theo ô trong các lô lớn.** Thứ tự «xếp» nhanh hơn «nóng» 11–24%, nhưng phải trả chi phí sắp xếp, và chỉ có lợi khi nhiều điểm chung một ô.

### 12.4 Hướng 2, bước 2: tầng C gọn hơn (2a) và kernel quét lai (2b)

Người dùng duyệt ngày 2026-10-05: làm 2a + 2b thay cho «SIMD theo điểm» (lý do ở §12.3). Cả hai chỉ đổi tốc độ; kết quả luôn giống hệt và bằng ground truth.

**2a. Đường của tầng C** (`FastBoundaryStore::Options::head`, kiểu `HeadPath`). Có ba chế độ, đổi tại chỗ bằng `TriStateIndex::set_head_path`:
- **`Call`**: `query_head` luôn là một lời gọi hàm thật (`query_head_call`, `[[gnu::noinline]]`). Chế độ này tái lập đúng mã máy đã đo ở §12.3 và là mốc A/B.
  - Lý do cần chế độ riêng: sau thay đổi nhỏ ở `subgrid_box` (tách phép chia nguyên `8/G` ra `subgrid_box_s`), g++-13 **tự inline** `query_head` vào pipeline, kiểm bằng `objdump`.
  - Quyết định inline đó là heuristic, có thể đổi giữa các phiên bản và trình biên dịch. Vì vậy nó được đo riêng như chế độ **`Inline`** (`query_head`, để trình biên dịch tự quyết).
- **`Lean`** (`head_lean` + `head_lean_mask`, `[[gnu::always_inline]]`):
  - kiểm hộp không rẽ nhánh, không có con trỏ `path`;
  - ô ≤ 2 cạnh: hai cạnh nhúng tính cùng lúc bằng `s2::edge_flags2` (SSE2, hai lane double, khoảng 25 lệnh thay cho khoảng 80 lệnh setcc của hai lần `edge_flags`);
  - ô nhiều cạnh: chỉ số u, v của mặt nạ và lưới con tính bằng phép nhân với 8/(xmax − xmin), 8/(ymax − ymin). Hai nghịch đảo này lưu sẵn trong vùng cạnh nhúng đang trống của ô nhiều cạnh: `Rec::many` = `ManyDir { SubDir sub; double inv_w, inv_h; }`, 56/64 byte, bố cục 128 byte không đổi;
  - hộp con tính với s = 8/G cho sẵn, không còn phép chia nguyên.

  Truy vấn có thống kê `QueryPath` luôn đi qua `query_head`.

**Vì sao phép nhân vẫn chính xác.** Chỉ số tính bằng phép nhân có thể lệch 1 so với phép chia khi p cách biên tiểu ô vài ulp. Khi đó mặt nạ, hoặc lát cắt cần quét, là của tiểu ô hay ô con láng giềng. Kết quả vẫn đúng cho p vì ba lẽ:
- tiểu ô của mặt nạ (`compute_masks`) đã nới biên an toàn m ≥ 1e-12 về phía láng giềng;
- hộp con (`subgrid_box`) cũng nới như vậy, và m lớn hơn sai số chỉ số hàng triệu lần;
- p vẫn được kiểm lại chính xác trong hộp con; nếu ngoài hộp con thì trả `BoxViolation` như `query_head`.

Test `SimdStore.LeanHeadMatchesQueryPerCell` tìm được **12 144 điểm** có chỉ số tính bằng phép nhân khác phép chia, và cả 1.14M phép so khớp vẫn đúng.

**2b. Kernel quét SoA** (`Options::scan`, kiểu `s2::ScanKernel`; đổi tại chỗ bằng `set_scan_kernel`).
- **`Skip`**: `scan_simd` như Pha 4.
- **`Hybrid`**: `scan_simd_hybrid`, chọn theo độ dài danh sách.
  - Danh sách ≤ `kHybridPrefix` = 16 khe, tức gần như mọi ô của dữ liệu thật, chạy **không rẽ nhánh theo dữ liệu**: không có nhánh `am == 0`, không có nhánh đuôi, lane ngoài n bị che bằng bộ đếm ngược, parity tích lũy bằng XOR các mặt nạ (chỉ một `popcount` ở cuối). Chỉ còn nhánh cho lane không chắc chắn (chỉ có ở điểm suy biến) và lần thoát vòng lặp.
  - Danh sách dài hơn đi nguyên đường `scan_simd`.
  - Cho cùng quyết định với `Skip`, vì lane mà `Skip` bỏ qua không x-active.

  Có cho AVX2 và AVX-512; mức Scalar dùng `scan_filtered` cho cả hai kernel.
- **Thiết kế đi qua hai bản trước**, dữ liệu ở `docs/results/opt2_ab/`:
  - **Full** (`run1_full/`): tính đủ mọi nhóm trên cả danh sách. Có lợi ở danh sách ngắn (USA res 6 ×1.12) nhưng thiệt ở danh sách dài: F100K res 10 (~86 khe mỗi lần quét) ×0.86, dù nhánh đoán sai giảm từ 3.0 xuống 1.0 mỗi lần quét, vì phần lớn trong khoảng 22 nhóm không phủ px nên tính đủ tốn hơn bỏ qua.
  - **Tiền tố** (`run2_prefix/`): 16 khe đầu tính đủ, phần sau như Skip. Vẫn ×0.97 ở F100K res 10.
  - Bản cuối chọn theo độ dài và gỡ được chỗ thiệt đó: ở F100K res 10, đo thử cho riêng 2b ×1.02.

  Mã của hai bản trước không giữ lại.

**Đo A/B.**
- **Cách đo.** Công cụ là `tools/opt2_probe`, tổng hợp bằng `python/summarize_opt2_ab.py`; dữ liệu ở `docs/results/opt2_ab/` (`README.md` giải thích các lần chạy).
  - Sáu biến thể chạy xen kẽ theo lượt, đổi tại chỗ trên cùng một chỉ mục: `base` = Call + Skip (đúng engine §12.3), `base_aa` (bản sao của base, đối chứng A/A), `inline` = Inline + Skip, `lean` = Lean + Skip, `hybrid` = Call + Hybrid, `both` = Lean + Hybrid.
  - Cấu hình: 13 cấu hình E3 + E7, 1M điểm, 9 lượt. **Thước đo chính là chu kỳ lõi mỗi điểm** (PMU), lấy lượt ít chu kỳ nhất. Xung nhịp phiên này ~3.9–4.1 GHz nhưng chu kỳ không phụ thuộc xung nhịp.
  - Kết quả đúng: mọi biến thể cho 0 điểm khác ground truth.
- **Kết quả.** Bảng dưới là khối lượng bám biên E3/E7; × = chu kỳ của base ÷ chu kỳ của biến thể (> 1 là nhanh hơn).

| Đa giác | res | base (chu kỳ/điểm) | lean (2a) | hybrid (2b) | both (2a + 2b) | Tri ÷ Juh (thông lượng): base → both |
|---|---|---|---|---|---|---|
| F1K | 10 | 227 | ×1.056 | ×1.045 | **×1.110** | 0.70 → 0.78 |
| F1K | 12 | 200 | ×1.081 | ×1.001 | **×1.078** | 0.93 → **1.00** |
| F10K | 10 | 353 | ×1.045 | ×1.011 | **×1.043** | 0.44 → 0.46 |
| F10K | 12 | 263 | ×1.043 | ×1.064 | **×1.111** | 0.68 → 0.75 |
| F100K | 10 | 499 | ×1.049 | ×1.000 | **×1.052** | 0.32 → 0.33 |
| F100K | 12 | 401 | ×1.038 | ×1.031 | **×1.055** | 0.45 → 0.48 |
| VNM | 9 | 235 | ×1.084 | ×1.003 | **×1.082** | 1.40 → 1.52 |
| NOR | 9 | 334 | ×1.060 | ×0.997 | **×1.044** | 1.51 → 1.58 |
| IDN | 8 | 265 | ×1.088 | ×1.005 | **×1.077** | 1.34 → 1.44 |
| CHL | 8 | 259 | ×1.082 | ×1.001 | **×1.082** | 0.98 → **1.06** |
| USA | 6 | 316 | ×1.030 | ×1.106 | **×1.149** | 0.57 → 0.66 |
| RUS | 6 | 299 | ×1.026 | ×1.077 | **×1.114** | 0.65 → 0.73 |
| CAN | 8 | 374 | ×1.062 | ×1.010 | **×1.069** | 0.83 → 0.89 |

- **Các khối lượng khác.**
  - A/A (base ÷ base_aa): ×0.992–1.012.
  - `inline` (để trình biên dịch tự inline `query_head`): trung vị ×1.028, tức khoảng một nửa phần lợi của 2a đến từ riêng việc inline.
  - Chỉ điểm lệch (giống dữ liệu thật): `both` ×1.029–1.175, trung vị ×1.069.
  - Điểm đều: `both` trung vị ×1.004. Lần chạy chính có VNM ×0.943, nhưng đo lại 15 lượt (`rerun_uniform/`) cho ×1.013: hai biến thể chạy cùng số lệnh và cùng số nhánh sai mỗi điểm, nên đó là nhiễu bộ nhớ.
  - **CAN res 8, điểm đều chậm ~2% thật** (lean ×0.972–0.982, both ×0.960–0.979 qua 4 lần đo). Khối lượng này nghẽn bộ nhớ ở tầng B (~130 chu kỳ mỗi điểm cho bảng khối), và việc inline tầng C vào cùng vòng lặp làm nó chậm đi một chút (chế độ `Inline` cũng ×0.98–0.99).
- **Theo tầng** (bám biên, chu kỳ mỗi điểm).
  - Tầng C giảm 24–35% với `lean`, ví dụ VNM 62 → 41, USA 47 → 32, F100K res 10 99 → 75. Số lệnh giảm theo: 125–192 → 82–162.
  - Tầng D với `hybrid`: USA 125 → 96 chu kỳ (nhánh sai 2.03 → 1.11), RUS 101 → 80. Danh sách dài không đổi, đúng như thiết kế (F100K res 10: 262 → 261).

**Đọc kết quả.**
- **2a + 2b làm mọi cấu hình bám biên nhanh hơn** (×1.04–1.15, trung vị ×1.08), không cấu hình nào chậm đi. Tỉ lệ Tri-State ÷ Juhász tăng 0.01–0.12.
  - Ở F1K res 12, Tri-State **ngang Juhász** trên điểm bám biên (1.00).
  - Ở CHL, Tri-State vượt Juhász (0.98 → 1.06).
  - Ở VNM, NOR, IDN, khoảng cách nới rộng (1.44–1.58), trong khi Juhász sai 46–48% số điểm bám biên.
- **Thấp hơn ước lượng trần của §12.3 ở ô rất nhiều cạnh.** F100K res 10 chỉ được ×1.05, so với ước lượng ×1.37. Ở danh sách dài, tính đủ mọi nhóm tốn hơn phần nhánh sai tiết kiệm được (bản Full: ×0.86), nên tầng D ở đó giữ nguyên. Khoảng cách 0.33 với Juhász ở cấu hình này vẫn là việc quét ~86 khe mỗi điểm.
- **USA và RUS res 6 (dữ liệu thật, Tri-State chậm nhất): 0.57 → 0.66 và 0.65 → 0.73.** Khoảng cách còn lại là 275 so với 181 chu kỳ mỗi điểm. Tri-State vẫn tốn 128 chu kỳ ở tầng C + D, cộng 46 chu kỳ tra bảng khối; Juhász chỉ tra bảng băm một lần (~75 chu kỳ). Cả hai đều trả thêm bước mã hóa chung (~105 chu kỳ). Đây là giá của việc trả lời đúng trên 50% số điểm bám biên mà Juhász trả lời sai.
- **Điểm đều: trung tính**, trừ CAN chậm ~2%.

**Quyết định: mặc định Lean + Hybrid** (2026-10-05, sau khi người dùng duyệt làm 2a + 2b). Lý do: mọi cấu hình bám biên đều nhanh hơn, và cái giá duy nhất đo được là ~2% trên điểm đều của CAN. Đặt `head = HeadPath::Call` và `scan = s2::ScanKernel::Skip` để quay lại engine Pha 4–6; `tools/phase4_report` ghim các giá trị này để vẫn tái lập §8. `cost_breakdown`, `opt2_probe` và `phase5_env.txt` đều ghi cấu hình hướng 2 vào env.

**Kiểm chứng.** Có 87 test; ba test mới:
- `Stage2Kernel.EdgeFlags2MatchesScalarPair`: 200K cặp cạnh, gồm cạnh lính canh, cạnh đứng/ngang, điểm trùng đỉnh, điểm trên cạnh, tọa độ kinh vĩ thật; 74.8K cặp có cạnh không chắc chắn.
- `SimdStore.LeanHeadMatchesQueryPerCell`: 1.14M phép so khớp `head_lean` == `query` == `BBoxEdgeSet`; 12 144 điểm có chỉ số tính bằng phép nhân khác phép chia.
- `SimdIndex.LeanHeadAndHybridScanMatchGroundTruth`: 288 cấu hình × 40K điểm mỗi đa giác, gồm cả đổi công tắc tại chỗ và bản có đo tầng.

Ngoài ra, mọi test kernel cũ giờ chạy cả hai kernel ở mọi độ dài danh sách (0–257 khe, cả hai nhánh ≤ 16 và > 16).

Kết quả: build g++, clang và ASan (mọi target) không cảnh báo; g++-13 87/87, clang-17 87/87, ASan + UBSan (quick) 87/87 với **0 báo cáo sanitizer**, Python 15/15, Intel SDE `-skx` 31/31. Nhật ký: `docs/results/opt2ab_verification.txt`. Sau lần kiểm chứng này chỉ đổi tên một test (`…FullScan…` thành `…HybridScan…`), và test đó đã chạy lại qua với g++.

### 12.5 Đo lại E1/E3/E7 với cấu hình mặc định mới, và Pareto theo res (E4)

**Mục tiêu.** Kiểm trên toàn bộ benchmark, chứ không chỉ trên các công cụ A/B, xem bốn tối ưu §12.1–12.4 thay đổi cán cân thông lượng · độ sai · bộ nhớ so với Juhász thế nào. Bốn tối ưu này hiện đều bật mặc định: fallback thích nghi, lưới con G=4/E=64, tầng C `Lean`, kernel quét `Hybrid`. Đo thêm E4 (res 7…12), vì biểu đồ Pareto cần nhiều res cho cả hai phương pháp. Người dùng duyệt ngày 2026-10-05, kèm yêu cầu dọn hạ tầng sau khi xong.

**Cách đo.**
- **Harness.** `tools/phase5_bench` giữ nguyên cách đo (lấy lượt nhanh nhất; ground truth chính xác chạy ngoài vùng đo). Thêm biến thể `tristate_phase5` (`Variant::phase5_engine`) = engine như lúc đo Pha 4–6: lưới con 0, `HeadPath::Call`, `ScanKernel::Skip`, `ExactFallback::Expansion`.
  - Biến thể này đo trên **cùng chỉ mục** (`reflatten`), ngay sau bản mặc định, trong **cùng phiên**, nên so trước/sau không trộn phiên.
  - Đường chính xác là công tắc toàn cục dùng chung với slab và R-tree, nên chỉ được đổi trong lúc chạy biến thể này.
- **Hai máy, cùng mã nguồn, chạy song song:**
  - **Laptop** Ryzen 5 PRO 7530U (WSL2, AVX2, L3 16 MiB), 16:59 → 17:22 UTC. Canary trung vị 4.02 GHz; 95% số hàng nằm trong 3.95–4.07 GHz. Có 4 phép đo F100K điểm bám biên bị đổi xung nhịp giữa chừng; các cặp trước/sau dính vào chúng được đánh `*` và không tính vào dải số liệu.
  - **AWS c6i.xlarge**, Xeon Platinum 8375C (Ice Lake-SP, AVX-512, L3 54 MiB; CPU kế hoạch nêu cho bài báo), 16:57 → 17:26 UTC. Canary 3.46–3.47 GHz; không cặp nào bị đánh dấu.
- **Tổng hợp.** `python/visualize_rerun.py` sinh `docs/results/rerun_opt/figures/` và `docs/results/rerun_opt_c6i/figures/`, gồm:
  - `fig10_pareto_{uniform,cluster,boundary}`, mỗi hình có bản nền tối;
  - `fig11_before_after`;
  - `summary_rerun.md`;
  - `tables/*.csv`.

  Mỗi thư mục có `README.md` riêng.

**Kiểm chứng.**
- **Laptop:** 489 hàng. 362 hàng của các phương pháp exact (252 hàng Tri-State, cả hai engine) có **0 điểm sai và 0 điểm khác GEOS**.
- **c6i:** 544 hàng. 417 hàng exact (284 hàng Tri-State) cũng 0/0.
- **87/87 test chạy native trên Ice Lake.** Đây là lần đầu tầng C `Lean` và kernel `Hybrid` bản AVX-512 chạy trên phần cứng thật; ở §12.4 chúng chỉ được kiểm bằng Intel SDE.

**Trước / sau (E1, E3, E7).** × = thông lượng của engine hiện tại ÷ engine Pha 4–6, cùng phiên. Đây là số đo toàn hệ thống trên 1M–10M điểm (lấy lượt nhanh nhất). Số đo chu kỳ PMU cho từng tối ưu riêng lẻ vẫn ở §12.1–12.4.

| Khối lượng (số cấu hình) | Laptop, AVX2 | c6i, AVX-512 |
|---|---|---|
| Điểm đều, E1 + E7 (13) | ×0.99–1.06, trung vị ×1.01 | ×0.99–1.05, trung vị ×1.00 |
| Cụm Gaussian, E3 (6) | ×0.99–1.18, trung vị ×1.04 | ×1.00–1.16, trung vị ×1.02 |
| Điểm bám biên, E3 + E7 (13) | ×1.11–1.28, trung vị ×1.21; riêng F100K res 10 ×1.78 `*` | ×1.09–1.73, trung vị ×1.15 (F100K res 10 ×1.73) |
| Tri ÷ Juh trên điểm bám biên, trung vị | 0.71 → 0.82 (12 cặp không `*`) | 0.65 → 0.73 |

- **Tri ÷ Juh trên điểm bám biên, sau tối ưu, dữ liệu thật (E7):**
  - laptop: VNM 1.51, NOR 1.54, IDN 1.32, CHL 1.19, CAN 0.87, RUS 0.72, USA 0.63;
  - c6i: VNM 1.09, NOR 0.96, IDN 0.92, CHL 0.84, CAN 0.80, RUS 0.59, USA 0.57.
- **Tri ÷ Juh trên điểm bám biên, sau tối ưu, đa giác tổng hợp (E3, res 10 / res 12):**
  - laptop: F1K 0.76 / 1.00, F10K 0.46 / 0.73, F100K 0.33`*` / 0.47;
  - c6i: F1K 0.73 / 0.92, F10K 0.48 / 0.67, F100K 0.32 / 0.45.
- **Điểm đều sau tối ưu:** Tri-State nhanh hơn hoặc ngang Juhász ở mọi cấu hình. Laptop: 1.13–2.89 (dữ liệu thật), 1.01–1.07 (tổng hợp). c6i: 1.14–1.58 và 1.02–1.08.
- **Tại sao Tri ÷ Juh trên dữ liệu thật chênh nhiều giữa hai máy.** Ví dụ VNM điểm bám biên: Juhász 12.95 Mpts/s trên laptop nhưng 13.25 trên c6i, dù c6i chạy xung nhịp thấp hơn (3.47 so với 4.02 GHz) và encoder AVX-512 của phiên đó chậm (xem dưới). Bảng băm của Juhász lớn: 50 MB (VNM res 9), 101 MB (NOR), 403 MB (CAN). §12.3 đo được rằng thời gian của nó là thời gian chờ bộ nhớ. Giả thuyết là L3 54 MiB của Xeon giữ được phần lớn bảng, còn 16 MiB của laptop thì không. Chưa đo PMU trên c6i.

**Lưới con ở res thô (E4, F100K, mỗi ô biên vài trăm tới vài nghìn cạnh).** Engine hiện tại ÷ Pha 4–6 trên c6i (xung nhịp ổn định):

| res | ×, theo các khối lượng |
|---|---|
| 7 | ×3.5–4.0 |
| 8 | ×2.0–3.3 |
| 9 | ×1.2–2.5 |
| 10 | ×1.04–1.73 |
| 11–12 | ×1.00–1.33 |

Laptop cho cùng hình dạng (ví dụ cụm res 7 ×3.72). Trên toàn E4, c6i cho: bám biên ×1.07–3.71 (trung vị ×1.18), cụm ×0.98–4.03 (×1.03), đều ×1.00–3.54 (×1.01).

**Bộ nhớ ×1.000–1.072.** Mức cao nhất là F100K res 11: 5.55 so với 5.18 MB. Con số này **vượt mức «≤ ×1.04» ghi ở §12.2**, vì §12.2 chỉ đo res 10/12 và dữ liệu thật; res 11 chưa từng được đo. Cấu hình giống nhau thì kích thước giống nhau từng byte trên hai máy.

**Pareto theo res (E4, `fig10_pareto_*`).**
- **Định nghĩa.** Một cấu hình Juhász (res r) **bị trội** nếu có một res của Tri-State hiện tại vừa nhanh hơn hoặc bằng, vừa tốn bộ nhớ ít hơn hoặc bằng. Tri-State luôn sai 0, nên khi đó Tri-State tốt hơn trên cả ba mục tiêu. «Trội trong sai số đo» nới thông lượng thêm 5%.
- **Kết quả.** Trên 75 cấu hình Juhász (5 đa giác × 3 khối lượng × res):

  | | c6i | laptop |
  |---|---|---|
  | bị trội | 24 | 25 |
  | trội trong sai số đo | 2 | 2 |
  | không bị trội | 49 | 48 |

  Theo khối lượng (c6i): điểm đều 12 bị trội / 13 không; cụm 10 (+1 trong sai số) / 14; bám biên 2 (+1) / 22.

1. **Dữ liệu thật (VNM, NOR), điểm đều và cụm: Tri-State ở res thô nhất trội gần hết.**
   - Tri-State res 7 (VNM 1.06 MB, NOR 3.96 MB) vừa đúng tuyệt đối vừa nhanh hơn **mọi** res của Juhász: cả 8 cấu hình VNM (điểm đều + cụm) đều bị trội trên cả hai máy.
   - NOR res 7 của Juhász là ngoại lệ: nhỏ hơn (3.15 MB), đổi lại sai 0.062% (điểm đều) và 0.80% (cụm).
   - Để Juhász sai ≤ 0.1% trên VNM:
     - điểm đều cần res 9: 50 MB, 13.9 Mpts/s trên c6i, 9.9 trên laptop;
     - cụm cần res 10: 403 MB, 11.8 và 9.2 Mpts/s.

     Trong khi đó Tri-State res 7 sai 0, dùng 1.06 MB, chạy 21.4 / 20.5 Mpts/s trên c6i (27.5 / 26.4 trên laptop). Tức là bộ nhớ ít hơn 47–380 lần và nhanh hơn 1.5–2.9 lần.
2. **Đa giác tổng hợp (cỡ thành phố, bán kính ~5.5 km).**
   - Ở res 7–9, Juhász gần như không có ô trong (0.8–25 KB), nên rất nhanh và nhỏ nhưng sai 2.8–17% trên điểm đều. Các cấu hình này không bị trội: chúng đổi độ sai lấy tốc độ.
   - Khi Juhász xuống tới ~1% (res 10–12), Tri-State trội ở 6/9 cấu hình điểm đều: F1K res 10–12, F10K res 11–12, F100K res 12.
   - Ba ngoại lệ là F10K res 10 và F100K res 10–11. Ở đây Juhász (sai 0.51–1.29%, 98–786 KB) nhỏ hơn mọi res của Tri-State (F10K ≥ 499 KB; F100K ≥ 4.67 MB, chủ yếu là 100K cạnh).
   - Trong dải res 7–12, Juhász **không bao giờ** đạt ≤ 0.1% trên đa giác tổng hợp (tốt nhất 0.17–0.24% ở res 12, 6.29 MB). Trên cụm của F10K/F100K, nó cũng không đạt ≤ 1%.
3. **Điểm bám biên.**
   - Juhász sai 37–51% ở mọi res và không bao giờ xuống dưới 1%.
   - 22/25 cấu hình của nó không bị trội chỉ vì nhanh hơn mọi res của Tri-State (13–25 Mpts/s trên c6i), tức là nhanh nhưng sai gần một nửa.
   - Tri-State nhanh nhất ở res mịn nhất (res 12 với đa giác tổng hợp, res 8–9 với quốc gia), đạt 8–16 Mpts/s trên c6i và 11–21 trên laptop, và đúng tuyệt đối.
4. **Đối chiếu với luận điểm của bài báo** («cân bằng thời gian – độ chính xác tốt hơn Juhász»):
   - **Đúng khi độ chính xác là ràng buộc.**
     - Với mọi mục tiêu độ sai ≤ ~1% trên quốc gia thật, Tri-State vừa nhanh hơn vừa nhỏ hơn.
     - Juhász không đạt sai 0 ở res nào, và trên điểm bám biên luôn sai 40–50%.
   - **Không đúng khi chấp nhận sai vài %.** Khi đó Juhász ở res 7 nhanh hơn Tri-State tốt nhất ~1.2× trên điểm đều, và nhỏ hơn nhiều bậc.
   - **Trên điểm bám biên, Tri-State vẫn chậm hơn hoặc chỉ ngang Juhász ở nhiều cấu hình**, dù Juhász sai gần một nửa số điểm:
     - mọi đa giác tổng hợp: c6i 0.32–0.92, laptop 0.33–1.00;
     - USA / RUS / CAN: c6i 0.57–0.80, laptop 0.63–0.87;
     - trên c6i, nơi bảng băm vừa L3, còn cả CHL / IDN / NOR (0.84–0.96).

**Encoder AVX-512 trên c6i chậm hơn lần Pha 5b khoảng 16% (chưa rõ nguyên nhân).**
- **Hiện tượng.** So với `docs/results/avx512_c6i/` (cùng loại máy, phiên khác), các phương pháp dùng encoder H3 vector AVX-512 đều chậm hơn: Tri-State ×0.82–0.90 trên điểm đều (E1, E7), Juhász ×0.81–0.88 ở mọi khối lượng. Riêng Tri-State trên điểm bám biên ×0.96–1.03, vì phần lợi Stage 2 bù lại.
- **Những gì không đổi** (±3%): GEOS, R-tree, slab (vô hướng, AVX2, cả AVX-512), ground truth, các bản dùng encoder libh3, các bản ép AVX2.
- **Đã loại trừ.** Mã nguồn encoder AVX-512 (`src/h3_encoder_avx512.cpp`) và các header của nó không đổi từ 2026-10-03, tức trước cả hai lần chạy Pha 5b. Compiler, cờ biên dịch, kernel, microcode và canary (3.47 GHz) cũng giống lần trước.
- **Giả thuyết, chưa kiểm:** máy chủ vật lý khác hạ xung nhịp với lệnh FP64 512-bit nặng. Encoder dùng nhiều FMA đa thức, còn canary là chuỗi nhân số nguyên nên không thấy được việc này.
- **Hệ quả.**
  - So sánh trước/sau và Tri ÷ Juh trong phiên này vẫn đúng chiều, vì hai bên dùng cùng encoder. Có thể bị pha loãng nhẹ, vì phần chung chiếm tỉ lệ lớn hơn.
  - Số tuyệt đối AVX-512 thấp hơn §10.9.
  - AVX-512 ÷ AVX2 trên điểm đều E1 chỉ còn 1.08–1.09 (E7: 1.00–1.06), so với 1.27–1.31 ở §10.9, nên không đại diện.
- **AVX-512 với AVX2 trên điểm bám biên.** Bản ép AVX2 (engine hiện tại, `tristate_avx2`) nhanh hơn bản AVX-512 2–10% ở 12/13 cấu hình E3/E7; riêng F1K res 12, AVX-512 nhanh hơn 2%. Ở Pha 5b, AVX-512 nhanh hơn 1.04–1.21×. Phần chênh này khớp với độ chậm của encoder (USA: 7.7 ns mỗi điểm chênh, so với 8.3 ns encoder chậm đi trên điểm đều; CAN: 8.6 so với 10.1 ns). Nếu trừ phần đó, AVX-512 xấp xỉ AVX2 ở Stage 2, đúng như kết luận §10. Phép tách này chưa đo trực tiếp vì không chạy E6.

**Hạ tầng AWS và chi phí.**
- Cùng cách làm như §10.7: VPC 10.79.0.0/16 với subnet, IGW, route table, security group (cổng 22 chỉ mở cho IP của người chạy), key pair, gắn thẻ `Project=tdgg-pip-opt`.
- Instance `c6i.xlarge` On-Demand, volume gp3 40 GB `DeleteOnTermination`, IMDSv2. Có hẹn giờ tự tắt sau 4 giờ (instance-initiated shutdown = terminate) làm lưới an toàn chi phí.
- Instance chạy 16:46:18 → 17:26:49 UTC (≈ 41 phút; build, 87 test, benchmark 29 phút) ≈ **0.13 USD** theo giá niêm yết (không phải hóa đơn), cộng EBS và IPv4 công khai không đáng kể.
- **Đã dọn sạch** ngay sau khi tải kết quả:
  - instance đã terminate; volume tự xóa theo instance;
  - đã xóa security group, route table, IGW, subnet, VPC, key pair;
  - khóa `.pem` đã xóa ở cả Windows lẫn WSL.
- Kiểm tra lại (chỉ đọc) ở **cả 17 vùng** đang bật: không còn instance chưa hủy, volume, snapshot, Elastic IP hay NAT gateway. Ở `ap-southeast-1` cũng không còn VPC, subnet, IGW, security group hay key pair. Trên máy cục bộ không còn tiến trình đo hay theo dõi nào; Docker chỉ có container của dự án khác, đã dừng sẵn và không bị động tới.

**Đọc chung.**
- **Không đổi mặc định.** Trên toàn bộ E1/E3/E7, không cấu hình nào chậm đi ngoài dải nhiễu: điểm đều ×0.99–1.06.
  - Mức ~2% chậm ở CAN điểm đều thấy trong A/B §12.4 không hiện ra ở đây: laptop ×1.01, c6i ×1.00.
  - Phần lợi tập trung đúng nơi đã nhắm: điểm bám biên ×1.09–1.28 nói chung, và ô rất nhiều cạnh ×1.7–4.0 nhờ lưới con.
- **Khoảng cách trên điểm bám biên chưa đóng lại.** Tri ÷ Juh trung vị trên điểm bám biên chỉ tăng từ 0.65 lên 0.73 (c6i). Chi phí còn lại là mã hóa H3 (dùng chung với Juhász) cộng tầng C + D (§12.3); Juhász chỉ trả một lần tra bảng băm. Hướng 2c (sắp điểm theo ô) và giảm chi phí encoder là các hướng còn lại, chưa làm.
- **Giới hạn.**
  - Mỗi máy chạy một lần; laptop còn dao động ±5% giữa các phép đo.
  - Pareto chỉ có 5 đa giác và res 7–12 (VNM 7–10, NOR 7–9).
  - Không đo đa luồng hay join nhiều đa giác.
  - Nguyên nhân encoder AVX-512 chậm trên c6i chưa được kiểm chứng.

## 13. Benchmark chuẩn (kết quả cuối)

**Yêu cầu** (người dùng, 2026-10-06): thay cho nhiều bảng rời rạc, cần **một benchmark cố định** so độ chính xác và tốc độ của Tri-State với Juhász và 1–2 phương pháp cùng loại, kèm 1–2 bảng và biểu đồ. Báo cáo duy nhất: `docs/results/benchmark/README.md`. `docs/results/README.md` là trang mục lục, chỉ người đọc tới báo cáo đó trước.

**Định nghĩa (phiên bản 1, cố định; muốn đổi thì tạo phiên bản mới).**
- **Dữ liệu.** 7 quốc gia Natural Earth ở res như E7: VNM 9, NOR 9, IDN 8, CHL 8, USA 6, RUS 6, CAN 8 (4K–68K đỉnh).
- **Khối lượng.** 10M điểm đều trong hộp bao (seed 101) và 1M điểm sát biên (lệch 1e-3…1e-9°, gồm điểm trùng đỉnh và nằm trên cạnh; seed 102).
- **Bốn phương pháp.**
  - Tri-State, cấu hình mặc định.
  - Juhász, dùng cùng encoder H3 vector nên chỉ khác ở cấu trúc dữ liệu.
  - GEOS 3.13 PreparedGeometry: thư viện exact chuẩn của PostGIS / Shapely.
  - Slab theo x ở mức SIMD cao nhất của máy: cài đặt của dự án, không phải Simba.
- **Cách đo.** Ground truth chính xác cho mọi điểm, GEOS làm oracle thứ hai. Một luồng. Đo **xoay vòng** 5 lượt (`measure_rr`: mỗi lượt chạy cả 4 phương pháp, thứ tự xoay theo lượt), lấy lượt nhanh nhất. Nhờ vậy xung nhịp trôi rơi đều lên mọi phương pháp.
- **Bảng 2.** VNM res 7–10, 1M điểm đều và 1M điểm sát biên (seed 103/104); GEOS và slab là mốc không phụ thuộc res.

**Mã.**
- `phase5_bench bench bench_res` (`exp_bench`, `exp_bench_res`, `measure_rr`); phần ghi một hàng của `measure` tách thành `finish_row` để dùng chung.
- `python/report_benchmark.py` sinh `README.md`, 4 hình (`fig_b1_throughput`, `fig_b2_speed_accuracy`, `fig_b3_tradeoff_vnm`, `fig_b4_memory`, mỗi hình có bản nền tối) và `tables/`.
- `scripts/run_benchmark.sh` chạy tất cả bằng một lệnh, ~6 phút.

**Kết quả** (laptop Ryzen 5 PRO 7530U, AVX2, canary 3.91–4.04 GHz, 2026-10-06 02:08 UTC):
- **Độ chính xác.** Tri-State, GEOS và slab: 0 điểm sai trên toàn bộ 85M điểm đo của Tri-State, và 0 điểm khác GEOS. Juhász sai 0.008–0.20% trên điểm đều, 46–50% trên điểm sát biên.
- **So với phương pháp exact.** Tri-State nhanh hơn GEOS ×2.4–14.2 (trung vị ×8.5) và slab ×2.1–12.3 (trung vị ×3.6). Mức ×12.3 là slab ở Chile sát biên (1.4 Mpts/s, lặp lại ở ba phiên đo): phân dải theo x kém với đa giác hẹp theo kinh độ nhưng dài theo vĩ độ.
- **So với Juhász.**
  - Điểm đều: ×1.05–2.68 (trung vị ×1.53).
  - Điểm sát biên: ×0.64–1.51 (trung vị ×0.91). Tri-State nhanh hơn ở VNM, NOR, IDN; Juhász nhanh hơn ở CHL, USA, RUS, CAN nhưng sai 46–50% số điểm.
- **Đánh đổi theo res (VNM).**
  - Juhász giảm độ sai trên điểm đều 0.40% → 0.023% (res 7 → 10) bằng cách tăng bộ nhớ 1.57 → 403 MB; thông lượng tụt 24.0 → 7.7 Mpts/s.
  - Trên điểm sát biên, Juhász vẫn sai 43–50% ở mọi res.
  - Tri-State res 7 đúng tuyệt đối với 1.06 MB và 27.2 Mpts/s.
- **Bộ nhớ.** Juhász 6.3–403 MB, Tri-State 4.6–47 MB. GEOS (0.3–3.4 MB) và slab (0.15–2.4 MB) nhỏ nhất vì chỉ lưu cạnh.

**Đọc chung.**
- Trên dữ liệu thật, Tri-State là phương pháp **exact nhanh nhất** với khoảng cách lớn.
- So với Juhász, Tri-State nhanh hơn trên điểm đều và vẫn đúng tuyệt đối.
- Trên điểm sát biên, Tri-State chậm hơn Juhász ở 4/7 quốc gia; đó là cái giá của việc trả lời đúng gần một nửa số điểm mà Juhász trả lời sai.
- Để Juhász đến gần độ đúng của Tri-State thì phải tăng res, và khi đó nó vừa chậm hơn vừa tốn bộ nhớ hơn nhiều lần.
- **Giới hạn.** Một máy, một luồng. Thứ hạng giữa các phương pháp đã được kiểm lại trên Xeon AVX-512 ở §10 và §12.5. Juhász dùng libh3 gốc chỉ đạt 1.05–1.57 Mpts/s, tức encoder của dự án làm nó nhanh hơn 8–16 lần.
- **Ghi chú (2026-10-06, sau §14).** Số ở mục này là lượt 02:08 UTC với build không LTO; báo cáo của lượt đó (Bảng 1–2 đủ từng hàng) khôi phục ở `docs/results/archive/benchmark_s13_2026-10-06_0208/`, còn dữ liệu thô không còn (§14.4). Từ §14, `docs/results/benchmark/` là lượt đo lại với build LTO, có thêm Bảng 3 đa luồng, và `run_benchmark.sh` mất ~21 phút.

## 14. LTO mặc định và truy vấn đa luồng

**Yêu cầu** (người dùng, 2026-10-06): sau thử nghiệm Rust tách riêng (`pip_engine_rs/`), «tập trung vào bản C++»: đưa vào engine hai đòn bẩy mà thử nghiệm chỉ ra — (1) bật LTO mặc định, (2) truy vấn đa luồng — rồi đo trước/sau như các lần trước.

**Bối cảnh: thử nghiệm Rust** (`pip_engine_rs/results/README.md`).
- Bản port Rust (~2 200 dòng, cùng thuật toán, chỉ mục chép nguyên byte từ bản C++) cho 0 điểm sai trên 385M phép kiểm và encoder trùng từng ô.
- Rust nhanh hơn bản C++ build bằng g++ ×1.03 (trung vị). Khoảng cách đến từ việc cargo tối ưu xuyên module trong cả crate, không phải từ ngôn ngữ: bật LTO cho C++ thì tỉ số thành ×0.98.
- Đòn bẩy lớn hơn nhiều là đa luồng: ×3.5–6.4 ở 12 luồng ngay trong bản Rust.

### 14.1 LTO mặc định

**Cấu hình** (`CMakeLists.txt`):
- `option(PIP_ENABLE_LTO ON)`. Khi bật và không dùng sanitizer: `check_ipo_supported`, rồi `CMAKE_INTERPROCEDURAL_OPTIMIZATION_RELEASE ON`.
- Biến được đặt **sau** FetchContent, nên chỉ áp lên target của dự án (`pip_core`, `pip_datagen`, công cụ, test, module Python). libh3, GEOS, GoogleTest giữ nguyên cờ.
- g++-13 dùng `-flto=auto`, clang-17 dùng ThinLTO (`-flto=thin`, `llvm-ar-17`).
- Tắt khi bật sanitizer (bản ASan / UBSan không cần LTO).
- Tắt bằng `-DPIP_ENABLE_LTO=OFF`. `pip_engine_rs/bench/CMakeLists.txt` ghim cờ này theo từng biến thể để kết quả của thử nghiệm Rust tái lập được.

**Vì sao không đổi kết quả.**
- **Không gộp FMA.** Với LTO, phần sinh mã chạy ở bước link, nên `-ffp-contract=off` được truyền cả ở bước link. Mọi cận sai số của `orient2d` giả định không có phép gộp a·b+c.
- **Đa ISA.** Kernel AVX2 / AVX-512 nằm ở TU riêng, biên dịch với `-mavx2 -mfma` (+ cờ AVX-512); LTO giữ tùy chọn đích theo từng hàm.
  - Trình biên dịch chỉ inline hàm có tập lệnh con của hàm gọi. Vì vậy hàm nền có thể bị kéo vào kernel AVX2, nhưng kernel không bao giờ bị kéo vào đường nền chạy trước bước kiểm tra CPU.
  - Kiểm bằng Intel SDE giả lập CPU không có AVX (`-nhm`, chip-check) trên bản LTO: toàn bộ test chạy hết, 0 lệnh không hỗ trợ (§14.3).

**A/B** (`docs/results/opt4_lto/`, `scripts/run_lto_ab.sh`):
- Cùng mã nguồn, `build/` (LTO) so với `build-nolto/`, benchmark chuẩn `bench` (một luồng, 7 quốc gia). Hai bản chạy xen kẽ theo quốc gia, đổi thứ tự mỗi quốc gia.
- **Tri-State ×1.048** (trung vị LTO ÷ không LTO; điểm đều ×1.056, sát biên ×1.012). Juhász ×1.025, slab ×1.011.
- **GEOS ×1.011.** GEOS không LTO ở cả hai bản, nên làm mốc: phiên đo ổn định ở mức trung vị.
- Tỉ số từng quốc gia lệch vài % giữa hai tiến trình (×0.986–1.107), nên chỉ đọc trung vị. Cả hai bản 0 điểm sai.
- Giải thích phù hợp với số đo: đường nóng `TriStateIndex::batch_staged` gọi encoder ở TU khác (`h3_encoder.cpp`), và LTO cho phép tối ưu xuyên ranh giới đó. Đây là suy luận, chưa đo trực tiếp.

### 14.2 Truy vấn đa luồng

**Hàm nền** `pip::parallel_chunks(n, chunk, threads, f)` (`include/pip/core/parallel.hpp`):
- **Chia khúc động.** Một bộ đếm nguyên tử phát khúc tiếp theo cho luồng nào rảnh. Luồng gọi là worker 0 và cũng làm việc.
- **Mã worker.** `f(worker, begin, end)` nhận mã worker cố định theo luồng, nên mỗi luồng có vùng nhớ tạm riêng.
- **Ngoại lệ.** Ngoại lệ trong một worker dừng việc phát khúc và được ném lại ở luồng gọi sau khi join.
- **Số luồng.** `threads = 0` nghĩa là mọi luồng phần cứng. Không tạo được luồng thì chạy tiếp với số luồng đã có. n ≤ chunk thì chạy ngay trên luồng gọi.
- **Khúc mặc định** `kParallelChunk = 16384` điểm (~272 KB lon/lat/out), vừa L2 512 KB mỗi lõi của Zen 3.

**API C++.**
- `TriStateIndex::contains_batch_mt(lon, lat, n, out, threads = 0, chunk = kParallelChunk)`: mỗi khúc đi qua đúng pipeline `batch_staged`. Kết quả mỗi điểm không phụ thuộc cách chia, nên trùng từng bit với bản một luồng.
- **`PolygonJoin`: số luồng.** `Options::query_threads` (mặc định 1; 0 = mọi luồng phần cứng), ghi đè theo từng lần gọi bằng `join(..., threads)` / `contains(..., method, threads)`.
- **`PolygonJoin`: thứ tự kết quả.** `join` ghi kết quả mỗi khúc vào vector riêng rồi nối theo thứ tự khúc. Các cặp (điểm, đa giác) **và thứ tự của chúng** trùng bản một luồng.
- **`PolygonJoin`: bộ nhớ tạm.** Bộ đệm encoder và danh sách ứng viên cấp một lần mỗi luồng mỗi lần gọi.
- **`contains`.** Tri-State dùng `contains_batch_mt`; Exact và Juhász dùng `parallel_chunks`.
- **`JoinMetrics`.** Gộp từ các worker: `seconds_*` từng tầng là **tổng thời gian các luồng**, `seconds_total` là thời gian thực.

**Python và pipeline.**
- `PolygonIndex.build(..., query_threads=1)`, `join(lon, lat, *, threads=None)`, `contains(poly_id, lon, lat, method="tristate", *, threads=None)`, thuộc tính `query_threads`. Các truy vấn vẫn nhả GIL như trước.
- `python/pipeline.py`: `run(..., threads=1)`, CLI `--threads` (mặc định 0 = mọi luồng phần cứng).

**Benchmark** `phase5_bench bench_mt`:
- 7 quốc gia, 1 / 2 / 4 / 6 / 8 / 12 luồng, cả bốn phương pháp cùng sơ đồ chia khúc (`parallel_chunks`, 16384 điểm).
- GEOS mỗi luồng một `PreparedGeometry` + context riêng.
- Khối lượng như Bảng 1 (10M điểm đều, 1M điểm sát biên); đo xoay vòng 5 lượt cho từng số luồng.
- `results.csv` thêm cột `threads`; nối vào tệp schema cũ thì báo lỗi. Báo cáo thêm Bảng 3 và Hình 5 (`fig_b5_threads`).

**Không có thread pool.** Mỗi lần gọi tự tạo luồng (cỡ chục µs mỗi luồng). Không đáng kể khi lô ≥ 10^5 điểm; lô nhỏ hơn một khúc chạy một luồng.

### 14.3 Kiểm chứng (`docs/results/opt4_lto_mt_verification.txt`)

**Kết quả chạy test:**
- g++-13 có LTO: 93/93 test.
- clang-17 ThinLTO: 93/93.
- g++ + ASan + UBSan: 93/93, 0 báo cáo sanitizer.
- Python: `pip install -e .` + pytest 16/16.
- Intel SDE `-skx` (AVX-512), nhóm test SIMD + đa luồng: 37/37.
- Intel SDE `-nhm` (không AVX, chip-check), toàn bộ test: 92 đạt + 1 bỏ qua có chủ đích, 0 lệnh không hỗ trợ. Test bỏ qua là `Encoder.ScalarAndSimdBackendsAreBitIdentical`: không có backend SIMD để so.

**Test mới:**
- `tests/test_parallel.cpp`:
  - `Parallel.*`: mỗi chỉ số đúng một lần; một luồng chạy trên luồng gọi; mã worker gắn với một luồng; ngoại lệ ném lại ở luồng gọi.
  - `TriStateMt.MatchesSingleThreadAndGroundTruth`: đa giác fractal res 9, luồng {0, 1, 2, 5, 12} × khúc {300, 4096, 16384}.
- `PolygonJoin.MultiThreadedJoinIsIdenticalIncludingOrder`: cặp, thứ tự và metrics; `query_threads = 0`; `contains` với cả ba phương pháp.
- Python: `test_internal_threads_give_identical_output`; `pipeline.run(..., threads=0)` cho khung dữ liệu trùng bản một luồng.

### 14.4 Benchmark chuẩn đo lại: build LTO + Bảng 3 đa luồng

Lượt chuẩn của mục này: 2026-10-06 15:26 UTC — build LTO, `bench bench_res bench_mt`, ~19.5 phút, cắm sạc suốt lượt. Bảng 1–2 giữ nguyên định nghĩa phiên bản 1 (§13); Bảng 3 là phần thêm. Từ §15, lượt này nằm nguyên vẹn ở `docs/results/archive/benchmark_2026-10-06_1526_s14/` (dữ liệu thô, README, hình); `docs/results/benchmark/` là lượt đo lại của §15.

**Một luồng (Bảng 1–2; canary các hàng một luồng 4.05 GHz, 3.74–4.20):**
- **Độ chính xác.** Tri-State, GEOS, slab: 0 điểm sai trên toàn bộ 547M điểm đo của Tri-State (kể cả Bảng 3), 0 điểm khác GEOS.
- **So với phương pháp exact.** Tri-State ÷ GEOS ×2.4–14.0 (trung vị ×8.2); ÷ slab ×2.09–11.73 (trung vị ×3.36).
- **So với Juhász.** Điểm đều ×0.94–2.87 (trung vị ×1.77). Sát biên ×0.66–1.56 (trung vị ×1.12): Tri-State nhanh hơn ở VNM, NOR, IDN, CHL; Juhász nhanh hơn ở USA, RUS, CAN.
- **Bảng 2 và bộ nhớ** như §13. Juhász giảm độ sai 0.40% → 0.023% (res 7 → 10) với bộ nhớ 1.57 → 403 MB. Tri-State res 7 đúng tuyệt đối với 1.06 MB và 27.3 Mpts/s.

**So với §13** (khác phiên đo, nên chỉ so tỉ số giữa các phương pháp):
- Tri ÷ Juhász trung vị đổi từ ×1.53 / ×0.91 (§13) thành ×1.77 / ×1.12 (điểm đều / sát biên). LTO chỉ giải thích khoảng ×1.02 (A/B: Tri-State ×1.048, Juhász ×1.025).
- Phần còn lại là dao động giữa các phiên. Cùng ngày, các phiên không bị nhiễu cho:
  - điểm đều: ×1.65 (A/B, không LTO), ×1.69 (A/B, LTO), ×1.78 (phần Bảng 1 của lượt `_sleep`, đo trước lúc rút sạc), ×1.77 (lượt chuẩn);
  - sát biên: ×1.00, ×1.07, ×1.10 và ×1.12 theo cùng thứ tự.
- Phiên A/B chạy ở xung nhịp thấp hơn (canary 3.78 so với 3.98–4.07 GHz). Phù hợp với việc Tri-State thiên về tính toán còn Juhász thiên về truy cập bộ nhớ.
- Tỉ số với GEOS ổn định hơn nhiều: ×7.46–7.58 trên điểm đều ở cả bốn phiên.
- Kết luận của §13 giữ nguyên về hướng:
  - Tri-State nhanh hơn Juhász rõ trên điểm đều.
  - Trên điểm sát biên hai phương pháp ngang nhau (×0.9–1.1 tùy phiên), trong khi Juhász sai 46–50%.

**Đa luồng (Bảng 3, trung vị 7 nước; Mpts/s và ×so với một luồng của chính phương pháp đó):**

| Khối lượng, số luồng | Tri-State | Juhász | GEOS | Slab |
|---|---|---|---|---|
| điểm đều, 6 | 110 (×4.3) | 67 (×4.9) | 13.4 (×3.6) | 32 (×4.0) |
| điểm đều, 12 | 140 (×5.7) | 91 (×6.5) | 14.2 (×4.5) | 38 (×5.4) |
| sát biên, 6 | 52 (×3.8) | 66 (×4.6) | 6.4 (×3.8) | 12.1 (×3.9) |
| sát biên, 12 | 62 (×4.7) | 87 (×6.2) | 6.4 (×4.6) | 15.9 (×5.0) |

- **Ở 12 luồng.** Tri-State ÷ Juhász / GEOS / slab = ×1.59 / ×10.1 / ×3.43 trên điểm đều và ×0.94 / ×9.1 / ×3.60 trên điểm sát biên.
- **Khoảng cách theo số luồng.**
  - Với Juhász khoảng cách hẹp lại: điểm đều ×1.80 → ×1.59, sát biên ×1.19 → ×0.94 (1 → 12 luồng).
  - Với GEOS khoảng cách rộng ra: ×7.4 → ×10.1 trên điểm đều.
- **Juhász tăng tốc tốt hơn Tri-State.** Giải thích phù hợp với số đo, chưa đo trực tiếp:
  - Khi chạy toàn lõi, laptop hạ xung nhịp (canary các hàng nhiều luồng trung vị 3.54 GHz, thấp nhất 2.96).
  - Tri-State thiên về tính toán nên chịu trọn mức hạ đó.
  - Juhász chủ yếu chờ bộ nhớ nên ít bị ảnh hưởng, và SMT che bớt độ trễ của nó.
- **Độ lặp lại trong lượt.** Cùng cấu hình một luồng đo hai lần (Bảng 1 và hàng 1 luồng của Bảng 3) cho tỉ số trung vị ×0.98, khoảng ×0.75–1.08 trên 56 cặp. Vì vậy chỉ đọc trung vị 7 nước. Ví dụ NOR sát biên: phép đo một luồng của Bảng 3 gặp nhiễu, nên hệ số ở 2 luồng thành ×2.65.
- **Sát biên nhiễu hơn.** 1M điểm chỉ là 62 khúc: ở 12 luồng trần hiệu suất chia việc ~86%, mỗi lượt đo của Tri-State / Juhász chỉ ~12–16 ms.

**Sự cố khi đo.** Hai lượt chạy trước lượt chuẩn không dùng. Dữ liệu và README giải thích nằm trong `docs/results/archive/`:
- `benchmark_2026-10-06_disturbed/` (10:00 UTC): tác vụ nền làm chậm theo mức phụ thuộc bộ nhớ (Juhász −31…41%, Tri-State VNM −24%, GEOS −9%). Canary không bắt được; phát hiện nhờ đối chiếu với phiên A/B vừa chạy.
- `benchmark_2026-10-06_sleep/` (10:41 UTC): máy rút sạc rồi gập nắp, vào Modern Standby, rồi ngủ đông; lượt kéo dài 4 giờ 40 phút.
  - Phần đa luồng từ khoảng USA tới CAN đo bằng pin hoặc trong standby (canary 1.8–2.9 GHz).
  - Phát hiện qua thời gian chạy và nhật ký System của Windows (Kernel-Power 105 / 506 / 42).
- Lượt chuẩn: nhật ký Windows không có sự kiện ngủ, standby hay đổi nguồn điện trong suốt lượt.
- Quy tắc từ nay (ghi ở đầu `scripts/run_benchmark.sh`):
  - cắm sạc, mở nắp, không chạy việc nặng trong lúc đo;
  - sau mỗi lượt, đối chiếu với phiên trước và kiểm nhật ký nguồn điện.

**Dữ liệu thô của §13.** `scripts/run_benchmark.sh` ghi đè `docs/results/benchmark/`.
- Lượt đo lại đầu tiên đã thay `results.csv` / `bench_log.txt` của lượt §13 (02:08 UTC, build không LTO).
- Bản sao cuối trong thư mục WSL bị `sync_to_wsl.sh` (rsync --delete) xóa sau đó.
- **Báo cáo của lượt §13** (Bảng 1–2 đủ từng hàng) được khôi phục từ nhật ký phiên làm việc: `docs/results/archive/benchmark_s13_2026-10-06_0208/README.md`. Đây là căn cứ của các số trong §13. `results.csv`, nhật ký và hình của lượt đó không còn.
- Dữ liệu thô gần nhất của build không LTO là `docs/results/opt4_lto/results_nolto.csv` (chỉ Bảng 1, phiên A/B).
- Từ nay, trước khi đo lại phải chuyển lượt chuẩn cũ vào `archive/` (ghi ở đầu `scripts/run_benchmark.sh`).

**Giới hạn.**
- **Một máy.** Laptop 6 lõi / 12 luồng; mức tăng tốc đa luồng phụ thuộc giới hạn công suất và nhiệt khi chạy toàn lõi. Chưa đo đa luồng trên máy chủ (Xeon).
- **Không có thread pool**, như đã nêu ở §14.2.
- **Canary có điểm mù.** Nó chỉ đo xung nhịp lõi, không thấy tranh chấp cache / băng thông bộ nhớ hay máy ngủ. Cần đối chiếu giữa các phiên và kiểm nhật ký nguồn điện.
- **Lợi ích LTO mới đo với g++-13.** clang-17 ThinLTO chỉ được kiểm đúng (93/93), chưa đo tốc độ.

## 15. So sánh theo thước đo của Juhász (Fig. 3–5 của bài demo)

**Yêu cầu** (người dùng, 2026-10-07): bài demo của Juhász (SIGSPATIAL '26, `docs/Accelerating Point-in-Polygon Predicates via Algebraic.pdf`) đo bằng total latency, encode rate, vector matched, DGGS matched, join speedup qua Fig. 3–5; vì sao benchmark không dùng các chỉ số đó. Phạm vi người dùng chọn: đủ ba kịch bản của bài (on-the-fly, pre-indexed Level 1, Level 2); phía vector là GEOS C++ như hiện tại; chỉ dùng Natural Earth, không tải gì thêm.

**Vì sao trước đó không dùng.**
- Kế hoạch tái lập bài Tri-State quy định các cột đo theo RQ1–RQ4 (Mpts/s, FPR/FNR, bộ nhớ, thời gian dựng). Juhász chỉ là một phương pháp đối chứng; dự án cài lại *phương pháp* của ông (phủ ô theo tâm + hash-join), không dựng lại dashboard DuckDB + Python.
- Phần lớn chỉ số của bài đã có trong dữ liệu dưới tên khác: vector matched = `tp + fn`, DGGS matched = `tp + fp`, missed / extra = `fn` / `fp` (lâu nay báo thành FNR / FPR %), total latency = số điểm ÷ thông lượng. Thiếu thật sự: thời gian phủ ô trong total latency, encode rate trong benchmark chuẩn, hai kịch bản pre-indexed, dữ liệu kiểu của bài và bản đồ kiểu Fig. 4.

### 15.1 Định nghĩa (Bảng 4 của benchmark chuẩn, phiên bản 1)

**Ba pha đo riêng cho từng phương pháp:**

| Pha | Juhász | Tri-State | GEOS («vector») |
|---|---|---|---|
| encode | encoder vector của dự án; biến thể `juhasz_h3`: `latLngToCell` của libh3 như bài | cùng encoder vector | không có |
| cover | `polygonToCells` của libh3 (đúng hàm phía H3 trong dashboard của bài) + dựng bảng băm | `TriStateIndex::build` (bố cục Fast, mặc định) | `GEOSBuildArea` + prepare + một truy vấn để dựng chỉ mục lười |
| join | tra bảng băm theo cell id | bảng khối + kiểm exact ô biên (cần lon/lat) | `PreparedIntersects` từng điểm |

- **Kịch bản:** on-the-fly = encode + cover + join; Level 1 = cover + join; Level 2 = join. Ở Level 2 hình học của GEOS cũng coi như đã prepare sẵn.
- **Chỉ số:** encode rate = n ÷ encode; join speedup theo cách bài = thời gian cả truy vấn vector (GEOS cover + join) ÷ pha join của DGGS (bài: 8.7 s ÷ 0.015 s = 566×); thêm tốc độ so với GEOS đầu–cuối (on-the-fly) và ở Level 2.
- **Dữ liệu:**
  - urban (như Fig. 3–4): vùng đô thị London từ `ne_10m_urban_areas` (đa giác chứa −0.1276, 51.5072; 4 vòng, 1,685 đỉnh), 1M điểm hỗn hợp Gaussian 5 tâm bốc đều trong đa giác, σ = 0.12 × đường chéo hộp bao (seed 201), H3 res 9 và 10.
  - global (như Fig. 5): Brazil (43 vòng, 11,078 đỉnh) res 5 / 6 và Nam Phi (4 vòng, 2,203 đỉnh) res 6 / 7 — res thô / mịn chọn theo cỡ tập phủ ≈ 30K / ≈ 220K ô; lưới Fibonacci toàn cầu 100k / 1M / 5M điểm.
- **Cách đo:** mỗi pha lấy lượt nhanh nhất của nhiều lượt xoay vòng giữa các phương pháp; encode và join ở 1 và 12 luồng (`parallel_chunks`, khúc 16384), cover một luồng (cả ba bộ dựng đều một luồng), tối đa 3 lần dựng. Ground truth chính xác cho mọi điểm. Phần δ trong bộ dựng Tri-State (`estimate_delta_deg`) và phần `polygonToCells` trong cover của Juhász được đo tách.

### 15.2 Mã

- `tools/juhasz_bench.cpp` (target `juhasz_bench`): đo, ghi `results_juhasz.csv`, `juhasz_env.txt` và dữ liệu bản đồ `juhasz_map_*` (đa giác; mẫu điểm của Juhász theo loại tp / tn / fn / fp; khung zoom quanh ô lưới 0.02° dày lỗi nhất, vuông theo km, với biên các ô biên H3 gắn cờ «cover» / «gap»). Chế độ `probe POLY res...` chỉ đo bước phủ ô, dùng để chọn res.
- `JuhaszBaseline`: `h3_cover(poly, res)` (gọi `polygonToCells` cho từng phần: vòng ngoài và lỗ xác định bằng độ lồng chẵn-lẻ của các vòng), hàm dựng từ danh sách ô, `contains_batch_cells` (join với ô mã hóa sẵn).
- `benchmark/data_generator`: `fill_fibonacci_soa` (lưới Fibonacci toàn cầu, đều theo diện tích) và `make_urban_points` (hỗn hợp Gaussian quanh tâm trong đa giác).
- `tools/export_ne.py --at=LON,LAT --name TÊN`: lấy bản ghi chứa một điểm, cho lớp không có mã (vùng đô thị). `~/pip_data` có thêm `BRA`, `ZAF`, `LON_URBAN`.
- `python/report_juhasz.py`: Bảng 4a (đúng 5 chỉ số trên telemetry của bài), Bảng 4b (phân rã pha và ba kịch bản), các ý «Đọc Bảng 4» sinh từ số đo, Hình 6 (`fig_b6_pipeline_breakdown`, như Fig. 3), Hình 7 (`fig_b7_boundary_map`, như Fig. 4), Hình 8 (`fig_b8_global_scaling`, như Fig. 5). Màu ba pha dùng slot 3 / 6 / 7 của bảng màu chung, đã chạy bộ kiểm bảng màu ở cả nền sáng và tối.
- `scripts/run_benchmark.sh` chạy `phase5_bench bench bench_res bench_mt` rồi `juhasz_bench` trong cùng lượt (~20 phút).

### 15.3 Kiểm chứng (`docs/results/opt5_juhasz_metrics_verification.txt`)

- **Tập phủ:** tập ô của `polygonToCells` trùng tuyệt đối với tập Cin + ô biên có tâm trong đa giác của Tri-State, lệch 0 ô ở mọi cấu hình đo và probe (London res 9–10, Nam Phi res 5–8, Brazil res 4–6). Cài đặt Juhász của dự án vì vậy khớp với H3 gốc.
- **Test:** thêm `TriState.JuhaszH3CoverEqualsCenterInSetAndPreIndexedJoinAgrees` (đa giác có lỗ và hai phần, res 7–8; join với ô mã hóa sẵn bằng đường mã hóa + join), `DataGenerator.FibonacciLatticeIsGlobalAndEqualArea`, `DataGenerator.UrbanPointsAreDeterministicClustersAroundInteriorCenters`. g++-13 LTO 96/96, clang-17 96/96, ASan + UBSan 96/96 (0 báo cáo), pytest 16/16.
- **Trong lượt đo:** Tri-State và GEOS 0 missed / 0 extra ở mọi hàng; encoder vector trùng `latLngToCell` từng điểm; đường gộp (mã hóa + join một lượt) cho cùng kết quả với đường tách pha.

### 15.4 Kết quả (lượt chuẩn 2026-10-07 04:39 UTC; canary hàng một luồng 3.97 GHz)

Lượt này đo lại toàn bộ benchmark chuẩn (Bảng 1–4) trong một lượt; cắm sạc suốt lượt, nhật ký Windows không có sự kiện ngủ / standby. Bảng 1 khớp lượt §14: tỉ số mới ÷ cũ trung vị 0.98–1.01 cho cả bốn phương pháp.

**Bảng 4, một luồng (trích):**

| Kịch bản | Total latency on-the-fly: Tri-State / Juhász / Juhász·libh3 / GEOS | Missed / extra của Juhász | Join speedup (cách bài): Tri-State / Juhász |
|---|---|---|---|
| London res 9, 1M | 268 ms / 248 ms / 947 ms / 159 ms | 3,634 / 3,365 (vector matched 404,845; Juhász 404,576) | ×11.5 / ×10.9 |
| London res 10, 1M | 384 ms / 1.21 s / 1.96 s / 156 ms | 1,347 / 1,320 | ×12.2 / ×10.3 |
| Brazil res 6, 5M | 479 ms / 6.18 s / 9.18 s / 110 ms | 220 / 210 | ×2.97 / ×1.65 |
| Nam Phi res 7, 5M | 474 ms / 1.47 s / 5.04 s / 74 ms | 17 / 13 | ×1.78 / ×1.06 |

- **Hiện tượng của Fig. 4 tái hiện được:** tổng số điểm Juhász trả về gần khớp số thật (London res 9 lệch −269), nhưng tập điểm sai 3,634 + 3,365 điểm bù trừ nhau. Tri-State 0 / 0 ở mọi cấu hình.
- **Encode rate:** `latLngToCell` 1.3–1.8M ops/s một luồng (bài: 1.1M ops/s cho H3; libh3 mã hóa 1M điểm trong 0.72 s, khớp câu «under one second» của bài); encoder vector 38–43M ops/s, ×23–32.
- **Phủ ô chi phối on-the-fly:** `polygonToCells` 0.2 s (London res 9) tới 6.0 s (Brazil res 6), chiếm tới 99% total latency của Juhász và tăng ~×6 mỗi res (×5.6–6.2). Bộ dựng Tri-State 0.22–0.35 s, trong đó δ ~0.18 s không phụ thuộc đa giác. GEOS chỉ cần prepare 0.6–25 ms.
- **Một truy vấn đơn lẻ (on-the-fly): GEOS nhanh nhất ở cả 14/14 cấu hình** (GEOS ÷ phương pháp: Tri-State ×0.012–0.60, Juhász ×0.003–0.64; thấp nhất ở 100k điểm toàn cầu, nơi GEOS chỉ mất vài ms). Ước tính (chưa đo): nếu δ tính sẵn theo res, Tri-State nhanh hơn GEOS ở London res 9 (≈86 ms so với 159 ms); ở kịch bản toàn cầu GEOS loại phần lớn điểm bằng hộp bao còn DGGS phải mã hóa mọi điểm (riêng mã hóa 5M điểm đã 115–132 ms).
- **Level 2 (phần phủ / hình học dựng sẵn):** Tri-State nhanh hơn GEOS ở 14/14 cấu hình (×1.73–12.2), Juhász ở 11/14 (×0.95–10.8). Join của Juhász ÷ Tri-State ×1.06–2.02 (trung vị ×1.78): join của Tri-State nhanh hơn — join của Juhász ở đây là tra bảng băm từng điểm không prefetch, của Tri-State là pipeline lô có prefetch. Ở 12 luồng, Level 2 của Tri-State cho 1M điểm London mất 2.6 ms so với 30 ms của GEOS.
- **Join speedup theo cách bài:** Tri-State ×1.78–37.3, Juhász ×1.03–20.7 — xa con số 566× của bài vì (1) bài chỉ tính pha join, và (2) phía vector của bài là DuckDB `ST_Intersects`, ~0.11 triệu điểm/s, trong khi GEOS PreparedGeometry gọi trực tiếp ở đây đạt ~6.4 triệu điểm/s trên kịch bản đô thị.

**Đọc chung.** Đo theo đúng thước đo của bài, Tri-State giữ được điều bài nhắm tới — join nhanh sau khi đã dựng sẵn — mà không có sai số biên. Nhưng đo đủ các pha cho thấy chi phí dựng (phủ ô / chỉ mục) quyết định kết quả on-the-fly: với một truy vấn đơn lẻ, GEOS dùng trực tiếp nhanh hơn cả hai phương pháp DGGS; lợi thế của DGGS là ở Level 1–2, khi phần phủ được dùng lại nhiều lần. Phủ ô của Juhász ÷ bộ dựng Tri-State = ×0.91–18.5: ở res thô (London res 9, Nam Phi res 6) Tri-State chậm hơn 6–9% vì δ, ở res mịn nhanh hơn ×3.4–18.5 (Brazil res 6); δ (~0.18 s / lần dựng) là chi phí cố định có thể bỏ được.

**Giới hạn.**
- Không lặp lại nguyên cấu hình của bài: phía vector là GEOS C++ chứ không phải DuckDB `ST_Intersects`; London là vùng đô thị Natural Earth chứ không phải ranh giới OSM; độ rộng cụm Gaussian và res thô / mịn của bài không được công bố nên là lựa chọn của dự án; pipeline của bài qua Python / DuckDB, ở đây mọi pha là C++.
- Pha encode đo 1 và 12 luồng xen kẽ trong cùng vòng xoay (join đo riêng từng số luồng), nên số mã hóa một luồng có thể hơi thấp. 4/14 cấu hình (cuối lượt) có canary đầu và cuối lệch > 15% do phần 12 luồng làm máy hạ xung, như Bảng 3.
- Một máy (laptop AVX2). Chưa thử cache δ theo res: đó là thay đổi engine, chờ người dùng quyết định.
- Lượt chuẩn của §14 (2026-10-06 15:26 UTC) được chuyển nguyên vẹn vào `docs/results/archive/benchmark_2026-10-06_1526_s14/` trước khi đo lại, theo quy tắc mới.

## 16. Tối ưu kịch bản on-the-fly: thời gian dựng chỉ mục

Mục tiêu (người dùng chọn 2026-10-09): độ chính xác đã xong (0 lỗi), nên tối ưu tiếp theo là **thời gian**, bắt đầu từ kịch bản on-the-fly của §15 (mỗi truy vấn dựng chỉ mục lại từ đầu), nơi GEOS thắng 14/14 cấu hình. Ràng buộc cứng: chỉ mục và kết quả phải giữ nguyên (0 lỗi); mỗi thay đổi là một công tắc, đo A/B cùng phiên.

### 16.1 Phân rã thời gian dựng theo pha

`BuildStats::phase` (đồng hồ steady_clock giữa các pha, chi phí đo không đáng kể) + `n_raster_samples`, `n_cell_infos`; công cụ `tools/build_probe` (13 cấu hình: đa giác Bảng 4 + 7 quốc gia Bảng 1, bố cục Fast, lấy lần nhanh nhất của 3 lần dựng, canary 3.8–4.0 GHz):

| Pha | Đa giác Bảng 4 (London, BRA, ZAF; 210–370 ms) | Quốc gia ở res Bảng 1 (0.5–8.6 s) |
|---|---|---|
| δ = `estimate_delta_deg(res)` | **176–199 ms, 60–85%** (cố định, không phụ thuộc đa giác) | 2–35% |
| raster cạnh (pha 1: libh3 encode mẫu + `gridDisk` + `cellToBoundary`) | 13–74 ms | 23–30% (~1.5 µs/mẫu) |
| ô biên (pha 2: cạnh qua `EdgeXIndex`, tâm, mặt nạ 8×8) | 9–50 ms | 16–36% (~4.5–8.6 µs/ô biên; CHL cao nhất vì chỉ mục cạnh theo x) |
| loang Cin (pha 3: `gridDisk` mỗi ô Cin) | 8–62 ms | **22–55%** (~290–375 ns/ô Cin) |
| khối + dẹt hóa (pha 4–5) | < 2 ms | < 1% |

### 16.2 Bảng δ(res) tính sẵn (mặc định BẬT)

*(Từ §19: δ(res) và bảng này được thay bằng hộp chứng minh được cho từng ô; bảng, `delta_from_table` và `build_probe --estimate-delta / --print-delta` đã gỡ.)*

`estimate_delta_deg` tất định (seed 1, 20 000 ô, hệ số 2), nên `delta_deg_table(res)` lưu sẵn giá trị res 0..15 dạng hexfloat (sinh bằng `build_probe --print-delta`). Test `DeltaBound.TableMatchesEstimate` khẳng định bảng **trùng từng bit** với ước lượng lúc chạy (res 0..15; quick mode 3 res) — vì vậy chỉ mục dựng bằng bảng giống hệt chỉ mục cũ (số ô Cin / biên / fallback trùng ở cả 13 cấu hình). Công tắc `TriStateOptions::delta_from_table` (false = ước lượng như §1–§15), `build_probe --estimate-delta`.

A/B cùng phiên (ms, lần nhanh nhất của 3): London res 9 238 → **53** (×4.5), res 10 353 → 175; BRA res 5 237 → 61, res 6 330 → 165; ZAF res 6 208 → 32 (×6.5), res 7 294 → 115; quốc gia: VNM 1558 → 1399, USA 541 → 362, RUS 702 → 508; CAN 8.6 s không đổi (δ chỉ ~2%). Verification: 97/97 test (g++ LTO).

Ước tính on-the-fly Bảng 4 (chưa đo lại bằng `juhasz_bench`): London res 9 = mã hóa 24 + dựng ~53 + join 14 ≈ 91 ms < GEOS 159 ms; Brazil / Nam Phi toàn cầu vẫn chậm hơn GEOS vì pha **mã hóa 5M điểm toàn cầu** (115–132 ms) — GEOS loại phần lớn điểm bằng hộp bao.

### 16.3 Kiểm tra encoder trong đường truy vấn lô (batch_simple / batch_staged)

Người dùng đề nghị xem lại «cache encoder», `batch_simple` và `batch_staged`. Công cụ `tools/encoder_probe` (4M điểm, lượt nhanh nhất của 5, biến thể xoay vòng; ns/điểm, canary 3.9–4.1 GHz trừ dòng VNM đầu 3.4–3.6):

| | VNM 9 | USA 6 | CAN 8 | London 9 | BRA 5 | ZAF 6 |
|---|---|---|---|---|---|---|
| encode một lần gọi / theo khúc 256 (đều) | 29.1 / 29.1 | 27.2 / 27.2 | 28.5 / 28.2 | 25.3 / 25.0 | 25.6 / 25.8 | 25.9 / 25.5 |
| Staged / Simple (đều) | 51.8 / 47.6 | 36.6 / 37.2 | 61.7 / 65.6 | 36.3 / 41.0 | 38.0 / 41.3 | 34.7 / 36.2 |
| chỉ phần chỉ mục (cell id có sẵn), đều | 14.4 | 9.4 | 27.7 | 13.5 | 13.7 | 10.1 |
| encoder ÷ Staged: đều / toàn cầu | 56% / 77% | 74% / 75% | 46% / 70% | 69% / 78% | 68% / 77% | 73% / 78% |
| điểm Fibonacci toàn cầu nằm trong hộp bao | 0.25% | 31% | 4.0% | 0.00% | 4.1% | 1.1% |

Kết luận:
- **Không có chi phí cố định nào để cache** trong encoder: gọi theo khúc 256 điểm (như `batch_staged`) bằng gọi một lần (±1%). `make_kernel_params` / `FinishCtx` / bảng tĩnh là vài lệnh mỗi lần gọi, so với ~6.5 µs mã hóa mỗi khúc.
- `batch_simple` (Pha 3) không nhanh hơn `batch_staged` một cách nhất quán (±10%, tùy cấu hình); giữ Staged làm mặc định, không đáng tối ưu riêng Simple.
- **Encoder là 46–78% thời gian truy vấn**, mỗi điểm ~25–29 ns. Không có chi phí cố định nào để cache; muốn nhanh hơn phải giảm chính công việc của encoder (xem §16.4).

Ghi chú (2026-10-13): đã thử lưới thô Stage 0 đặt trước encoder (bỏ qua mã hóa cho điểm ở ô chắc chắn trong / ngoài): điểm đều ×5.9–7.4, nhưng chậm 5–10% trên điểm sát biên và là bộ lọc hộp bao ngoài cấu trúc DGGS (GEOS / Juhász cũng đặt được), nên bị gỡ khỏi codebase; lượt đo nằm trong `docs/results/history.zip` (`archive/benchmark_2026-10-13_1530_stage0_thu/`).

### 16.4 Encoder: ba cải tiến nhỏ, một thử nghiệm không có tác dụng

Phân rã encoder trên khúc 512 điểm (`encoder_probe --stages`, AVX2, ns/điểm, trung bình VNM 9 / USA 6 / CAN 8 / BRA 5, điểm đều và toàn cầu): front end (lượng giác + chiếu + làm tròn lục giác) **15.4**, vòng chữ số vector **3.0**, hoàn tất ô (ô gốc + xoay, vô hướng) **7.5**, tổng **25.9**.

Đã làm (A/B xen kẽ cùng phiên giữa binary cũ và mới, 3 lượt, nhất quán):
1. **Tìm mặt gần nhất theo 10 cặp đối cực** (`h3_encoder_kernel.hpp`, `kAntipode`): 20 tâm mặt đi thành 10 cặp (c, −c), nên max trên 20 giá trị v·c_f = max trên 10 cặp của |v·c_p|, mặt thắng là đại diện hoặc đối cực tùy dấu. 10 tích vô hướng thay vì 20. Tâm mặt trong bảng libh3 chỉ là âm bản của nhau đến ~1e-16 (không từng bit), nên `best` có thể lệch ≤ 1 ulp, nằm trong ngân sách Ka của dải bảo vệ; điểm gần hòa / gần biên ô vẫn rơi về libh3 nên kết quả cuối vẫn trùng libh3 (test hiện có so với libh3 trên hàng triệu điểm ngẫu nhiên và đối kháng; test mới `Encoder.FaceCentersAreAntipodalPairs` khẳng định cấu trúc cặp). Front end 15.4 → 14.0.
2. **Cache hằng số theo res** (`KernelParams`, `FinishCtx` thành thành viên của `H3VecEncoder`, tính một lần ở constructor thay vì mỗi lần gọi `run_kernel` / `encode`), **bỏ đếm thống kê khi `stats == nullptr`**, và **front end ghi đầu ra dạng vector** (`V::store_i32` + một từ cờ ghép từ bảng `kMaskBytes` thay vì vòng vô hướng theo từng lane): front end 14.0 → 13.5, encode 24.8 → 24.0.

Tổng: encode **25.9 → 24.0 ns/điểm (−7.5%)**, front end −12%. Đầu-cuối `contains_batch` (một luồng, `encoder_probe`): điểm đều 41.7–43.7 → 39.8–40.1 ns (−5%), điểm toàn cầu 33.7–35.3 → 31.7 ns (−6%); phần chỉ mục (không encoder, `cells_only`) không đổi (15.0 vs 14.8).

Đã thử, KHÔNG có tác dụng, đã gỡ: gộp ba lần tra bảng ô gốc (ô gốc, số lần xoay, cờ ngũ giác) thành một lần đọc `uint16` trong `finish_cell`: 23.9 → 23.9 ns.

Về `batch_staged` / `batch_simple`: gọi encoder theo khúc 256 điểm bằng gọi một lần (§16.3); phần chỉ mục của `batch_staged` ~15 ns/điểm, phần lớn là chờ bộ nhớ ở bảng khối (thuc − xep = 3–8 ns); không tìm thấy việc thừa đo được. `batch_simple` (Pha 3) chậm hơn `batch_staged` 5–7% (42.1–43.1 vs 39.8–40.1 ns), không có đường sản xuất nào gọi nó (chỉ ablation), nên không tối ưu riêng.

Còn lại (chưa làm): hoàn tất ô 7.5 ns (30% encoder): xoay chữ số theo bảng 9 bit mỗi cụm; vector hóa phép tra ô gốc + xoay bằng gather có thể cắt ~3–4 ns nhưng đụng vòng chữ số của cả ba backend (AVX-512 chỉ kiểm được dưới SDE).

### 16.5 Loang vùng Cin theo khối (`FloodMode::Blocks`, mặc định)

Loang vùng Cin từng ô (gridDisk + 6 phép tra băm mỗi ô, ~375 ns / ô Cin) chiếm 22–55% thời gian dựng đa giác lớn. `flood_interior_blocks` (`include/pip/dggs/interior_flood.hpp`, `src/interior_flood.cpp`) làm theo khối 49 ô (con của tổ tiên res−2, đơn vị của `CellBlockTable`): khối có ô biên / Fallback («lẫn») chia các ô còn lại thành thành phần liên thông trong khối (bảng kề nội khối, mặt nạ 49 bit) và mỗi thành phần một PiP chính xác ở tâm; khối không có ô đặc biệt («thuần») liên thông toàn bộ nên một PiP cho cả khối, và khối thuần ở trong được tìm bằng BFS trên các khối thuần kề nhau xuất phát từ khối thuần kề một khối lẫn. 12 khối có tổ tiên ngũ giác xử lý từng ô (`cellToChildren`). Giả định cấu trúc H3, **kiểm toàn cầu** ở res 2–5 trong `InteriorFlood.GlobalAssumptionsHold` (mọi ô, mọi cặp ô kề; > 2.2 triệu cặp ở res 5): (1) hai ô kề nhau thuộc hai khối khác nhau thì tổ tiên của chúng cách đúng 1 vòng; (2) quan hệ kề giữa các ô con trong một khối giống hệt nhau với mọi tổ tiên lục giác (một mẫu, 240 cặp có hướng).

Kết quả GIỐNG HỆT loang từng ô (`FloodMode::Cells`, giữ làm bản tham chiếu): test so sánh tập Cin, số ô biên / Fallback / khối và bộ nhớ trên đa giác sao có lỗ (res 2–9), bờ biển fractal, đa giác rộng 6° và 50°, sát antimeridian, sát cực, bé hơn một khối và bao quanh từng ô ngũ giác. Trên 13 cấu hình thật, số ô Cin / biên / Fallback trùng. Pha loang (ms, cùng phiên): CAN 8 4009 → 527, NOR 9 1689 → 198, VNM 9 792 → 69, IDN 8 646 → 74, CHL 8 342 → 57, London 10 58 → 6.

### 16.6 Raster cạnh, mặt nạ Stage 1 và center_in

Bốn thay đổi trong `TriStateIndex::build`, mỗi cái cho kết quả giống hệt cài đặt trước (test độc lập `tests/test_builder_exactness.cpp`):
1. **Mã hóa mẫu cạnh bằng encoder vector** theo từng cạnh (id giống hệt `latLngToCell`; trước đây gọi libh3 từng mẫu, ~13% thời gian dựng theo gprof).
2. **Bộ nhớ đệm theo cạnh** (64 ô gần nhất): ô đã xét với cùng một đoạn cho cùng kết quả (hoặc đã là ô biên / Fallback, hoặc không giao) nên bỏ qua là loại trừ chính xác; giảm các phép `segment_intersects_rect` lặp (40.6M lần trước đó).
3. **Mặt nạ Stage 1**: chỉ thử các tiểu ô 8×8 mà hộp bao của cạnh (± biên an toàn m) có thể chạm; các tiểu ô không chạm cạnh nào và kề nhau (4 hướng) chồng nhau một dải 2m nên hợp của chúng là một vùng liên thông không giao biên đa giác ⇒ cùng trạng thái, mỗi thành phần chỉ cần một `contains` (trước đây một phép cho mỗi tiểu ô, 15.8M lần). Test so mặt nạ `m_in` / `m_out` với cài đặt vét cạn cũ (sao chép nguyên văn vào test) trên mọi ô biên của 8 cấu hình.
4. **`center_in`** của ô biên lấy từ `BBoxEdgeSet::contains` (tập cạnh của hộp ô, chính xác và bao gồm biên; tâm nằm trong hộp) thay cho PiP toàn đa giác (~138 cạnh mỗi phép ở CAN); test so với `AcceleratedPip::contains` trên mọi ô biên.

Công cụ: `tools/build_probe` (phân rã thời gian dựng theo pha, `--flood-cells`, `--estimate-delta`, `--print-delta`), `tools/encoder_probe` (`--stages`).

### 16.7 Thời gian dựng chỉ mục: tổng kết (ms, một luồng, ~4.0 GHz, lần nhanh nhất của 3)

Cột «trước §16» = bảng δ ước lượng lúc dựng + loang từng ô + raster / mặt nạ / center_in cũ (lượt `build_probe` đầu tiên của §16.1). Cột «δ tính sẵn» = §16.2 riêng. Cột «sau» = §16.2 + §16.5 + §16.6.

| Cấu hình | trước §16 | + δ tính sẵn (§16.2) | sau (+ §16.5, §16.6) | tăng tốc toàn phần |
|---|---|---|---|---|
| London 9 | 238 | 53 | **26** | ×9.2 |
| London 10 | 353 | 175 | **66** | ×5.3 |
| Brazil 5 | 237 | 61 | **28** | ×8.5 |
| Brazil 6 | 330 | 165 | **56** | ×5.9 |
| Nam Phi 6 | 208 | 32 | **12** | ×17.3 |
| Nam Phi 7 | 294 | 115 | **34** | ×8.6 |
| VNM 9 | 1558 | 1399 | **374** | ×4.2 |
| NOR 9 | 4372 | 3930 | **1634** | ×2.7 |
| IDN 8 | 2112 | 1850 | **736** | ×2.9 |
| CHL 8 | 1609 | 1425 | **722** | ×2.2 |
| USA 6 | 541 | 362 | **161** | ×3.4 |
| RUS 6 | 702 | 508 | **207** | ×3.4 |
| CAN 8 | 8598 | 8615 | **2794** | ×3.1 |

Số ô Cin / biên / Fallback giống hệt trước ở cả 13 cấu hình. Pha còn lại của CAN 8 (2794 ms): raster cạnh 1035, ô biên 1217, loang 490; phần lớn của raster / ô biên là `cellToBoundary` (hộp ô, ~13% theo gprof) và truy vấn tập cạnh theo x (62 cạnh mỗi ô ở CAN).

### 16.8 Benchmark chuẩn sau §16 (lượt cuối 2026-10-13 18:28 UTC, sau §16.9; canary 4.04 GHz một luồng, 3.68 nhiều luồng; nhật ký Windows sạch)

0 điểm sai của Tri-State / GEOS / slab, 0 điểm khác GEOS. So với lượt §15 (2026-10-07; canary 3.97 / 3.53; lượt đó nằm trong `history.zip`, `archive/benchmark_2026-10-07_0439_s15/`), trung vị 7 nước:

| | §15 | §16 |
|---|---|---|
| Tri-State, điểm đều, một luồng (Mpts/s) | 24.3 | 28.8 |
| Tri-State, điểm sát biên, một luồng (Mpts/s) | 15.2 | 15.6 |
| Tri ÷ Juhász, điểm đều / sát biên | ×1.71 / ×1.09 | ×1.77 / ×1.22 |
| Tri ÷ GEOS, điểm đều / sát biên | ×7.3 / ×8.7 | ×7.8 / ×9.0 |
| Tri ÷ slab, điểm đều / sát biên | ×2.96 / ×4.20 | ×3.31 / ×4.28 |
| 12 luồng, điểm đều / sát biên (Mpts/s) | 144 / 68 | 167 / 71 |
| On-the-fly: GEOS nhanh hơn Tri-State | 14/14 cấu hình | 12/14 (Tri-State thắng ở London res 9 và 10) |

Đọc kết quả, thẳng thắn: (1) hai lượt của cùng một mã (bản 17:04, trước §16.9, và bản này) lệch nhau ~5% ở điểm đều (27.5 vs 28.8) và ~7% ở Tri ÷ Juhász sát biên (×1.14 vs ×1.22), nên độ nhiễu giữa các lượt cỡ 5–10% (§14) và mức tăng truy vấn đo được trên benchmark chuẩn (+18% điểm đều, +3% sát biên) lớn hơn phần các phép đo vi mô giải thích được (encoder −12% thời gian, chiếm ~60–70% thời gian truy vấn điểm đều ≈ +8–9% thông lượng); chỉ nên tin cỡ +8–10% ở điểm đều và không đổi ở điểm sát biên (nơi encoder chỉ chiếm một phần). (2) Bộ dựng nhanh hơn ×2–5 (§16.7), kéo on-the-fly từ thua GEOS ở mọi cấu hình sang thắng ở 2/14 (đô thị London); kịch bản toàn cầu (5M điểm Fibonacci) vẫn thua GEOS vì phải mã hóa mọi điểm trong khi GEOS loại phần lớn bằng hộp bao. (3) Điểm sát biên vẫn là chỗ Tri-State chậm hơn Juhász ở USA, RUS, CAN và chưa được cải thiện đáng kể; ở 12 luồng Juhász co giãn tốt hơn (×7.0 vs ×5.9 điểm đều, ×6.3 vs ×4.7 điểm sát biên).

### 16.9 Đẩy tiếp (2026-10-14): chẩn đoán bằng bộ đếm phần cứng

`encoder_probe --stages` nay in thêm chu kỳ / lệnh / nhánh đoán sai mỗi điểm (PMU) cho từng pha. Phát hiện: pha «hoàn tất ô» (7–8 ns) tốn **115–125 lệnh / điểm với IPC ≈ 4.5 và gần như không đoán sai nhánh** (0.05–0.34 / điểm) ⇒ bị chặn bởi số lệnh. Mã máy (`g++ -O3 -S`) cho thấy `finish_cell` là một lệnh call thật cho từng điểm và gọi tiếp `rotate_digits` tới ba lần.

1. **Ép inline `finish_cell` / `rotate_digits`** vào vòng của `encode` (`finish_cell_inl`, `[[gnu::always_inline]]`; bản có biểu tượng giữ cho test / công cụ): 115–125 → 96–107 lệnh / điểm; hoàn tất ô −1 ns; encode −4% (23.8–24.4 → 23.0–23.2 ns, 3 lượt xen kẽ).
2. **Front end quảng bá thay gather** khi cả vector cùng một mặt (`h3_encoder_kernel.hpp`): 6 gather bảng P/Q chỉ cần khi các lane khác mặt; dữ liệu có tính cục bộ cho cả vector cùng mặt. Điểm đều: front end 13.4–13.6 → 12.8–13.1 ns (−2%); điểm toàn cầu (khác mặt) trung tính (13.4–13.5 → 13.2–13.5). Kết quả giống hệt từng bit (cùng giá trị bảng).
3. **`BBoxEdgeSet::add_edge`: đường tắt theo hộp bao y** (cạnh nằm hẳn dưới hộp: bỏ; hẳn trên hộp: thẳng tới parity, tách `add_parity`): cùng kết quả với các phép thử chính xác (điểm (xs, ymax) nằm dưới / trên đường thẳng của cạnh nên `side` có dấu xác định); pha ô biên −6–10% (CAN 1217 → 1115 ms, NOR 652 → 580, CHL 403 → 361). Test: `BuilderExactness`, `BBox*`.

Tổng encode sau §16.4 + §16.9: 25.9 → ~22.7 ns/điểm (−12%).

Đã xem xét, KHÔNG làm: (a) loại bớt `cellToBoundary` (~25% bộ dựng theo gprof, 3.5M lần `_hex2dToGeo` cho CAN) bằng cận hình học từ tâm ô: chỉ cắt ~9% và đòi một cận mới phải kiểm toàn cầu; (b) vector hóa xoay chữ số (shuffle theo byte / `pdep`) cho ~3 ns: đụng cả ba backend, AVX-512 chỉ kiểm được dưới SDE; (c) tìm mặt thứ hai chỉ trên 3 mặt kề thay vì theo dõi `second` qua cả 10 cặp: cần thêm gather; (d) tính cờ «hòa mặt» từ sin r: 40% điểm rơi về libh3.

## 17. Tri-State phân cấp: lưới thô theo khối

Mục tiêu (người dùng, 2026-10-14): cải thiện **đáng kể** hiệu năng và thời gian bằng các phương pháp **cùng cơ sở lý thuyết** với Tri-State (phân loại ô trong / ngoài / biên rồi trả lời ngay điểm ở ô chắc chắn), không phải bộ lọc ngoài cấu trúc DGGS như Stage 0 đã bị gỡ ở §16.3. Ràng buộc cứng giữ nguyên: kết quả của mọi điểm giống hệt truy vấn phẳng (§1–§16) và đúng exact; mỗi thay đổi là một công tắc (`TriStateOptions::coarse`, `TriStateIndex::set_coarse`, `--no-coarse` của công cụ đo).

### 17.1 Các phương pháp cùng cơ sở lý thuyết và điểm còn thiếu

| Phương pháp | Ý tưởng | Quan hệ với Tri-State |
|---|---|---|
| Žalik & Kolingerová, *A cell-based point-in-polygon algorithm suitable for large sets of points*, Computers & Geosciences 27(10), 2001, tr. 1135–1145 | lưới đều, nhãn mỗi ô trong / ngoài / biên; điểm ở ô trong hoặc ngoài trả lời ngay, chỉ ô biên cần thử cục bộ | chính là Tri-State một mức (§1–§16, ô H3 thay ô vuông) |
| Google S2: `S2RegionCoverer` (covering và *interior covering* là tập ô **nhiều cấp** của cùng lưới phân cấp), `S2ShapeIndex` | ô lớn cho vùng đồng nhất, ô nhỏ chỉ ở biên | Tri-State dùng **một** res cho mọi ô |
| ACT, Kipf và cộng sự, *Adaptive Main-Memory Indexing for High-Performance Point-Polygon Joins*, EDBT 2020 (doi 10.5441/002/edbt.2020.31) | xấp xỉ đa giác bằng quadtree các ô, lưu trong radix tree; «true-hit filtering» tránh phép hình học ở hầu hết điểm | cùng ý «ô thô cho vùng trong / ngoài», cùng cơ sở phân cấp |
| Raster Intervals, Georgiadis và cộng sự, SIGMOD 2023 (doi 10.1145/3588716) | xấp xỉ raster đầy / một phần / rỗng, loại sớm trước phép chính xác | cùng ba trạng thái |

Điểm chung và điều Tri-State §1–§16 còn thiếu: **nhiều mức phân giải**. Với một res, mọi điểm phải mã hóa đến ô mịn nhất, và encoder chiếm 46–78% thời gian truy vấn (§16.3), trong khi 86–99% điểm đều nằm sâu trong vùng đồng nhất (cách biên đa giác nhiều ô). Mức thứ hai ở đây là **khối** (ô res−2, chính là đơn vị 49 ô con của `CellBlockTable`) nên không thêm cấu trúc dữ liệu lạ: raster 2 bit mỗi ô thô, dựng từ bảng khối đã có.

### 17.2 Lưới thô: định nghĩa và tính đúng

**Định nghĩa.** Mỗi mặt icosahedron có lưới hex2d của riêng nó ở mỗi res; lưới res−2 là lưới con chỉ số 49 của lưới res (cùng hướng, cùng gốc, bước lưới lớn gấp 7 lần). Với ô thô K = (mặt f, I, J) gọi R(K) là K và 6 láng giềng của nó (hệ ij của libh3: (±1, 0), (0, ±1), ±(1, 1)). Trạng thái của K:
- `kOut` nếu cả 7 khối trong R(K) đều VẮNG trong bảng khối (không có ô Cin, ô biên, ô Fallback nào);
- `kIn` nếu cả 7 khối đều ĐẦY (49 ô Cin);
- `kMixed` còn lại.
Điểm có ô thô `kOut` / `kIn` được trả lời ngay là 0 / 1; điểm còn lại đi tiếp đường §1–§16 nguyên vẹn.

**Bổ đề (khối của ô mịn nằm trong vòng-1 của ô thô).** Gọi p là điểm, F ô mịn chứa p, B khối (tổ tiên res−2) của F, K ô thô gần nhất (hex Voronoi) của vị trí p' với |p' − p| ≤ e (đơn vị bước lưới mịn). Khi đó B ∈ R(K) nếu e < 3.85. *Chứng minh.* Lưới aperture-7: ô cha của một ô con là ô thô mà «hoa» 7 ô (ô tâm + 6 láng giềng) của nó chứa ô con (`_upAp7` làm tròn từng tọa độ ij; kiểm: cả 6 láng giềng của gốc đều về cha (0, 0)), nên tâm cha cách tâm con ≤ 1 bước của con; hai cấp (bước của res−1 là √7): tâm B cách tâm F ≤ 1 + √7 ≈ 3.65. Tâm F cách p ≤ 1/√3 ≈ 0.58, p' cách p ≤ e, và p' cách K ≤ 7/√3 ≈ 4.04 (bán kính phủ của lưới bước 7). Vậy |B − K| ≤ 3.65 + 0.58 + e + 4.04 = 8.27 + e, còn khoảng cách giữa hai điểm khác nhau của lưới bước 7 chỉ có thể là 0, 7, 7√3 ≈ 12.12, 14, …; 8.27 + e < 12.12 ⇔ e < 3.85 nên B = K hoặc là một láng giềng của K. ∎ Hệ quả: `kIn` ⇒ khối của ô mịn đầy ⇒ ô mịn là Cin ⇒ truy vấn phẳng trả 1; `kOut` ⇒ khối vắng ⇒ truy vấn phẳng trả 0. Kết quả giống hệt truy vấn phẳng (vốn bằng exact) mà không cần biết gì thêm về hình học.

Bổ đề chỉ cần vị trí **xấp xỉ** (e < 3.85 đơn vị ô mịn): pass lưới thô chạy bằng float32 (§17.3) với sai số vị trí ≲ 9·10⁻⁷·S đơn vị (S = hệ số tỉ lệ của res), tức < 0.3 đơn vị ở res ≤ 12 (`kCoarseMaxRes`); res cao hơn không dùng lưới thô.

**Biên mặt icosahedron.** Quan hệ khối ↔ (mặt, I, J) chỉ duy nhất khi các khối quanh điểm có tâm cùng mặt với điểm (khối ở sát biên mặt có thể có biểu diễn ở hai mặt, ô ngũ giác nằm ở 12 đỉnh). Vì vậy điểm chỉ được tra lưới thô khi cách biên mặt ít nhất `kCoarseSeamUnits = 8` đơn vị hex2d của res. Cách đo rẻ: mặt tốt thứ hai của mọi điểm luôn là một mặt KỀ (kiểm 900 000 điểm gồm sát biên và sát đỉnh: 0 ngoại lệ), hai tâm mặt kề nhau cách dây cung 0.7136 và biên chung nằm trên mặt phẳng v·(c_f − c_g) = 0, nên khoảng cách góc θ tới biên thỏa best − second = 0.7136·sin θ và khoảng cách trên mặt phẳng gnomonic ≥ S·sin θ đơn vị: cờ «tra được» là best − second > 0.7137·8 / S. Ngưỡng 8 đơn vị lấy dư: lý thuyết cần 1 + √7 + 1/√3 ≈ 4.2 (tâm khối cách điểm), thực nghiệm (res 9, 120 000 điểm sát biên mặt và 120 000 điểm sát đỉnh mỗi dòng, hạ ngưỡng bằng `set_coarse_seam_units`) cho thấy quan hệ vòng-1 đúng ở MỌI ngưỡng còn biểu diễn khối (`cell_face_ij`) chỉ sai khi điểm quá sát biên:

| biên an toàn (đơn vị ô mịn) | 1 | 2 | 3 | 4 | 6 | **8 (mặc định)** | 12 |
|---|---|---|---|---|---|---|---|
| vi phạm vòng-1 (sát biên mặt \| sát đỉnh) | 0 \| 0 | 0 \| 0 | 0 \| 0 | 0 \| 0 | 0 \| 0 | **0 \| 0** | 0 \| 0 |
| sai biểu diễn khối (sát biên mặt \| sát đỉnh) | 1709 \| 1425 | 310 \| 50 | 31 \| 0 | 0 \| 0 | 0 \| 0 | **0 \| 0** | 0 \| 0 |

(res 6 và 12 cho cùng dạng: sai ở ≤ 2–3 đơn vị, sạch từ 4.)

**Dựng.** `CoarseRaster::build` (phụ thuộc duy nhất vào bảng khối cuối cùng): với mỗi khối, `cell_face_ij(khóa)` (đảo của ghép chữ số: `_h3ToFaceIjk`; khóa khối là ô con GIỮA nên tọa độ mịn của nó = 7 × tọa độ ô thô) cho (mặt, I, J); mỗi mặt một cửa sổ chữ nhật (hộp bao các khối + 2 ô đệm, đệm luôn `kOut`, tọa độ ngoài cửa sổ được kẹp vào đệm nên tra cứu không rẽ nhánh); raster tạm 1 byte mỗi ô (vắng / đầy / một phần) rồi trạng thái mỗi ô thô từ 7 ô quanh nó, đóng gói 2 bit. Cửa sổ tổng quá 8M ô thì không dựng (chỉ mục chạy phẳng). Chi phí: pha `coarse` của `BuildStats` (VNM 9: 23 ms trên 374 ms; CAN 8: 100 ms trên 2.8 s; London: < 1 ms).

### 17.3 Truy vấn

`TriStateIndex::batch_staged` gọi `H3VecEncoder::encode_coarse` thay cho `encode` (khúc 256 điểm):
1. **Pass 1 (float32, 8 lane AVX2; máy AVX-512 dùng chung vì đều có AVX2)** `coarse_kernel` (`h3_coarse_kernel.hpp`): lượng giác (đa thức Cephes sinf / cosf), mặt gần nhất theo 10 cặp đối cực, chiếu gnomonic, tọa độ hex2d ÷ 7, làm tròn lục giác, rồi **tra luôn raster** (chỉ số ô tính bằng float, chính xác vì mọi số nguyên < 2^24; một lệnh gather 32 bit cho từ 2 bit) và ghi kết quả 0/1 của điểm đã giải quyết cùng mặt nạ lane chưa giải quyết. Hai tối ưu của pass: (a) **đường tắt «cùng mặt với vector trước»**: mặt trước thắng cả ba mặt kề với chênh lệch ≥ ngưỡng cho cả vector ⇒ bỏ vòng quét 10 cặp mặt (cùng lập luận hình học như trên); (b) hằng số theo mặt (tâm / P / Q / cửa sổ raster) quảng bá khi cả vector một mặt, ngược lại **tra bảng bằng hoán vị thanh ghi** (`vpermps` + blend) thay cho gather (gather 8 lane ≈ 10 chu kỳ / lệnh trên Zen 3).
2. **Pass 2** chỉ cho điểm CHƯA giải quyết, gom liền nhau bằng mặt nạ bit: encoder double + dải bảo vệ + libh3 như §1–§16 (kết quả cell id giống hệt `encode`), rồi các tầng A–D của `batch_staged` cho các điểm này.
3. **Bộ điều khiển thích nghi**: khúc nào được giải quyết dưới 20% số điểm thì bỏ lưới thô một quãng (16, 32, … tối đa 256 khúc) rồi thử lại một khúc, nên dữ liệu hoàn toàn sát biên không phải trả chi phí pass 1 (đo: 0.97–1.05× phẳng, trong nhiễu).
Không qua lưới thô: đường có thống kê (`QueryPath` / `EncodeStats`), cell id cho sẵn, encoder libh3, `BatchMode::Simple`, `contains_batch_profiled`, truy vấn một điểm; CPU không có AVX2 hoặc res ngoài [2, 12] thì lưới thô không được dựng.

### 17.4 Kiểm thử (`tests/test_coarse.cpp`, `tests/test_coarse_index.cpp`; 15 test mới, thêm vào bộ 105 → 120)

- `CoarseCells`: trên hàng triệu điểm toàn cầu, sát biên mặt và sát 12 đỉnh (res 2–12): khối của ô mịn do libh3 cho **luôn nằm trong R(K)** (0 vi phạm, kể cả khi hạ biên an toàn xuống 1 đơn vị); biểu diễn khối (`cell_face_ij`) khớp ô thô khi biên ≥ 8 (0 sai; bảng quét biên ở §17.2); mặt thứ hai luôn kề (900 000 điểm, 0 ngoại lệ); pass float32 khớp tham chiếu double (cùng mặt, ô thô khớp hoặc lệch đúng một láng giềng với tỉ lệ 0 – 0.004% ở res ≤ 8, 0.02% ở 9, 0.035% ở 10, 0.31% ở 12; cờ chỉ khác sát ngưỡng).
- `CoarseRaster`: raster == tính vét cạn từ chính bảng khối bằng đường suy dẫn độc lập ((mặt, I, J) → ô res−2 qua `_faceIjkToH3` → con giữa → tra bảng khối) trên đa giác sao + 3 lỗ (res 6–9), bờ biển fractal (7–9), đa giác nằm ngang biên mặt (5–8): 0 sai trên mọi ô đối chiếu được.
- `CoarseQuery`: 350 000 điểm mỗi cấu hình (đều trong hộp bao nới 10%, sát biên đa giác lệch 1e-2 … 1e-9°, toàn cầu): truy vấn qua lưới thô == truy vấn phẳng == đường libh3 một điểm == `contains_batch_mt` 4 luồng == exact trên sao + lỗ (res 6–10, cả layout Fast), fractal (7–9), qua biên mặt (5, 6, 8), đa giác rộng 24°, sát antimeridian, ô bé hơn một khối; ngoại lệ có từ trước: đa giác vĩ độ cao 84° (cạnh dài 340° kinh độ) lệch exact 37 / 92 858 điểm ở **cả đường phẳng lẫn đường libh3 một điểm** (δ của bảng không đủ ở vĩ độ đó), lưới thô vẫn giống hệt hai đường đó.
- `CoarseEncoder`: `encode_coarse` cho đúng cell id (== `encode`) với điểm chưa giải quyết, chỉ số tăng dần, và đúng trạng thái ô mịn trong bảng khối với điểm đã giải quyết (không bao giờ là ô biên / Fallback).
- Toàn bộ 120 test (g++ LTO), 31 test liên quan (clang-17), 24 test liên quan dưới Intel SDE (Skylake-X, encoder mịn AVX-512 + lưới thô AVX2) và nhóm `Coarse*` dưới ASan/UBSan (15 quick + 9 đầy đủ): đều qua, không báo lỗi.
- `tools/coarse_probe` đối chiếu đầu ra có / không lưới thô trên 4M điểm đều + 4M điểm sát biên cho mỗi cấu hình trong 13 cấu hình thật (104 triệu điểm): 0 điểm khác.

### 17.5 Kết quả

**Điều kiện đo (đọc trước khi dùng số).** Laptop AMD Ryzen 5 PRO 7530U (AVX2) **đang chạy bằng pin: xung ~1.7–1.8 GHz** (canary của `coarse_probe`; lượt chuẩn §16.8 là 4.04 GHz), nên số tuyệt đối thấp ~2.2 lần và **chưa phải số của benchmark chuẩn**; lượt chuẩn cắm sạc ở 4.04 GHz nằm ở §17.7. Cột tỉ lệ đáng tin hơn cột tuyệt đối vì mỗi dòng đo **A/B xen kẽ cùng phiên**: cùng chỉ mục (bố cục Fast), cùng 4M điểm, bật / tắt lưới thô bằng `set_coarse`, thứ tự đảo mỗi lượt, lấy lượt nhanh nhất của 3; điểm đều = đều trong hộp bao (`make_uniform_points`), sát biên = `make_boundary_points_k` k = 3..9 như Pha 5. Độ trễ bộ nhớ cố định theo ns nên ở 4 GHz phần bộ nhớ của đường phẳng đắt hơn tương đối: tỉ lệ có thể lệch vài chục phần trăm so với bảng này. Số 12 luồng nhiễu hơn nhiều (máy chạy pin hạ xung theo tải: cột phẳng 12 luồng của điểm đều nhảy 45–92 Mpts/s giữa các cấu hình dù cùng một mã).

| Cấu hình | raster (KiB) | pha dựng thêm (ms) | điểm đều được giải quyết | đều, 1 luồng: phẳng → lưới thô (Mpts/s) | tỉ lệ | đều, 12 luồng: phẳng → lưới thô (Mpts/s) | tỉ lệ | sát biên, 1 luồng: phẳng → lưới thô | tỉ lệ |
|---|---|---|---|---|---|---|---|---|---|
| VNM 9 | 67 | 22.4 | 95.2% | 12.9 → 58.1 | **×4.49** | 45 → 269 | ×6.03 | 9.8 → 9.7 | ×0.99 |
| NOR 9 | 121 | 60.1 | 99.0% | 11.5 → 48.2 | **×4.20** | 81 → 306 | ×3.76 | 5.7 → 6.2 | ×1.09 |
| IDN 8 | 112 | 21.0 | 90.1% | 12.1 → 34.9 | **×2.89** | 75 → 202 | ×2.68 | 8.5 → 8.5 | ×1.00 |
| CHL 8 | 132 | 11.6 | 96.6% | 12.8 → 43.1 | **×3.38** | 92 → 248 | ×2.71 | 8.7 → 8.6 | ×0.99 |
| USA 6 | 9 | 1.9 | 92.3% | 12.8 → 36.0 | **×2.81** | 59 → 198 | ×3.37 | 6.0 → 6.0 | ×1.00 |
| RUS 6 | 11 | 3.0 | 85.9% | 12.4 → 31.2 | **×2.52** | 47 → 143 | ×3.04 | 6.9 → 6.9 | ×1.00 |
| CAN 8 | 226 | 99.2 | 87.8% | 8.5 → 26.4 | **×3.08** | 47 → 164 | ×3.48 | 6.1 → 6.0 | ×0.98 |
| BRA 5 | 2 | 0.2 | 62.7% | 12.6 → 18.7 | **×1.48** | 80 → 130 | ×1.62 | 5.7 → 5.5 | ×0.96 |
| BRA 6 | 5 | 1.3 | 84.1% | 12.2 → 29.0 | **×2.38** | 66 → 164 | ×2.49 | 6.9 → 7.0 | ×1.01 |
| ZAF 6 | 2 | 0.2 | 80.5% | 13.1 → 27.4 | **×2.09** | 55 → 157 | ×2.87 | 9.1 → 9.2 | ×1.01 |
| ZAF 7 | 7 | 1.5 | 91.9% | 12.4 → 37.3 | **×3.02** | 49 → 172 | ×3.49 | 8.9 → 8.8 | ×0.99 |
| LON_URBAN 9 | 1 | 0.6 | 53.7% | 13.2 → 20.7 | **×1.57** | 90 → 143 | ×1.60 | 8.3 → 7.7 | ×0.93 |
| LON_URBAN 10 | 4 | 1.8 | 76.0% | 13.1 → 30.7 | **×2.34** | 60 → 221 | ×3.67 | 8.5 → 8.4 | ×0.99 |
| **trung vị 13 cấu hình** | | | | | **×2.81** | | ×3.04 | | ×0.99 |
| **trung vị 7 quốc gia (9 cấu hình)** | | | | | **×3.08** | | ×3.37 | | ×1.00 |

Số điểm khác nhau giữa có / không lưới thô: **0** (13 cấu hình × {đều, sát biên} × 4M điểm = 104 triệu điểm so sánh). Ở xung pin cột «12 luồng» nhiễu mạnh: tỉ lệ 12 luồng của điểm sát biên (không in trong bảng) dao động ×0.5–2.0 dù hai chế độ chạy đúng cùng một mã (lưới thô đã tự tắt), nên nhiễu 12 luồng ở máy này cỡ ±50% và chỉ cột «1 luồng» (nhiễu ~±5%) là số có ý nghĩa; riêng điểm sát biên một luồng nằm trong ×0.93–1.09.

Đọc kết quả:
- **Điểm rải đều, một luồng: nhanh hơn ×1.5–4.5 ở cả 13 cấu hình; 7 quốc gia ×2.5–4.5, trung vị ×3.08** (VNM 9 ×4.49, NOR 9 ×4.20, CHL 8 ×3.38, CAN 8 ×3.08, IDN 8 ×2.89, USA 6 ×2.81, RUS 6 ×2.52). Càng nhiều điểm nằm sâu trong vùng đồng nhất (đa giác lớn, res vừa) càng lợi: NOR 9 giải quyết 99.0% điểm, VNM 9 95.2%; đa giác nhỏ so với ô thô thì ít hơn (London res 9: 53.7% → ×1.57; Brazil res 5 62.7% → ×1.48).
- **Điểm sát biên: không đổi** (×0.93–1.09 một luồng, trung vị ×0.99, trong nhiễu). Lưới thô không giúp điểm nằm trong dải ô thô quanh biên, và bộ điều khiển thích nghi (§17.3) tắt nó nên không tốn thêm. Vì vậy các số **sát biên** của §16.8 (Tri/Juhász ×1.22; USA, RUS, CAN chậm hơn Juhász) KHÔNG đổi.
- Cái giá: bộ nhớ thêm 1–226 KiB (VNM 9: 67 KiB; CAN 8: 226 KiB), pha dựng thêm 0.2–100 ms (3–7% với đa giác lớn: VNM 9 22 ms / 374 ms, CAN 8 99 ms / 2.8 s).
- Về so sánh với Juhász: lưới thô dùng thứ bậc ô của H3 (ô cha), một thứ baseline của Juhász (một res, tập ô «tâm trong» + bảng băm) không có. Nên báo **cả hai tỉ lệ** (phẳng và phân cấp) và không trộn: tỉ lệ «×1.77 điểm đều» của §16.8 là Tri-State phẳng.

Phân rã chu kỳ / điểm (điểm đều, khúc 256, 1.7–1.8 GHz, `coarse_probe --stages`): pass float32 (một mặt: 11; nhiều mặt: 21–23 chu kỳ) so với encode phẳng 84–109 chu kỳ; trên cả `encode_coarse` (gồm tra raster + mã hóa chính xác cho phần chưa giải quyết):

| Cấu hình | giải quyết | pass float32 | `encode_coarse` | encode phẳng |
|---|---|---|---|---|
| VNM 9 | 95.2% | 10.9 | 26.0 | 83.9 |
| NOR 9 | 99.0% | 20.7 | 33.9 | 108.5 |
| IDN 8 | 90.1% | 21.3 | 44.4 | 94.5 |
| CHL 8 | 96.6% | 21.8 | 36.6 | 96.1 |
| USA 6 | 92.3% | 22.8 | 42.0 | 103.5 |
| RUS 6 | 85.9% | 21.2 | 48.1 | 97.5 |
| CAN 8 | 87.8% | 22.2 | 49.4 | 108.2 |
| BRA 5 | 62.7% | 21.1 | 69.7 | 89.5 |
| BRA 6 | 84.1% | 21.4 | 48.8 | 93.2 |
| ZAF 6 | 80.5% | 22.3 | 52.7 | 93.7 |
| ZAF 7 | 91.9% | 22.2 | 41.5 | 96.3 |
| LON_URBAN 9 | 53.7% | 11.4 | 64.8 | 82.7 |
| LON_URBAN 10 | 76.0% | 11.6 | 44.4 | 84.6 |

Các bước tối ưu pass 1 (chu kỳ / điểm, cùng phiên, nhiều mặt): quét 10 cặp mặt + gather 26.6 → hoán vị thay gather 21–23; một mặt (VNM, London): 18 → 11 nhờ đường tắt «cùng mặt» (VNM 9: `encode_coarse` 34.6 → 26.0). Lần đo đầu của lưới thô (kernel double một pass, chưa float32) chỉ đạt ×1.2–2.1 (VNM 9 ×1.70, USA 6 ×1.55, CAN 8 ×2.10, London 9 ×1.23); chuyển pass 1 sang float32 và tra raster ngay trong kernel đưa lên ×1.5–4.5 (VNM 9 ×4.49).

### 17.6 Giới hạn, phát hiện phụ và bước tiếp

- Lưới thô chỉ lợi cho điểm **sâu trong vùng đồng nhất**; điểm sát biên và điểm trong dải ô thô quanh biên (điểm đều chưa giải quyết: NOR 1.0%, CHL 3.4%, VNM 4.8%, USA 7.7%, IDN 9.9%, CAN 12.2%, RUS 14.1%; London res 9: 46%) vẫn chạy đường §1–§16 đầy đủ, nên cải thiện của điểm đều đến từ phần điểm được giải quyết, còn phần chưa giải quyết giờ chiếm phần lớn thời gian còn lại. Hai mức thô (thêm res−1, cần cấu trúc con trong khối) sẽ thu hẹp dải đó cho đa giác nhỏ và res thô — chưa làm.
- Cần CPU có AVX2 (kernel float32 8 lane; máy AVX-512 dùng chung, đã kiểm dưới SDE) và 2 ≤ res ≤ 12; ngoài ra chỉ mục chạy phẳng như §16. Điểm cách biên mặt icosahedron dưới 8 đơn vị ô và quanh 12 đỉnh không qua lưới thô (toàn cầu: 12% điểm ở res 5, 4.6% ở res 6, 1.7% ở res 7, 0.7% ở res 8, 0.2% ở res 9).
- Phát hiện phụ có từ trước (không do §17): đa giác có cạnh dài 340° kinh độ ở 84° vĩ độ lệch exact 37 / 92 858 điểm ở CẢ truy vấn phẳng lẫn đường libh3 một điểm: δ(res) của bảng (§16.2) không đủ cho cạnh cung tròn lớn ở vĩ độ cao. Chưa xử lý (ngoài phạm vi); đa giác thật của benchmark không bị. **Đính chính (§19.1): chẩn đoán này sai** — cả 37 điểm có kinh độ ngoài [-180°, 180°] (bộ điểm nới 10% quanh hộp bao), H3 quấn kinh độ còn vị từ exact thì không; δ đủ ở vĩ độ đó. Đã sửa ở §19.3.
- Bước tiếp (chưa làm, cần OK): (a) ~~chạy lại benchmark chuẩn khi cắm sạc~~ đã làm, xem §17.7; (b) ~~dựng chỉ mục song song~~ đã làm, xem §18; (c) AVX-512 16 lane cho pass 1; (d) hai mức thô cho đa giác nhỏ.

### 17.7 Benchmark chuẩn sau §17 (lượt 2026-10-14 15:59 UTC, cắm sạc; canary 4.04 GHz một luồng; nhật ký Windows sạch)

Chạy `scripts/run_benchmark.sh full` với lưới thô BẬT (mặc định), ~19 phút, máy cắm sạc suốt lượt (các sự kiện Kernel-Power 105 / 506 / 507 / 566 chỉ nằm trước giờ bắt đầu 6 phút). Lượt phẳng ngay trước đó (§16.8, 2026-10-13 18:28 UTC, canary 4.04 GHz) được lưu nguyên vẹn ở `history.zip`, `archive/benchmark_2026-10-13_1828_s16_flat/`; hai lượt cách nhau một ngày nhưng cùng máy, cùng canary, nên so từng dòng được (không đo lại lượt `--no-coarse` riêng; bảng A/B xen kẽ cùng phiên ở §17.5 vẫn là phép so sánh sạch nhất). 0 điểm sai của Tri-State / GEOS / slab trên 547 triệu điểm, 0 điểm khác GEOS.

Tri-State một luồng, từng quốc gia (Mpts/s, §16.8 → §17):

| | điểm đều | điểm sát biên |
|---|---|---|
| VNM 9 | 29.7 → **122.6** (×4.12) | 19.9 → 20.8 (×1.04) |
| NOR 9 | 26.3 → **110.2** (×4.19) | 13.3 → 13.0 (×0.97) |
| IDN 8 | 28.8 → **74.6** (×2.59) | 17.3 → 16.8 (×0.97) |
| CHL 8 | 30.9 → **98.6** (×3.19) | 19.6 → 18.5 (×0.94) |
| USA 6 | 30.0 → **85.0** (×2.83) | 15.4 → 15.2 (×0.99) |
| RUS 6 | 28.6 → **72.9** (×2.55) | 15.6 → 15.9 (×1.02) |
| CAN 8 | 18.1 → **58.8** (×3.24) | 12.4 → 12.1 (×0.97) |
| **trung vị** | **×3.19** (×2.55–4.19) | **×0.97** (×0.94–1.04) |

Trung vị 7 nước so với §16.8:

| | §16.8 (phẳng) | §17 (lưới thô) |
|---|---|---|
| Tri-State, điểm đều, một luồng (Mpts/s) | 28.8 | **85.0** |
| Tri-State, điểm sát biên, một luồng (Mpts/s) | 15.6 | 15.9 |
| Tri ÷ Juhász, điểm đều / sát biên | ×1.77 / ×1.22 | **×5.54** / ×1.04 |
| Tri ÷ GEOS, điểm đều / sát biên | ×7.8 / ×9.0 | **×24.7** / ×8.9 |
| Tri ÷ slab, điểm đều / sát biên | ×3.31 / ×4.28 | **×10.8** / ×4.2 |
| 12 luồng, Tri-State, điểm đều / sát biên (Mpts/s) | 167 / 71 | **452** / 65 |
| On-the-fly: GEOS nhanh hơn Tri-State | 12/14 cấu hình | 12/14 (không đổi) |

Đọc kết quả, thẳng thắn: (1) kết quả của phép A/B xen kẽ ở xung pin (§17.5, trung vị ×3.08) được xác nhận ở 4.04 GHz: ×3.19 một luồng điểm đều, cùng thứ tự các quốc gia (VNM, NOR cao nhất; RUS, IDN thấp nhất). (2) Điểm sát biên không đổi (×0.94–1.04, trong nhiễu 5–10% của §14), nên Tri ÷ Juhász sát biên ×1.22 → ×1.04 đến từ phía Juhász (dao động giữa các lượt), không phải do Tri-State chậm đi; chỗ yếu của §16.8 (USA, RUS, CAN chậm hơn Juhász trên điểm sát biên) giữ nguyên. (3) Ở 12 luồng điểm đều tăng ×2.7 (167 → 452 Mpts/s), thấp hơn một chút so với mức một luồng (×2.95), chưa tách nguyên nhân (laptop hạ xung khi chạy toàn lõi; ngoài ra phần mã hóa đã rẻ nên truy vấn nhiều luồng dễ chạm giới hạn bộ nhớ hơn); điểm sát biên 12 luồng 71 → 65 nằm trong nhiễu (lưới thô tự tắt ở đó). (4) Phần on-the-fly không đổi vì chi phí do dựng chỉ mục / phủ ô quyết định, không phải do truy vấn.

## 18. Dựng chỉ mục song song (`TriStateOptions::build_threads`)

Bộ dựng một luồng (§16) vẫn là chi phí lớn của kịch bản on-the-fly (CAN res 8: 2.6 s; phân rã §16.7: raster cạnh 40%, ô biên 40%, loang 18%). Cả ba pha đều chia được theo đơn vị độc lập, nên §18 chia việc cho nhiều luồng bằng `parallel_chunks` (§14). Mặc định `build_threads = 1` (hành vi cũ; `PolygonJoin` đã dựng nhiều đa giác song song nên không lồng thêm luồng); `0` = mọi luồng phần cứng. Chỉ mục thu được **giống hệt** với mọi số luồng.

### 18.1 Thiết kế

- **Pha 1, raster cạnh.** Cạnh được gom vào một mảng rồi chia khúc 64 cạnh. Mỗi luồng giữ tập ô biên / Fallback, bộ đệm hộp ô và bộ đệm mẫu riêng; cuối pha hợp các tập lại. Tính đúng: một ô thuộc tập ô biên khi **tồn tại** một cạnh chạm hộp ô của nó (δ-nới), và thuộc Fallback khi hộp phẳng không hợp lệ (thuộc tính của ô); cả hai là hợp theo cạnh nên không phụ thuộc thứ tự hay cách chia. Lối tắt «ô đã là ô biên thì bỏ qua» chỉ là tối ưu cục bộ. Hộp nới δ của từng ô biên được lưu cùng ô (thay cho bộ đệm `info_cache` toàn cục), nên pha 2 không phải tính lại `cellToBoundary`.
- **Pha 2, ô biên.** Danh sách ô biên đã sắp theo id; mỗi ô chỉ đọc chỉ mục cạnh theo x (`EdgeXIndex::query` const) và ghi vào phần tử riêng của nó. Chia khúc 32 ô.
- **Pha 3, loang vùng Cin** (`flood_interior_blocks`). (a) Khối «lẫn»: mặt nạ Cin của từng khối tính song song, rồi ghi vào bảng khối tuần tự theo thứ tự cố định. (b) BFS khối «thuần» **theo tầng**: trong mỗi tầng, PiP ở tâm từng khối và danh sách khối thuần kề (cho khối nằm trong) tính song song; ghi bit Cin và đẩy khối chưa thăm sang tầng sau làm tuần tự theo chỉ số. Thứ tự duyệt tất định và không phụ thuộc số luồng. Tầng dưới 2048 khối chạy tuần tự vì tạo luồng đắt hơn việc.
- Thống kê `n_cell_infos` với nhiều luồng là tổng các bộ đệm riêng (một ô có thể được tính ở vài luồng) nên lớn hơn một luồng (CAN 8 +3%, NOR 9 +1%, USA 6 +37% ở 12 luồng vì đa giác nhỏ có ít ô cho mỗi luồng dùng chung); mọi thống kê khác (`n_interior`, `n_boundary`, `n_fallback`, `n_blocks`, `n_raster_samples`) và `memory_report().total()` giống hệt.

### 18.2 Kết quả

`build_probe --threads N`, bố cục Fast, lần nhanh nhất của 3, canary 4.0–4.1 GHz, laptop 6 lõi / 12 luồng, cắm sạc. Thời gian dựng (ms):

| Cấu hình | 1 luồng | 4 luồng | 12 luồng | tăng tốc 12 luồng |
|---|---|---|---|---|
| CAN 8 | 2595 | 904 | 714 | ×3.6 |
| NOR 9 | 1465 | 515 | 365 | ×4.0 |
| IDN 8 | 682 | 230 | 166 | ×4.1 |
| CHL 8 | 653 | 214 | 136 | ×4.8 |
| VNM 9 | 355 | 139 | 110 | ×3.2 |
| RUS 6 | 195 | 66 | 43 | ×4.5 |
| USA 6 | 150 | 51 | 34 | ×4.4 |
| LON_URBAN 10 | 66 | 24 | 18 | ×3.7 |
| LON_URBAN 9 | 25 | 9 | 7 | ×3.6 |
| BRA 6 | 54 | 21 | 15 | ×3.6 |

Phân rã CAN 8 (ms, 1 → 12 luồng): raster 1129 → 201 (×5.6), ô biên 925 → 161 (×5.7), loang 470 → 256 (×1.8), còn lại ~95 (khối 17, dẹt hóa 34, lưới thô 42) không song song hóa. Phần tuần tự của loang nhiều khả năng là chèn bảng băm `visited` và ghi bảng khối của BFS (chưa đo riêng); 4 luồng đã đạt ×2.6–3.1, 12 luồng (6 lõi vật lý) thêm 10–40% so với 4 luồng.

### 18.3 Kiểm chứng

- `tests/test_parallel_build.cpp` (4 test): với 1 / 2 / 3 / 0 luồng, trên sao có lỗ, bờ biển fractal, đa giác 10 cạnh, đa giác ở 80° vĩ độ (có ô Fallback) và đa giác bán kính 8° ở res 8 (tầng BFS vượt ngưỡng song song): cùng số ô Cin / biên / Fallback / khối / mẫu cạnh, cùng bộ nhớ, **cùng từng khối của bảng khối (khóa, `in_mask`, `bnd_mask`, `rank_base`), cùng từng ô biên (id, chỉ số k, hộp, `center_in`)** và cùng đáp án trên 300 nghìn điểm (đều + sát biên).
- Các test loang cũ (`Blocks == Cells`) và `BuilderExactness` vẫn qua. Toàn bộ suite: 124/124 (g++ LTO). ThreadSanitizer (`-fsanitize=thread`, trên WSL2 phải chạy dưới `setarch x86_64 -R`): 13/13 test song song / loang, không có cảnh báo.
- Công cụ: `build_probe --threads N`.

### 18.4 Giới hạn

- Tăng tốc dừng ở ×3–5 với 12 luồng: loang BFS còn một phần tuần tự và laptop chỉ có 6 lõi vật lý. Có thể song song hóa tiếp bằng cách thay bảng băm `visited` bằng bảng băm đồng thời hoặc bộ nhớ tạm theo luồng, và bằng nhóm luồng tạo sẵn thay cho tạo luồng mỗi tầng; chưa làm.
- Mặc định 1 luồng nên các benchmark chuẩn (§17.7) không đổi; số on-the-fly chưa đo lại với `build_threads > 1` (kịch bản của Juhász là một luồng, nên so sánh công bằng vẫn dùng 1 luồng).

## 19. Hộp ô chứng minh được thay cho δ(res), và miền tọa độ đầu vào

Người dùng hỏi bảng δ(res) tính sẵn (§16.2) có còn hợp lệ cho máy khác / dataset khác không, rồi yêu cầu khắc phục điểm yếu của nó. Bảng không phụ thuộc máy hay dataset (hàm tất định, chỉ phụ thuộc res và hình học H3), nhưng δ là **ước lượng thực nghiệm**: max độ lệch trên 20 000 ô lấy mẫu × hệ số 2, một giá trị chung cho mọi ô. Mục này thay nó bằng một hộp chứng minh được cho từng ô, và sửa lỗi thật đằng sau "lỗi 84°" mà §17.6 đã quy nhầm cho δ.

### 19.1 Chẩn đoán lại "lỗi 84°" (§17.6): không phải δ

Tái hiện đúng bộ điểm của `CoarseQuery.LargeAreaAndHighLatitudeAndAntimeridian` (đa giác `{(-60,80), (60,80), (170,84), (-170,84)}`, res 5): 234 / 350 000 điểm lệch exact (37 trên 1/7 số điểm mà test kiểm), và **cả 234 điểm có kinh độ ngoài [-180°, 180°]** (vd. (196.9°, 83.8°)) — bộ điểm đều được nới 10% quanh hộp bao nên kinh độ tới ±204°. Vị từ exact phẳng (và GEOS) coi (196.9°, 83.8°) là điểm ngoài đa giác (x > 170), còn H3 quấn kinh độ thành -163.1° — một điểm nằm trong. Với 3 triệu điểm trong miền (đều + sát biên), cùng chỉ mục lệch exact 0 điểm, và độ phồng thật của cạnh ô ở vĩ độ đó (≤ 0.00099° ở 89°) nhỏ hơn δ(5) = 0.0047° gần 5 lần. Lời giải thích ở §17.6 ("δ không đủ cho cạnh cung tròn lớn ở vĩ độ cao") là sai.

### 19.2 Điểm yếu thật của δ(res) và hộp thay thế

Đo trên ~23 triệu điểm (toàn cầu, sát biên mặt icosahedron, dải 80–89°), res 0..15 — hộp "cung" chính xác (cực trị vĩ độ của từng cung tính giải tích) so với hộp các đỉnh nới δ:

| res | δ(res) (°) | độ phồng thật lớn nhất của cung (°) | diện tích hộp cung / hộp δ (trung vị) |
|---|---|---|---|
| 0 | 16.8 | 0.463 | 0.17 |
| 3 | 0.385 | 0.0167 | 0.40 |
| 5 | 0.00466 | 0.000875 | 0.91 |
| 7 | 9.1e-05 | 1.8e-05 | 0.99 |
| 9 | 1.9e-06 | 3.0e-07 | 1.00 |
| 15 | 1.6e-11 | 4e-11 (nhiễu làm tròn) | 1.00 |

Đọc: (1) δ không sai ở res nào trong thực tế, nhưng không có chứng minh — là max của mẫu nhân 2, và vì phải phủ cả ô sát 89° (độ phồng ∝ tan φ) nên một δ chung làm hộp ở vĩ độ thấp rộng tới 6 lần cần thiết ở res thô; (2) ở res 15, δ (1.6e-11°) còn nhỏ hơn nhiễu làm tròn của chính phép tính (≈ 4e-11°) — cận đó vô nghĩa ở độ phân giải mịn nhất.

Hộp mới (`cell_box_deg`, `include/pip/dggs/delta_bound.hpp`), cho từng ô:
- **Vì sao cạnh ô là cung tròn lớn:** trong mỗi mặt icosahedron H3 dùng phép chiếu gnomonic (đường thẳng của lưới lục giác ↔ đường tròn lớn); ranh giới giữa hai mặt là mặt phẳng trung trực của hai tâm mặt, đi qua tâm cầu, cũng là một đường tròn lớn; cellToBoundary trả cả đỉnh ở chỗ cạnh ô cắt cạnh mặt.
- **Kinh độ:** dọc một cung tròn lớn không qua cực, kinh độ đơn điệu (mỗi nửa kinh tuyến cắt đường tròn lớn đúng một lần) ⇒ khoảng kinh độ của ô = khoảng kinh độ các đỉnh.
- **Vĩ độ:** tham số theo độ dài cung s, φ'' = −sin²α·tan φ (α: phương vị; từ định lý Clairaut), nên |φ''| ≤ tan|φ|max; hàm có |f''| ≤ K lệch khỏi đoạn nối hai đầu mút tối đa K·θ²/8. Độ dài cung θ ≤ |Δφ| + cos(φmin)·|Δλ| (đi dọc kinh tuyến rồi dọc vĩ tuyến không ngắn hơn cung tròn lớn), và |φ| trên cung ≤ max(|φ1|, |φ2|) + θ/2. Mỗi ô chỉ cần một cos và một tan.
- Cạnh có thể chạm quá 89° hoặc ô cắt antimeridian ⇒ ô Fallback (exact toàn đa giác), như trước.
- Nới thêm `kCellBoxMarginDeg` = 1e-9° cho sai số làm tròn của cellToBoundary / latLngToCell.
- `TriStateOptions::delta_deg >= 0` vẫn dựng theo cách cũ (hộp đỉnh + δ đều) để đối chứng; mặc định (< 0) là hộp mới. Bỏ `delta_from_table`, `delta_deg_table` (bảng) và pha `delta` của `BuildStats::phase`; `build_probe --legacy-delta` thay cho `--estimate-delta` / `--print-delta`; cột `cover_delta_s` của `juhasz_bench` từ nay để trống.

(Một phiên bản trước tính cực trị vĩ độ chính xác bằng tích có hướng của các đỉnh, nhưng cần ~24 phép sin/cos mỗi ô và làm pha dựng chậm 0–13%; cận theo φ'' cho hộp gần như cùng độ chặt với 2 phép lượng giác.)

### 19.3 Miền tọa độ đầu vào

Quy tắc mới: **điểm ngoài lon [-180, 180] × lat [-90, 90] (kể cả NaN / Inf) được mọi đường truy vấn trả lời bằng vị từ exact trên tọa độ gốc** — đúng như ground truth phẳng, GEOS và `PolygonJoin` (vốn đã coi điểm ngoài miền là không thuộc đa giác nào). Cài đặt không tốn thêm lệnh trên đường nóng:
- Kernel encoder double (mọi backend, cùng template): phép kiểm miền vốn có (|góc| ≤ 8 rad, để giữ thu hẹp miền của sincos) đổi thành |lat| ≤ 90°, |lon| ≤ 180° trên giá trị độ gốc — cùng số lệnh; điểm có cờ miền nay cho ô 0 thay vì gọi libh3 (libh3 quấn kinh độ). `H3VecEncoder` vì vậy trùng latLngToCell trên miền và trả 0 ngoài miền.
- Kernel lưới thô float32 (§17): ngưỡng ±8 rad đổi thành π/2 − 1e-5 và π − 1e-5 rad (chặt hơn để sai số đổi double → float ≤ 1.2e-7 rad không cho điểm ngoài miền lọt qua); điểm bị loại đi lượt double (ô 0 nếu ngoài miền).
- Đường libh3 (`use_vec_encoder = false`, `contains`): hàm `encode` trả lỗi cho điểm ngoài miền. `contains_cell` (cell id do người gọi đưa) tự kiểm miền; `contains_batch_cells` yêu cầu ô 0 cho điểm ngoài miền (như encoder của engine trả) — ghi trong header.
- Đã thử trước: kiểm cả khúc 256 điểm trong `batch_staged` rồi ghi đè bằng exact. Đúng, nhưng tốn 0.3–0.9 ns/điểm (microbench, 1.8 GHz) và 1–5% thông lượng điểm đều đầu-cuối (đo xen kẽ hai bản thư viện, nhiễu pin ±5%) — nên bỏ, thay bằng cờ miền trong kernel.

### 19.4 Kiểm chứng và số đo

- `tests/test_delta_bound.cpp`: `CellBox.ContainsCellRegion` (res 0..15, ~2.1M điểm toàn cầu + sát biên mặt + quanh 12 đỉnh + dải 80–89°: mọi điểm nằm trong hộp ô mà latLngToCell gán cho nó), `CellBox.ContainsArcSamples` (63 điểm nội suy cầu trên mỗi cạnh của ~13 000 ô mỗi res: nằm trong hộp; độ phồng thật đo được tới 0.463° ở res 0). Chẩn đoán riêng trên ~23 triệu điểm: 0 điểm nằm ngoài hộp kể cả khi chưa nới.
- `tests/test_input_domain.cpp`: `InputDomain.EncoderReturnsZeroOutsideDomainAndMatchesLibh3Inside` (backend Scalar và Auto, res 0/5/9/15, kinh độ ±540°, vĩ độ ±100°, đúng ±180° / ±90° và một ulp quanh chúng, NaN / Inf) và `InputDomain.OutOfRangeCoordinatesFollowExactOnRawCoordinates` (3 đa giác × Fast / Compact × lưới thô bật / tắt, đa luồng, encoder libh3, QueryPath, `contains`, `contains_cell`, `contains_batch_cells`, BatchMode::Simple: mọi đường = exact trên tọa độ gốc). `Encoder.InvalidInputsReturnZero` thay cho `Encoder.InvalidInputsFollowLibh3`. `CoarseQuery` đa giác 84° nay kiểm cả exact: lệch 0 / 92 858 (trước: 37).
- A/B hộp mới so với δ cũ, cùng tiến trình, bố cục Fast, 4M điểm, **máy chạy pin (~1.8 GHz) nên chỉ tin tỉ lệ**: 0 điểm khác giữa hai chỉ mục và 0 điểm lệch exact ở cả 11 cấu hình (7 quốc gia, London 9, BRA 5/6, ZAF 6); số ô biên giảm 0.07–5.1% (BRA 5: 2214 → 2102; USA 6, RUS 6: −1.2%); bộ nhớ giảm tới 8% (BRA 5: 0.95 → 0.87 MB); thời gian dựng và thông lượng truy vấn không đổi ngoài nhiễu (dựng −19…+5%, truy vấn ±10% giữa hai lượt đo).

### 19.5 Giới hạn

- ~~Tính đúng của hộp dựa trên hai tính chất hình học của H3, chưa lập luận trên mã libh3~~ — đã làm ở §19.6 (lập luận theo từng hàm libh3 v4.1.0, chứng minh bằng máy cho phép làm tròn lục giác, kiểm vét cạn mọi ô ở res 0–4, độ nới tương đối cho chỗ libh3 xấp xỉ có chủ ý). Còn lại: không phải chứng minh hình thức trên mã C / dấu phẩy động, và gắn với libh3 v4.1.0.
- ~~Benchmark chuẩn chưa chạy lại sau §19~~ — đã chạy, xem §19.7: không chậm đi (trung vị ×1.02 ở cả điểm đều lẫn sát biên, trong nhiễu).
- Đổi hành vi có chủ ý: `H3VecEncoder` không còn trùng latLngToCell ngoài miền (trả 0). Baseline Juhász (xấp xỉ, không thuộc phạm vi sửa) dùng encoder này nên điểm ngoài miền của nó nay ra "ngoài"; đường libh3 của Juhász (`use_vec_encoder = false`) vẫn quấn kinh độ. Benchmark không có điểm ngoài miền nên số đo không đổi.

### 19.6 Lập luận theo mã nguồn libh3 (v4.1.0) cho hộp ô

Người dùng hỏi giới hạn "dựa trên tính chất H3, chưa chứng minh trên mã libh3" (§19.5 cũ) có sửa được không. Mục này nối lập luận của §19.2 với
từng hàm của libh3 v4.1.0 (bản dự án cố định qua FetchContent; đường dẫn `build/_deps/h3-src/src/h3lib/lib/`). Mệnh đề cần chứng minh:
**mọi điểm p mà latLngToCell gán cho ô c nằm trong `cell_box_deg(c)`** (encoder vector của engine cho cùng cell id với latLngToCell trên miền —
test `Encoder.*`, `InputDomain.*` — nên mệnh đề áp dụng cho nó).

1. **Chọn mặt** — `_geoToClosestFace` (faceijk.c:936): mặt có khoảng cách Euclid bình phương nhỏ nhất từ p tới tâm mặt, tức tích vô hướng lớn
   nhất. Vùng của mỗi mặt là ô Voronoi của tâm mặt trên cầu = tam giác cầu của mặt icosahedron; ranh giới giữa hai mặt kề là mặt phẳng trung
   trực của hai tâm, đi qua tâm cầu — một đường tròn lớn.
2. **Chiếu** — `_geoToHex2d` (faceijk.c:392–412): góc r tới tâm mặt, `r = tan(r)` rồi nhân tỉ lệ; hướng theo phương vị. Đó là phép chiếu
   gnomonic (chiếu từ tâm cầu lên mặt phẳng tiếp xúc), nên mọi đoạn thẳng trong mặt phẳng là ảnh của một cung tròn lớn và ngược lại.
3. **Làm tròn** — `_hex2dToCoordIJK` (coordijk.c:56): chọn tâm lục giác GẦN NHẤT trong mặt phẳng, nên vùng của một ô trên một mặt là lục giác
   (đa giác lồi cạnh thẳng). Chứng minh bằng máy với số hữu tỉ chính xác cho cây so sánh ở góc phần tư thứ nhất: `tools/verify_hex_rounding.py`
   (10 lá, mỗi lá là đa giác lồi, mọi đỉnh của lá gần góc ô thoi được chọn nhất; các lá phủ kín ô thoi, tổng diện tích = 1; năm điều kiện của mã
   — r2 < (1+r1)/2, r1+r2 < 1, r2 < r1/2, r2 < 2·r1, 2·r1−1 < r2 — đúng là các đường trung trực giữa các cặp góc ô thoi, tính từ
   d(a, b) = (r1−a)² − (r1−a)(r2−b) + (r2−b)²). Phần gập theo dấu
   x, y là phép đối xứng của lưới; mã C thật (cả bốn góc phần tư) được kiểm bằng `H3Geometry.Hex2dRoundingIsNearestCenter` (hơn 500 000 điểm,
   ngẫu nhiên và lưới nhị phân 1/64 quanh gốc, so với tâm gần nhất tìm vét cạn).
4. **Biên ô** — `_faceIjkToCellBoundary` (faceijk.c): đỉnh lục giác lấy trên lưới nền 33r (33r7r ở res lớp III), chiếu ngược bằng cùng
   phép gnomonic (`_hex2dToGeo`) của mặt chứa đỉnh. Res lớp III: khi một cạnh lục giác cắt cạnh mặt, thêm đỉnh tại giao điểm (`_v2dIntersect`), nên
   mỗi đoạn biên nằm trọn trên một mặt và là một cung tròn lớn. Res lớp II: chú thích của mã nói "Class II cell edges have vertices on the face
   edge, with no edge line intersections"; kiểm lại bằng tính toán: trong lưới nền 33r, ảnh của (1,0,0) và (0,1,0) qua `_downAp3` + `_downAp3r`
   là (3,0,0) và (0,3,0) (chạy trên chính hàm libh3, cùng 6 561 tâm thử), nên mọi tâm ô (a, b) có a + b ≡ 0 (mod 3). Sáu đỉnh lục giác lệch khỏi
   tâm (±2,±1), (±1,±2), (∓1,±1) có i + j ∈ {0, ±3}; cạnh mặt (0 → 1) là đường i + j = 3·maxDim, nên với mọi ô nó lệch khỏi tâm một lượng
   ≡ 0 (mod 3) ∈ {…, −3, 0, 3, …}: qua tâm và hai đỉnh đối, hoặc chạy dọc một cạnh, hoặc không chạm ô — không bao giờ cắt phần trong của cạnh lục
   giác. Hai cạnh mặt còn lại là ảnh của cạnh này qua phép quay 120° của lưới, phép quay giữ a + b mod 3. Vậy mọi cạnh lục giác nằm trọn trên một mặt.
   ⇒ Vùng của ô là đa giác cầu với cạnh là cung tròn lớn giữa các đỉnh liên tiếp mà cellToBoundary trả về; §19.2 cho hộp của nó.
5. **Chỗ duy nhất libh3 xấp xỉ có chủ ý**: ở res lớp III, giao điểm bị bỏ (không thành đỉnh) khi cách đỉnh lục giác dưới `FLT_EPSILON`
   (≈ 1.19e-7) theo mỗi trục trong đơn vị lưới nền (`_v2dAlmostEquals`, vec2d.c:64). Khi đó biên thật lệch khỏi chuỗi cung một đoạn
   ≲ 1.2e-7 đơn vị, mà ô rộng ≈ 3.5 đơn vị — tức ≲ 4e-8 bề rộng ô. Hộp được nới thêm `kCellBoxMarginRel` = 1e-6 × cạnh lớn của hộp (dư ≥ 25 lần).
6. **Làm tròn số double**: libh3 tính mỗi đỉnh và mỗi quyết định gán ô bằng vài chục phép double, với tọa độ lưới ≤ ~10⁷ đơn vị ở res 15, nên sai
   số cỡ 10⁻¹³° (vài trăm ulp của góc 180°). Độ nới tuyệt đối `kCellBoxMarginDeg` = 1e-9° dư hàng nghìn lần. Đây là ước lượng, không phải phân tích
   sai số hình thức; thực đo: không điểm nào cần tới độ nới (mục 7).
7. **Kiểm vét cạn ở res thô**: `CellBox.EveryCellCoarseResBoundaryNeighbourhood` lấy MỌI ô ở res 0–2 (122 + 842 + 5 882 ô, gồm 12 ngũ giác mỗi
   res và mọi ô vắt qua cạnh mặt), và với `PIP_EXHAUSTIVE` mọi ô ở res 0–4 (thêm 41 162 và 288 122 ô); trên mỗi cạnh 7 điểm trên cung và 6 điểm lệch
   hai phía (1e-9 / 1e-6 / 1e-3 độ dài cạnh), quanh mỗi đỉnh 24 điểm; mỗi điểm phải nằm trong hộp của ô mà latLngToCell gán cho nó.
   Kết quả (2026-10-15, `PIP_EXHAUSTIVE=2`): res 0–4, 336 130 ô, 147 430 800 điểm sát biên / đỉnh — **0 điểm nằm ngoài hộp**; (res 0: 52 560 điểm, res 1: 394 200, res 2: 2 575 440, res 3: 18 212 040, res 4: 126 196 560; 0.2–18% rơi vào ô Fallback sát cực / antimeridian). Mặc định (không PIP_EXHAUSTIVE) test chạy res 0–2 trong ~10 s.

Còn lại (không sửa được ở mức dự án): đây là lập luận đọc mã cộng kiểm bằng máy, không phải chứng minh hình thức trên mã C và số học dấu phẩy
động (việc đó cần công cụ kiểu Coq / Frama-C cho toàn bộ libh3); và nó gắn với libh3 v4.1.0 — đổi phiên bản thì phải đọc lại các hàm ở trên (các
test hộp ô sẽ báo nếu hành vi đổi).

### 19.7 Benchmark chuẩn sau §19 (lượt 2026-10-15 05:17 UTC, cắm sạc; canary một luồng trung vị 4.00 GHz; nhật ký Windows sạch)

Lượt trước (§17.7, 2026-10-14 15:59 UTC) được lưu nguyên vẹn ở `history.zip`, `archive/benchmark_2026-10-14_1559_s17/`. 0 điểm sai của Tri-State / GEOS / slab trên 547 triệu điểm, 0 điểm khác GEOS.

| Trung vị 7 nước | §17.7 | §19 |
|---|---|---|
| Tri-State, điểm đều, một luồng (Mpts/s) | 85.0 | 87.4 (từng nước ×0.94–1.05, trung vị ×1.02) |
| Tri-State, điểm sát biên, một luồng (Mpts/s) | 15.9 | 16.2 (×0.99–1.11, trung vị ×1.02) |
| Tri ÷ Juhász, điểm đều / sát biên | ×5.54 / ×1.04 | ×5.70 / ×1.03 |
| Tri ÷ GEOS, điểm đều / sát biên | ×24.7 / ×8.9 | ×24.7 / ×8.7 |
| 12 luồng, Tri-State, điểm đều / sát biên (Mpts/s) | 452 / 65 | 445 / 74 |
| Tổng thời gian dựng 7 nước, một luồng (s) | 6.68 | 6.37 |
| Bộ nhớ Tri-State, nhỏ nhất – lớn nhất (MB) | 4.59 – 47.39 | 4.50 – 47.33 |
| On-the-fly: GEOS nhanh hơn Tri-State | 12/14 | 12/14 |

Đọc: hộp ô chứng minh được và quy tắc miền tọa độ không làm chậm hệ thống — mọi thay đổi nằm trong nhiễu 5–10% giữa các lượt (§14); bộ nhớ nhỏ hơn chút vì ít ô biên hơn (§19.4). Điểm sát biên nhích lên ×1.02 (IDN, CAN ×1.10) nhưng cũng trong nhiễu; chỗ yếu so với Juhász ở USA, RUS, CAN vẫn còn.

## 20. Các điểm yếu còn lại so với kỳ vọng của bài: thử khắc phục theo thứ tự

Sau §19 còn bốn điểm yếu: (1) on-the-fly GEOS thắng 12/14 cấu hình của Bảng 4; (2)–(3) điểm sát biên chậm hơn Juhász ở USA, RUS, CAN
(Tri ÷ Juhász 0.63 / 0.69 / 0.87 ở lượt §19.7); (4) bộ nhớ Tri-State lớn hơn GEOS và phần «succinct» của bài gần như không có tác dụng (§6).
Người dùng duyệt làm theo thứ tự: (1) báo cáo on-the-fly đúng định nghĩa và đo với bộ dựng song song; (2) hạ ngưỡng lưới con; (3) Tri-State
phân cấp đi xuống nếu (2) chưa đủ; (4) nén cạnh kiểu succinct.

### 20.1 On-the-fly: đường một lệnh và bộ dựng song song (đã làm)

**Vấn đề đo.** Bảng 4 tính on-the-fly của Tri-State = mã hóa MỌI điểm ở res mịn + dựng + join, đúng pipeline tách pha của bài. Nhưng
không ai gọi Tri-State như vậy: đường dùng thật là một lệnh `contains_batch` trên lon/lat thô, trong đó lưới thô (§17) loại điểm ở xa đa giác
trước khi mã hóa ở res mịn. Với lưới Fibonacci toàn cầu, phần lớn điểm nằm xa Brazil / Nam Phi nên đường này rẻ hơn hẳn. `juhasz_bench` đã đo
nó từ §15 (cột `fused_s`) nhưng báo cáo không dùng. Ngoài ra cột phủ ô của Tri-State ở hàng nhiều luồng vẫn là bộ dựng một luồng, dù §18 đã
có `build_threads`.

**Thay đổi** (chỉ công cụ đo và báo cáo, engine không đổi):
- `tools/juhasz_bench.cpp`: `build_all` dựng thêm Tri-State với `build_threads` = số luồng phần cứng (cùng vòng xoay, lấy lần nhanh nhất);
  hàng nhiều luồng của Tri-State ghi thời gian đó vào `cover_s`. `polygonToCells` của libh3 và prepare của GEOS không có bản song song nên
  giữ số một luồng. CSV không đổi cột.
- `python/report_juhasz.py`: thêm chỉ số **on-the-fly một lệnh** = `cover_s + fused_s` (Tri-State, Juhász; GEOS = prepare + join) bên cạnh
  on-the-fly tách pha. Bảng 4a có cả hai cột và hai tỉ số so với GEOS; Bảng 4b thêm cột một lệnh ở 1 luồng và ở mọi luồng, cùng thời gian dựng
  song song; mục 3 của «Đọc Bảng 4» và headline nêu cả hai cách đếm; Hình 8 (trái) vẽ đường một lệnh, Tri-State tách pha thành nét đứt.

**Kết quả** (lượt tạm 2026-10-15, cắm sạc, cùng cấu hình full của Bảng 4; số chuẩn ở §20.5):

| | GEOS nhanh hơn Tri-State |
|---|---|
| On-the-fly tách pha (như bài), 1 luồng | 12/14 |
| On-the-fly một lệnh, 1 luồng | 8/14 |
| On-the-fly một lệnh, 12 luồng (dựng song song) | 5/14 |

- Bộ dựng song song ở 12 luồng: London res 9 / 10 ×3.5 / ×3.6, Brazil ×3.5, Nam Phi ×2.8–2.9.
- Ví dụ một lệnh, 1 luồng: Brazil res 5, 5M điểm 88 ms so với GEOS 109 ms (tách pha 172 ms); Nam Phi res 6, 5M điểm 61 ms so với 73 ms.
- Chỗ còn thua đều là Nam Phi (prepare GEOS 2 ms, đa giác 2 203 đỉnh) hoặc 100k–1M điểm: thời gian dựng chỉ mục Tri-State (13–65 ms một
  luồng, 4.6–18 ms 12 luồng) lớn hơn cả truy vấn GEOS. Không bộ dựng lưới nào rẻ bằng prepare của GEOS, nên với rất ít điểm GEOS sẽ luôn thắng.
- Đây là sửa định nghĩa đo cho đúng cách dùng, không phải tăng tốc engine; báo cáo vẫn in số tách pha như bài để so được với Juhász.

### 20.2 Hạ ngưỡng lưới con (đã đo — không có lợi, giữ E = 64)

§12.2 chỉ đo E ≥ 16, nhưng ở USA / RUS res 6 phần lớn ô biên nhiều cạnh có 3–15 khe (trung bình 5.2 / 4.2 khe mỗi ô biên), tức dưới mọi E
đã đo. `tools/subgrid_probe` thêm biến thể `g4_e2`, `g2_e2`, `g4_e4` (mọi ô > 2 / > 4 cạnh có lưới con). 1M điểm, 9 lượt xoay vòng, canary
3.92–4.04 GHz, A/A trong ±1.5%, 0 điểm sai ở mọi biến thể:

| Biến thể | USA res 6 sát biên | RUS res 6 | CAN res 8 | bộ nhớ |
|---|---|---|---|---|
| off / off_aa (Mpts/s) | 15.69 / 15.87 | 15.89 / 15.96 | 12.70 / 12.67 | 4.50 / 5.42 / 47.33 MB |
| g4_e2 (73% / 67% / 13% ô có lưới con) | 14.58 (×0.93) | 13.98 (×0.88) | 11.71 (×0.92) | ×1.47 / ×1.43 / ×1.10 |
| g2_e2 | 14.32 (×0.91) | 13.97 (×0.88) | 11.61 (×0.91) | ×1.17 / ×1.15 / ×1.03 |
| g4_e4 | 15.41 (×0.98) | 14.61 (×0.92) | 12.76 (×1.00) | ×1.37 / ×1.28 / ×1.00 |
| g4_e8 … g4_e64 | ×1.00–1.02 | ×0.96–1.00 | ×1.00–1.03 | ≤ ×1.18 |
| Juhász (sai 49–50%) | 23.90 | 22.87 | 13.57 | 6.29 / 12.58 / 402.65 MB |

Điểm đều không đổi. Chia nhỏ ô làm **chậm đi**: lát cắt cần quét ngắn hơn, nhưng mỗi điểm trả thêm tính hộp con và tra thư mục, mà quét 5 cạnh
bằng AVX2 vốn đã rẻ. Kết luận của §12.2 đúng cả ở E nhỏ: chỗ thua Juhász không nằm ở số cạnh phải quét. Mặc định giữ G = 4, E = 64.

### 20.3 Tri-State phân cấp đi xuống (không làm — giới hạn trên đã đo không thắng)

Ý tưởng: ô biên nhiều cạnh chia tiếp thành ô con H3 res+1 / res+2, mỗi ô con có ba trạng thái riêng. Với Tri-State, res chỉ là núm hiệu
năng (đáp án luôn exact), và từ §17 lưới thô đã gộp phần trong thành khối. Vì vậy **dựng cả chỉ mục ở res mịn hơn** là giới hạn trên của ý
tưởng này: ô biên ở res mịn có ít cạnh nhất có thể, còn phần trong vẫn rẻ. Đo bằng một chương trình tạm (không đưa vào kho; cùng khối lượng E7
như §20.2, 1M điểm, 7 lượt xoay vòng, canary ~4 GHz):

| res của Tri-State | 6 | 7 | 8 | 9 | Juhász res 6 |
|---|---|---|---|---|---|
| USA: khe / ô biên | 5.2 | 2.5 | 1.6 | 1.3 | |
| USA sát biên (Mpts/s) | 15.2 | 16.2 | 14.5 | 11.5 | 24.1 (sai 50%) |
| USA điểm đều (Mpts/s) | 85.8 | 99.3 | 96.0 | 20.4 | 24.5 |
| USA bộ nhớ (MB) / dựng (s) | 4.5 / 0.17 | 10.5 / 0.42 | 32 / 1.48 | 136 / 6.5 | 6.3 / 11.3 |
| RUS sát biên (Mpts/s) | 15.6 | 15.0 | 13.3 | 10.2 | 24.6 (sai 50%) |

Ở res 8–9 gần như mọi ô biên chỉ còn 1–2 cạnh nằm ngay trong bản ghi (không còn tầng D), nhưng bảng khối và bản ghi lớn lên nên trượt cache
nhiều hơn, và thông lượng giảm. Không res nào vượt ~16 Mpts/s. Phân cấp đi xuống bằng bảng con H3 còn thêm một lần truy cập ngẫu nhiên mỗi
điểm biên, nên không thể tốt hơn giới hạn trên này: **không cài**. (Điểm đều ở res 9 tụt còn 20 Mpts/s: bảng khối 136 MB vượt cache, ngoài
phạm vi mục này.)

**Kết luận cho điểm (2)–(3):** trên khối lượng E7 (mọi điểm cách cạnh 1e-3…1e-9°, 20% đúng trên đỉnh / cạnh), Tri-State tốn ~63 ns mỗi
điểm so với ~42 ns của Juhász ở 4 GHz: mã hóa ~15 ns như nhau, bảng khối rẻ hơn bảng băm, phần chênh là phép kiểm exact (lấy bản ghi ô biên +
kiểm cạnh). Juhász bỏ phép kiểm đó nên sai 49–50% số điểm. Khoảng chênh này là giá của tính exact trên khối lượng đối nghịch, không phải một
chỗ kém hiệu quả còn sửa được trong bố cục hiện tại. Ở 4/7 nước (VNM, NOR, IDN, CHL) Tri-State vẫn nhanh hơn Juhász cả trên điểm sát biên,
vì bảng băm của Juhász ở res mịn trượt cache. *(Đính chính §22.4: chỉ đúng với bảng băm như bài; với bảng chỉ khóa tra theo lô có prefetch,
Juhász nhanh hơn Tri-State trên điểm sát biên ở cả 7 nước, ×0.42–0.78.)*

### 20.4 Nén kiểu succinct: đo trước khi làm

Phân rã bộ nhớ ở res E7 (chương trình tạm, `TriStateIndex::memory_report`):

| Nước res | Fast tổng (MB) | bảng khối | bản ghi ô biên | tọa độ cạnh | Compact tổng | B / ô biên (Fast) |
|---|---|---|---|---|---|---|
| VNM 9 | 8.46 | 2.89 | 5.43 | 0.07 | 7.30 | 199 |
| NOR 9 | 26.45 | 5.34 | 20.66 | 0.32 | 21.99 | 164 |
| IDN 8 | 15.13 | 2.65 | 11.82 | 0.54 | 12.71 | 164 |
| CHL 8 | 10.62 | 1.22 | 8.60 | 0.66 | 8.79 | 158 |
| USA 6 | 4.50 | 0.29 | 1.92 | 2.28 | 3.57 | 300 |
| RUS 6 | 5.42 | 0.50 | 2.57 | 2.33 | 4.28 | 270 |
| CAN 8 | 47.33 | 13.19 | 30.75 | 3.16 | 40.27 | 197 |

(Ở Fast, ô ≤ 2 cạnh có cạnh nằm trong bản ghi 128 B, nên cột «tọa độ cạnh» chỉ là SoA của ô nhiều cạnh.) Giả thuyết ở lượt trước — «bộ nhớ
tốn vì cạnh bị lưu lặp ở nhiều ô» — chỉ đúng ở USA / RUS res 6. Ở res mịn, 65–80% là bản ghi ô biên (hộp 32 B, hai mặt nạ 16 B, cạnh nhúng
64 B) và phần còn lại là bảng khối. Một bố cục succinct thật (cạnh lưu một lần, ô giữ chỉ số cạnh, bản ghi rút gọn) ước tính giảm ~×2 (CAN
47 → ~20 MB, bảng khối 13 MB thành phần lớn nhất), vẫn trên GEOS (0.3–3.4 MB), và mỗi điểm biên thêm 1–2 lần truy cập bộ nhớ phụ thuộc
nhau. Chưa làm: chờ người dùng quyết có cần một bố cục bộ nhớ thấp với cái giá đó không.

### 20.5 Benchmark chuẩn sau §20 (lượt 2026-10-15 06:50–07:09 UTC, cắm sạc; canary một luồng trung vị 4.00 GHz; nhật ký Windows sạch)

Lượt §19 được lưu nguyên vẹn ở `history.zip`, `archive/benchmark_2026-10-15_0517_s19/`. Engine không đổi so với §19; chỉ `juhasz_bench`
(dựng song song ở hàng nhiều luồng) và báo cáo (on-the-fly một lệnh) đổi. 0 điểm sai của Tri-State / GEOS / slab, 0 điểm khác GEOS.

| | §19.7 | §20 |
|---|---|---|
| Tri-State, điểm đều / sát biên, một luồng, trung vị 7 nước (Mpts/s) | 87.4 / 16.2 | 83.9 / 15.9 (từng nước ×0.96–1.02 / ×0.90–1.01) |
| Tri ÷ Juhász, điểm đều / sát biên, trung vị | ×5.70 / ×1.03 | ×5.39 / ×0.88 |
| Tri ÷ GEOS, điểm đều / sát biên, trung vị | ×24.7 / ×8.7 | ×25.0 / ×8.6 |
| 12 luồng, Tri-State, điểm đều / sát biên (Mpts/s) | 445 / 74 | 407 / 68 |
| Tổng thời gian dựng 7 nước, một luồng (s) | 6.37 | 6.52 |
| Bộ nhớ Tri-State, nhỏ nhất – lớn nhất (MB) | 4.50 – 47.33 | 4.50 – 47.33 |
| On-the-fly, GEOS nhanh hơn Tri-State: tách pha / một lệnh 1 luồng / một lệnh 12 luồng | 12/14 / — / — | 12/14 / 8/14 / 5/14 |

Đọc: mọi số của engine nằm trong nhiễu giữa các lượt (§14). Trung vị Tri ÷ Juhász trên điểm sát biên tụt từ ×1.03 xuống ×0.88 KHÔNG phải hồi
quy: nước đứng giữa là CHL, có tỉ số sát 1, và lượt này Juhász trên CHL nhanh hơn 11% (18.3 → 20.4 Mpts/s) còn Tri-State chậm 4%
(18.8 → 18.0), nên tỉ số đổi phía (1.03 → 0.88). Từng nước: VNM ×1.38, NOR ×1.50, IDN ×1.17, CHL ×0.88, USA ×0.63, RUS ×0.67, CAN ×0.83. Với
tỉ số sát 1, trung vị 7 nước dao động ±15% giữa các lượt; con số bền hơn là «Tri-State thắng 3–4/7 nước trên điểm sát biên, thua rõ ở USA và
RUS res 6».

## 21. Bố cục Succinct: mã hóa ô biên gọn mà vẫn nhanh (`StoreLayout::Succinct`)

Người dùng (2026-10-15): phần «succinct» là cốt của bài báo, cần giữ nếu cân bằng được với tốc độ. §20.4 cho thấy bộ nhớ của Fast nằm ở
bản ghi 128 byte của từng ô biên và ở các bản sao tọa độ cạnh; Compact (bản bám bài: bản ghi 64 byte + SoA cạnh + Rank/Select) chỉ nhỏ hơn
Fast ×1.16–1.27 mà chậm ×2–3 trên điểm sát biên.

### 21.1 Thiết kế

Quan sát then chốt: mọi thứ một ô biên cần (`BBoxEdgeSet`) là dữ liệu GỐC của đa giác — cạnh là cạnh gốc đã chuẩn hóa x0 ≤ x1, breakpoint là
hoành độ một đỉnh gốc. Vì vậy (`include/pip/index/succinct_boundary_store.hpp`, `src/succinct_boundary_store.cpp`):
- **Bảng cạnh dùng chung**: mỗi cạnh khác nhau và mỗi breakpoint khác nhau lưu đúng một lần, 32 byte [x0, y0, x1, y1] căn 32 (một dòng
  cache), khử trùng theo mẫu bit (0.0 và −0.0 khác nhau). Phần tử 0 là cạnh lính canh (+∞, ·, −∞, ·).
- **Cạnh giả toàn cục cho breakpoint**: b thành (b, 1000, 1000, 1000). Với |px| ≤ 180, |py| ≤ 90 (miền mà kho ô biên nhận, §19.3): x-active
  khi b ≤ px ≤ 1000; dl = (b − px)(1000 − py) ≤ 0, dr = (1000 − py)(1000 − px) ≥ 910 · 820 nên det = dl − dr ≤ −7.4·10⁵, còn cận lọc
  A(|dl| + |dr|) < 10⁻⁹ — dấu luôn chắc chắn, đảo parity đúng khi b ≤ px. Cùng ngữ nghĩa với cạnh giả (b, ymax+1)–(xmax+1, ymax+1) của Fast
  nhưng không phụ thuộc ô, nên dùng chung được (`SuccinctStore.PseudoEdgeSemantics` kiểm 400 nghìn trường hợp, có px = b, ±1 ulp, lon ±180,
  lat ±90).
- **Bản ghi ô biên 32 byte** (hai bản ghi một dòng cache): góc (xmin, ymin) double, bề rộng / cao float làm tròn LÊN (xmax = xmin + double(w)),
  hai từ 32 bit. Ô ≤ 2 khe: s0, s1 = chỉ số trong bảng cạnh; bit 31 của s0 = u0. Ô > 2 khe: bit 31 của s1 = 1, s0 = u0 | chỉ số bản ghi phụ.
- **Bản ghi phụ 64 byte** cho ô nhiều khe: mặt nạ Stage 1, 8/w, 8/h, và danh sách chỉ số: ≤ 6 khe nằm ngay trong bản ghi phụ, dài hơn ở
  mảng `slots` u32; ô > 64 khe có lưới con 4×4 như Fast (§12.2), thư mục `SubDir` dùng chung kiểu với Fast. Danh sách đệm tới số chẵn bằng
  lính canh.
- `center_in` (chỉ baseline Juhász dùng) thành bitvector riêng.
- **Hộp biểu diễn được**: builder đưa mọi hộp ô về dạng (xmin, ymin, xmin + w, ymin + h) với w, h là float nhỏ nhất đủ chứa
  (`SuccinctBoundaryStore::representable`, nới ≤ 1 ulp float của bề rộng, ~6·10⁻⁸ tương đối), cho CẢ BA bố cục — nên ba bố cục có cùng
  ô biên, cùng tập cạnh; kho Succinct từ chối hộp chưa qua bước này.

Quan hệ với bài báo: phần «Succinct Bitwise Boundary Encoding» của bài là bitvector đánh dấu ô biên + rank để tới hình học của ô. Trong
engine phần đó nằm ở bảng khối (`bnd_mask` 49 bit mỗi khối, k = rank_base + popcount — rank trên bitvector ô biên) và giữ nguyên ở mọi bố
cục. Bố cục Succinct thực hiện mục tiêu bộ nhớ của bài cho phần hình học: không chép tọa độ, ô chỉ giữ chỉ số; Compact vẫn giữ nguyên dạng
chữ của bài (dòng bit Euler + Rank/Select cho offset) để đối chứng.

**Truy vấn** (`TriStateIndex::batch_staged<StoreLayout::Succinct>`): B prefetch bản ghi 32 byte; C kiểm hộp, rồi không rẽ nhánh: prefetch hai
cạnh (ô ≤ 2 khe) hoặc bản ghi phụ (ô nhiều khe); C2 xử lý bản ghi phụ (mặt nạ, lưới con) và prefetch cạnh (danh sách trong bản ghi phụ) hoặc
dòng chỉ số (danh sách ở `slots`); D kiểm cặp cạnh bằng `edge_flags2p` (đúng phép SSE2 của hai cạnh nhúng Fast); D2 quét danh sách bằng
`s2::scan_ids_avx2` (4 cạnh AoS một lượt, chuyển vị 4×4, cùng phép IEEE với `scan_simd`) hoặc `s2::scan_ids_pairs`. Lane không chắc chắn
(điểm suy biến) đi đường chính xác của riêng cạnh đó. Đường có thống kê QueryPath, `BatchMode::Simple` và `contains()` một điểm dùng
`SuccinctBoundaryStore::query`.

### 21.2 Các bước tối ưu và số đo

A/B trong cùng tiến trình (chương trình tạm, không đưa vào kho): mỗi nước dựng một lần, `reflatten` xoay vòng Fast / Fast (A/A) / Succinct /
Compact, khối lượng E7 (1M điểm sát biên seed 7, 1M điểm đều), một luồng, lần nhanh nhất của 9 lượt, canary 3.9–4.1 GHz, 0 điểm sai ở mọi
biến thể. Tách theo loại ô (USA res 6, điểm sát biên; ns mỗi điểm, Succinct − Fast):

| Bước | ô ≤ 2 khe (3%) | nhiều khe, ≤ 6 khe (32%) | nhiều khe, > 6 khe (64%) | USA ÷ Fast (cả khối) |
|---|---|---|---|---|
| bản đầu: danh sách luôn ở `slots`, quét từng cặp SSE2, điểm suy biến chạy lại cả danh sách | +1.4 | +8.8 | +20.7 | 0.82 |
| danh sách ≤ 6 khe nằm trong bản ghi phụ, prefetch cạnh ngay ở C2 | ≈ | ≈ | ≈ | 0.77–0.78 (trong nhiễu) |
| kernel AVX2 theo chỉ số, lane không chắc xử lý riêng | +1.6 | +6.6 | +9.0 | — |
| thử tầng C3 «đọc dòng chỉ số rồi prefetch cạnh»: **bỏ** (chậm hơn) | +1.0 | +7.1 | +12.7 | — |
| bản cuối (phần dư của AVX2 đi cùng đường với lính canh) | +1.6 | +7.1 | +9.6 | 0.84 |

Phần chênh còn lại ở ô nhiều khe là một bước đọc phụ thuộc thêm (bản ghi → bản ghi phụ), cái giá cấu trúc của bản ghi 32 byte; bảng cạnh
nằm trong L2/L3 nên prefetch thêm không bù được (bước C3).

**Bản cuối, 7 nước** (2026-10-15, A/A trong ±1.6%):

| Nước res | bộ nhớ Fast → Succinct (MB) | Fast ÷ Succinct | sát biên Succinct ÷ Fast | đều | dựng Succinct ÷ Fast | Compact: bộ nhớ ×, sát biên ÷ Fast |
|---|---|---|---|---|---|---|
| VNM 9 | 8.46 → 4.57 | ×1.85 | 1.00 | 1.01 | 1.01 | ×1.16, 0.52 |
| NOR 9 | 26.45 → 11.66 | ×2.27 | 0.99 | 1.01 | 1.01 | ×1.20, 0.49 |
| IDN 8 | 15.13 → 7.01 | ×2.16 | 0.99 | 0.98 | 0.95 | ×1.19, 0.45 |
| CHL 8 | 10.62 → 4.77 | ×2.22 | 1.02 | 1.02 | 1.00 | ×1.21, 0.50 |
| USA 6 | 4.50 → 3.04 | ×1.48 | 0.84 | 1.01 | 1.00 | ×1.26, 0.52 |
| RUS 6 | 5.42 → 3.61 | ×1.50 | 0.83 | 0.99 | 1.02 | ×1.27, 0.52 |
| CAN 8 | 47.33 → 26.47 | ×1.79 | 0.93 | 0.97 | 1.01 | ×1.18, 0.37 |

Đọc:
- Succinct **nhỏ hơn cả Compact** ở mọi nước (Compact là bản bám chữ của bài), và nhỏ hơn Fast ×1.5–2.3.
- **Tốc độ ngang Fast** ở điểm đều (0.97–1.02), thời gian dựng (khử trùng cạnh bằng bảng băm không đáng kể) và điểm sát biên ở res mịn
  (VNM, NOR, IDN, CHL: 0.99–1.02). Chậm hơn ở res thô nơi đa số ô biên có nhiều khe: USA / RUS res 6 ×0.83–0.84, CAN ×0.93.
- So với Compact: cùng mục tiêu bộ nhớ, nhanh gấp ×1.6–2.6 trên điểm sát biên (×1.6 ở USA / RUS, ×2.0–2.6 ở các nước còn lại).
- Sau Succinct, phần lớn bộ nhớ còn lại là bảng khối (CAN 13.2 / 26.5 MB) — chung cho mọi bố cục, ngoài phạm vi mục này.

### 21.3 Kiểm chứng

- `tests/test_succinct_store.cpp` (4 test mới):
  - `SuccinctStore.RepresentableBox`: 200 nghìn hộp (bề rộng 10⁻¹²…3°): chứa hộp vào, cố định khi áp lần hai, nới ≤ 1 ulp float.
  - `SuccinctStore.PseudoEdgeSemantics` (ở trên).
  - `SuccinctStore.PerCellMatchesReference`: sao 6000 đỉnh có lỗ ở res 7 và 9; lưới con {tắt, G2/E2, G4/E2, G4/E64} × Stage 1 bật/tắt × kernel
    {cặp SSE2, AVX2}; từng ô: hộp (từng bit), u0, center_in, nội dung danh sách (cạnh thật rồi cạnh giả, đệm lính canh; trong bản ghi phụ hay
    ở `slots`), mặt nạ, thư mục lưới con; bảng cạnh không phần tử trùng và ≤ số đỉnh đa giác; `query`, `stage2` và đường pipeline (head →
    head_many → pair / scan) bằng `BBoxEdgeSet::contains` trên điểm ngẫu nhiên, biên tiểu ô (± 1 ulp, ± biên an toàn), góc, đỉnh, trung điểm
    cạnh, hoành độ breakpoint, góc hộp — 15.5 triệu phép so khớp.
  - `SuccinctIndex.MatchesGroundTruthAndFast`: đa giác thưa / dày / fractal có lỗ / gần cực (80°, có ô Fallback); mọi đường (Staged có / không
    lưới thô, Simple, có thống kê, encoder libh3, cell id cho sẵn, đa luồng, một điểm) × hai chế độ đường chính xác, ~50 nghìn điểm đều + sát
    biên + đỉnh: 0 điểm khác ground truth; bộ nhớ nhỏ hơn Fast.
- `tests/python/test_bindings.py::test_layouts_agree`: module Python nhận `layout="succinct"`; ba bố cục cho cùng cặp join, succinct nhỏ nhất.
- Kết quả: g++-13 133/133, Python 23/23, ASan + UBSan 20 test liên quan sạch, clang build sạch và qua test Succinct.

### 21.4 Giới hạn

- Ô nhiều khe tốn thêm một lần đọc phụ thuộc so với Fast: điểm sát biên ở res thô (USA / RUS res 6) chậm ×0.83–0.84 so với Fast — tức xa
  Juhász thêm ở đúng chỗ Tri-State vốn thua (§20.3).
- Hộp ô nới ≤ 1 ulp float bề rộng ở mọi bố cục; ở res rất mịn (res 15, ô ~5·10⁻⁶°, ulp float ở 100° là 7.6·10⁻⁶°) hộp có thể nới gấp đôi bề
  rộng — vẫn đúng (hộp chỉ cần chứa ô) nhưng ô biên có thêm cạnh. Các res benchmark (5–12) không bị ảnh hưởng đo được.
- Kernel AVX-512 không có bản theo chỉ số riêng (mức Avx512 dùng `scan_ids_avx2`); danh sách ngắn nên 4 cạnh một lượt đã đủ.

### 21.5 Quyết định: Succinct là bố cục mặc định; benchmark chuẩn sau §21

Người dùng giao quyết định theo tiêu chí «bám sát bài báo»: mã hóa ô biên gọn là cốt của bài, và Succinct thực hiện được nó với tốc độ ≈
Fast ở mọi nơi trừ điểm sát biên res thô. Từ nay **mặc định = Succinct** ở `TriStateOptions::layout` (trước là Compact — lệch với mọi đường
chính, vốn dùng Fast), `PolygonJoin::Options::layout`, module Python (`layout="succinct"`), mọi biến thể `tristate*` của `phase5_bench`
(trừ `tristate_phase5` = engine Pha 4–6, giữ Fast), `juhasz_bench` và `build_probe`. Fast (nhanh nhất, tốn bộ nhớ) và Compact (dạng chữ của
bài) vẫn là tùy chọn. `test_boundary_store` sửa một chỗ ngầm giả định mặc định Compact (`idx.store()` → `boundary_count()`); nhãn hình
«Tri-State (exact, Fast)» thành «Tri-State (exact)», bảng định nghĩa của báo cáo ghi bố cục lấy từ cột `layout`.

**Benchmark chuẩn** (lượt 2026-10-15 08:38–08:56 UTC, cắm sạc, canary một luồng trung vị 4.01 GHz, nhật ký Windows sạch; lượt §20 lưu ở
`history.zip`, `archive/benchmark_2026-10-15_0650_s20/`). 0 điểm sai của Tri-State / GEOS / slab.

| | §20 (Fast) | §21 (Succinct) |
|---|---|---|
| Bộ nhớ Tri-State (MB): VNM / NOR / IDN / CHL / USA / RUS / CAN | 8.46 / 26.45 / 15.13 / 10.62 / 4.50 / 5.42 / 47.33 | 4.57 / 11.66 / 7.01 / 4.77 / 3.04 / 3.61 / 26.47 |
| Điểm đều một luồng, trung vị (Mpts/s); từng nước | 83.9 | 84.9; ×0.94–1.01 (trung vị ×0.96) |
| Điểm sát biên một luồng, trung vị (Mpts/s); từng nước | 15.9 | 13.5; VNM / NOR / IDN / CHL ×0.97–1.12, USA ×0.85, RUS ×0.81, CAN ×0.79 |
| Tri ÷ Juhász sát biên: VNM / NOR / IDN / CHL / USA / RUS / CAN | 1.38 / 1.50 / 1.17 / 0.88 / 0.63 / 0.67 / 0.83 | 1.41 / 1.49 / 1.32 / 1.00 / 0.55 / 0.56 / 0.74 |
| Tri ÷ Juhász / GEOS, trung vị, điểm đều | ×5.39 / ×25.0 | ×5.25 / ×23.9 |
| 12 luồng, điểm đều / sát biên (Mpts/s) | 407 / 68 | 462 / 71 |
| Tổng thời gian dựng 7 nước (s) | 6.52 | 6.73 |
| On-the-fly, GEOS nhanh hơn: tách pha / một lệnh 1 luồng / một lệnh 12 luồng | 12 / 8 / 5 (trên 14) | 12 / 9 / 5 (trên 14) |

Đọc: bộ nhớ giảm ×1.5–2.3 đúng như A/B (§21.2). Điểm sát biên ở USA / RUS chậm ×0.81–0.85, khớp A/B (×0.83–0.84). CAN ×0.79 ở đây tệ hơn A/B
cùng tiến trình (×0.93), nhưng Juhász trên CAN cũng chậm đi 11% giữa hai lượt (15.7 → 13.9 Mpts/s), nên một phần là dao động giữa các lượt;
con số A/B là ước lượng đáng tin hơn. Các nước res mịn và điểm đều nằm trong nhiễu giữa lượt (§14). On-the-fly một lệnh: BRA res 6, 5M điểm đổi
phía (§20: Tri-State 106 ms, GEOS 110 ms; §21: 112.3 so với 111.9 ms — hòa trong nhiễu) nên 8 → 9/14. Chỗ Tri-State thua Juhász trên điểm sát biên (USA, RUS, CAN; §20.3)
sâu thêm ~15% — đó là cái giá đã chọn để giữ phần succinct của bài trên đường chính; ai cần tốc độ tối đa ở res thô dùng `StoreLayout::Fast`.
Điểm đều theo từng nước: 6/7 nước chậm đi nhẹ (×0.94–1.01, trung vị ×0.96), trong nhiễu giữa lượt nhưng cùng chiều — không nên tóm là
«giữ nguyên» (A/B cùng tiến trình ở §21.2: 0.97–1.02).

## 22. Kiểm tra công bằng và benchmark chuẩn phiên bản 2

Người dùng (2026-10-19) yêu cầu năm phép kiểm thường làm với một sản phẩm nghiên cứu: số liệu có khớp dữ liệu thô không, baseline có công
bằng không, các tài liệu có nhất quán không, thiết kế thí nghiệm, và khả năng tái lập. Sau đó duyệt sửa ba mục: (1) thêm khối lượng điểm đều
trong đa giác và báo kèm Tri-State tắt lưới thô; (2) thêm một Juhász với bảng băm tối ưu; (3) sửa các chỗ diễn đạt sai, rồi đo lại.

### 22.1 Kết quả kiểm tra (trước khi sửa)

- **Số liệu so với dữ liệu thô:** hai script độc lập (không dùng `report_*.py`) tính lại Bảng 1–3 từ `results.csv` (310 ô) và các con số đếm
  của Bảng 4 từ `results_juhasz.csv` (12/14, 9/14, 5/14, 14/14, khoảng Level 2, encode rate, join speedup): **0 ô lệch**.
- **Cách đếm điểm:** «0 điểm sai trên 547 triệu điểm» là số *lần đánh giá*: `bench_mt` đo lại đúng các điểm của `bench` ở 6 mức luồng. Số điểm
  khác nhau là 85 triệu. Các hàng Tri-State / Juhász của Bảng 2 (`bench_res`) không được kiểm chéo với GEOS (cột `vs_geos_mismatch` trống) vì
  GEOS đo ở một lượt riêng.
- **Khối lượng «điểm đều»** rải trong hộp bao, nên phần lớn điểm nằm ngoài đa giác: tỉ lệ điểm trong là NOR 1.5%, CHL 4.6%, USA 5.9%,
  IDN 19.8%, RUS 20.0%, VNM 25.7%, CAN 46.2% (hộp bao của RUS và USA gần trọn 360° kinh độ vì lãnh thổ vắt qua kinh tuyến 180°). Lưới thô (§17)
  trả lời các điểm đó rất rẻ; Juhász, GEOS, slab không có cơ chế tương đương. Các tỉ số ×5.25 (Juhász) và ×23.9 (GEOS) của §21.5 phần lớn đến từ đây.
- **Baseline Juhász chưa tối ưu:** bảng `CellHash` lưu cả mảng giá trị 4 byte không dùng (12 byte/khe), tra từng điểm, không prefetch,
  trong khi Tri-State có pipeline lô có prefetch. Cách cài bám mô tả của bài nhưng không phải bản tốt nhất của phương pháp đó; các nhận xét
  «Tri-State nhanh hơn Juhász cả trên điểm sát biên ở res mịn vì bảng băm của Juhász trượt cache» (§12.1, §12.3, §20.3) dựa vào điểm này.
- **Baseline khác:** slab chia ~√L dải cố định, không dò tham số (CAN điểm đều ×21.6, CHL sát biên ×12.6 cho thấy baseline yếu ở đa giác dài
  theo vĩ độ); bộ nhớ của GEOS là mức tăng heap (`mallinfo2`, gồm chi phí bộ cấp phát), các phương pháp khác tính bằng byte của cấu trúc.
- **Tài liệu:** README gốc vẫn dùng số của Tri-State phẳng §16 (GEOS ×8.9, Juhász ×1.8, 167 Mpts/s), 96 test C++ / 16 pytest (thực tế 133 / 23),
  encoder «23–32 lần»; spec §20.5 và §21.5 ghi Tri ÷ GEOS ×25.1 trong khi dữ liệu cho ×25.05 (đã sửa thành ×25.0); sau §21 điểm đều được
  tóm thành «giữ nguyên» trong khi 6/7 nước chậm đi (trung vị ×0.96, trong nhiễu nhưng cùng chiều).
- **Thiết kế / tái lập** (chưa sửa ở lượt này): mỗi ô là lượt nhanh nhất của 5 lượt, không ghi độ phân tán; ba kết quả trong spec (§20.3,
  §20.4, §21.2) đến từ chương trình tạm không đưa vào kho; script sinh PDF nằm ngoài kho.

### 22.2 Thay đổi (benchmark chuẩn phiên bản 2)

- `include/pip/index/cell_hash.hpp`: `CellSet` — tập chỉ lưu khóa (8 byte/khe, tải ≤ 0.7, cùng hàm băm và dò tuyến tính với `CellHash`),
  `contains_batch` tính khe của cả lô 256 phần tử trước rồi prefetch khe của phần tử i + 16 trong lúc dò phần tử i. Khóa 0 không bao giờ thuộc tập.
- `JuhaszBaseline`: tham số `JuhaszTable {Paper, Tuned}` (mặc định Paper, mọi lời gọi cũ không đổi); Tuned dùng `CellSet` cho mọi đường
  (một điểm, lô, lô cell id). Kết quả hai bảng giống hệt.
- `benchmark/data_generator.hpp`: `fill_uniform_inside_soa` — lấy mẫu loại bỏ theo lô 2^20 ứng viên đều trong hộp bao, giữ ứng viên mà vị từ
  (ở đây `AcceleratedPip`, exact, chạy song song) đánh dấu nằm trong; tất định theo seed.
- `tools/phase5_bench.cpp`:
  - `bench`: thêm khối lượng `inside` (10M điểm đều trong đa giác, seed 105) bên cạnh `uniform` (seed 101) và `boundary` (seed 102); thêm hai
    phương pháp `tristate_flat` (cùng chỉ mục, `set_coarse(false)` chỉ trong lúc chạy, đo xen kẽ với `tristate`) và `juhasz_tuned`.
  - `bench_res`: thêm `juhasz_tuned`; đầu ra GEOS của từng khối lượng được giữ lại làm oracle cho mọi hàng theo res (`measure_rr` nhận
    `geos_out` có sẵn).
  - `bench_mt`: thêm `juhasz_tuned`.
- `tools/juhasz_bench.cpp`: hàng `juhasz_tuned` (cùng phủ libh3; cover_s = polygonToCells + dựng bảng tối ưu; join và đường một lệnh đo trong
  cùng vòng xoay); cảnh báo nếu kết quả khác `juhasz`.
- Báo cáo: `report_benchmark.py` — Bảng 1 có cột «% trong» và ba khối lượng, **Bảng 1b** (kiểm tra công bằng), Bảng 2 / 3 / Hình 1–5 có
  Juhász tối ưu, «Kết quả chính» đếm điểm khác nhau và số lần đánh giá, số hàng có kiểm chéo GEOS, và kết luận theo số đo (vùng ±10% = ngang);
  `report_juhasz.py` — Bảng 4a/4b có Juhász tối ưu, mục 5 của «Đọc Bảng 4» so cả hai bảng; `visualize_results.py` có màu cho hai phương pháp mới.
- Test mới: `CellSet.MatchesCellHashIncludingZeroKeyAndBatches`, `TriState.JuhaszTunedTableMatchesPaperTable` (res 7 và 9, mọi đường, ô 0,
  dựng từ chỉ mục lẫn từ phủ libh3), `DataGenerator.UniformInsidePointsAreInsideDeterministicAndUniform`. g++-13 136/136, pytest 23/23,
  clang và ASan + UBSan sạch ở các test mới và liên quan.

### 22.3 Benchmark chuẩn phiên bản 2 (lượt 2026-10-19 05:50–06:17 UTC, cắm sạc; canary một luồng trung vị 3.98 GHz; nhật ký Windows sạch)

Lượt §21 được lưu nguyên vẹn ở `history.zip`, `archive/benchmark_2026-10-15_0838_s21/`. Engine không đổi so với §21, nên lượt này cũng là phép
đo nhiễu: Tri-State lượt mới ÷ lượt §21 trung vị ×0.99 (từng nước ×0.94–1.04 điểm đều, ×0.96–1.22 sát biên); Juhász, GEOS, slab ×0.99–1.02.

**Độ đúng:** 0 điểm sai của Tri-State, Tri-State phẳng, GEOS, slab trên **149 triệu điểm khác nhau** (617 triệu lần đánh giá của Tri-State);
0 điểm khác GEOS trên 241 hàng có kiểm chéo, nay gồm cả Bảng 2. Hai bảng của Juhász cho kết quả giống hệt nhau ở mọi hàng.

| Trung vị 7 nước, một luồng | đều · hộp bao | đều · trong đa giác | sát biên |
|---|---|---|---|
| % điểm nằm trong đa giác | 19.8% | 100% | 55.1% |
| Tri-State (Mpts/s) | 82.6 | 55.4 | 13.0 |
| Tri-State phẳng (tắt lưới thô) | 27.6 | 28.2 | 13.2 |
| Juhász như bài / Juhász tối ưu | 15.6 / 23.9 | 21.6 / 29.8 | 15.3 / 27.7 |
| Juhász sai | 0.008–0.20% | 0.12–0.57% | 46–50% |
| Tri ÷ chính nó khi tắt lưới thô | ×3.23 (×2.46–4.42) | ×2.03 (×1.63–3.54) | ×0.99 (×0.98–1.01) |
| Juhász tối ưu ÷ như bài | ×1.59 (×1.15–2.39) | ×1.31 (×1.05–1.38) | ×1.81 (×1.24–2.07) |
| Tri ÷ Juhász như bài | ×5.74 (×2.78–13.45) | ×2.75 (×1.70–5.37) | ×1.04 (×0.54–1.51) |
| **Tri ÷ Juhász tối ưu** | **×3.09 (×2.32–5.62)** | **×1.99 (×1.53–3.89)** | **×0.64 (×0.42–0.78)** |
| Tri phẳng ÷ Juhász tối ưu | ×1.11 (×0.73–1.30) | ×0.94 (×0.60–1.10) | ×0.65 |
| Tri ÷ GEOS | ×23.1 | ×17.7 | ×8.0 |

Bộ nhớ bảng tối ưu nhỏ hơn bảng như bài đúng ×1.50 (VNM res 10: 403 → 268 MB). Bảng 2 (VNM): Juhász tối ưu res 7 → 10 = 1.05 → 268 MB,
33.2 → 21.5 Mpts/s trên điểm đều (bảng như bài 28.2 → 7.7), vẫn sai 43–50% trên điểm sát biên. 12 luồng: Tri-State 434 / 68 Mpts/s
(đều / sát biên); Tri ÷ Juhász như bài / tối ưu / GEOS / slab = ×4.23 / ×3.09 / ×28.2 / ×11.18 trên điểm đều, ×0.77 / ×0.55 / ×8.5 / ×3.90
trên điểm sát biên. Bảng 4: on-the-fly không đổi (GEOS nhanh hơn Tri-State 12/14 tách pha, 8/14 một lệnh một luồng, 5/14 một lệnh 12 luồng;
BRA res 6, 5M điểm lại đổi phía như ở §21.5 — hòa trong nhiễu); Level 2 join Juhász tối ưu ÷ Tri-State ×0.71–1.57 (trung vị ×1.28, bảng như
bài ×1.66), vì ở kịch bản toàn cầu phần lớn điểm rơi vào ô vắng mà bảng khối trả lời rẻ.

### 22.4 Đọc lại các kết luận cũ

- **Điểm đều: phần lớn lợi thế là lưới thô.** Bỏ lưới thô đi thì Tri-State chỉ ngang Juhász tối ưu (×1.11 trên điểm đều trong hộp bao, ×0.94
  trong đa giác; chậm hơn ở CAN ×0.60–0.73), dù vẫn đúng tuyệt đối. Tri-State phẳng đạt 26–31 Mpts/s ở 5/7 nước (CAN 17–18, NOR trong đa
  giác 17): ~36 ns/điểm ở 4 GHz, phần lớn là mã hóa H3 (~21 ns/điểm theo encode rate của Bảng 4) cộng tra bảng khối; ở CAN res 8 bảng khối
  13 MB vượt cache. Lưới thô thuộc DGGS (§17) nên là một phần hợp lệ của Tri-State, nhưng mọi tỉ số với phương pháp
  không có thứ bậc ô phải đọc cùng con số phẳng. Trên điểm đều trong đa giác lưới thô vẫn có ích (×2.03): phần sâu trong vùng trong cũng được
  trả lời ở khối thô.
- **Điểm sát biên: Tri-State chậm hơn Juhász tối ưu ở mọi nước** (×0.42–0.78, trung vị ×0.64; ~77 ns so với ~36 ns mỗi điểm ở 4 GHz). Các nhận
  xét ở §12.1, §12.3 và §20.3 rằng Tri-State nhanh hơn Juhász trên điểm sát biên ở VNM, NOR, IDN (CHL) vì bảng băm của Juhász trượt cache chỉ
  đúng với bảng như bài: một bảng chỉ khóa, tra theo lô có prefetch xóa phần lợi đó (VNM res 9: 13.6 → 26.5 Mpts/s). Khoảng chênh còn lại là
  giá của phép kiểm exact (bản ghi ô biên + kiểm cạnh), đúng phần Juhász bỏ qua và vì thế sai 46–50% số điểm này.
- **Juhász trên điểm đều trong đa giác sai 0.12–0.57%**, gấp ×1.1–35 so với trên điểm đều trong hộp bao (0.008–0.20%; NOR ×35, CHL ×11, USA ×8,
  CAN ×1.1 vì CAN đã có 46% điểm nằm trong): khối lượng hộp bao pha loãng độ sai bằng các điểm ở xa biên. Con số trong đa giác sát hơn với một truy vấn mà điểm nằm quanh vùng quan tâm.
- **Kết luận còn đứng:** đúng tuyệt đối (0 sai, 0 khác GEOS); nhanh hơn GEOS ×8.0–23.1 và slab ×3.9–11.1 (trung vị theo khối lượng); bộ nhớ
  nhỏ hơn bảng ô của Juhász ở res mịn (VNM res 9: 4.57 MB so với 33.6 MB bảng tối ưu); phép join đã dựng sẵn (Level 2) vẫn nhanh hơn ở trung vị.

### 22.5 Giới hạn

- Juhász tối ưu là bản hash-join dự án tự cài cho cùng phương pháp; chưa thử bảng cuckoo, dò SIMD theo nhóm (kiểu Swiss table) hay mảng ô sắp
  xếp + tìm theo khối, nên đây là cận dưới của một Juhász tối ưu hoàn toàn. Bảng như bài vẫn được đo và báo song song.
- Slab vẫn chưa dò số dải; GEOS vẫn đo bộ nhớ bằng mức tăng heap.
- Chưa làm (mục 4–5 của lượt kiểm tra): ghi độ phân tán giữa các lượt vào CSV; đưa các chương trình tạm (§20.3, §20.4, §21.2) và script sinh PDF
  vào kho.
- Chưa đo lại AVX-512 (§10, §12.5) với lưới thô và với Juhász tối ưu.

## 23. Xử lý theo ô cho điểm dày đặc quanh biên (đã đo — không đạt ngưỡng, không đưa vào engine)

Câu hỏi của người dùng (2026-10-19): có cách học thuật nào để Tri-State có được lợi thế «tốc độ thô cao nhất trên dữ liệu dày đặc quanh biên»
của Juhász không. Giới hạn đã biết (§20.3, §22.4): điểm cách cạnh 1e-9° thì mọi phương pháp exact phải kiểm hình học, nên Tri-State không thể
vượt hẳn Juhász trên khối lượng này; mục tiêu là thu hẹp từ ×0.64 về gần ×1. Kế hoạch được duyệt: đo trước khi làm, chỉ đưa vào engine nếu
nhanh hơn pipeline hiện tại ≥ ×1.3.

### 23.1 Chẩn đoán

`tools/cost_breakdown` (bố cục Fast; 1M điểm sát biên; ns mỗi điểm ở ~4 GHz):

| | USA res 6 | VNM res 9 |
|---|---|---|
| mã hóa H3 (chung cho cả hai phương pháp) | 22 | 23 |
| Tri-State: bảng khối / bản ghi ô biên + hộp / quét cạnh | 9 / 8 / 24 | 12 / 11 / 1 |
| Tri-State tổng; Juhász (bảng như bài) tổng | 63; 42 | 46; 70 |
| thứ tự ngẫu nhiên → 1000 ô nóng («chờ bộ nhớ») | 63 → 59 | 46 → 41 |
| 1000 ô nóng → điểm xếp theo ô («nhánh đoán sai») | 59 → 45 | 41 → 35 |

Điểm suy biến (đúng đỉnh / trên cạnh, 20%) chỉ thêm ~4 ns trung bình; phần lớn khoảng chênh là việc lặp lại cho từng điểm của cùng ô (đọc bản
ghi, dựng danh sách, rẽ nhánh theo loại ô, quét cạnh). Gợi ý: gom điểm theo ô để chia chi phí mỗi ô cho cả nhóm (radix-partitioned /
sort-merge join; vector hóa theo bản ghi — SIMD theo điểm thay vì theo cạnh; trong không gian: PBSM, Raster Join).

### 23.2 Cài đặt thử

- `BatchMode::Grouped`: các tầng 0 / A / B của `batch_staged` như thường (mã hóa, lưới thô, bảng khối — điểm Cin / Cout / Fallback xong ngay);
  điểm rơi vào ô biên được gom thành bản ghi 24 byte (k << 32 | i, x, y) trong mỗi khối `group_block` điểm, sắp theo k bằng radix LSD 11 bit
  (ổn định), rồi mỗi đoạn cùng k: đọc bản ghi ô một lần, kiểm hộp từng điểm, kiểm cả nhóm bằng `s2::points_ids_avx2` (4 điểm một vector, cạnh
  phát cho cả 4 lane, cùng dãy phép IEEE với `edge_flags`; lane không chắc đi đường chính xác của riêng cặp cạnh–điểm) trên danh sách cạnh
  đầy đủ của ô (bỏ qua mặt nạ Stage 1); ô có lưới con và điểm ngoài hộp đi đường từng điểm.
- Bản đầu đọc tọa độ theo chỉ số sau khi sắp (truy cập rải rác): USA tốt nhất ×1.10, VNM ×0.62–0.79. Bản cuối mang tọa độ theo bản ghi.
- `tools/grouped_probe`: cùng chỉ mục (Succinct), Staged và Grouped với khối 16K / 64K / 256K / 1M điểm, Juhász bảng tối ưu (§22), và hai mốc
  trên dãy đã xếp theo ô trước khi đo (thời gian xếp không tính): Tri-State Staged, Juhász tối ưu. Bốn khối lượng: sát biên 1M (seed 102),
  sát biên thưa (100K điểm đầu của chính khối lượng đó), đều trong đa giác 1M, đều trong hộp bao 1M. 5 lượt xoay vòng, lần nhanh nhất.

### 23.3 Kết quả (lượt 2026-10-19 07:42 UTC, cắm sạc, canary 3.93–4.16 GHz; 0 điểm lệch ground truth ở cả 224 phép đo)

Điểm sát biên 1M, ns mỗi điểm:

| Nước res | khe / điểm biên | điểm / ô biên (khối 64K / 1M) | Staged | Grouped tốt nhất (khối) | Staged ÷ Grouped | Juhász tối ưu | Tri ÷ Juhász (Staged → Grouped) |
|---|---|---|---|---|---|---|---|
| USA 6 | 9.6 | 5.9 / 79 | 75.1 | 61.2 (64K) | ×1.23 | 31.8 | ×0.42 → ×0.52 |
| RUS 6 | 8.0 | 4.7 / 61 | 74.0 | 63.1 (64K) | ×1.17 | 32.8 | ×0.44 → ×0.52 |
| VNM 9 | 2.3 | 2.8 / 26 | 46.0 | 55.5 (256K) | ×0.83 | 35.6 | ×0.77 → ×0.64 |
| NOR 9 | 2.4 | 1.5 / 8 | 68.7 | 86.1 (64K) | ×0.80 | 52.5 | ×0.76 → ×0.61 |
| IDN 8 | 2.7 | 1.8 / 14 | 52.3 | 67.1 (64K) | ×0.78 | 37.3 | ×0.71 → ×0.56 |
| CHL 8 | 3.0 | 2.1 / 18 | 50.7 | 61.2 (64K) | ×0.83 | 33.4 | ×0.66 → ×0.55 |
| CAN 8 | 3.4 | 1.3 / 6 | 76.1 | 80.3 (1M) | ×0.95 | 37.6 | ×0.49 → ×0.47 |

Điểm sát biên thưa (100K, một khối): USA ×1.29, RUS ×1.28 (khối 1M = cả tập, 2.4 MB bản ghi vừa L3), các nước khác ×0.87–1.02. Điểm đều
trong đa giác / trong hộp bao: ×1.00–1.11 (rất ít điểm vào ô biên, trong nhiễu). Mốc xếp sẵn theo ô (điểm sát biên 1M): Tri-State Staged nhanh hơn ×1.23–1.73,
Juhász tối ưu ×1.25–1.45 — Juhász hưởng lợi từ thứ tự theo ô gần như ngang Tri-State, nên ngay cả khi gom miễn phí, Tri ÷ Juhász trên điểm sát
biên vẫn chỉ ×0.44–0.80 (USA, RUS ×0.44–0.47).

### 23.4 Vì sao không đạt

- **Chi phí gom ngang phần tiết kiệm.** Đưa điểm về thứ tự ô (ghi bản ghi + 2 lượt radix + duyệt đoạn) tốn ~15–20 ns mỗi điểm biên; phần việc
  sau bảng khối mà nó thay thế chỉ ~13 ns ở res mịn (VNM: 46 − 33) và ~42 ns ở res 6 (USA: 75 − 33). Khối lớn (1M) thì bản ghi 24 MB vượt
  L3 và lượt sắp bị chặn bởi DRAM (USA 1M: 89.9 ns); khối nhỏ thì mỗi ô chỉ có 1–6 điểm, chi phí mỗi đoạn không được chia.
- **Mật độ theo ô thấp ở res mịn.** Cùng 1M điểm sát biên rải trên 42K ô (VNM res 9) hay 166K ô (CAN res 8) thay vì 12.7K ô (USA res 6). Dựng
  ở res thô thì nhiều điểm mỗi ô nhưng mỗi điểm phải kiểm 8–10 khe (USA, RUS); res mịn thì ít khe nhưng ít điểm mỗi ô — §20.3 đã cho thấy đổi
  res không thoát khỏi đánh đổi này.
- **Ước lượng ban đầu (~33–35 ns mỗi điểm) sai ở hai chỗ:** bỏ quên tra bảng khối (~9 ns, vẫn phải làm từng điểm trước khi biết ô biên) và
  đánh giá chi phí gom ~4 ns thay vì ~15–20 ns đo được.

### 23.5 Quyết định và tái lập

Không đưa vào engine (dưới ngưỡng ×1.3 ở 7/7 nước; chậm hơn ở 5/7). Mã đã gỡ; bản vá đầy đủ (`BatchMode::Grouped`, `points_ids_avx2`,
`SuccinctBoundaryStore::group`, `tools/grouped_probe.cpp`), CSV và nhật ký của lượt cuối nằm trong `history.zip`, `exp_s23_grouped/` (README
ghi cách áp bản vá và chạy lại). Kết luận cho câu hỏi ban đầu: trên điểm sát biên, khoảng chênh với một hash-join tối ưu là giá của phép kiểm
exact (đọc bản ghi ô + 2–10 phép định hướng mỗi điểm so với một lần tra bảng); gom theo ô không xóa được nó vì Juhász hưởng lợi từ cùng thứ tự.
Hướng còn lại (chưa đo): khi dữ liệu đầu vào ĐÃ có thứ tự không gian (vết GPS, AIS theo thời gian), mốc «xếp sẵn» cho Tri-State ×1.23–1.73 trên điểm
sát biên mà không tốn gì thêm (Juhász cũng được ×1.25–1.45) — đây là thuộc tính của dữ liệu, không phải của thuật toán.

## 24. Dọn codebase (không đổi kết quả)

Yêu cầu của người dùng (2026-10-19): tối ưu codebase — gọn hơn, sạch hơn — mà vẫn giữ nguyên kết quả. Quy tắc đặt trước: mỗi bước phải có
phép kiểm chứng rằng kết quả KHÔNG đổi (so từng byte), đi theo thứ tự rủi ro tăng dần: script Python → tool / build → engine.

### 24.1 Script báo cáo

- `report_benchmark.py` và `report_juhasz.py` từng import `visualize_results.py` (854 dòng) và `visualize_rerun.py` (565 dòng) chỉ để dùng
  ~20 hàm định dạng. Các hàm đó nay nằm trong `python/report_style.py` (~190 dòng; bỏ nhánh họa tiết `texture` không bao giờ bật).
- Mười script của các thí nghiệm đã xong đọc những thư mục kết quả đã chuyển vào `history.zip`, nên không chạy được trong cây mã:
  `visualize_results.py`, `visualize_rerun.py`, `visualize_avx512.py`, năm `summarize_*.py`, `scripts/make_figures.sh`, `scripts/run_lto_ab.sh`.
  Chúng được chép nguyên văn vào `history.zip/scripts_archive/` (README ghi script nào đọc thư mục nào) rồi gỡ khỏi cây mã.
- `app.py`: bỏ một biến và một tham số không dùng (pyflakes).
- Kiểm chứng: sinh lại báo cáo benchmark chuẩn từ cùng `results.csv` / `results_juhasz.csv` / bản đồ London — README, 8 hình PNG và 8 bảng CSV
  (17 tệp) giống từng byte với bản trước khi sửa (và với bản trong repo); bản nền tối vẫn chạy.

### 24.2 Tool và build

- Mười tool C++ chỉ phục vụ các thí nghiệm đã xong (`phase1_report` … `phase4_report` + `linear_block_table.hpp`, `fallback_probe`,
  `subgrid_probe`, `opt2_probe`, `build_probe`, `encoder_probe`, `coarse_probe`) và `scripts/run_phase4_{bench,stage1}.sh` chuyển vào
  `history.zip/tools_archive/` cùng khối CMake của từng tool (`CMakeLists_tools.txt`) để dựng lại với engine hiện tại. Giữ lại: `phase5_bench`,
  `juhasz_bench` (benchmark chuẩn), `cost_breakdown` (§12.3, §23.1), `gt_cli` (`validate_ground_truth.py`).
- Sửa cảnh báo duy nhất của build (`-Wdangling-else`, `tests/test_coarse.cpp`).
- Kiểm chứng (build sạch g++-13, LTO, cùng đường dẫn): `phase5_bench`, `juhasz_bench`, `cost_breakdown`, `gt_cli` giống từng byte với bản
  trước khi sửa, nên mọi số của benchmark chuẩn không đổi mà không cần đo lại. Build phần dự án 51 → 31 s (20 → 10 target), 0 cảnh báo;
  136/136 test qua.

### 24.3 Engine: đã kiểm, không đổi

- Code chết: dựng không LTO với `-ffunction-sections` + `--gc-sections`, lấy các hàm `pip::` có định nghĩa mạnh trong `libpip_core.a` mà không
  tệp chạy nào (test, `phase5_bench`, `juhasz_bench`, `cost_breakdown`, `gt_cli`) giữ lại: 5 / 133. Cả 5 đều đang dùng — `bucket_of`,
  `finish_cell` (đã inline vào nơi gọi), `PolygonJoin::memory_bytes` (module Python), `H3VecEncoder::front_end` và `encode` dạng AoS (API công
  khai; `front_end` cần cho `build_probe` / `encoder_probe` trong `tools_archive/`). Engine không có code chết để gỡ.
- Các biến thể chỉ dùng cho thí nghiệm (bố cục Compact / Fast, `BatchMode::Simple`, `HeadPath`, `ScanKernel::Skip`,
  `ExactFallback::Expansion`, `Stage1Mode`, CSR, ~1.1K dòng ở `include/pip/index/` + `src/`) vẫn được `phase5_bench` (E1–E8, ablation,
  `tristate_phase5`), module Python và test dùng. Gỡ chúng là quyết định phạm vi nghiên cứu (mất khả năng chạy lại ablation của §8–§12) và
  đổi nhị phân của benchmark (phải đo lại), nên KHÔNG làm ở đây. Chúng chỉ được chọn một lần mỗi lô, không nằm trong vòng lặp từng điểm.
- Đường nóng không sửa: không có lý do đo được (§20, §23 đã thử hai hướng chính cho điểm sát biên).

## 25. Kiểm phản chứng chuỗi lập luận về tính chính xác; sai số acos của libh3 quanh tâm mặt icosahedron

Bối cảnh (2026-11-14): audit bản thảo (`research/RESEARCH_LOG.md`, rủi ro R1) chỉ ra rằng định lý «Tri-State bằng vị từ exact với mọi điểm» dựa
trên ba mệnh đề mà hai trong số đó mới được kiểm trên điểm ngẫu nhiên hoặc ở res thô. Mục này cố tình tìm phản ví dụ cho từng mệnh đề ở chỗ
dễ sai nhất — sát cạnh và đỉnh của ô H3, lệch từng bước cỡ ulp — thay vì đếm thêm điểm ngẫu nhiên không sai.

### 25.1 Ba mệnh đề và công cụ

- **H1 (encoder).** `H3VecEncoder` trả đúng ô của `latLngToCell`. Dựa vào dải bảo vệ `eps = u·S·(Ka + Kb / sin r)` (Ka = 256, Kb = 16) và khe hòa
  mặt 1e-12: hằng số chọn rồi đo, không phải cận chứng minh (§6.3).
- **H2 (hộp ô).** Mọi điểm mà `latLngToCell` gán cho ô c nằm trong `cell_box_deg(c)`. §19.6 lập luận theo mã nguồn libh3 và kiểm vét cạn mọi ô
  ở res 0–4 (147 triệu điểm), nhưng điểm thử lệch khỏi cạnh theo tỉ lệ độ dài cạnh (1e-9 … 1e-3), và ở res 5–15 chỉ có điểm ngẫu nhiên.
- **H3 (chỉ mục).** Với ô biên, truy vấn tự kiểm lúc chạy (điểm ngoài hộp → `BoxViolation` → vị từ exact). Với ô Cin / Cout chỉ có một lần tra
  bảng, nên đúng sai phụ thuộc hoàn toàn vào H1 và H2.

`tools/exactness_probe` (target CMake cùng tên): mỗi ô lấy 6 vị trí trên mỗi cạnh (cung tròn lớn giữa hai đỉnh liên tiếp của `cellToBoundary`,
nội suy bằng long double; đỉnh là một trong số đó), từ mỗi vị trí lệch 8 hướng × 34 bước k × 2⁻⁴⁶° (1.4e-14° … 1e-5°): 9 828 điểm mỗi lục giác.
- `encoder`: res 0–10, 12, 15; tập ô: ngẫu nhiên toàn cầu, vắt qua biên mặt icosahedron, 12 ngũ giác + hai vòng, hai vòng quanh 20 tâm mặt, ô ở
  bán kính 1e-9 … 3e-3 rad quanh tâm mặt, dải vĩ độ 80–88.9°. Với mỗi điểm: ô của libh3, ô cuối của encoder, quyết định THÔ của kernel (bỏ qua
  cờ), và ô theo một mốc tham chiếu — cùng phép chiếu đại số của kernel tính bằng long double 80 bit. Đo phần dải bảo vệ thực sự cần
  (g = khoảng cách tới biên lục giác / eps trên các điểm mà quyết định thô khác libh3), phần độ nới hộp thực sự cần, và độ vượt hộp theo khoảng
  cách tới tâm mặt gần nhất.
- `index`: chỉ mục của 7 quốc gia ở res của benchmark chuẩn; ô biên, ô kề ô biên, ô ngẫu nhiên trong hộp bao, và ô ở chỗ lưới thô đổi trạng
  thái; `contains_batch` (có lưới thô) và đường phẳng có `QueryPath` so với `AcceleratedPip`.

### 25.2 Kết quả trước khi sửa (engine của §24)

1 034 007 156 điểm trên 103 116 ô (encoder) và 722 371 104 điểm trên 73 500 ô (chỉ mục), 12 luồng, 639 s:

| Mệnh đề | Kết quả |
|---|---|
| H1 | **Đứng vững.** 0 điểm encoder khác libh3. Quyết định thô của kernel khác libh3 ở 81 459 276 điểm, cả 81 459 276 đều có cờ rơi về libh3 (0 điểm không cờ). Phần dải cần tới: max g = 0.0334 (dư 30 lần, khớp 16–31 lần của §6.3); phần khe hòa mặt cần tới: 3.4e-4. |
| H2 | **Bị bác bỏ.** 77 227 điểm nằm NGOÀI hộp của ô mà libh3 gán cho chúng: 25 điểm ở res 12 (vượt tới 1.73e-9°, 1.005 lần độ nới) và 77 202 điểm ở res 15 (vượt tới 5.68e-8°, 54 lần độ nới). Tất cả cách một tâm mặt icosahedron dưới 1e-5 rad. Ở res ≤ 10 không điểm nào ra ngoài hộp, nhưng phần độ nới bị dùng tăng đều theo res: 3.5e-5 (res 6), 1.9e-3 (res 8), 1.7e-2 (res 9), 4.2e-2 (res 10). |
| H3 | **Đứng vững ở res của benchmark** (6–9): 0 điểm sai trên cả hai đường truy vấn, 0 `BoxViolation`. |

Độ vượt hộp CHƯA nới theo khoảng cách r tới tâm mặt gần nhất (mọi res gộp lại; K = độ vượt theo cung × sin r / u, u = 2⁻⁵³; lượt sau khi sửa,
cùng điểm thử):

| r (rad) | điểm | libh3 khác mốc 80 bit | vượt tối đa | K |
|---|---|---|---|---|
| 1e-8 … 1e-7 | 5 644 826 | 37.8% | 0 | — |
| 1e-7 … 1e-6 | 13 664 854 | 39.7% | 5.68e-8° | 0.38 |
| 1e-6 … 1e-5 | 28 044 670 | 31.4% | 3.55e-9° | 0.44 |
| 1e-5 … 1e-4 | 89 311 709 | 26.9% | 6.59e-10° | 0.47 |
| 1e-4 … 1e-3 | 92 154 442 | 16.8% | 9.61e-11° | 0.43 |
| 1e-3 … 1e-2 | 99 428 507 | 12.5% | 8.67e-12° | 0.46 |
| 1e-2 … 0.1 | 118 396 001 | 5.0% | 4.83e-13° | 0.56 |
| 0.1 … 1 | 587 359 227 | 1.2% | 1.28e-12° | (5.4: vùng làm tròn chung, không theo luật 1 / sin r) |

### 25.3 Cơ chế

`_geoToHex2d` (faceijk.c) tính góc từ điểm tới tâm mặt bằng `r = acos(1 − sqd / 2)`, sqd = bình phương dây cung. Phép trừ `1 − sqd/2` cho kết quả
trong [0.5, 1) nên làm tròn tới u/2, và d(acos x)/dx = −1 / sin r, nên r sai tới **u / (2 sin r)** cộng vài u (sai số của sqd là O(u·r), của phương
vị là O(u) theo cung). Đây là sai số vị trí theo phương bán kính: 5.5e-17 / r rad, tức ~3.5 cm ở cách tâm mặt 6 cm, ~0.35 mm ở 6 m. Hằng số đo
được K = 0.38–0.56 khớp cận lý thuyết 0.5 (bảng trên; trên trục kinh độ độ vượt tính bằng độ còn lớn hơn 1 / cos φ lần — có tâm mặt ở vĩ độ 75°).
Dưới r ≈ 1e-8 rad kết quả của acos bị lượng tử hóa (0, 1.5e-8, 2.1e-8, …) và điểm bị kéo về tâm mặt, nhưng vẫn nằm trong ô tâm (trung đoạn của
ô tâm ở res 15 là 8.8e-8 rad), nên không gán nhầm ô.

Hệ quả: sát tâm mặt, **`latLngToCell` không nhất quán với `cellToBoundary`** — nó gán cho ô c cả điểm nằm ngoài vùng của c tới u / (2 sin r). So
với mốc 80 bit, libh3 đặt khác ô ở 80 991 883 / 1 034 007 156 điểm thử (7.8%; 1.2% ở các tập không quanh tâm mặt), còn quyết định thô của kernel
(phép chiếu đại số, không acos) chỉ khác ở 3 994 375 điểm (0.39%; 0.43% ở các tập không quanh tâm mặt) — các điểm cách biên ô vài ulp, nơi làm
tròn double quyết định. Encoder của engine vẫn trùng libh3 ở mọi điểm vì số hạng Kb / sin r của dải bảo vệ đưa các điểm này về libh3: engine
tái tạo đúng cả chỗ đặt lệch của libh3, và hộp ô (dựng từ `cellToBoundary`) phải bao được chỗ lệch đó.

Vùng bị ảnh hưởng trước khi sửa: độ lệch vượt độ nới 1e-9° khi r < ~3e-6 rad (≈ 20 m; tới ~80 m theo kinh độ ở tâm mặt vĩ độ cao), tức chỉ
các ô có cạnh nằm trong vài chục mét quanh 20 tâm mặt —
res ≥ 12 (res 11 sát ngưỡng, không nằm trong tập res đã thử). Benchmark chuẩn (res 6–10) không bị ảnh hưởng.

Đối chiếu upstream (tra ngày 2026-11-14, chưa đọc toàn văn): không thấy báo cáo lỗi tương ứng; PR #1145 «Vec3d indexing refactor» của uber/h3
(gộp 2026-04) có ghi chú thay chuỗi acos-rồi-tan bằng dạng đại số, nên bản H3 mới hơn có thể không còn hiện tượng này. Dự án cố định libh3 v4.1.0.

### 25.4 Sửa và test hồi quy

`cell_box_deg` (`src/delta_bound.cpp`) nới thêm số hạng thứ ba **kCellBoxAcosK · u / (sin(r_min) · cos φ)**, kCellBoxAcosK = 16 (cùng cơ chế và
cùng hệ số với Kb của dải bảo vệ; dư ≥ 28 lần so với K đo được):
- r_min = cận dưới của góc từ một điểm bất kỳ trên biên ô tới tâm mặt gần nó nhất. Cận rẻ: r(đỉnh 0) − nửa chu vi (4 phép lượng giác + 20 hiệu
  tọa độ mỗi ô). Khi cận rẻ < 1e-3 rad: min theo từng đỉnh − nửa cạnh dài nhất; ô chứa tâm mặt cho r_min ≈ nửa bán kính ngoại tiếp > 0.
- Chia cos(vĩ độ lớn nhất của ô): độ dịch theo cung δ là δ / cos φ độ kinh.
- Xa tâm mặt số hạng này là 1e-13 … 1e-11°, nhỏ hơn độ nới tuyệt đối 1e-9° hai bậc trở lên. `cell_box_deg` có thêm tham số ra `pad_deg`.

Test mới trong `tests/test_delta_bound.cpp` (bộ test 136 → 138):
- `CellBox.FaceCentreNeighbourhoodNeedsAcosMargin`: ô quanh cả 20 tâm mặt ở res 9 / 12 / 15, điểm lệch 1e-12 … 1e-6°; mọi điểm phải trong hộp, K
  theo cung < kCellBoxAcosK / 4, và ở res 15 độ vượt hộp chưa nới phải > 1e-9° (test tự kiểm rằng nó vẫn tái hiện được hiện tượng).
- `CellBox.IndexExactWherePolygonEdgeSeparatesMisplacedPointFromItsCell`: ca đầu-cuối. Tìm điểm p bị libh3 gán cho ô c dù nằm ngoài khoảng
  kinh độ các đỉnh của c, đặt cạnh của một đa giác chữ nhật vào giữa p và c: c là Cin (hộp không chạm cạnh), p nằm ngoài đa giác.
Chạy hai test trên bản dựng với kCellBoxAcosK = 0 (engine trước khi sửa): cả hai thất bại — 916 điểm ngoài hộp ở res 15, và **112 / 112 điểm cho
kết quả sai** ở test đầu-cuối. Với bản sửa: cả hai qua, K theo cung 0.38–0.44, 0 / 112 kết quả sai. Toàn bộ 138 test qua (g++-13, LTO).

### 25.5 Kết quả sau khi sửa

Cùng lệnh, cùng seed (`docs/results/exactness/`, 535 s): **0 phản ví dụ** trên 1 034 007 156 + 722 371 104 điểm. H2: 0 điểm ngoài hộp; phần độ nới
bị dùng tối đa 2.6% (res 15), 2.2% (res 12), 1.1% (res 10), 0.55% (res 9). H1 và H3 không đổi (0 lệch libh3, max g = 0.0334; 0 điểm sai, 0
`BoxViolation`). Kết quả trước khi sửa: `history.zip`, `exp_s25_exactness_before/`.

### 25.6 Điều rút ra và giới hạn

- Câu «hộp ô chứng minh được» của §19 đúng về hình học của ô nhưng thiếu một nguồn sai số của chính hàm gán ô. Sau §25 độ nới có ba số hạng,
  mỗi số hạng ứng với một cơ chế đã định danh: làm tròn chung (tuyệt đối), giao điểm bị bỏ ở res lớp III (tương đối), acos quanh tâm mặt (u / sin r).
- **Vẫn chưa phải chứng minh hình thức.** Hằng số của dải bảo vệ (Ka, Kb, khe hòa mặt) và độ nới tuyệt đối 1e-9° là hằng số chọn rồi đo; phép
  kiểm này cho biết chúng dư 30 lần / 3 000 lần / ≥ 38 lần ở điểm xấu nhất tìm được, không cho biết không tồn tại điểm xấu hơn. Lập luận gắn với
  libh3 v4.1.0.
- Tập res đã thử không có 11, 13, 14; tập ô là mẫu (103 nghìn ô), không vét cạn.
- Hướng mở (sổ cơ hội O3): định nghĩa ô theo chính kernel của engine (không acos, sai số vài u·S và có thể chặn bằng phân tích sai số chuẩn) thì
  tính chính xác không còn phụ thuộc libh3 và encoder còn đúng hơn bản gốc; cái giá là mất tính trùng bit với libh3 trong vùng ~1e-8 rad quanh
  20 tâm mặt và ở các điểm cách biên ô vài ulp.

### 25.7 Chi phí của bản sửa và benchmark chuẩn sau §25

- **Thời gian dựng chỉ mục** (A/B cùng phiên, một luồng, bản trước §25 và bản sau liên kết với cùng mã còn lại; 3 vòng xen kẽ, mỗi vòng lấy
  lần nhanh nhất của 3 lần dựng): VNM res 9 0.3927 → 0.3904 s, USA res 6 0.1587 → 0.1581 s, IDN res 8 0.7625 → 0.7755 s, CAN res 8
  2.7653 → 2.7855 s — từ −0.6% tới +1.7%, trong nhiễu. Số ô biên và kích thước bảng khối giống hệt.
- **Chỉ mục của 7 quốc gia không đổi:** `ram_bytes` của mọi hàng Tri-State giống từng byte với lượt s22; số điểm đúng / sai của mọi hàng giống hệt.
- **Lượt đo đầu tiên (2026-11-14 12:34 UTC) bị loại.** Nó chạy ngay sau ~20 phút tải toàn lõi của `exactness_probe`: canary một luồng 3.88 GHz
  (s22: 3.98), 22 phép đo một luồng có cờ «xung nhịp đổi > 15% trong lúc đo» (s22: 0), mọi phương pháp chậm 3–7% kể cả GEOS (mã không đổi),
  CAN sát biên ×0.70. Lưu ở `history.zip`, `archive/benchmark_2026-11-14_1234_s25_hot/`. Bài học quy trình: để máy nghỉ trước lượt chuẩn.
- **Lượt chuẩn mới** (2026-11-14 13:16–13:43 UTC, sau 7 phút nghỉ; cắm sạc; không có sự kiện Kernel-Power; canary một luồng trung vị
  3.96 GHz): so với s22, thông lượng một luồng của từng phương pháp ×0.98–1.03 (trung vị trên 21 cấu hình). Một cấu hình (RUS, điểm đều
  trong đa giác) có cờ xung nhịp cho cả sáu phương pháp (đo xen kẽ trong cùng vòng; số đo không lệch khỏi s22). 0 điểm sai, 0 điểm khác GEOS
  trên 241 hàng.

| Trung vị 7 nước | s22 (2026-10-19) | sau §25 |
|---|---|---|
| Tri ÷ Juhász tối ưu (hộp bao / trong đa giác / sát biên) | ×3.09 / ×1.99 / ×0.64 | ×2.96 / ×1.95 / ×0.62 |
| Tri ÷ Juhász như bài | ×5.74 / ×2.75 / ×1.04 | ×5.46 / ×2.76 / ×1.05 |
| Tri ÷ GEOS | ×23.1 / ×17.7 / ×8.0 | ×24.8 / ×18.1 / ×8.2 |
| Tri ÷ Tri tắt lưới thô | ×3.23 / ×2.03 / ×0.99 | ×3.31 / ×2.03 / ×0.97 |
| Tri-State, Mpts/s một luồng | 82.6 / 55.4 / 13.0 | 82.8 / 54.4 / 14.0 |
| Tri-State, 12 luồng (hộp bao / sát biên) | 434 / 68 Mpts/s | 449 / 67 Mpts/s |
| On-the-fly, GEOS nhanh hơn: tách pha / một lệnh 1 luồng / một lệnh 12 luồng | 12 / 8 / 5 trên 14 | 12 / 9 / 5 trên 14 |
| Encoder vector ÷ libh3 | ×25–37 | ×25–38 |

Mọi thay đổi nằm trong nhiễu giữa hai phiên đo (§14: 5–10%, tỉ số gần 1 tới ±15%); không kết luận nào của §22 đổi. Lượt s22 lưu ở
`history.zip`, `archive/benchmark_2026-10-19_0550_s22/`.

## 26. Join nhiều đa giác trên dữ liệu NYC so với S2ShapeIndex (đo lần đầu — engine hiện tại KHÔNG thắng)

Lý do (2026-11-15, `research/LITERATURE_REVIEW.md`): ACT (EDBT 2020) và cộng đồng đo join điểm–đa giác trên taxi NYC × boroughs /
neighborhoods / census blocks và lấy Google S2ShapeIndex làm baseline chính xác; benchmark chuẩn của dự án chỉ có một đa giác lớn mỗi truy vấn.

### 26.1 Dữ liệu và công cụ

- `tools/export_nyc.py`: điểm đón khách taxi vàng tháng 1/2010 (tệp parquet của TLC; từ 2011 TLC chỉ còn mã vùng), lọc trong hộp bao NYC:
  12 triệu điểm đầu ghi ra `points.f64`. Ranh giới từ dịch vụ ArcGIS của Sở Quy hoạch NYC: boroughs (5 đa giác, 80 945 đỉnh), NTA 2010
  (195 / 111 968), census blocks 2010 (38 797 / 480 310). Nguồn ranh giới khác ACT (boroughs của ACT trung bình 662 đỉnh, ở đây 16 189),
  nên **không so trực tiếp với số trong bài ACT**.
- `tools/nyc_bench.cpp` (target tùy chọn `-DPIP_WITH_S2=ON`, cần abseil 20250127.1 + s2geometry v0.12.0 cài ở `~/local`): `PolygonJoin`
  của engine (nhận lon/lat thô, hoặc mã ô H3 tính sẵn) so với `MutableS2ShapeIndex` + `S2ContainsPointQuery` (CLOSED) ở tối đa 10 và 1 cạnh
  mỗi ô (SI10 / SI1 của ACT), nhận `S2Point` tính sẵn hoặc lat/lng thô. Kiểm với vị từ exact phẳng trên 1 triệu điểm đầu.

### 26.2 Kết quả (5 triệu điểm, một luồng, lượt nhanh nhất của 2; `docs/results/nyc/`; lưới lọc hộp bao 0.02°)

Triệu điểm/giây; Tri-State lấy res tốt nhất trong 9 / 10 / 11:

| Lớp | Tri-State (lon/lat thô) | Tri-State (mã ô sẵn) | S2 SI1 (S2Point sẵn) | S2 SI1 (lat/lng thô) | S2 SI10 (sẵn) |
|---|---|---|---|---|---|
| boroughs (5) | 13.6 | 20.8 | 11.7 | 8.7 | 7.9 |
| neighborhoods (195) | 5.3 | 6.3 | 6.3 | 5.0 | 3.8 |
| census (38 797) | 0.49 | 0.49 | 1.32 | 1.22 | 0.92 |

- **Đúng sai:** Tri-State khác vị từ exact phẳng 0 cặp ở mọi cấu hình. S2 khác 0 cặp ở boroughs và neighborhoods, 14 cặp (trên ~1 triệu) ở
  census — khác biệt mô hình (cạnh trắc địa trên cầu so với cạnh thẳng trong lon/lat; mô hình đỉnh), không phải lỗi của S2.
- **Tốc độ:** thắng S2 ở 5 đa giác lớn (×1.2–1.8), ngang ở 195 đa giác, **thua ×2.7 ở 38 797 đa giác nhỏ**. So với một đa giác lớn trong
  benchmark chuẩn (55–120 Mpts/s điểm đều) thì chậm hơn một bậc.
- **Bộ nhớ:** Tri-State 651–781 MB (trong đó lưới lọc hộp bao ~650 MB), S2 1.8–70.8 MB.

### 26.3 Vì sao

`PolygonJoin` (§11) được thiết kế cho đa giác cỡ quốc gia: (1) mỗi đa giác một `TriStateIndex` riêng — một điểm phải lần lượt hỏi từng đa
giác ứng viên, và lượt thô (§17) không dùng được trên đường này; (2) lưới lọc hộp bao phủ cả miền lon/lat toàn cầu (ô 0.005° tốn 10 GB; ô
0.02° tốn 650 MB và ở census mỗi ô lưới chứa hàng trăm đa giác ứng viên). ACT và S2 dùng MỘT cấu trúc chung cho mọi đa giác.

### 26.4 Hệ quả

Kịch bản nhiều đa giác nhỏ là điểm yếu thật của engine và là kịch bản mà cộng đồng dùng để đánh giá. Hướng sửa (chưa làm): một bảng khối
chung cho mọi đa giác — mỗi ô Cin mang chỉ số đa giác, ô biên mang danh sách (đa giác, cạnh), lưới thô trả thẳng chỉ số đa giác — để mã hóa
theo nhu cầu của phép join (hướng B) áp dụng được cho join nhiều đa giác.

## 27. Tối ưu giai đoạn 2 theo đề xuất của đồng tác giả (2A–2D): bộ lọc hộp bao, bộ dựng, lưới PolygonJoin, chọn res theo chi phí

Nguồn: báo cáo `phase2_optimization_report.md` của đồng tác giả (2026-11-19, đo trên i5-12500H / WSL2 4 vCPU, mã không được chuyển lại).
Ở đây cài lại từ mô tả trong báo cáo trên cây hiện tại (sau §25–§26), đo trên laptop của dự án, và thêm các phép kiểm công bằng / chính xác
mà báo cáo chưa có. Mọi thay đổi giữ đáp án exact (145 test C++, 24 pytest, probe đối kháng §25 ở res 0–4).

### 27.1 2A — bộ lọc hộp bao trong truy vấn lô (`TriStateOptions::bbox_filter`, mặc định bật)

`batch_staged` (đường thường, không thống kê): mỗi khúc 256 điểm đếm điểm trong hộp bao các đỉnh (không rẽ nhánh; NaN cho false). Khúc
thưa (< 75% trong hộp): ghi 0 cho cả khúc, nén điểm trong hộp vào bộ đệm trên stack rồi chạy pipeline trên phần nén — `sel` ánh xạ về chỉ số
trong khúc như lưới thô §17, nên các tầng sau không đổi; áp dụng cả cho cell id cho sẵn (Level 2) và cho lưới thô (kết quả của
`encode_coarse` trên phần nén được rải lại). Khúc đầy có ≥ 75% trong hộp: tắt bộ lọc 16 → 256 khúc (lùi lũy thừa), khúc thưa đưa về 16.
Đúng vì đa giác đóng nằm trong hộp bao các đỉnh của nó (điểm ngoài hộp: cả vị từ exact cũng cho 0). `set_bbox_filter()` đổi tại chỗ để đo A/B.
Test `TriState.BBoxFilterKeepsAnswersOnSparseAndDensePoints` (dãy thưa ↔ dày, NaN / ngoài miền / điểm đúng trên cạnh hộp, cell id cho sẵn,
lưới thô bật / tắt, đa luồng).

Lưu ý: §16 đã thử và GỠ một bộ lọc kiểu này («Stage 0») vì nằm ngoài DGGS; lần này người dùng yêu cầu cài theo báo cáo, nên các tỉ số với
baseline phải báo kèm bản baseline cũng có cùng bộ lọc (27.5).

### 27.2 2B — bộ dựng

1. Mẫu cạnh của cả khúc 64 cạnh mã hóa trong MỘT lời gọi encoder (trước: một lời gọi mỗi cạnh; cạnh ngắn chỉ 2–4 mẫu nên lane SIMD bỏ trống).
2. Bộ đệm hộp ô của pha raster: `CellHash` (băm phẳng sẵn có) → chỉ số trong `std::vector<CellInfo>`, thay `std::unordered_map`.
3. Khử trùng cạnh của kho Succinct: bảng băm phẳng `FlatEdgeMap` (dò tuyến tính, tải ≤ 1/2), thay `std::unordered_map<Key, …>`.
4. Mặt nạ Stage 1 chỉ tính khi bố cục đích đọc: Succinct chỉ đọc mặt nạ của ô > 2 khe (~85–90% ô biên ở res mịn có ≤ 2 khe), Fast
   (Stage 1 ≠ Off) và Compact (stage1) đọc mọi ô; `retain_reference` luôn tính đủ (reflatten). Test
   `TriState.SkippedStage1MasksDoNotChangeAnswers`: cùng đáp án, cùng QueryPath, cùng bộ nhớ ở cả ba bố cục.

### 27.3 2C — lưới lọc của PolygonJoin theo hộp bao hợp

Lưới CSR chỉ phủ hộp bao hợp của mọi đa giác (trước: cả miền 360° × 180°, ô 0.02° tốn 648 MB riêng mảng offset); điểm ngoài hộp hợp bị loại
trước khi tính ô lưới; các `TriStateIndex` bên trong tắt bộ lọc 2A (PolygonJoin đã lọc theo hộp bao từng đa giác). Test
`PolygonJoin.UnionBBoxGridKeepsMemorySmallForFineGrid` (vùng cỡ NYC, ô 0.02°: lưới < 64 KB; điểm ngoài / trên cạnh hộp hợp, NaN).

### 27.4 2D — chọn res theo chi phí và truy vấn một lần

`include/pip/dggs/resolution_advisor.hpp`: với Tri-State res không ảnh hưởng độ chính xác, chỉ ảnh hưởng tốc độ / bộ nhớ, nên chọn r cực
tiểu hóa T_build(r) + N · t_query(r) (N = số điểm trong hộp bao). Hình học đo trong O(V): chu vi L, diện tích A (sinusoidal), hộp bao.
Ước lượng: N_bnd = β(r) L / e(r), N_in = ι(r) A / a(r), p(r) = min(1, N_bnd a(r) / A_bbox), k = max(1, V / N_bnd);
T_build = cV V + cB N_bnd + cI N_in + cBk N_bnd √k; t_query = t0 + tfull p(r − 2) + te p(r) √k. Hiệu chỉnh MỘT LẦN (bình phương tối thiểu
không âm, trọng số sai số tương đối) trên 11 đa giác Natural Earth × res 0–12, một luồng, điểm đều trong hộp bao: dựng cV = 0.70 µs/đỉnh,
cB = 3.3 µs/ô biên, cI = 25 ns/ô nội, cBk = 2.9 µs; truy vấn t0 = 11.0 ns, tfull = 27.2 ns, te = 3.6 ns; bộ nhớ 13.6 KB + 35 B/đỉnh +
64 B/ô biên + 0.8 B/ô nội. Sai số tương đối trung vị: dựng 17% (p90 37%), truy vấn 23% (p90 62%), bộ nhớ 9%. Tăng tốc theo luồng giả định
T^0.6 (dựng) / T^0.7 (truy vấn). r mặc định trong [2, 12].

- `TriStateIndex::build(poly, -1, opt)` (`auto_expected_points`, `auto_query_threads`, `auto_ram_budget_bytes`), `PolygonJoin(polys, -1)`
  (`Options::auto_expected_points`, `auto_ram_budget_bytes`), Python `PolygonIndex.build(polys, None, expected_points=…)`,
  `pip_engine.suggest_resolution(…)`.
- `contains_oneshot(poly, lon, lat, n, out, threads, &stats)`: lọc hộp bao (song song khi ≥ 2^17 điểm); đo THẬT AcceleratedPip trên ≤ 512
  điểm trong hộp (đáp án giữ lại); nếu kiểm exact phần còn lại < 0.9 · T_total(r*) của mô hình thì dùng AcceleratedPip (đường «pip», không
  dựng lưới H3), ngược lại dựng Tri-State ở r* (dựng nhỏ < 2 ms thì một luồng) rồi truy vấn lô (≥ 75% trong hộp: chạy thẳng trên mảng gốc).
  `stats` ghi đường đi và r*. Python `pip_engine.contains_oneshot(polygon, lon, lat, threads=…)`.
- Test `ResolutionAdvisor.*`, `ContainsOneshot.ExactOnBothPathsSparseAndDense`, pytest `test_auto_resolution_and_oneshot_are_exact`.
- Kiểm chính xác ở res thô: `exactness_probe index --res 0,1,2,3,4` (thêm tùy chọn `--res`; 7 nước + BRA, ZAF, LON_URBAN) — 240 tập ô,
  1 032 333 120 điểm sát cạnh / đỉnh ô, 0 sai (cả đường có lưới thô lẫn đường phẳng), 0 vi phạm hộp (`docs/results/exactness/index_res.csv`).

**Giới hạn của mô hình:** hằng số đo trên chính bộ đa giác dùng trong benchmark và trên một máy; trên máy khác cần hiệu chỉnh lại; chưa
kiểm trên dữ liệu ngoài tập hiệu chỉnh.

### 27.5 Benchmark chuẩn sau §27 (2026-11-22 15:29–15:58 UTC, cắm sạc, nhật ký Windows sạch, canary 3.74–4.1 GHz)

Lượt §25 (2026-11-14 13:16 UTC) được lưu vào `history.zip` `archive/benchmark_2026-11-14_1316_s25/` trước khi chạy. `run_benchmark.sh` nay
chạy thêm `juhasz_bench adaptive` (ghi `adaptive.csv`).

**Bảng 1 (7 nước, một luồng):** không đổi ngoài nhiễu — mọi điểm của Bảng 1 nằm trong hộp bao nên bộ lọc 2A tự tắt. Trung vị Tri ÷ Juhász
tối ưu ×3.21 / ×1.80 / ×0.64 (đều · hộp bao / trong đa giác / sát biên; §25: ×2.96 / ×1.95 / ×0.62), Tri ÷ GEOS ×24.1 / ×18.0 / ×7.9;
12 luồng 445 Mpts/s đều, 59 sát biên. 0 điểm sai.

**Bảng 4, Tri-State trước (§25) → sau (§27), cùng máy, một luồng** (ms; toàn cầu = Fibonacci 5M):

| Cấu hình | cover (dựng) | join Level 2 | fused (một lệnh) | một lệnh ÷ GEOS |
|---|---|---|---|---|
| LON_URBAN r9 1M | 26.8 → 22.0 (×1.22) | 15.0 → 15.7 (×0.96) | 22.0 → 22.4 (×0.98) | ×3.41 → ×3.59 |
| LON_URBAN r10 1M | 71.1 → 56.8 (×1.25) | 13.9 → 14.6 (×0.95) | 14.6 → 14.9 (×0.98) | ×1.95 → ×2.23 |
| BRA r5 5M | 28.0 → 26.8 (×1.04) | 37.5 → 13.9 (×2.69) | 62.9 → 16.4 (×3.82) | ×1.21 → ×2.63 |
| BRA r6 5M | 60.9 → 55.4 (×1.10) | 38.2 → 14.3 (×2.68) | 48.3 → 15.0 (×3.22) | ×0.99 → ×1.61 |
| ZAF r6 5M | 13.5 → 12.8 (×1.06) | 37.2 → 11.6 (×3.20) | 48.3 → 11.9 (×4.04) | ×1.17 → ×3.06 |
| ZAF r7 5M | 37.8 → 32.8 (×1.15) | 40.8 → 11.8 (×3.46) | 42.2 → 11.4 (×3.70) | ×0.91 → ×1.69 |

12 luồng: join ×1.5–2.0, fused ×2.0–2.6 trên toàn cầu 5M; LON_URBAN fused 12 luồng 4.5 → 5.2 ms (×0.86) và join r10 ×0.88 — dữ liệu dày,
ở 12 luồng nhiễu lớn (laptop hạ xung), chưa tách được phần do chi phí kiểm bộ lọc. On-the-fly một lệnh ở res CỐ ĐỊNH của Bảng 4: Tri-State
thắng GEOS 9/14 (một luồng; §25: 5/14) và 11/14 (12 luồng; §25: 9/14). Tách pha như bài (mã hóa mọi điểm + phủ + join): GEOS vẫn thắng
12/14 và 6/14.

So với báo cáo của đồng tác giả (máy khác): fused ×3.2–4.0 ở đây so với ×3.61–5.43; join ×2.7–3.5 so với ×2.33–3.32; cover ×1.04–1.25 so
với ×1.13–1.30; thắng GEOS (res cố định) 5 → 9 / 9 → 11 so với 4 → 8 / 7 → 11 của báo cáo. Khác báo cáo: ở đây LON_URBAN không chậm đi ở
một luồng (báo cáo: join 14.8 → 16.1 ms, fused 4 luồng 10.1 → 12.8 ms).

### 27.6 2D đo thật: on-the-fly có chọn res (`adaptive.csv`, lượt 2026-11-22 16:07 UTC)

14 cấu hình on-the-fly của Bảng 4 (không gì dựng sẵn; GEOS = dựng + PreparedIntersects), lượt nhanh nhất xoay vòng, 0 điểm sai ở mọi hàng.
Số cấu hình nhanh hơn GEOS:

| Cách của Tri-State | 1 luồng | 12 luồng |
|---|---|---|
| res cố định của Bảng 4 (dựng + `contains_batch_mt`) | 9 / 14 | 10 / 14 |
| `tri_auto_res`: đếm điểm trong hộp bao → r* của mô hình → dựng + truy vấn lô | **14 / 14** (×1.43–3.69) | 12 / 14 |
| `tri_oneshot` (`contains_oneshot`) | **14 / 14** (×3.53–19.4) | **14 / 14** (×2.13–17.9) |

- r* mô hình chọn: LON_URBAN r8 (1 luồng) / r7 (12 luồng) thay vì r9–10; toàn cầu r2 (0.1M–1M điểm) và r3 (5M) thay vì r5–7. Thua GEOS ở
  12 luồng của `tri_auto_res`: ZAF 0.1M (×0.89–0.90, toàn bộ việc ~3 ms nên chi phí tạo luồng chiếm phần lớn).
- **Đường đi của `tri_oneshot` phải báo tách bạch:** 8/14 cấu hình (mọi cấu hình 0.1M và 1M điểm toàn cầu: 1 058–40 580 điểm trong hộp
  bao) đi đường «pip» — KHÔNG dùng lưới H3, chỉ lọc hộp bao + AcceleratedPip (vị từ exact tham chiếu của dự án). Các con số lớn nhất
  (×5.8–19.4) đến từ đường này, tức từ việc né dựng chỉ mục, không phải từ chỉ mục Tri-State. 6/14 (LON_URBAN, toàn cầu 5M) đi đường
  «index» ở r3 / r7–8.
- Báo cáo của đồng tác giả: 14/14 cả hai luồng cho cả `tri_auto_res` lẫn `tri_oneshot` (máy 4 vCPU); ở đây `tri_auto_res` 12 luồng 12/14.
- Quy tắc luồng cho việc nhỏ (`suggest_build_threads`: dựng ước lượng < 2 ms thì một luồng; đếm hộp bao song song từ 2^17 điểm) thêm sau
  lượt 15:57; lượt 16:07 là lượt ghi trong `adaptive.csv`.

### 27.7 Level 2 công bằng: bộ lọc hộp bao ở cả hai phía (`adaptive.csv`, phần `l2`)

Juhász tối ưu (bảng chỉ khóa, §22) được bọc cùng bộ lọc hộp bao (`bbox_prefiltered` trong `juhasz_bench`: khúc 256, nén điểm trong hộp —
cùng phép loại rẻ như 2A). Tri-State ÷ Juhász tối ưu (thời gian Juhász ÷ thời gian Tri; > 1 là Tri-State nhanh hơn):

| Cấu hình | join L2, chỉ Tri-State lọc | join L2, cả hai lọc | gộp (lon/lat thô), cả hai lọc |
|---|---|---|---|
| LON_URBAN r9 1M, 1 luồng | ×0.71 | ×0.85 | ×1.35 |
| BRA r5 / r6 5M toàn cầu, 1 luồng | ×3.89 / ×3.67 | ×0.69 / ×0.72 | ×0.83 / ×0.95 |
| ZAF r6 / r7 5M toàn cầu, 1 luồng | ×4.74 / ×4.28 | ×0.58 / ×0.62 | ×0.65 / ×0.71 |
| 5M toàn cầu, 12 luồng | ×1.66–2.00 | ×0.96–1.02 | ×1.00–1.11 |

**Kết luận:** con số «nhanh hơn Juhász tối ưu ×4.44 ở Level 2» của báo cáo đồng tác giả là hiệu ứng của bộ lọc hộp bao chỉ có ở một phía.
Khi cả hai cùng lọc, ở Level 2 Tri-State CHẬM hơn Juhász tối ưu (×0.58–0.85 một luồng; ngang ở 12 luồng) — đúng như kỳ vọng: sau khi lọc,
điểm còn lại tập trung quanh đa giác, nơi Tri-State phải kiểm exact ô biên còn Juhász chỉ tra băm (và vẫn sai: 13–486 missed + extra trên
5M). Ở đường gộp, lưới thô của Tri-State bù phần mã hóa: ngang hoặc hơn ở LON_URBAN và 12 luồng, kém ×0.65–0.95 ở một luồng toàn cầu.
Bộ lọc chỉ bớt điểm «extra» ngoài hộp bao của Juhász (1–4 điểm), không đổi điểm nào trong hộp.

### 27.8 2C đo thật trên NYC (`docs/results/nyc/`, lượt 2026-11-22 16:08 UTC; lượt §26 vào `history.zip` `archive/nyc_2026-11-15_s26/`)

5M điểm taxi, một luồng, lưới lọc 0.02°; Mpts/s (res tốt nhất trong 9–11) và bộ nhớ Tri-State:

| Lớp | Tri-State thô (§26 → §27) | Tri-State mã ô sẵn | S2 SI1 sẵn / lat-lng | Bộ nhớ Tri-State (§26 → §27) | S2 SI1 |
|---|---|---|---|---|---|
| boroughs (5) | 13.6 → 14.3 | 20.9 | 11.1 / 8.7 | 652 → 3.5–5.3 MB | 12.1 MB |
| neighborhoods (195) | 5.3 → 6.7 | 7.7 | 6.6 / 5.5 | ~655 → 5.7–9.6 MB | 18.2 MB |
| census (38 797) | 0.49 → 0.62 | 0.62 | 1.65 / 1.67 | 781 → 108–133 MB | 70.8 MB |

0 cặp khác vị từ exact phẳng ở mọi cấu hình Tri-State. Bộ nhớ giảm ×6–185 đúng như báo cáo (lưới 648 MB biến mất). Tốc độ: thắng S2 ở
boroughs (×1.3–1.9), ngang / hơn chút ở neighborhoods, **vẫn thua ×2.7 ở census** (S2 lượt này cũng nhanh hơn §26: 1.32 → 1.65) — 2C
không chạm tới nguyên nhân (mỗi đa giác một chỉ mục, §26.3). Bộ nhớ census vẫn ×1.5–1.9 của S2 SI1.

### 27.9 Tổng kết và việc còn mở

- Xấp xỉ được mọi con số của báo cáo trên máy của dự án (27.5, 27.6, 27.8), 0 sai số ở mọi phép đo, probe đối kháng ở res thô 0 phản ví dụ.
- Bài báo PHẢI báo kèm 27.7 (Level 2 công bằng) và tách đường «pip» / «index» của `contains_oneshot` (27.6); không dùng ×4.44 hay «14/14»
  không kèm chú thích.
- Mô hình chi phí hiệu chỉnh trên chính tập đa giác của benchmark (27.4): cần kiểm trên dữ liệu ngoài tập (vd. NYC, đa giác tổng hợp).
- Census NYC vẫn là điểm yếu (cần bảng khối chung cho nhiều đa giác, §26.4).

## 28. Bảng khối dùng chung cho join nhiều đa giác (đã cài: M1, M3 — kết quả ở §28.7)

Mục tiêu (quyết định 2026-11-22, hướng B): sửa điểm yếu §26 — join nhiều đa giác nhỏ (NYC census 38 797 đa giác) — để join của Tri-State
vượt S2ShapeIndex rõ rệt trên đúng kịch bản cộng đồng dùng (ACT, EDBT'20). Mốc dừng: sau ~4 tuần, census ≥ ~×0.8 của S2 thì viết bài
Regular; thấp hơn thì chuyển sang bài Short Research về tính chính xác (§25).

### 28.1 Đo trước khi thiết kế (2026-11-22, 5M điểm taxi, một luồng)

1. **Lưới lọc mới là nút thắt lớn nhất ở census.** Nhờ 2C (§27.3) lưới mịn mới dùng được (trước đó 0.005° cần ~10 GB). Quét `grid_deg`
   (res tốt nhất trong 10–12, `nyc_bench`): census 0.62 (0.02°) → 1.14 (0.005°) → 1.55 (0.002°) → 1.56 (0.001°) → **1.62–1.75 (0.0005°)**
   Mpts/s, so với S2 SI1 1.37–1.60 cùng lượt — tức **đã ngang S2 chỉ bằng chỉnh tham số**. Boroughs / neighborhoods hầu như không đổi (đã hơn
   S2). Bộ nhớ census vẫn 120–184 MB (S2 SI1 71 MB, SI10 14 MB), dựng 1.8–3.5 s (S2 1.07 s).
2. **Phân rã thời gian (`JoinMetrics`, census, lưới 0.002°):** lọc 169 ns/điểm, mã hóa 25 ns, **truy vấn 527 ns** — 2.14 đa giác ứng viên mỗi
   điểm ⇒ ~245 ns mỗi cặp (điểm, đa giác), trong khi một truy vấn trên một đa giác lớn tốn 12–50 ns. Thời gian nằm ở việc gọi
   `contains_batch_cells` của TỪNG đa giác với nhóm rất nhỏ (~4 điểm / đa giác / khúc 8 192 điểm): dựng khung pipeline, gom / rải, nhảy giữa
   38 797 chỉ mục rời nhau trong bộ nhớ.
3. **Cấu trúc ô khi gộp mọi đa giác vào một bảng** (`cell_stats.py`, 1M điểm):

| Lớp · res | Ô (Cin / biên) | Điểm rơi vào ô Cin của đúng 1 đa giác | ô biên | Kiểm ô biên / điểm | Đa giác biên mỗi ô |
|---|---|---|---|---|---|
| boroughs r10 | 47 938 / 7 483 | 98.4% | 1.3% | 0.01 | 1: 95%, 2: 5% |
| neighborhoods r11 | 326 147 / 46 951 | 79.9% | 19.7% | 0.40 | 1–2: 99% |
| census r11 | 108 395 / 264 702 | 3.7% | 95.8% | 3.13 | 2: 57%, 3–6: 37% |
| census r12 | 1 662 480 / 904 965 | 24.8% | 74.7% | 1.84 | 2: 81% |

   Không ô nào là Cin của hơn một đa giác, không ô nào vừa Cin vừa biên (các lớp NYC là phân hoạch); thiết kế vẫn phải đúng với đa giác chồng nhau.

### 28.2 Cấu trúc

Một `SharedCellTable` cho MỌI đa giác, cùng một res, cùng `CellBlockCodec` (khối 49 ô con):

- **Bảng khối chung** (cùng kiểu nhóm-16 thẻ u16 của `CellBlockTable`): khóa khối → `present_mask` (49 bit: ô có dữ liệu) + `rank_base`.
  Ô có dữ liệu thứ k = rank_base + popcount có một **từ ô 32 bit**:
  - bit 31 = 0: ô Cin của đúng một đa giác, 31 bit còn lại là chỉ số đa giác (trường hợp chung: 0 lần gián tiếp, trả cặp ngay);
  - bit 31 = 1: chỉ số vào **danh sách ô** (CSR): các đa giác coi ô là Cin, rồi các cặp (đa giác, chỉ số ô biên trong kho của đa giác đó),
    cờ Fallback. Ô vắng (không đa giác nào) = không có bit ⇒ không cặp.
- **Kho ô biên:** giữ kho Succinct của từng đa giác (đã đúng, đã kiểm) nhưng ghép vào MỘT mảng liên tục (bảng cạnh, bản ghi, khe nối đuôi
  nhau, chỉ số đổi gốc) để mọi ô biên của mọi đa giác nằm trong một vùng nhớ; truy vấn ô biên = `head` / `pair` / `scan` như hiện nay.
- **Không còn chỉ mục riêng từng đa giác lúc truy vấn:** bỏ bảng khối, lưới thô, encoder của từng đa giác (ước lượng phần lớn 120–184 MB
  của census là chi phí cố định × 38 797 — đo lại ở M3). Giữ `AcceleratedPip` từng đa giác cho đường hiếm (vi phạm hộp, Fallback, ô 0).
- **Không cần lưới lọc hộp bao trên đường chính:** mã hóa trước, ô vắng là kết quả. Lưới hộp bao thô chỉ còn cho đường hiếm (ô 0 của điểm
  hợp lệ, Fallback).
- (M2) **Lưới thô chung:** ô thô res-2 mang trạng thái vắng / Cin-đầy của đúng một đa giác (kèm chỉ số) / hỗn hợp — trả cặp không cần mã
  hóa mịn cho điểm sâu trong đa giác lớn (boroughs, quốc gia).

### 28.3 Truy vấn (một khúc 256 điểm, cùng khung `batch_staged`)

mã hóa (hoặc mã sẵn) → băm + prefetch bảng khối → tra: ô vắng bỏ; từ ô đơn → ghi cặp; từ ô danh sách → ghi cặp Cin, đẩy các (điểm, đa giác,
k) biên vào hàng chờ + prefetch bản ghi → `head` → `pair` / `scan` → ghi cặp. Thứ tự đầu ra: theo điểm (trong khúc), rồi theo vị trí trong
danh sách ô — tất định, không phụ thuộc số luồng.

Ước lượng census r12: 25 (mã hóa) + ~30 (bảng) + 1.84 × ~40–60 (ô biên) ≈ 130–170 ns/điểm ⇒ **~6–8 Mpts/s, ~×4–5 S2 SI1**; neighborhoods
r11 ≈ 25 + 30 + 0.4 × 50 ≈ 75 ns ⇒ ~13 Mpts/s (~×2 S2). Đây là ước lượng, chưa đo.

### 28.4 Dựng

Dựng từng đa giác như hiện nay (bộ dựng song song theo đa giác, §18), rồi GỘP: duyệt Cin / ô biên của mỗi chỉ mục, gom theo ô (sắp theo id
ô), ghi từ ô / danh sách; nối kho Succinct; giải phóng phần riêng. Đúng vì mỗi chỉ mục con đã exact và gộp chỉ hợp trạng thái theo ô.
Res chung chọn bằng mô hình §27.4 mở rộng cho nhiều đa giác (đã có `advise_resolution(vector<PolygonShape>)`, cần hiệu chỉnh lại cho chi
phí mới).

### 28.5 Kiểm

Ground truth exact trên các tập của `test_polygon_join.cpp` (đa giác chồng nhau, lỗ, sát kinh tuyến 180°, NaN / ngoài miền, ranh giới khúc),
so sánh với đường cũ, đa luồng giống hệt; `nyc_bench` thêm phương pháp `tristate_shared` (0 cặp khác exact phẳng); probe §25 cho chỉ mục chung.

### 28.6 Các mốc

| Mốc | Nội dung | Tiêu chí |
|---|---|---|
| M1 (~1–1.5 tuần) | bảng chung + truy vấn lô + test + `nyc_bench` | đúng 0 sai; census ≥ ×2 so với đường cũ ở lưới tốt nhất |
| M2 | lưới thô chung có chỉ số đa giác | boroughs / quốc gia nhanh hơn M1 |
| M3 | bộ nhớ (bỏ phần riêng, kho liền) + dựng song song phần gộp | bộ nhớ census cùng bậc S2 SI1 |
| M4 | res tự chọn cho nhiều đa giác, Python API, đa luồng, benchmark chuẩn + spec | số cuối cho bài |

Đường cũ (mỗi đa giác một chỉ mục) giữ làm tùy chọn để đo A/B đến khi bài xong.

### 28.7 M1 đã cài (2026-11-23) và kết quả

Cài trong `PolygonJoin` (`Options::shared`, mặc định bật, chỉ với layout Succinct; `false` = đường cũ để đo A/B):
- `build_shared()`: gom (ô, đa giác, Cin / chỉ số ô biên / Fallback) của mọi chỉ mục con (song song theo đa giác), sắp theo id ô, ghi bảng
  khối chung (`CellBlockTable`, `in_mask` = ô có mặt, `rank_base` = chỉ số từ ô đầu khối). Từ ô 32 bit: Cin của đúng một đa giác (chỉ số đa
  giác) hoặc chỉ số danh sách CSR (đa giác, k). Danh sách không có ô biên (vùng chồng nhau) giống hệt nhau dùng chung một bản; khối mà mọi ô
  có mặt cùng một từ ô («khối đồng nhất», `bnd_mask = kUniformBlock`) lưu từ ô ngay trong `rank_base`, không tốn từ ô nào.
- Sau khi gộp, mỗi chỉ mục riêng bị tiêu thụ bằng `TriStateIndex::into_parts()`: chỉ giữ kho Succinct (chỉ số ô biên k giữ nguyên),
  `AcceleratedPip` và thống kê dựng (`PolygonJoin::stores_`, `pips_`, `stats_`); bảng khối, tập Fallback, encoder và bản thân đối tượng
  (~1.6 KB mỗi đa giác) bị hủy. `PolygonJoin::index(i)` khi đó ném `std::logic_error`; dùng `stats(i)`, `exact(i)`, `index_bytes(i)`. Lưới
  thô riêng không còn được dựng (`coarse = false`).
- `join_chunk_shared()`: khúc con 256 điểm: mã hóa → băm + prefetch → tra (ô vắng: xong; khối đồng nhất: từ ô có ngay) + prefetch từ ô →
  cặp Cin / Fallback / hàng chờ ô biên → kiểm ô biên theo tầng như `batch_staged` (head → bản ghi phụ → cặp cạnh / quét). Mẫu thống kê
  1/N tự kiểm với vị từ exact và với đường không theo tầng.
- `contains(poly, Method::TriState)`, `for_each_cell_of`, Python `cells()` / `build(shared=…)` / `.shared` đi qua bảng chung.
- Bộ dựng: đa giác có hộp bao < 1 024 ô loang vùng trong từng ô thay vì theo khối (chỉ mục GIỐNG HỆT, §16.5) — loang theo khối có chi phí
  cố định ~0.25 ms mỗi đa giác: census r12 tổng CPU dựng 41.4 → 24.0 s, thời gian thực 3.9 → 2.2 s.

Test: `PolygonJoin.MatchesExactGroundTruthAcrossChunksAndLayouts` (thêm Succinct có / không bảng chung, cell id cho sẵn),
`SharedTableKeepsPerPolygonCellsAndFreesLookupTables`; pytest `test_layouts_agree` so bảng chung với đường cũ.

**NYC, 5M điểm taxi, một luồng, lượt nhanh nhất của 3** (2026-11-23 01:04 giờ VN, cắm sạc, nhật ký sạch; đường cũ với lưới lọc 0.001° — tốt
nhất của §28.1; `docs/results/nyc/`). Mpts/s; heap = RAM thật tăng thêm khi dựng (mallinfo2, gồm hình học và chỉ mục phụ), đo cho mọi phương
pháp như nhau:

| Lớp | res | Tri-State bảng chung (thô / mã sẵn) | Đường cũ (thô) | S2 SI1 (S2Point sẵn) | S2 SI10 | heap: bảng chung / đường cũ / S2 SI1 / SI10 | dựng: bảng chung / S2 SI1 |
|---|---|---|---|---|---|---|---|
| boroughs (5) | 11 | **28.9** / 79.7 | 13.9 | 12.0 | 9.3 | 13.8 / 13.3 / 24.5 / 7.3 MB | 0.15 / 0.18 s |
| neighborhoods (195) | 12 | **19.9** / 36.5 | 7.3 | 6.7 | 4.1 | 31.1 / 27.7 / 33.5 / 7.9 MB | 0.47 / 0.23 s |
| census (38 797) | 11 | **4.31** / 4.88 | 1.94 | 1.75 | 1.24 | **131** / 256 / 150 / 61 MB | **0.87** / 1.12 s |
| census (38 797) | 12 | **6.03** / 7.30 | 2.13 | 1.75 | 1.24 | 194 / 299 / 150 / 61 MB | 2.27 / 1.12 s |

- Bảng chung ÷ S2 SI1 (Tri-State nhận lon/lat thô, S2 nhận S2Point tính sẵn — bất lợi cho Tri-State): boroughs ×2.4, neighborhoods ×3.0,
  census ×2.5 (r11) / ×3.4 (r12). Với mã ô sẵn (cách ACT đo): ×6.6 / ×5.4 / ×2.8 / ×4.2. 0 cặp khác vị từ exact phẳng ở mọi cấu hình
  (S2: 14 cặp ở census — khác mô hình cạnh, §26).
- Census r11: nhanh hơn S2 SI1 ×2.5, heap ×0.87, dựng ×0.78 — cả ba cùng lúc. So với S2 SI10 (bộ nhớ nhỏ nhất): ×3.5 tốc độ, ×2.1 heap.
- Bảng chung ÷ đường cũ: census ×2.2–2.8, neighborhoods ×2.5–2.7, boroughs ×1.9–2.1; heap census ×0.51–0.65.
- Heap census r11 còn lại (đo riêng từng phần, `heap_parts`): kho Succinct riêng của 38 797 đa giác (nhiều cấp phát nhỏ), AcceleratedPip
  30 MB, bản sao đa giác 10.5 MB, bảng chung ~10 MB. Có thể giảm thêm bằng một kho ô biên liền cho mọi đa giác (chưa làm).
- res 10 không có lợi cho census (ô ≈ cỡ khối phố: 6.5 kiểm ô biên mỗi điểm, §28.1): chọn res cho nhiều đa giác nhỏ phải theo cỡ đa giác.

## 29. Phân loại ô theo vùng tiền tố: join chính xác trên mã ô H3 lưu sẵn ở mọi res (2026-11-23)

Lý do: đánh giá khả năng nhận bài ở SSTD (tính mới ~2–2.5/5 vì gần ACT) — cần một đóng góp kỹ thuật mà ACT / S2 không có. Dữ liệu dùng H3
thường lưu MỘT mã ô mịn (res 15) cho mỗi điểm rồi lấy ô thô bằng `cellToParent` (phép bit). Nhưng phân cấp H3 KHÔNG lồng nhau về hình học:
ô con không nằm gọn trong ô cha.

### 29.1 Hiện tượng (đo)

- `cellToParent(latLngToCell(p, f), r) ≠ latLngToCell(p, r)` ở **6.2–7.5% điểm** với mọi r = 0..14 và f > r (test `PrefixBox.*`, 65 000 điểm
  mỗi res, gồm biên mặt / đỉnh / dải cực); 6.4% ở res 9/11/12 với điểm đều toàn cầu và quanh NYC (h3-py 4.1.2, 100 000 điểm mỗi res).
- Hệ quả: một chỉ mục phân loại theo vùng ô hình học (§19: hộp của `cellToBoundary(c)`) KHÔNG được bảo đảm đúng khi tra bằng tổ tiên của mã
  mịn. Census r11, 3 triệu điểm taxi đầu: bảng chung §28 tra bằng tổ tiên của mã res 15 cho **75 cặp khác vị từ exact phẳng** (73 cặp mất);
  tra bằng mã ở đúng res: 0. Boroughs: 0 cặp sai (ít ranh giới). Test sao 2 km, 13 000 điểm sát cạnh có tổ tiên ≠ ô hình học: 1 sai ở r11.
  Lỗi hiếm vì hộp lon/lat của lục giác rộng hơn lục giác; một hệ phân loại theo đúng hình lục giác (ô «lõi» nằm trọn trong đa giác) sai
  nhiều hơn 4.6–112 lần trên census (29 lần ở r11) — đo ở §29.5.

### 29.2 Bổ đề vùng tiền tố

Vùng tiền tố của c (res r): tập điểm p mà ô của p ở một res f ≥ r (do libh3 gán) có c làm tổ tiên theo mã. Các vùng tiền tố LỒNG NHAU ĐÚNG
(vùng của c là hợp rời vùng của 7 con) — khác vùng hình học.

**Bổ đề.** Trong mặt phẳng gnomonic của mặt icosahedron chứa p, |p − tâm(c)| ≤ ρ·R(c), ρ = √3 / (√7 − 1) ≈ 1.0524, R(c) = bán kính ngoại
tiếp của lục giác c trong mặt phẳng đó.

Chứng minh: libh3 tính ô res f của p bằng làm tròn tọa độ hex2d của p về tâm lưới gần nhất (p cách tâm ô res f ≤ R_f), rồi lấy chữ số từ mịn
lên thô bằng `_upAp7`/`_upAp7r` trên CÙNG mặt phẳng; chữ số k là hiệu (đã chuẩn hóa) giữa tâm ô res k và tâm con-giữa của cha — luôn là 0 hoặc
một vectơ đơn vị lưới (nếu không, libh3 trả chữ số không hợp lệ). Vectơ đơn vị lưới ở res k dài √3·R_k, và R_k = R_r·7^{−(k−r)/2} (lưới
mọi res đều trong cùng mặt phẳng, khẩu độ 7). Vậy |p − tâm(c)| ≤ Σ_{k=r+1}^{f} √3 R_k + R_f = ρR_r(1 − s^n) + R_r s^n < ρR_r với
s = 7^{−1/2}, n = f − r (vì ρ = √3·s/(1 − s) > 1). Đo được: tối đa 1.047 (h3-py, 300 000 điểm).

Giới hạn: lập luận chỉ dùng một mặt phẳng. Điểm của mặt g khác có thể nhận c làm tổ tiên chỉ khi tâm của c (biểu diễn trên g) cách tam giác của
g ≤ ρR; nên đòi tâm c cách mọi đường phân giác (tâm f, tâm g) quá 2.5·ρ·R, ngược lại ô đi Fallback (exact toàn đa giác). Ngũ giác và ô có đỉnh
méo (cắt cạnh mặt) cũng Fallback. Sai số số học của latLngToCell (§25, quanh tâm mặt) vẫn nằm trong độ nới acos.

### 29.3 Cài đặt

- `prefix_box_deg(c)` (`src/delta_bound.cpp`): chiếu tâm và 6 đỉnh của c lên mặt phẳng tiếp xúc tại tâm mặt gần nhất (x = v / (v·F)), lấy R,
  dựng đa giác 12 cạnh ngoại tiếp đĩa ρR (bán kính đỉnh ρR / cos 15° · (1 + 1e-9)), đưa về cầu (cạnh thẳng ↔ cung tròn lớn), lấy hộp cung như
  §19 (tách thành `arc_polygon_box_deg`, dùng chung với `cell_box_deg`), hợp với hộp ô hình học. Hộp chứa cả vùng ô hình học nên MỘT chỉ mục
  trả lời đúng cho cả `latLngToCell(p, r)` lẫn tổ tiên của mã mịn hơn.
- `TriStateOptions::prefix_cells` / `PolygonJoin::Options::prefix_cells` (mặc định false). Bộ dựng: hộp tiền tố; bước lấy mẫu cạnh 0.125 cạnh
  (thay 0.25) để vòng 1 quanh ô của mẫu vẫn đủ (1.54R + nửa bước + R ≤ 2.63R < 3R — tâm gần nhất ngoài vòng 1; vòng 2 cho đúng cùng chỉ mục
  nhưng dựng chậm hơn 1.5 lần). Loang vùng trong không đổi (hộp hai ô kề nhau chồng lên nhau).
- `PolygonJoin::join(..., cells)`: khi prefix_cells, `cells` ở mọi res ≥ res() — tổ tiên lấy bằng `CellBlockCodec::ancestor` (ghi đè trường res,
  đặt chữ số mịn hơn thành 7), ở cả bảng chung lẫn đường cũ.
- Test: `PrefixBox.ContainsEveryPointWhoseFineCellDescendsFromTheCell` (res 0..14, mọi điểm nằm trong hộp tiền tố của tổ tiên, hộp tiền tố ⊇
  hộp ô), `PrefixBox.IndexExactWhenQueriedWithAncestorsOfFineCells`, `PolygonJoin.PrefixCellsExactWithFineCellIds` (mã res 15 và res + 3, bảng
  chung và đường cũ). 149 test qua.
- `tools/nyc_bench`: thêm `tristate_shared_anc15` (cách tắt trên chỉ mục vùng ô hình học — đo số cặp sai), `tristate_shared_prefix` (tọa độ
  thô) và `tristate_shared_prefix_h3_15` (mã res 15 nguyên, lấy tổ tiên trong phép đo).

### 29.4 Đo thăm dò (3 triệu điểm, 1 lượt, máy đang chậm hơn lượt §28.7 — chỉ so trong cùng lượt)

| Lớp, res | bảng chung thô | mã đúng res | tổ tiên res 15, chỉ mục hình học | vùng tiền tố thô | vùng tiền tố, mã res 15 | S2 SI1 |
|---|---|---|---|---|---|---|
| census r11 | 3.79 | 3.94 | 3.84 (**75 cặp sai**) | 3.20 | **3.77** | 1.49 |
| boroughs r11 | 19.98 | 45.33 | 38.08 (0 sai) | 19.73 | **43.81** | 9.85 |
| boroughs r12 | 18.67 | 42.25 | 35.05 (0 sai) | 18.93 | **41.11** | 9.85 |
| census r12 | 4.29 | 4.68 | 4.99 (0 sai) | 4.61 | **5.24** | 1.42 |
| census r13 | 4.69 | 6.14 | 5.22 (**16 cặp sai**) | 4.60 | **5.86** | 1.42 |
| neighborhoods r11 | 14.10 | 21.35 | 18.20 (0 sai) | 13.31 | **19.95** | 5.50 |
| neighborhoods r12 | 13.79 | 21.32 | 17.16 (0 sai) | 14.06 | **21.44** | 5.50 |

Ba lượt riêng (census r11 + boroughs; census r12/r13 + neighborhoods), S2 SI1 đo trong từng lượt. Số tuyệt đối thấp hơn lượt §28.7 (census r12
bảng chung 4.29 so với 6.03): máy chậm hơn trong phiên này — chỉ so trong cùng lượt.

- **Không phải kỹ thuật tăng tốc.** Cùng đầu vào tọa độ thô, vùng tiền tố so với vùng ô hình học: −16% … +7% (trung vị ≈ −1%; lượt một lần
  nhiễu cỡ ±10%); heap +4–11%; dựng chậm 1.2–1.7×.
- Với mã res 15 lưu sẵn: ×1.0–2.2 so với mã hóa lại từ tọa độ (boroughs ×2.2, neighborhoods ×1.4–1.6, census ×1.0–1.25); trong khoảng
  −7% … +12% của mã ở ĐÚNG res chỉ mục (trường hợp tốt nhất, cần một cột mã cho mỗi res chỉ mục); lượt thăm dò thấy nhanh hơn cách tắt ở 6/7
  cấu hình, nhưng lượt chuẩn §29.6 KHÔNG xác nhận (chậm hơn cách tắt 0–8%) — đó là nhiễu của lượt một lần. So với S2 SI1: ×2.5–4.4 (mã res
  15), ×2.0–3.2 (tọa độ thô).
- Cận trên của phân cấp nhiều mức kiểu ACT: census r13 một mức chỉ hơn r12 +9% (thô) / +31% (mã sẵn), heap ×1.9 (374 / 194 MB). Chỉ mục
  nhiều mức không nhanh hơn mức mịn nhất của nó ⇒ trên census chỉ có thể tiết kiệm bộ nhớ so với r13, không thêm tốc độ đáng kể. Không làm
  trước hạn nộp 06/12.
- Chưa làm: lượt chuẩn 12 triệu điểm × 3 lượt.

### 29.5 Cách tắt sai bao nhiêu khi chỉ mục phân loại theo đúng hình lục giác (`tools/nesting_probe`, 12 triệu điểm)

`nesting_probe` (2026-11-23; `docs/results/nesting/`: nesting.csv, log.txt, env.txt) đếm cặp khác vị từ exact phẳng trên toàn bộ 12 triệu
điểm taxi, ba lớp NYC, res 9–12, cho ba cách phân loại ô của chỉ mục, mỗi cách tra bằng ô của điểm ở đúng res (đối chứng) và bằng tổ tiên
của mã res 15 (cách tắt):
- `hex`: «ô lõi» theo ĐÚNG hình lục giác — đa giác cellToBoundary cạnh thẳng trong lon/lat (như phép đa giác của libh3 và chế độ
  CONTAINMENT_FULL / OVERLAPPING của `polygonToCellsExperimental` ở H3 ≥ 4.2; bản libh3 4.1.0 của dự án chưa có nên mô phỏng, quan hệ lục
  giác–đa giác tính exact bằng orient2d) nằm trọn trong đa giác → nhận cặp ngay; giao biên → kiểm exact; không giao → bỏ.
- `box`: Tri-State vùng ô hình học (§19). `prefix`: Tri-State vùng tiền tố (§29). Cả hai qua PolygonJoin bảng chung.

Tổ tiên ≠ ô của điểm ở 6.5–6.7% điểm (781 664 – 804 499). Số cặp sai khi tra bằng tổ tiên (tổng 11.94 triệu cặp đúng mỗi lớp; thừa / thiếu):

| Lớp | res 9 | res 10 | res 11 | res 12 |
|---|---|---|---|---|
| census, hex | **66 675** (2 / 66 673) | **14 206** (26 / 14 180) | **7 585** (2 153 / 5 432) | **1 111** (358 / 753) |
| census, box | 14 636 | 127 | 258 | 2 |
| neighborhoods, hex | **6 471** (2 696 / 3 775) | **798** | **844** | **116** |
| neighborhoods, box | 5 | 0 | 0 | 0 |
| boroughs, hex | 2 | 1 | 1 | 1 |
| boroughs, box | 1 | 0 | 0 | 0 |
| mọi lớp, prefix | 0 | 0 | 0 | 0 |

- Đối chứng (tra bằng ô của điểm ở đúng res): **0 cặp sai ở mọi lớp, mọi res, cả ba cách** — lỗi hoàn toàn do phân cấp không lồng nhau.
- Phân loại theo đúng lục giác sai nhiều hơn phân loại theo hộp ô 29× (census r11), 112× (census r10), 4.6× (census r9): hộp lon/lat rộng
  hơn lục giác nên vô tình che phần lớn độ lệch. Census r11: 7 585 cặp sai = 0.064% số cặp; r9 (ô lớn hơn khối phố): 0.56%. Sai cả hai chiều
  (thừa và thiếu), nên không thể sửa bằng một phép lọc sau.
- Phần cặp nhận thẳng từ ô lõi (hex): census 1.5 / 2.0 / 10.6 / 36.5% (r9–r12), neighborhoods 39 / 73 / 83 / 90%, boroughs 95–100%.
- Kết luận cho bài: một pipeline exact «tự nhiên» trên H3 (ô lõi + kiểm exact ô biên) mất tính chính xác khi điểm được khóa bằng mã mịn lưu
  sẵn; phân loại theo vùng tiền tố (Bổ đề §29.2) cho 0 cặp sai ở mọi cấu hình (3 lớp × 4 res, tra bằng ô của điểm và bằng tổ tiên; thêm 9
  cấu hình mã res 15 ở §29.6).

### 29.6 Lượt NYC chuẩn (2026-11-23 12:05; `docs/results/nyc/`)

12 triệu điểm, kiểm đúng sai trên CẢ 12 triệu điểm (lượt §28.7 cũ: 5 triệu điểm, kiểm 1 triệu — đã lưu `history.zip`
`archive/nyc_2026-11-23_s28/`), 3 lượt lấy nhanh nhất, một luồng, res 10/11/12, lưới lọc 0.001°. Cắm điện suốt, không có sự kiện Kernel-Power
42/105/506; nghỉ ~28 phút sau lượt đa luồng trước. Số đi vào bài qua `latex/scripts/sync_results.py` (khóa `nyc.*`, `nest.*`).

| Lớp, res | bảng chung thô | mã đúng res | cách tắt (sai) | tiền tố thô | tiền tố, mã res 15 | S2 SI1 | heap chung / tiền tố MB |
|---|---|---|---|---|---|---|---|
| boroughs r11 | **26.25** | 77.37 | 78.81 (0) | 28.84 | **75.61** | 11.58 | 13.8 / 14.4 |
| neighborhoods r11 | **18.50** | 31.59 | 29.99 (0) | 17.89 | 27.45 | 6.76 | 20.5 / 21.8 |
| neighborhoods r12 | 18.08 | 33.40 | 34.02 (0) | 20.70 | **34.34** | 6.76 | 31.1 / 32.6 |
| census r11 | 4.32 | 4.85 | 4.36 (**258**) | 3.88 | 4.26 | 1.74 | 130.5 / 140.0 |
| census r12 | **5.81** | 6.83 | 6.78 (**2**) | 5.49 | **6.48** | 1.74 | 194.4 / 205.1 |

- Mọi hàng Tri-State trừ cách tắt: 0 cặp khác vị từ exact phẳng trên 12 triệu điểm. S2 SI1 / SI10 khác 128 cặp (census) và 16 cặp
  (neighborhoods) — mô hình cạnh trắc địa (§26).
- Bảng chung thô ÷ S2 SI1 ở res tốt nhất của mỗi lớp: ×2.3 (boroughs r11), ×2.7 (neighborhoods r11), ×3.3 (census r12).
- Tiền tố so với vùng ô hình học, trên 9 cấu hình (3 lớp × res 10–12): thông lượng thô ×0.90–1.14, heap ×1.02–1.07, dựng ×1.2–1.6. Với mã
  res 15 lưu sẵn: ×0.9–2.9 so với mã hóa lại (census r10–r11 không lợi: hộp lớn hơn làm thêm việc ô biên), ×0.87–1.03 so với mã ở đúng res,
  ×0.92–1.01 so với cách tắt (sai), ×1.2–6.5 so với S2 SI1.

## 30. Đối chiếu với một bản đánh giá độc lập: bộ dựng, giao thức đo, S2 trên đa giác quốc gia (2026-11-23)

Lý do: một agent khác đọc codebase và nêu sáu điểm yếu. Phần lớn đã lỗi thời (nó đọc bản bài cũ trong `latex/archive/`) hoặc sai về kỹ
thuật (lưới thô «chữ nhật», đa thức «bậc 5», khối «16 byte», ρ ≈ 1.52, NYC «10 triệu điểm / dựng 52.5 s»). Các điểm đúng mà dự án chưa xử
lý được làm ở mục này: (1) lập luận «bộ dựng tìm đủ ô biên» chưa chặt; (2) số Stage 1 trong bài đã cũ; (3) 15/70 hàng on-the-fly một
luồng bị gắn cờ xung nhịp mà bài không nhắc; (4) con số libh3 lệch bản 80-bit ở 30.2% điểm đối kháng sát tâm mặt (res 15) chưa vào bài;
(5) baseline x-slab yếu (CHL sát biên 1.43 Mpts/s, dưới cả GEOS) — thay bằng S2; (6) Level 2 «chỉ có mã ô» (không bên nào có tọa độ để lọc
hộp bao) chưa báo; cộng thêm hai đề xuất về phương pháp đo: báo trung vị kèm tứ phân vị và khóa xung nhịp.

### 30.1 Bộ dựng tìm đủ ô biên (test + sửa `cos(vĩ độ giữa)`)

- **Lập luận đúng là theo VÙNG ô, không theo hộp.** Pha 3 gán In / Out cho ô không phải ô biên bằng PiP exact tại TÂM ô rồi lan qua ô kề
  không phải ô biên; nên tính đúng chỉ cần mọi ô mà cạnh đi qua vùng lồi của nó (lục giác + độ nới số học, hoặc đa giác 12 cạnh bán kính
  ρR / cos 15° ≈ 1.09 R của vùng tiền tố) được thăm. Ô chỉ có HỘP lon/lat chạm cạnh (góc hộp; hộp rất rộng ở vĩ độ cao — điều agent kia lo)
  mà bị bỏ sót vẫn cho đáp án đúng. Cạnh vào vùng ô q tại x ⇒ mẫu gần nhất cách x ≤ nửa bước ⇒ tâm ô của mẫu cách tâm q ≤ 1.09 R + nửa bước
  + R; tâm ô ngoài vòng 1 cách ≥ 3 R ⇒ đủ khi bước < 1.8 R (bước hiện tại 0.25 / 0.125 cạnh trung bình). Chú thích cũ trong
  `tri_state_grid.cpp` dùng nửa đường chéo HỘP đo trong mặt phẳng mặt — không đúng nguyên văn ở vĩ độ cao — nay viết lại theo vùng.
- **Điểm yếu thật:** số mẫu mỗi cạnh dùng `cos(vĩ độ giữa)` nên ở cạnh dài vĩ độ cao, khoảng cách thật giữa hai mẫu ở đầu gần xích đạo tới
  ~1.9 lần bước danh nghĩa (vẫn trong biên dư). Sửa: `include/pip/dggs/edge_sampling.hpp` (`edge_sample_segments`) dùng cos lớn nhất trên
  đoạn (= 1 nếu cắt xích đạo) ⇒ khoảng cách mẫu ≤ bước trên mặt cầu (111.32 km/độ ≥ 111.195 của bán kính H3). Builder và raster tham chiếu
  của test dùng chung hàm.
- **Test mới** `BuilderCompleteness.EveryCellAnEdgeEntersIsBoundaryAtHighLatitude` (`tests/test_builder_exactness.cpp`): 4 đa giác với cạnh
  dài 60–88.8° (bắc, nam, zig-zag 80–88.8°, cạnh cắt xích đạo trải 145° vĩ độ), res 0–7, cả vùng ô lẫn vùng tiền tố; điểm NẰM TRÊN cạnh ⇒
  ô khóa phải là ô biên / Fallback (kiểm cấu trúc), điểm lệch 1e-2 … 1e-9° ⇒ đúng vị từ exact. Trên mã CŨ: 0 ô sót, 0 sai — nhận định «sót ô
  ở vĩ độ cao» của agent kia không xảy ra.
- **Độ nhạy của test** (đổi bước chỉ trong bản sao WSL): bước 1 và 2 cạnh trung bình vẫn 0 sót; 4 cạnh ⇒ sót ô và SAI đáp án, lần đầu ở
  đúng các cạnh dài 60 → 88.5° (đầu gần xích đạo bị lấy mẫu thưa). Biên dư thực tế 8–16 lần (vùng ô) / 16–32 lần (vùng tiền tố).
- **Chỉ mục không đổi:** công cụ chẩn đoán tạm (không vào repo) dựng 16 cấu hình đa giác đơn (7 nước của benchmark chuẩn, VNM res 7–10,
  BRA, ZAF, LON_URBAN ở res của Bảng 4) và 24 cấu hình NYC (3 lớp × res 9–12 × vùng ô / vùng tiền tố) bằng bộ dựng cũ và mới: mã băm của
  tập (đa giác, ô trong) và (đa giác, ô biên) TRÙNG Ở CẢ 40 cấu hình; chỉ số mẫu tăng 0–0.018%. Vì vậy probe đối kháng §25 / §27 và
  nesting_probe §29.5 vẫn đúng cho bộ dựng mới, không cần chạy lại.
- 150 test qua.

### 30.2 Giao thức đo (benchmark chuẩn phiên bản 3)

- `phase5_bench`: `measure_rr` / `measure` giữ thời gian MỌI lượt; `throughput_mpts` = TRUNG VỊ, thêm cột `throughput_best`,
  `throughput_q1`, `throughput_q3`, `rounds` (cuối hàng; tệp cũ không có cột `rounds` thì không được nối thêm); `cycles_per_point` lấy tick
  của lượt trung vị. bench / bench_res / bench_mt: 7 lượt xoay vòng (trước: 5, lấy nhanh nhất). bench_mt chỉ 1 / 6 / 12 luồng (bài chỉ dùng
  1 và 12). Bỏ slab khỏi lượt chuẩn (lớp `SlabBaseline` vẫn dùng ở e1–e7).
- **S2 SI1 trên 7 nước** (`tools/s2_util.hpp` dùng chung với nyc_bench; `phase5_bench` liên kết S2 khi `-DPIP_WITH_S2=ON`, macro
  `PIP_HAVE_S2`): MutableS2ShapeIndex 1 cạnh / ô + S2ContainsPointQuery CLOSED, S2Point tính sẵn ngoài phép đo như ACT (có lợi cho S2). S2
  dùng cạnh trắc địa nối cùng các đỉnh nên khác vị từ phẳng ở điểm sát biên: lượt thử VNM (quick) 18% điểm sát biên — không tính vào «điểm
  sai của phương pháp exact», báo riêng (cột «S2 khác» của README, khóa `s2_err.*` của bài). Có ở bench (không ở bench_res, bench_mt).
- `juhasz_bench`: mọi pha (dựng tới 5 vòng; mã hóa / join / gộp 7 / 5 / 3 lượt theo thời gian ước tính) là trung vị.
- `nyc_bench`: `--reps` mặc định 7, `throughput_mpts` = trung vị, thêm `throughput_best`, `_q1`, `_q3`, `reps`.
- `report_benchmark.py` / `report_style.py` / `latex/scripts/sync_results.py`: S2 thay slab; khóa mới `s2_err.*`, `s1.*` (Stage 1 từ lượt
  chuẩn), `l2fair.pure*` (Level 2 chỉ có mã ô), `disp.*` (IQR / trung vị), `clock.flag.*`, `canary.*`, `rounds`, `nyc.reps`.

### 30.3 Khóa xung nhịp: thử và bỏ

Canary (chuỗi imul + add như phase5_bench), 20 s, đo mỗi 0.5 s, một luồng và khi 11 luồng khác bận (2026-11-23, cắm sạc):

| Cấu hình nguồn Windows | 1 luồng (GHz) | 12 luồng bận (GHz) |
|---|---|---|
| mặc định (Balanced, boost mode 2, trạng thái tối đa 100%) | 3.86–4.11, trung vị 4.03 (dao động 6.1%) | 2.79–3.42, trung vị 3.18 (19.9%) |
| trạng thái tối đa 99% | 3.83–4.14, trung vị 3.98 (7.9%) — boost KHÔNG tắt | 2.89–3.49 (19.3%) |
| boost mode 0 (PERFBOOSTMODE, ẩn) | 1.86–2.01, trung vị 1.90 (8.2%) | 1.05–1.85, trung vị 1.71 (46.8%) |

Tắt boost làm máy chậm một nửa mà độ dao động một luồng không giảm, đa luồng tệ hơn ⇒ giữ mặc định; độ ổn định dựa vào đo xoay vòng giữa
các phương pháp, trung vị + tứ phân vị và canary ghi ở mọi hàng. Cấu hình đã trả về như cũ (trạng thái tối đa 100%, boost mode 2 — nay là
giá trị riêng của scheme Balanced, bằng đúng giá trị mặc định).

### 30.4 Benchmark chuẩn phiên bản 3 (2026-11-23 12:35–13:00 UTC, 25 phút)

Lượt §27 (2026-11-22 15:29) lưu vào `history.zip` `archive/benchmark_2026-11-22_1529_s27/` trước khi chạy. Nghỉ 7 phút sau bộ test, cắm sạc
suốt, không có sự kiện Kernel-Power 42 / 105 / 506 / 107 / 507 trong 19:28–20:30 giờ VN. Canary một luồng 3.95–4.11 GHz (trung vị 4.04),
nhiều luồng trung vị 3.87; **0 hàng bị gắn cờ xung nhịp** (lượt §27: 15/70 hàng on-the-fly một luồng). Độ phân tán: IQR / trung vị của 152
hàng một luồng (bench + bench_res) trung vị 1.8%, p90 5.9%, tối đa 18%; đo lại cùng cấu hình cách vài phút (56 cặp) ×1.00 (0.89–1.08).
0 điểm sai của Tri-State và GEOS trên 149 triệu điểm khác nhau, 0 điểm Tri-State khác GEOS (92 hàng kiểm chéo).

Trung vị 7 nước, một luồng (đều trong hộp bao / đều trong đa giác / sát biên):

| | Tri-State | phẳng | Juhász tối ưu | GEOS | S2 SI1 |
|---|---|---|---|---|---|
| Mpts/s | 84.1 / 55.2 / 14.0 | 28.2 / 28.6 / 14.9 | 24.4 / 30.3 / 27.0 | 3.73 / 3.04 / 1.70 | 12.2 / 8.52 / 3.82 |
| Tri ÷ phương pháp | — | ×3.16 / ×2.07 / ×0.98 | ×3.09 / ×1.99 / ×0.65 | ×25.0 / ×17.7 / ×8.08 | ×6.42 / ×5.85 / ×4.55 |

- **S2 trên đa giác quốc gia:** Tri-State nhanh hơn ở MỌI nước và khối lượng (×5.41–10.2 / ×5.08–9.74 / ×3.44–5.33) dù S2 nhận S2Point
  tính sẵn. S2 khác vị từ phẳng ở 0.00015% / 0.00051% / **21%** (14–24%) điểm — mô hình cạnh trắc địa; heap 1.13–18.1 MB.
- Juhász tối ưu: Tri-State chậm hơn ở 7/7 nước trên điểm sát biên (×0.42–0.79); bỏ lưới thô thì ×1.13 / ×0.93 trên điểm đều.
- Stage 1 (bố cục Succinct, mặt nạ chỉ ở ô > 2 khe): phân định 1.4–59% điểm vào đường ô biên với điểm đều (USA, RUS res 6: 56–59%; nước
  khác 1.4–11%), chỉ 0.19–1.6% điểm sát biên. Số cũ của bài (83.9–89.5% / 5.6–7.7%) đo trên bố cục Fast — đã thay.
- 12 luồng: 373 Mpts/s điểm đều (×4.9), 68 sát biên (×4.6); Tri ÷ Juhász tối ưu ×2.52 / ×0.54.
- Level 2 (`adaptive.csv`, 5 cấu hình): cả hai cùng lọc hộp bao ×0.58–0.84 (12 luồng ×0.82–1.00); **chỉ có mã ô, không bên nào lọc
  ×0.71–1.47, chậm hơn ở 1/5 (LON_URBAN)**; gộp từ tọa độ thô ×0.65–1.35. On-the-fly một lệnh: GEOS nhanh hơn Tri-State ở 6/14 cấu hình
  (một luồng; lượt §27: 5/14), 4/14 ở 12 luồng; tách pha như bài 12/14.

### 30.5 Lượt NYC (2026-11-23 13:07–13:28 UTC, trung vị 7 lượt)

Lượt §29.6 lưu vào `history.zip` `archive/nyc_2026-11-23_1205_s29/`. 12 triệu điểm, kiểm trên cả 12 triệu, res 10–12, lưới lọc 0.001°.
IQR / trung vị: trung vị 2.6%, tối đa 10%. Mọi hàng Tri-State trừ cách tắt: 0 cặp khác vị từ exact phẳng; S2 khác 128 cặp (census), 16
(neighborhoods). Cách tắt trên chỉ mục hộp ô: census 127 / 258 / 2 cặp sai ở r10 / r11 / r12 — trùng hàng «box» của nesting_probe §29.5.

- Bảng chung thô ÷ S2 SI1 ở res tốt nhất: ×2.4 (boroughs r11: 28.4 so với 11.9 Mpts/s), ×3.0 (neighborhoods r12: 19.9 so với 6.64),
  ×3.4 (census r12: 5.9 so với 1.74). Neighborhoods nay tốt nhất ở r12 (lượt §29.6: r11).
- Vùng tiền tố so với vùng ô: thông lượng thô ×0.88–1.00, heap ×1.02–1.07, dựng ×1.2–1.6. Mã res 15 lưu sẵn: ×0.9–2.8 so với mã hóa lại,
  ×0.86–1.02 so với mã đúng res, ×0.89–1.02 so với cách tắt (sai), ×1.1–6.7 so với S2 SI1.

### 30.6 Bài báo

- Số đi vào bài qua `sync_results.py` (khóa mới ở 30.2). Abstract giữ nguyên câu chữ; bốn con số đổi theo lượt mới: ×2.3–3.3 → ×2.4–3.4 và
  tới ×6.5 → ×6.7 (so với S2), ×7.86–24.11 → ×8.08–24.99 (GEOS), ×0.64 → ×0.65 (Juhász tối ưu, sát biên).
- Mục 3: định nghĩa Cbnd viết lại theo điều bộ dựng thật sự bảo đảm; thêm tiểu mục Construction (lập luận theo vùng ô, biên dư ≥ 8 lần
  từ test). Mục 5: trường hợp (b) của chứng minh theo vùng lồi; test bộ dựng; con số 30.2% / 0.34%. Mục 6: thử nghiệm xung nhịp, trung vị
  + IQR, S2 thay x-slab. Mục 7: S2 trên đa giác quốc gia, Level 2 chỉ có mã ô, Stage 1 từ lượt chuẩn, câu «Tri-State nhanh hơn ×0.97»
  sửa thành «đạt ×0.97 thông lượng». `spec_numbers.tex` bỏ 21 khóa không còn dùng (gồm số Stage 1 cũ). PDF 10 trang (tài liệu tham khảo
  ở trang 10), 0 dòng tràn lề, lint 0 lỗi.
