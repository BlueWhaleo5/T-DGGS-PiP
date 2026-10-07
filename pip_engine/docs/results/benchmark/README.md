# Benchmark chuẩn: Tri-State so với Juhász, GEOS và slab

Một benchmark cố định (phiên bản 1) trên **7 quốc gia thật** (Natural Earth), chạy bằng một lệnh. Máy: AMD Ryzen 5 PRO 7530U, WSL2, AVX2. Thời điểm: 2026-10-07 04:39:07 UTC. Sinh tự động bởi `python/report_benchmark.py` từ `results.csv` trong thư mục này.

## Kết quả chính

1. **Độ chính xác.** Tri-State, GEOS và slab: **0 điểm sai** trên toàn bộ 547,000,000 điểm đo của Tri-State (ground truth chính xác, predicate orient2d), và 0 điểm khác GEOS. Juhász sai 0.008–0.195% trên điểm đều, **46–50%** trên điểm sát biên.
2. **So với các phương pháp exact cùng loại:** Tri-State nhanh hơn GEOS **×2.4–14.2** và slab **×2.14–12.18** (trung vị ×8.4 và ×3.51).
3. **So với Juhász:** trên điểm đều Tri-State ×1.00–2.82 (trung vị ×1.71), tức nhanh hơn hoặc ngang trong khi vẫn đúng tuyệt đối. Trên điểm sát biên ×0.65–1.70 (trung vị ×1.09): Tri-State nhanh hơn ở VNM, NOR, IDN, CHL; ở các quốc gia còn lại Juhász nhanh hơn, nhưng đổi lại sai 46–50% số điểm.
4. **Cân bằng thời gian · độ chính xác (VNM, Bảng 2):** Juhász giảm độ sai trên điểm đều từ 0.40% (res 7) xuống 0.023% (res 10) bằng cách tăng bộ nhớ 1.57 MB → 403 MB và tụt thông lượng 25.2 → 7.4 Mpts/s; trên điểm sát biên vẫn sai 43–50% ở mọi res. Tri-State ở res 7 đã đúng tuyệt đối với 1.06 MB và 27.8 Mpts/s.
5. **Bộ nhớ:** Juhász 6.29 MB–403 MB, Tri-State 4.58 MB–47.16 MB; GEOS 300 KB–3.42 MB và slab 148 KB–2.38 MB nhỏ nhất (chỉ lưu cạnh) nhưng chậm hơn nhiều (hình 4).
6. **Đa luồng (Bảng 3, Hình 5):** với 12 luồng, Tri-State đạt **144 Mpts/s** trên điểm đều (×5.4 so với một luồng) và 68 Mpts/s trên điểm sát biên (×4.7). Ở cùng số luồng, Tri-State ÷ Juhász / GEOS / slab = ×1.50 / ×10.3 / ×3.49 trên điểm đều và ×0.92 / ×9.5 / ×4.32 trên điểm sát biên (trung vị 7 nước).
7. **Theo thước đo của Juhász (Bảng 4, Hình 6–8):** ở kịch bản đô thị London res 9, Juhász báo 404,576 điểm so với 404,845 điểm thật nhưng sai 3,634 missed + 3,365 extra; Tri-State 0 / 0 ở mọi cấu hình. Join speedup tính như bài: Tri-State ×1.78–×37.3, Juhász ×1.03–×20.7; nhưng tính cả mã hóa và phủ ô (on-the-fly) thì GEOS nhanh hơn ở 14/14 cấu hình của Tri-State, vì phủ ô / dựng chỉ mục là pha đắt nhất.

## Định nghĩa benchmark (cố định — muốn đổi thì tạo phiên bản mới)

| Thành phần | Giá trị |
|---|---|
| Dữ liệu | 7 quốc gia Natural Earth (đa giác + lỗ): VNM (4,141 đỉnh, res 9), NOR (15,697 đỉnh, res 9), IDN (19,301 đỉnh, res 8), CHL (17,034 đỉnh, res 8), USA (35,637 đỉnh, res 6), RUS (36,542 đỉnh, res 6), CAN (67,781 đỉnh, res 8) |
| Khối lượng | **điểm đều** trong hộp bao (10M điểm, seed 101) và **điểm sát biên** (1M điểm lệch 1e-3…1e-9° khỏi biên, gồm điểm trùng đỉnh và nằm trên cạnh; seed 102) |
| Phương pháp | **Tri-State** (cấu hình mặc định hiện tại, exact) · **Juhász** (polyfill H3 theo tâm ô + hash-join, xấp xỉ; dùng CÙNG encoder H3 vector với Tri-State, nên chỉ khác ở cấu trúc dữ liệu) · **GEOS 3.13 PreparedGeometry** (thư viện exact chuẩn mà PostGIS / Shapely dùng) · **Slab theo x** (AVX2; cài đặt của dự án theo hướng phân dải, đối thủ exact mạnh nhất trong các lần đo — không phải Simba) |
| Độ đúng | so với ground truth chính xác (x-bucket + orient2d) trên **mọi** điểm; GEOS làm oracle độc lập thứ hai |
| Đo | Bảng 1–2 một luồng; làm nóng rồi **5 lượt xoay vòng** (mỗi lượt chạy cả 4 phương pháp, thứ tự xoay), lấy lượt nhanh nhất; xung nhịp lõi ghi ở mỗi hàng (`canary_ghz`) |
| Bảng 2 | VNM, res 7, 8, 9, 10; 1M điểm đều (seed 103) + 1M điểm sát biên (seed 104) |
| Bảng 3 (đa luồng, §14) | cùng dữ liệu và khối lượng như Bảng 1; 1, 2, 4, 6, 8, 12 luồng; MỌI phương pháp qua cùng sơ đồ chia khúc động (16384 điểm/khúc, bộ đếm nguyên tử); GEOS mỗi luồng một bản hình học riêng (context GEOS không dùng chung giữa các luồng được) |
| Bảng 4 (thước đo Juhász, §15) | urban: vùng đô thị London (Natural Earth), 1M điểm hỗn hợp Gaussian 5 cụm (seed 201), res 9, 10; global: lưới Fibonacci toàn cầu 100k, 1M, 5M điểm, BRA res 5, 6; ZAF res 6, 7; mỗi pha (mã hóa / phủ ô / join) đo riêng ở 1 và 12 luồng, phủ ô một luồng |
| Tái lập | `bash scripts/run_benchmark.sh` (WSL; ~21 phút ở ~4 GHz, máy cắm sạc và mở nắp) — đo và sinh lại toàn bộ thư mục này |

## Bảng 1 — Tốc độ (Mpts/s, một luồng) và độ chính xác

Tri-State, GEOS, slab: tổng 0 điểm sai trên mọi dòng. «÷» = thông lượng Tri-State ÷ phương pháp đó (> 1 là Tri-State nhanh hơn).

| Quốc gia | res | Khối lượng | **Tri-State** | Juhász | Juhász sai | GEOS | Slab | Tri ÷ Juhász | Tri ÷ GEOS | Tri ÷ slab |
|---|---|---|---|---|---|---|---|---|---|---|
| VNM (4,141 đỉnh) | 9 | điểm đều | **22.7** | 8.0 | 0.059% | 5.67 | 10.6 | ×2.82 | ×4.0 | ×2.14 |
| VNM (4,141 đỉnh) | 9 | sát biên | **19.2** | 11.3 | 45.9% | 3.91 | 7.6 | ×1.70 | ×4.9 | ×2.52 |
| NOR (15,697 đỉnh) | 9 | điểm đều | **23.8** | 8.5 | 0.008% | 10.04 | 6.1 | ×2.79 | ×2.4 | ×3.93 |
| NOR (15,697 đỉnh) | 9 | sát biên | **12.5** | 7.8 | 46.5% | 2.12 | 3.3 | ×1.60 | ×5.9 | ×3.74 |
| IDN (19,301 đỉnh) | 8 | điểm đều | **24.3** | 9.6 | 0.12% | 1.71 | 7.4 | ×2.52 | ×14.2 | ×3.28 |
| IDN (19,301 đỉnh) | 8 | sát biên | **16.1** | 11.5 | 48.3% | 1.22 | 5.5 | ×1.39 | ×13.2 | ×2.90 |
| CHL (17,034 đỉnh) | 8 | điểm đều | **25.9** | 15.1 | 0.053% | 3.81 | 8.8 | ×1.71 | ×6.8 | ×2.96 |
| CHL (17,034 đỉnh) | 8 | sát biên | **17.4** | 16.0 | 48.6% | 2.15 | 1.4 | ×1.09 | ×8.1 | ×12.18 |
| USA (35,637 đỉnh) | 6 | điểm đều | **27.8** | 23.6 | 0.068% | 3.80 | 12.5 | ×1.18 | ×7.3 | ×2.22 |
| USA (35,637 đỉnh) | 6 | sát biên | **14.7** | 22.7 | 49.9% | 1.68 | 2.5 | ×0.65 | ×8.7 | ×5.77 |
| RUS (36,542 đỉnh) | 6 | điểm đều | **26.3** | 20.5 | 0.20% | 2.00 | 9.0 | ×1.29 | ×13.1 | ×2.94 |
| RUS (36,542 đỉnh) | 6 | sát biên | **15.2** | 22.3 | 49.8% | 1.58 | 3.6 | ×0.68 | ×9.6 | ×4.20 |
| CAN (67,781 đỉnh) | 8 | điểm đều | **15.4** | 15.4 | 0.18% | 1.54 | 2.8 | ×1.00 | ×10.0 | ×5.49 |
| CAN (67,781 đỉnh) | 8 | sát biên | **12.5** | 13.9 | 48.8% | 1.16 | 2.2 | ×0.90 | ×10.8 | ×5.62 |
| **trung vị** | | điểm đều | **24.3** | 15.1 | 0.068% | 3.80 | 8.8 | ×1.71 | ×7.3 | ×2.96 |
| **trung vị** | | sát biên | **15.2** | 13.9 | 48.6% | 1.68 | 3.3 | ×1.09 | ×8.7 | ×4.20 |

Slab chậm bất thường ở CHL sát biên (1.4 Mpts/s, Tri ÷ slab ×12.18). Phân dải theo x kém khi đa giác hẹp theo kinh độ nhưng dài theo vĩ độ (Chile dài khoảng 38° vĩ độ): mỗi dải chứa rất nhiều cạnh. Con số này lặp lại ở các phiên đo trước (E7 của Pha 5 và §12.5).

## Bảng 2 — Đánh đổi thời gian · độ chính xác · bộ nhớ theo res (VNM)

GEOS và slab không phụ thuộc res (một dòng mỗi phương pháp). Sai = % điểm phân loại sai so với ground truth.

| Phương pháp | res | Bộ nhớ chỉ mục | Điểm đều: Mpts/s | Điểm đều: sai | Sát biên: Mpts/s | Sát biên: sai |
|---|---|---|---|---|---|---|
| **Tri-State** | 7 | 1.06 MB | 27.8 | 0% | 18.1 | 0% |
| **Tri-State** | 8 | 2.59 MB | 27.5 | 0% | 18.9 | 0% |
| **Tri-State** | 9 | 8.39 MB | 26.8 | 0% | 20.3 | 0% |
| **Tri-State** | 10 | 34.04 MB | 17.8 | 0% | 17.1 | 0% |
| Juhász | 7 | 1.57 MB | 25.2 | 0.40% | 24.8 | 49.7% |
| Juhász | 8 | 12.58 MB | 22.6 | 0.15% | 23.0 | 48.5% |
| Juhász | 9 | 50.33 MB | 10.3 | 0.061% | 17.5 | 45.7% |
| Juhász | 10 | 403 MB | 7.4 | 0.023% | 8.7 | 43.2% |
| GEOS | — | 208 KB | 5.9 | 0% | 4.0 | 0% |
| Slab | — | 148 KB | 10.9 | 0% | 7.8 | 0% |

## Bảng 3 — Đa luồng: thông lượng theo số luồng (Mpts/s, trung vị 7 nước)

Mỗi ô: thông lượng tổng (×so với một luồng của chính phương pháp đó). «Tri ÷» = Tri-State ÷ phương pháp đó ở CÙNG số luồng. Laptop hạ xung nhịp khi chạy toàn lõi; 76 phép đo nhiều luồng có xung nhịp đổi > 15% trong lúc đo (vẫn giữ: chúng phản ánh máy khi chạy hết lõi; các phương pháp chạy xen kẽ trong cùng phép đo nên tỉ số vẫn công bằng). Độ lặp lại trong lượt: cùng cấu hình một luồng đo hai lần (Bảng 1 và hàng 1 luồng ở đây, cách nhau vài phút) cho tỉ số trung vị ×1.04, khoảng ×0.98–1.25 trên 56 cặp. Vì vậy hệ số «×» của từng nước có thể lệch cỡ đó (kể cả vượt số luồng khi phép đo một luồng gặp nhiễu); bảng chỉ dùng trung vị 7 nước.

**điểm đều trong hộp bao**

| Luồng | **Tri-State** | Juhász | GEOS | Slab | Tri ÷ Juhász | Tri ÷ GEOS | Tri ÷ slab |
|---|---|---|---|---|---|---|---|
| 1 | **26.6 (×1.0)** | 15.1 (×1.0) | 3.8 (×1.0) | 9.1 (×1.0) | ×1.71 | ×7.3 | ×3.12 |
| 2 | **52.1 (×2.0)** | 30.9 (×2.0) | 6.9 (×1.9) | 16.6 (×1.9) | ×1.63 | ×7.7 | ×3.22 |
| 4 | **88.6 (×3.3)** | 58.6 (×3.8) | 11.4 (×3.0) | 26.4 (×2.9) | ×1.61 | ×8.2 | ×3.76 |
| 6 | **108.8 (×4.3)** | 68.6 (×4.7) | 13.5 (×3.6) | 31.6 (×3.8) | ×1.59 | ×9.2 | ×3.40 |
| 8 | **125.2 (×4.7)** | 77.9 (×5.4) | 14.3 (×3.9) | 36.4 (×4.4) | ×1.34 | ×8.8 | ×3.50 |
| 12 | **144.1 (×5.4)** | 95.6 (×6.3) | 14.7 (×4.4) | 40.7 (×5.3) | ×1.50 | ×10.3 | ×3.49 |

**điểm sát biên (lệch 1e-3…1e-9°)**

| Luồng | **Tri-State** | Juhász | GEOS | Slab | Tri ÷ Juhász | Tri ÷ GEOS | Tri ÷ slab |
|---|---|---|---|---|---|---|---|
| 1 | **14.9 (×1.0)** | 14.7 (×1.0) | 1.7 (×1.0) | 3.4 (×1.0) | ×1.09 | ×8.6 | ×4.17 |
| 2 | **28.9 (×1.9)** | 29.5 (×2.0) | 3.3 (×1.9) | 6.5 (×1.9) | ×1.07 | ×8.8 | ×4.33 |
| 4 | **49.5 (×3.4)** | 52.1 (×3.5) | 5.2 (×3.0) | 10.1 (×2.9) | ×1.08 | ×9.5 | ×4.73 |
| 6 | **61.7 (×4.0)** | 63.3 (×4.3) | 6.4 (×3.8) | 12.5 (×3.7) | ×1.02 | ×9.3 | ×4.92 |
| 8 | **64.7 (×4.4)** | 78.0 (×5.0) | 6.8 (×4.3) | 13.8 (×4.3) | ×0.95 | ×9.0 | ×4.06 |
| 12 | **67.5 (×4.7)** | 89.4 (×5.8) | 7.0 (×4.7) | 15.6 (×5.1) | ×0.92 | ×9.5 | ×4.32 |

## Bảng 4 — Theo thước đo của Juhász (Fig. 3–5 của bài demo)

Bài demo của Juhász (SIGSPATIAL '26) đo pipeline DGGS bằng các chỉ số **total latency, encode rate, vector matched, DGGS matched (missed / extra), join speedup** và ba kịch bản: **on-the-fly** (mã hóa điểm + phủ ô đa giác + join), **pre-indexed Level 1** (điểm đã mã hóa sẵn) và **Level 2** (điểm lẫn phần phủ đã có sẵn, chỉ còn join). Phần này đo đúng các chỉ số đó cho ba phương pháp, trên dữ liệu gần với bài nhất có trong Natural Earth:
- **urban** (như Fig. 3–4): vùng đô thị London (`ne_10m_urban_areas`) và điểm hỗn hợp Gaussian 5 cụm, H3 res 9 và 10;
- **global** (như Fig. 5): Brazil và Nam Phi với lưới Fibonacci toàn cầu 100k / 1M / 5M điểm, res thô và mịn (≈30K và ≈220K ô phủ).

Mỗi pha đo riêng (lượt nhanh nhất của nhiều lượt xoay vòng). Phủ ô của Juhász là `polygonToCells` của libh3, đúng hàm mà phía H3 trong dashboard của bài gọi, cộng bước dựng bảng băm. Tập ô này **trùng tuyệt đối** với tập «tâm ô trong đa giác» của Tri-State (lệch 0 ô ở mọi cấu hình). «Juhász · encoder libh3» là cùng phương pháp nhưng mã hóa điểm bằng `latLngToCell` của libh3 như bài; «Juhász» dùng encoder vector của dự án, giống Tri-State. Phía vector là GEOS PreparedGeometry gọi thẳng từ C++, không phải DuckDB `ST_Intersects`. Bảng ở 1 luồng. 4/14 cấu hình có canary đầu và cuối phép đo lệch > 15% (Brazil · res 6 · 5M điểm Fibonacci toàn cầu, Nam Phi · res 6 · 1M điểm Fibonacci toàn cầu, Nam Phi · res 7 · 1M điểm Fibonacci toàn cầu, Nam Phi · res 7 · 5M điểm Fibonacci toàn cầu): giữa hai lần đo canary có phần 12 luồng làm laptop hạ xung, như ở Bảng 3; các phương pháp vẫn đo xoay vòng trong cùng điều kiện nên tỉ số giữa chúng vẫn dùng được.

**Bảng 4a — Các chỉ số trên bảng telemetry của bài** (Fig. 3 và 5)

| Kịch bản | Phương pháp | Total latency (on-the-fly) | Encode rate | Vector matched | DGGS matched | Missed / Extra | Join speedup (cách bài) | So với GEOS, đầu–cuối |
|---|---|---|---|---|---|---|---|---|
| London (vùng đô thị) · res 9 · 1M điểm cụm đô thị | **Tri-State** | 268 ms | 42.2M ops/s | 404,845 | 404,845 | 0 / 0 | ×11.5 | ×0.60 |
| London (vùng đô thị) · res 9 · 1M điểm cụm đô thị | Juhász | 248 ms | 42.2M ops/s | 404,845 | 404,576 | 3,634 / 3,365 | ×10.9 | ×0.64 |
| London (vùng đô thị) · res 9 · 1M điểm cụm đô thị | Juhász · encoder libh3 | 947 ms | 1.4M ops/s | 404,845 | 404,576 | 3,634 / 3,365 | ×10.9 | ×0.17 |
| London (vùng đô thị) · res 9 · 1M điểm cụm đô thị | GEOS (vector) | 159 ms | — | 404,845 | 404,845 (exact) | 0 / 0 | mốc | mốc |
| London (vùng đô thị) · res 10 · 1M điểm cụm đô thị | **Tri-State** | 384 ms | 40.8M ops/s | 404,845 | 404,845 | 0 / 0 | ×12.2 | ×0.41 |
| London (vùng đô thị) · res 10 · 1M điểm cụm đô thị | Juhász | 1.21 s | 40.8M ops/s | 404,845 | 404,818 | 1,347 / 1,320 | ×10.3 | ×0.13 |
| London (vùng đô thị) · res 10 · 1M điểm cụm đô thị | Juhász · encoder libh3 | 1.96 s | 1.3M ops/s | 404,845 | 404,818 | 1,347 / 1,320 | ×10.3 | ×0.08 |
| London (vùng đô thị) · res 10 · 1M điểm cụm đô thị | GEOS (vector) | 156 ms | — | 404,845 | 404,845 (exact) | 0 / 0 | mốc | mốc |
| Brazil · res 5 · 5M điểm Fibonacci toàn cầu | **Tri-State** | 384 ms | 43.3M ops/s | 83,354 | 83,354 | 0 / 0 | ×3.02 | ×0.28 |
| Brazil · res 5 · 5M điểm Fibonacci toàn cầu | Juhász | 1.18 s | 43.3M ops/s | 83,354 | 83,342 | 486 / 474 | ×1.66 | ×0.09 |
| Brazil · res 5 · 5M điểm Fibonacci toàn cầu | Juhász · encoder libh3 | 3.78 s | 1.8M ops/s | 83,354 | 83,342 | 486 / 474 | ×1.66 | ×0.03 |
| Brazil · res 5 · 5M điểm Fibonacci toàn cầu | GEOS (vector) | 107 ms | — | 83,354 | 83,354 (exact) | 0 / 0 | mốc | mốc |
| Brazil · res 6 · 5M điểm Fibonacci toàn cầu | **Tri-State** | 479 ms | 42.4M ops/s | 83,354 | 83,354 | 0 / 0 | ×2.97 | ×0.23 |
| Brazil · res 6 · 5M điểm Fibonacci toàn cầu | Juhász | 6.18 s | 42.4M ops/s | 83,354 | 83,344 | 220 / 210 | ×1.65 | ×0.02 |
| Brazil · res 6 · 5M điểm Fibonacci toàn cầu | Juhász · encoder libh3 | 9.18 s | 1.6M ops/s | 83,354 | 83,344 | 220 / 210 | ×1.65 | ×0.01 |
| Brazil · res 6 · 5M điểm Fibonacci toàn cầu | GEOS (vector) | 110 ms | — | 83,354 | 83,354 (exact) | 0 / 0 | mốc | mốc |
| Nam Phi · res 6 · 5M điểm Fibonacci toàn cầu | **Tri-State** | 376 ms | 40.3M ops/s | 11,979 | 11,979 | 0 / 0 | ×2.08 | ×0.19 |
| Nam Phi · res 6 · 5M điểm Fibonacci toàn cầu | Juhász | 398 ms | 40.3M ops/s | 11,979 | 11,974 | 60 / 55 | ×1.03 | ×0.18 |
| Nam Phi · res 6 · 5M điểm Fibonacci toàn cầu | Juhász · encoder libh3 | 3.44 s | 1.6M ops/s | 11,979 | 11,974 | 60 / 55 | ×1.03 | ×0.02 |
| Nam Phi · res 6 · 5M điểm Fibonacci toàn cầu | GEOS (vector) | 72 ms | — | 11,979 | 11,979 (exact) | 0 / 0 | mốc | mốc |
| Nam Phi · res 7 · 5M điểm Fibonacci toàn cầu | **Tri-State** | 474 ms | 37.7M ops/s | 11,979 | 11,979 | 0 / 0 | ×1.78 | ×0.16 |
| Nam Phi · res 7 · 5M điểm Fibonacci toàn cầu | Juhász | 1.47 s | 37.7M ops/s | 11,979 | 11,975 | 17 / 13 | ×1.06 | ×0.05 |
| Nam Phi · res 7 · 5M điểm Fibonacci toàn cầu | Juhász · encoder libh3 | 5.04 s | 1.3M ops/s | 11,979 | 11,975 | 17 / 13 | ×1.06 | ×0.01 |
| Nam Phi · res 7 · 5M điểm Fibonacci toàn cầu | GEOS (vector) | 74 ms | — | 11,979 | 11,979 (exact) | 0 / 0 | mốc | mốc |

«Join speedup (cách bài)» = thời gian cả truy vấn vector (GEOS: prepare + join) ÷ chỉ pha join của phương pháp DGGS — đúng cách bài tính 566× (8.7 s ÷ 0.015 s), tức **không** tính mã hóa điểm và phủ ô. «So với GEOS, đầu–cuối» chia cho total latency on-the-fly; nhỏ hơn 1 nghĩa là chậm hơn GEOS.

**Bảng 4b — Phân rã theo pha và ba kịch bản** (thanh pipeline breakdown của Fig. 3; Level 2 là Fig. 5)

| Kịch bản | Phương pháp | Mã hóa điểm | Phủ ô / dựng | Join | On-the-fly | Level 1 | Level 2 | Level 2, 12 luồng |
|---|---|---|---|---|---|---|---|---|
| London (vùng đô thị) · res 9 · 1M điểm cụm đô thị | **Tri-State** | 24 ms | 230 ms (δ 182 ms) | 14 ms | 268 ms | 244 ms | 14 ms | 2.60 ms |
| London (vùng đô thị) · res 9 · 1M điểm cụm đô thị | Juhász | 24 ms | 209 ms (polygonToCells 209 ms) | 15 ms | 248 ms | 224 ms | 15 ms | 2.39 ms |
| London (vùng đô thị) · res 9 · 1M điểm cụm đô thị | GEOS (vector) | — | 0.60 ms | 159 ms | 159 ms | 159 ms | 159 ms | 30 ms |
| London (vùng đô thị) · res 10 · 1M điểm cụm đô thị | **Tri-State** | 25 ms | 347 ms (δ 185 ms) | 13 ms | 384 ms | 360 ms | 13 ms | 2.59 ms |
| London (vùng đô thị) · res 10 · 1M điểm cụm đô thị | Juhász | 25 ms | 1.17 s (polygonToCells 1.16 s) | 15 ms | 1.21 s | 1.18 s | 15 ms | 2.74 ms |
| London (vùng đô thị) · res 10 · 1M điểm cụm đô thị | GEOS (vector) | — | 0.64 ms | 155 ms | 156 ms | 156 ms | 155 ms | 31 ms |
| Brazil · res 5 · 5M điểm Fibonacci toàn cầu | **Tri-State** | 115 ms | 233 ms (δ 173 ms) | 35 ms | 384 ms | 268 ms | 35 ms | 7.42 ms |
| Brazil · res 5 · 5M điểm Fibonacci toàn cầu | Juhász | 115 ms | 997 ms (polygonToCells 996 ms) | 65 ms | 1.18 s | 1.06 s | 65 ms | 9.16 ms |
| Brazil · res 5 · 5M điểm Fibonacci toàn cầu | GEOS (vector) | — | 25 ms | 82 ms | 107 ms | 107 ms | 82 ms | 20 ms |
| Brazil · res 6 · 5M điểm Fibonacci toàn cầu | **Tri-State** | 118 ms | 324 ms (δ 176 ms) | 37 ms | 479 ms | 361 ms | 37 ms | 7.93 ms |
| Brazil · res 6 · 5M điểm Fibonacci toàn cầu | Juhász | 118 ms | 5.99 s (polygonToCells 5.99 s) | 66 ms | 6.18 s | 6.06 s | 66 ms | 11 ms |
| Brazil · res 6 · 5M điểm Fibonacci toàn cầu | GEOS (vector) | — | 25 ms | 85 ms | 110 ms | 110 ms | 85 ms | 24 ms |
| Nam Phi · res 6 · 5M điểm Fibonacci toàn cầu | **Tri-State** | 124 ms | 217 ms (δ 186 ms) | 34 ms | 376 ms | 252 ms | 34 ms | 7.05 ms |
| Nam Phi · res 6 · 5M điểm Fibonacci toàn cầu | Juhász | 124 ms | 204 ms (polygonToCells 204 ms) | 70 ms | 398 ms | 273 ms | 70 ms | 9.18 ms |
| Nam Phi · res 6 · 5M điểm Fibonacci toàn cầu | GEOS (vector) | — | 2.25 ms | 69 ms | 72 ms | 72 ms | 69 ms | 18 ms |
| Nam Phi · res 7 · 5M điểm Fibonacci toàn cầu | **Tri-State** | 132 ms | 300 ms (δ 184 ms) | 42 ms | 474 ms | 341 ms | 42 ms | 7.60 ms |
| Nam Phi · res 7 · 5M điểm Fibonacci toàn cầu | Juhász | 132 ms | 1.27 s (polygonToCells 1.26 s) | 70 ms | 1.47 s | 1.34 s | 70 ms | 11 ms |
| Nam Phi · res 7 · 5M điểm Fibonacci toàn cầu | GEOS (vector) | — | 2.15 ms | 72 ms | 74 ms | 74 ms | 72 ms | 18 ms |

GEOS không có pha mã hóa; ở Level 2 hình học của GEOS cũng coi như đã prepare sẵn (chỉ còn join), cho công bằng với phần phủ ô đã dựng sẵn của hai phương pháp DGGS. «δ» là phần ước lượng sai lệch ô của bộ dựng Tri-State: chỉ phụ thuộc res, giống nhau với mọi đa giác (lấy mẫu 20,000 ô H3), nên về nguyên tắc tính sẵn được một lần.

**Đọc Bảng 4:**

1. **Matched / missed / extra (Fig. 4).** London res 9: Juhász báo 404,576 điểm trong so với 404,845 điểm thật (lệch -269), nhưng tập điểm sai khác 3,634 missed + 3,365 extra. Hai lỗi bù trừ nên con số tổng gần khớp, đúng như bài nhận xét ở Fig. 4. Tri-State: missed = extra = 0 ở mọi cấu hình (kiểm exact trong ô biên).
2. **Encode rate.** `latLngToCell` của libh3 đạt 1.3–1.8M ops/s một luồng (bài báo 1.1M ops/s cho H3); encoder vector của dự án 38–43M ops/s, nhanh hơn ×23–32.
3. **On-the-fly: phủ ô chi phối.** Phủ ô chiếm tới 99% total latency của Juhász (Brazil · res 6 · 1M điểm Fibonacci toàn cầu: polygonToCells 5.99 s). Bộ dựng Tri-State cho cùng đa giác mất 324 ms, trong đó δ 176 ms cố định theo res. GEOS chỉ cần prepare 0.60 ms–25 ms, nên với một truy vấn đơn lẻ (on-the-fly) GEOS nhanh hơn Tri-State ở 14/14 cấu hình và nhanh hơn Juhász ở 14/14 cấu hình. Trong mọi cấu hình đo (tới 5,000,000 điểm), on-the-fly của DGGS chưa bù được chi phí phủ ô / dựng chỉ mục. Khi phần phủ đã dựng sẵn (Level 2), DGGS nhanh hơn GEOS ở 14/14 cấu hình của Tri-State, 11/14 cấu hình của Juhász. Ước tính (chưa đo): nếu δ được tính sẵn theo res, on-the-fly của Tri-State nhanh hơn GEOS ở 1/14 cấu hình (London (vùng đô thị) · res 9 · 1M điểm cụm đô thị); ở kịch bản toàn cầu GEOS loại phần lớn điểm bằng hộp bao, còn DGGS phải mã hóa mọi điểm.
4. **Join speedup.** Tính như bài (truy vấn vector ÷ pha join): Tri-State ×1.78–×37.3, Juhász ×1.03–×20.7. So hai bên cùng đã dựng sẵn (Level 2, GEOS đã prepare): Tri-State ×1.73–×12.2, Juhász ×0.95–×10.8. Con số 566× của bài lớn chủ yếu vì phía vector của bài là DuckDB `ST_Intersects`: 8.7 s cho 1M điểm, tức ~0.11 triệu điểm/s, trong khi GEOS PreparedGeometry gọi trực tiếp ở đây đạt 6.4 triệu điểm/s trên kịch bản đô thị (khác máy và khác đa giác, nên chỉ để thấy cỡ chênh lệch).
5. **Level 2 (chỉ còn join):** thời gian join của Juhász ÷ Tri-State = ×1.06–2.02 (trung vị ×1.78): join của Tri-State nhanh hơn. Join của Juhász ở đây là tra bảng băm từng điểm (không prefetch); join của Tri-State đi qua pipeline lô có prefetch và còn kiểm exact các điểm rơi vào ô biên. Tri-State đúng tuyệt đối, Juhász sai ở biên.

## Biểu đồ

**Hình 1 — Thông lượng theo quốc gia.** Dưới tên mỗi quốc gia là độ sai của Juhász.

![Hình 1](figures/fig_b1_throughput.png)

**Hình 2 — Tốc độ và độ chính xác.** Trái: ba phương pháp exact (sai 0); phải: Juhász theo độ sai.

![Hình 2](figures/fig_b2_speed_accuracy.png)

**Hình 3 — Đánh đổi theo res (VNM).** Độ sai, bộ nhớ và thông lượng; GEOS và slab là mốc nằm ngang.

![Hình 3](figures/fig_b3_tradeoff_vnm.png)

**Hình 4 — Bộ nhớ chỉ mục.**

![Hình 4](figures/fig_b4_memory.png)

**Hình 5 — Đa luồng.** Thông lượng theo số luồng, bốn phương pháp ở cùng số luồng (trục log).

![Hình 5](figures/fig_b5_threads.png)

**Hình 6 — Phân rã total latency theo pha** (kịch bản đô thị; như Fig. 3 của Juhász).

![Hình 6](figures/fig_b6_pipeline_breakdown.png)

**Hình 7 — Missed / extra của Juhász ở biên London** (như Fig. 4 của Juhász).

![Hình 7](figures/fig_b7_boundary_map.png)

**Hình 8 — Kịch bản toàn cầu theo số điểm, on-the-fly và Level 2** (như Fig. 5 của Juhász).

![Hình 8](figures/fig_b8_global_scaling.png)

Bảng số liệu của từng hình nằm trong `figures/tables/`.

## Giới hạn

- Một máy; Bảng 1–2 một luồng, Bảng 3 tới 12 luồng; số tuyệt đối đổi theo máy. Thứ hạng giữa các phương pháp đã được kiểm lại trên Intel Xeon 8375C (AVX-512, AWS) ở `docs/spec.md` §10 và §12.5.
- Slab là cài đặt của dự án, không phải Simba. Juhász được cài theo mô tả của bài báo và dùng encoder vector nhanh của dự án; bản dùng libh3 gốc chỉ đạt 1.05–1.57 Mpts/s, chậm hơn 8–16 lần (E7 trong `rerun_opt/` của `docs/results/history.zip`).
- Điểm sát biên là kịch bản xấu nhất cho cách xấp xỉ theo ô; tỉ lệ điểm như vậy trong dữ liệu thực tế phụ thuộc ứng dụng.
- res của mỗi quốc gia cố định như thí nghiệm E7 (để bảng băm của Juhász vừa bộ nhớ); ảnh hưởng của res thể hiện ở Bảng 2.
- Bảng 3, điểm sát biên: 1M điểm chỉ là 62 khúc, nên ở 12 luồng mỗi luồng nhận ~5.2 khúc (trần hiệu suất chia việc ~86%) và mỗi lượt đo của Tri-State / Juhász chỉ ~11–15 ms; số đo ở đây nhiễu hơn điểm đều (10M điểm), đọc xu hướng hơn là từng bậc.
- Bảng 4 không lặp lại được nguyên cấu hình của bài Juhász:
  - Phía vector của bài là DuckDB `ST_Intersects`; ở đây là GEOS PreparedGeometry gọi trực tiếp, nhanh hơn nhiều, nên join speedup không so thẳng với 566×.
  - Không có ranh giới hành chính London từ OSM: dùng vùng đô thị của Natural Earth.
  - Bài không công bố độ rộng cụm Gaussian và res «thô / mịn»: σ = 0.12 × đường chéo hộp bao và các res ở đây là lựa chọn của dự án.
  - Pipeline của bài chạy qua Python / DuckDB; ở đây mọi pha là C++.
- Bảng 4: pha mã hóa đo 1 luồng và 12 luồng xen kẽ trong cùng vòng xoay (pha join đo riêng từng số luồng), nên số mã hóa một luồng có thể thấp hơn một chút do máy vừa chạy hết lõi; pha phủ ô lấy lần nhanh nhất của tối đa 3 lần dựng (1 lần nếu một vòng > 20 s).
- Điều kiện đo: Xung nhịp lõi ước lượng (canary): hàng một luồng 3.97 GHz (3.63–4.11), hàng nhiều luồng 3.53 GHz (3.17–4.04); AMD Ryzen 5 PRO 7530U, WSL2, AVX2.
