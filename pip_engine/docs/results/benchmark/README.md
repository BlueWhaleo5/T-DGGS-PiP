# Benchmark chuẩn: Tri-State so với Juhász, GEOS và slab

Một benchmark cố định (phiên bản 1) trên **7 quốc gia thật** (Natural Earth), chạy bằng một lệnh. Máy: AMD Ryzen 5 PRO 7530U, WSL2, AVX2. Thời điểm: 2026-10-15 08:38:02 UTC. Sinh tự động bởi `python/report_benchmark.py` từ `results.csv` trong thư mục này.

## Kết quả chính

1. **Độ chính xác.** Tri-State, GEOS và slab: **0 điểm sai** trên toàn bộ 547,000,000 điểm đo của Tri-State (ground truth chính xác, predicate orient2d), và 0 điểm khác GEOS. Juhász sai 0.008–0.195% trên điểm đều, **46–50%** trên điểm sát biên.
2. **So với các phương pháp exact cùng loại:** Tri-State nhanh hơn GEOS **×5.3–39.8** và slab **×2.70–21.63** (trung vị ×12.2 và ×6.76).
3. **So với Juhász:** trên điểm đều Tri-State ×3.07–13.58 (trung vị ×5.25), tức nhanh hơn hoặc ngang trong khi vẫn đúng tuyệt đối. Trên điểm sát biên ×0.55–1.49 (trung vị ×1.00): Tri-State nhanh hơn ở VNM, NOR, IDN; ở các quốc gia còn lại Juhász nhanh hơn, nhưng đổi lại sai 46–50% số điểm.
4. **Cân bằng thời gian · độ chính xác (VNM, Bảng 2):** Juhász giảm độ sai trên điểm đều từ 0.40% (res 7) xuống 0.023% (res 10) bằng cách tăng bộ nhớ 1.57 MB → 403 MB và tụt thông lượng 27.4 → 7.8 Mpts/s; trên điểm sát biên vẫn sai 43–50% ở mọi res. Tri-State ở res 7 đã đúng tuyệt đối với 582 KB và 63.8 Mpts/s.
5. **Bộ nhớ:** Juhász 6.29 MB–403 MB, Tri-State 3.04 MB–26.47 MB; GEOS 300 KB–3.42 MB và slab 148 KB–2.38 MB nhỏ nhất (chỉ lưu cạnh) nhưng chậm hơn nhiều (hình 4).
6. **Đa luồng (Bảng 3, Hình 5):** với 12 luồng, Tri-State đạt **462 Mpts/s** trên điểm đều (×5.5 so với một luồng) và 71 Mpts/s trên điểm sát biên (×4.7). Ở cùng số luồng, Tri-State ÷ Juhász / GEOS / slab = ×4.17 / ×29.6 / ×10.93 trên điểm đều và ×0.74 / ×8.3 / ×3.71 trên điểm sát biên (trung vị 7 nước).
7. **Theo thước đo của Juhász (Bảng 4, Hình 6–8):** ở kịch bản đô thị London res 9, Juhász báo 404,576 điểm so với 404,845 điểm thật nhưng sai 3,634 missed + 3,365 extra; Tri-State 0 / 0 ở mọi cấu hình. Join speedup tính như bài: Tri-State ×1.87–×32.5, Juhász ×1.08–×21.6; nhưng tính cả mã hóa và phủ ô (on-the-fly, tách pha như bài) thì GEOS nhanh hơn ở 12/14 cấu hình của Tri-State, vì phủ ô / dựng chỉ mục là pha đắt nhất; theo đường một lệnh của Tri-State (dựng + `contains_batch`) còn 9/14.

## Định nghĩa benchmark (cố định — muốn đổi thì tạo phiên bản mới)

| Thành phần | Giá trị |
|---|---|
| Dữ liệu | 7 quốc gia Natural Earth (đa giác + lỗ): VNM (4,141 đỉnh, res 9), NOR (15,697 đỉnh, res 9), IDN (19,301 đỉnh, res 8), CHL (17,034 đỉnh, res 8), USA (35,637 đỉnh, res 6), RUS (36,542 đỉnh, res 6), CAN (67,781 đỉnh, res 8) |
| Khối lượng | **điểm đều** trong hộp bao (10M điểm, seed 101) và **điểm sát biên** (1M điểm lệch 1e-3…1e-9° khỏi biên, gồm điểm trùng đỉnh và nằm trên cạnh; seed 102) |
| Phương pháp | **Tri-State** (cấu hình mặc định hiện tại, exact; bố cục kho ô biên `succinct`) · **Juhász** (polyfill H3 theo tâm ô + hash-join, xấp xỉ; dùng CÙNG encoder H3 vector với Tri-State, nên chỉ khác ở cấu trúc dữ liệu) · **GEOS 3.13 PreparedGeometry** (thư viện exact chuẩn mà PostGIS / Shapely dùng) · **Slab theo x** (AVX2; cài đặt của dự án theo hướng phân dải, đối thủ exact mạnh nhất trong các lần đo — không phải Simba) |
| Độ đúng | so với ground truth chính xác (x-bucket + orient2d) trên **mọi** điểm; GEOS làm oracle độc lập thứ hai |
| Đo | Bảng 1–2 một luồng; làm nóng rồi **5 lượt xoay vòng** (mỗi lượt chạy cả 4 phương pháp, thứ tự xoay), lấy lượt nhanh nhất; xung nhịp lõi ghi ở mỗi hàng (`canary_ghz`) |
| Bảng 2 | VNM, res 7, 8, 9, 10; 1M điểm đều (seed 103) + 1M điểm sát biên (seed 104) |
| Bảng 3 (đa luồng, §14) | cùng dữ liệu và khối lượng như Bảng 1; 1, 2, 4, 6, 8, 12 luồng; MỌI phương pháp qua cùng sơ đồ chia khúc động (16384 điểm/khúc, bộ đếm nguyên tử); GEOS mỗi luồng một bản hình học riêng (context GEOS không dùng chung giữa các luồng được) |
| Bảng 4 (thước đo Juhász, §15) | urban: vùng đô thị London (Natural Earth), 1M điểm hỗn hợp Gaussian 5 cụm (seed 201), res 9, 10; global: lưới Fibonacci toàn cầu 100k, 1M, 5M điểm, BRA res 5, 6; ZAF res 6, 7; mỗi pha (mã hóa / phủ ô / join) đo riêng ở 1 và 12 luồng, cộng đường một lệnh `contains_batch`; phủ ô một luồng, riêng Tri-State có thêm bộ dựng song song ở hàng nhiều luồng |
| Tái lập | `bash scripts/run_benchmark.sh` (WSL; ~21 phút ở ~4 GHz, máy cắm sạc và mở nắp) — đo và sinh lại toàn bộ thư mục này |

## Bảng 1 — Tốc độ (Mpts/s, một luồng) và độ chính xác

Tri-State, GEOS, slab: tổng 0 điểm sai trên mọi dòng. «÷» = thông lượng Tri-State ÷ phương pháp đó (> 1 là Tri-State nhanh hơn).

| Quốc gia | res | Khối lượng | **Tri-State** | Juhász | Juhász sai | GEOS | Slab | Tri ÷ Juhász | Tri ÷ GEOS | Tri ÷ slab |
|---|---|---|---|---|---|---|---|---|---|---|
| VNM (4,141 đỉnh) | 9 | điểm đều | **122.7** | 9.0 | 0.059% | 5.88 | 10.8 | ×13.58 | ×20.9 | ×11.35 |
| VNM (4,141 đỉnh) | 9 | sát biên | **20.7** | 14.7 | 45.9% | 3.91 | 7.7 | ×1.41 | ×5.3 | ×2.70 |
| NOR (15,697 đỉnh) | 9 | điểm đều | **108.9** | 9.3 | 0.008% | 10.12 | 6.4 | ×11.76 | ×10.8 | ×17.13 |
| NOR (15,697 đỉnh) | 9 | sát biên | **13.5** | 9.0 | 46.5% | 2.13 | 3.4 | ×1.49 | ×6.3 | ×4.00 |
| IDN (19,301 đỉnh) | 8 | điểm đều | **71.3** | 10.9 | 0.12% | 1.82 | 7.6 | ×6.57 | ×39.1 | ×9.44 |
| IDN (19,301 đỉnh) | 8 | sát biên | **17.4** | 13.2 | 48.3% | 1.27 | 5.7 | ×1.32 | ×13.7 | ×3.06 |
| CHL (17,034 đỉnh) | 8 | điểm đều | **94.2** | 17.9 | 0.053% | 3.94 | 9.1 | ×5.25 | ×23.9 | ×10.36 |
| CHL (17,034 đỉnh) | 8 | sát biên | **18.7** | 18.7 | 48.6% | 2.20 | 1.5 | ×1.00 | ×8.5 | ×12.56 |
| USA (35,637 đỉnh) | 6 | điểm đều | **84.9** | 25.4 | 0.068% | 3.75 | 13.0 | ×3.34 | ×22.6 | ×6.52 |
| USA (35,637 đỉnh) | 6 | sát biên | **12.7** | 23.2 | 49.9% | 1.70 | 2.7 | ×0.55 | ×7.4 | ×4.72 |
| RUS (36,542 đỉnh) | 6 | điểm đều | **65.3** | 21.3 | 0.20% | 2.06 | 9.3 | ×3.07 | ×31.7 | ×6.99 |
| RUS (36,542 đỉnh) | 6 | sát biên | **12.9** | 23.0 | 49.8% | 1.56 | 3.7 | ×0.56 | ×8.2 | ×3.52 |
| CAN (67,781 đỉnh) | 8 | điểm đều | **59.6** | 15.7 | 0.18% | 1.50 | 2.8 | ×3.81 | ×39.8 | ×21.63 |
| CAN (67,781 đỉnh) | 8 | sát biên | **10.3** | 13.9 | 48.8% | 1.07 | 2.2 | ×0.74 | ×9.6 | ×4.77 |
| **trung vị** | | điểm đều | **84.9** | 15.7 | 0.068% | 3.75 | 9.1 | ×5.25 | ×23.9 | ×10.36 |
| **trung vị** | | sát biên | **13.5** | 14.7 | 48.6% | 1.70 | 3.4 | ×1.00 | ×8.2 | ×4.00 |

Slab chậm bất thường ở CAN điểm đều (2.8 Mpts/s, Tri ÷ slab ×21.63). Phân dải theo x kém khi đa giác hẹp theo kinh độ nhưng dài theo vĩ độ: mỗi dải chứa rất nhiều cạnh. Con số này lặp lại ở các phiên đo trước (E7 của Pha 5 và §12.5).

## Bảng 2 — Đánh đổi thời gian · độ chính xác · bộ nhớ theo res (VNM)

GEOS và slab không phụ thuộc res (một dòng mỗi phương pháp). Sai = % điểm phân loại sai so với ground truth.

| Phương pháp | res | Bộ nhớ chỉ mục | Điểm đều: Mpts/s | Điểm đều: sai | Sát biên: Mpts/s | Sát biên: sai |
|---|---|---|---|---|---|---|
| **Tri-State** | 7 | 582 KB | 63.8 | 0% | 16.8 | 0% |
| **Tri-State** | 8 | 1.25 MB | 95.0 | 0% | 19.0 | 0% |
| **Tri-State** | 9 | 4.57 MB | 121.7 | 0% | 20.8 | 0% |
| **Tri-State** | 10 | 24.00 MB | 110.8 | 0% | 16.2 | 0% |
| Juhász | 7 | 1.57 MB | 27.4 | 0.40% | 27.4 | 49.7% |
| Juhász | 8 | 12.58 MB | 25.6 | 0.15% | 24.9 | 48.5% |
| Juhász | 9 | 50.33 MB | 9.2 | 0.061% | 14.6 | 45.7% |
| Juhász | 10 | 403 MB | 7.8 | 0.023% | 8.1 | 43.2% |
| GEOS | — | 208 KB | 5.8 | 0% | 3.8 | 0% |
| Slab | — | 148 KB | 10.7 | 0% | 7.6 | 0% |

## Bảng 3 — Đa luồng: thông lượng theo số luồng (Mpts/s, trung vị 7 nước)

Mỗi ô: thông lượng tổng (×so với một luồng của chính phương pháp đó). «Tri ÷» = Tri-State ÷ phương pháp đó ở CÙNG số luồng. Laptop hạ xung nhịp khi chạy toàn lõi; 88 phép đo nhiều luồng có xung nhịp đổi > 15% trong lúc đo (vẫn giữ: chúng phản ánh máy khi chạy hết lõi; các phương pháp chạy xen kẽ trong cùng phép đo nên tỉ số vẫn công bằng). Độ lặp lại trong lượt: cùng cấu hình một luồng đo hai lần (Bảng 1 và hàng 1 luồng ở đây, cách nhau vài phút) cho tỉ số trung vị ×1.02, khoảng ×0.97–1.28 trên 56 cặp. Vì vậy hệ số «×» của từng nước có thể lệch cỡ đó (kể cả vượt số luồng khi phép đo một luồng gặp nhiễu); bảng chỉ dùng trung vị 7 nước.

**điểm đều trong hộp bao**

| Luồng | **Tri-State** | Juhász | GEOS | Slab | Tri ÷ Juhász | Tri ÷ GEOS | Tri ÷ slab |
|---|---|---|---|---|---|---|---|
| 1 | **84.6 (×1.0)** | 15.8 (×1.0) | 3.8 (×1.0) | 9.1 (×1.0) | ×5.04 | ×24.2 | ×10.75 |
| 2 | **171.8 (×2.0)** | 31.8 (×2.0) | 7.3 (×1.9) | 17.8 (×1.9) | ×4.74 | ×23.8 | ×10.60 |
| 4 | **291.8 (×3.5)** | 61.1 (×3.9) | 11.8 (×3.1) | 27.6 (×3.0) | ×4.63 | ×28.4 | ×12.33 |
| 6 | **380.7 (×4.4)** | 81.4 (×5.1) | 14.2 (×3.7) | 34.4 (×3.9) | ×4.30 | ×27.2 | ×11.85 |
| 8 | **399.7 (×5.0)** | 93.4 (×5.9) | 15.0 (×3.9) | 38.2 (×4.5) | ×4.26 | ×26.7 | ×11.31 |
| 12 | **461.6 (×5.5)** | 100.2 (×6.7) | 15.6 (×4.1) | 44.0 (×5.4) | ×4.17 | ×29.6 | ×10.93 |

**điểm sát biên (lệch 1e-3…1e-9°)**

| Luồng | **Tri-State** | Juhász | GEOS | Slab | Tri ÷ Juhász | Tri ÷ GEOS | Tri ÷ slab |
|---|---|---|---|---|---|---|---|
| 1 | **13.8 (×1.0)** | 15.9 (×1.0) | 1.7 (×1.0) | 3.3 (×1.0) | ×0.90 | ×8.1 | ×4.16 |
| 2 | **26.3 (×1.9)** | 31.0 (×1.9) | 3.4 (×1.9) | 6.6 (×1.9) | ×0.89 | ×8.0 | ×4.01 |
| 4 | **47.9 (×3.4)** | 53.8 (×3.4) | 5.3 (×3.1) | 10.3 (×3.0) | ×0.87 | ×8.2 | ×4.66 |
| 6 | **54.7 (×4.0)** | 72.6 (×4.6) | 6.5 (×3.9) | 13.4 (×3.9) | ×0.82 | ×7.9 | ×3.99 |
| 8 | **66.3 (×4.5)** | 76.4 (×4.8) | 7.0 (×4.3) | 14.8 (×4.5) | ×0.78 | ×7.4 | ×4.27 |
| 12 | **70.9 (×4.7)** | 102.0 (×5.8) | 7.4 (×5.0) | 17.7 (×5.4) | ×0.74 | ×8.3 | ×3.71 |

## Bảng 4 — Theo thước đo của Juhász (Fig. 3–5 của bài demo)

Bài demo của Juhász (SIGSPATIAL '26) đo pipeline DGGS bằng các chỉ số **total latency, encode rate, vector matched, DGGS matched (missed / extra), join speedup** và ba kịch bản: **on-the-fly** (mã hóa điểm + phủ ô đa giác + join), **pre-indexed Level 1** (điểm đã mã hóa sẵn) và **Level 2** (điểm lẫn phần phủ đã có sẵn, chỉ còn join). Phần này đo đúng các chỉ số đó cho ba phương pháp, trên dữ liệu gần với bài nhất có trong Natural Earth:
- **urban** (như Fig. 3–4): vùng đô thị London (`ne_10m_urban_areas`) và điểm hỗn hợp Gaussian 5 cụm, H3 res 9 và 10;
- **global** (như Fig. 5): Brazil và Nam Phi với lưới Fibonacci toàn cầu 100k / 1M / 5M điểm, res thô và mịn (≈30K và ≈220K ô phủ).

Mỗi pha đo riêng (lượt nhanh nhất của nhiều lượt xoay vòng). Phủ ô của Juhász là `polygonToCells` của libh3, đúng hàm mà phía H3 trong dashboard của bài gọi, cộng bước dựng bảng băm. Tập ô này **trùng tuyệt đối** với tập «tâm ô trong đa giác» của Tri-State (lệch 0 ô ở mọi cấu hình). «Juhász · encoder libh3» là cùng phương pháp nhưng mã hóa điểm bằng `latLngToCell` của libh3 như bài; «Juhász» dùng encoder vector của dự án, giống Tri-State. Phía vector là GEOS PreparedGeometry gọi thẳng từ C++, không phải DuckDB `ST_Intersects`. Bảng ở 1 luồng. 3/14 cấu hình có canary đầu và cuối phép đo lệch > 15% (Brazil · res 5 · 1M điểm Fibonacci toàn cầu, Brazil · res 6 · 5M điểm Fibonacci toàn cầu, Nam Phi · res 6 · 1M điểm Fibonacci toàn cầu): giữa hai lần đo canary có phần 12 luồng làm laptop hạ xung, như ở Bảng 3; các phương pháp vẫn đo xoay vòng trong cùng điều kiện nên tỉ số giữa chúng vẫn dùng được.

**Bảng 4a — Các chỉ số trên bảng telemetry của bài** (Fig. 3 và 5)

| Kịch bản | Phương pháp | Total latency (on-the-fly, tách pha) | On-the-fly một lệnh | Encode rate | Vector matched | DGGS matched | Missed / Extra | Join speedup (cách bài) | So với GEOS, đầu–cuối (tách pha / một lệnh) |
|---|---|---|---|---|---|---|---|---|---|
| London (vùng đô thị) · res 9 · 1M điểm cụm đô thị | **Tri-State** | 61 ms | 46 ms | 47.7M ops/s | 404,845 | 404,845 | 0 / 0 | ×10.5 | ×2.53 / ×3.33 |
| London (vùng đô thị) · res 9 · 1M điểm cụm đô thị | Juhász | 245 ms | 244 ms | 47.7M ops/s | 404,845 | 404,576 | 3,634 / 3,365 | ×10.8 | ×0.63 / ×0.63 |
| London (vùng đô thị) · res 9 · 1M điểm cụm đô thị | Juhász · encoder libh3 | 951 ms | — | 1.4M ops/s | 404,845 | 404,576 | 3,634 / 3,365 | ×10.8 | ×0.16 |
| London (vùng đô thị) · res 9 · 1M điểm cụm đô thị | GEOS (vector) | 154 ms | 154 ms | — | 404,845 | 404,845 (exact) | 0 / 0 | mốc | mốc |
| London (vùng đô thị) · res 10 · 1M điểm cụm đô thị | **Tri-State** | 101 ms | 81 ms | 48.0M ops/s | 404,845 | 404,845 | 0 / 0 | ×11.2 | ×1.55 / ×1.94 |
| London (vùng đô thị) · res 10 · 1M điểm cụm đô thị | Juhász | 1.21 s | 1.22 s | 48.0M ops/s | 404,845 | 404,818 | 1,347 / 1,320 | ×9.81 | ×0.13 / ×0.13 |
| London (vùng đô thị) · res 10 · 1M điểm cụm đô thị | Juhász · encoder libh3 | 1.98 s | — | 1.3M ops/s | 404,845 | 404,818 | 1,347 / 1,320 | ×9.81 | ×0.08 |
| London (vùng đô thị) · res 10 · 1M điểm cụm đô thị | GEOS (vector) | 156 ms | 156 ms | — | 404,845 | 404,845 (exact) | 0 / 0 | mốc | mốc |
| Brazil · res 5 · 5M điểm Fibonacci toàn cầu | **Tri-State** | 184 ms | 89 ms | 41.4M ops/s | 83,354 | 83,354 | 0 / 0 | ×3.06 | ×0.59 / ×1.22 |
| Brazil · res 5 · 5M điểm Fibonacci toàn cầu | Juhász | 1.22 s | 1.21 s | 41.4M ops/s | 83,354 | 83,342 | 486 / 474 | ×1.72 | ×0.09 / ×0.09 |
| Brazil · res 5 · 5M điểm Fibonacci toàn cầu | Juhász · encoder libh3 | 3.88 s | — | 1.8M ops/s | 83,354 | 83,342 | 486 / 474 | ×1.72 | ×0.03 |
| Brazil · res 5 · 5M điểm Fibonacci toàn cầu | GEOS (vector) | 109 ms | 109 ms | — | 83,354 | 83,354 (exact) | 0 / 0 | mốc | mốc |
| Brazil · res 6 · 5M điểm Fibonacci toàn cầu | **Tri-State** | 210 ms | 112 ms | 45.4M ops/s | 83,354 | 83,354 | 0 / 0 | ×3.03 | ×0.53 / ×1.00 |
| Brazil · res 6 · 5M điểm Fibonacci toàn cầu | Juhász | 6.64 s | 6.66 s | 45.4M ops/s | 83,354 | 83,344 | 220 / 210 | ×1.75 | ×0.02 / ×0.02 |
| Brazil · res 6 · 5M điểm Fibonacci toàn cầu | Juhász · encoder libh3 | 9.70 s | — | 1.6M ops/s | 83,354 | 83,344 | 220 / 210 | ×1.75 | ×0.01 |
| Brazil · res 6 · 5M điểm Fibonacci toàn cầu | GEOS (vector) | 112 ms | 112 ms | — | 83,354 | 83,354 (exact) | 0 / 0 | mốc | mốc |
| Nam Phi · res 6 · 5M điểm Fibonacci toàn cầu | **Tri-State** | 161 ms | 61 ms | 44.0M ops/s | 11,979 | 11,979 | 0 / 0 | ×2.15 | ×0.46 / ×1.20 |
| Nam Phi · res 6 · 5M điểm Fibonacci toàn cầu | Juhász | 387 ms | 385 ms | 44.0M ops/s | 11,979 | 11,974 | 60 / 55 | ×1.08 | ×0.19 / ×0.19 |
| Nam Phi · res 6 · 5M điểm Fibonacci toàn cầu | Juhász · encoder libh3 | 3.46 s | — | 1.6M ops/s | 11,979 | 11,974 | 60 / 55 | ×1.08 | ×0.02 |
| Nam Phi · res 6 · 5M điểm Fibonacci toàn cầu | GEOS (vector) | 74 ms | 74 ms | — | 11,979 | 11,979 (exact) | 0 / 0 | mốc | mốc |
| Nam Phi · res 7 · 5M điểm Fibonacci toàn cầu | **Tri-State** | 186 ms | 78 ms | 44.7M ops/s | 11,979 | 11,979 | 0 / 0 | ×1.87 | ×0.39 / ×0.93 |
| Nam Phi · res 7 · 5M điểm Fibonacci toàn cầu | Juhász | 1.44 s | 1.44 s | 44.7M ops/s | 11,979 | 11,975 | 17 / 13 | ×1.16 | ×0.05 / ×0.05 |
| Nam Phi · res 7 · 5M điểm Fibonacci toàn cầu | Juhász · encoder libh3 | 4.85 s | — | 1.4M ops/s | 11,979 | 11,975 | 17 / 13 | ×1.16 | ×0.01 |
| Nam Phi · res 7 · 5M điểm Fibonacci toàn cầu | GEOS (vector) | 72 ms | 72 ms | — | 11,979 | 11,979 (exact) | 0 / 0 | mốc | mốc |

«Join speedup (cách bài)» = thời gian cả truy vấn vector (GEOS: prepare + join) ÷ chỉ pha join của phương pháp DGGS — đúng cách bài tính 566× (8.7 s ÷ 0.015 s), tức **không** tính mã hóa điểm và phủ ô. Có hai cách tính on-the-fly, cả hai đều không có gì dựng sẵn: **tách pha** = mã hóa mọi điểm + phủ ô + join, như pipeline của bài; **một lệnh** = phủ ô / dựng + một lệnh `contains_batch` nhận lon/lat thô — cách người dùng gọi engine. Với Tri-State, lệnh này dùng lưới thô (§17) loại điểm ở xa đa giác trước khi mã hóa ở res mịn, nên rẻ hơn hẳn khi phần lớn điểm nằm ngoài (kịch bản toàn cầu); với Juhász nó chỉ gộp mã hóa và tra băm (≈ tách pha). GEOS: prepare + join ở cả hai cách. «So với GEOS» = thời gian GEOS ÷ thời gian phương pháp; nhỏ hơn 1 nghĩa là chậm hơn GEOS.

**Bảng 4b — Phân rã theo pha và ba kịch bản** (thanh pipeline breakdown của Fig. 3; Level 2 là Fig. 5)

| Kịch bản | Phương pháp | Mã hóa điểm | Phủ ô / dựng | Join | On-the-fly | On-the-fly một lệnh | Level 1 | Level 2 | On-the-fly một lệnh, 12 luồng | Level 2, 12 luồng |
|---|---|---|---|---|---|---|---|---|---|---|
| London (vùng đô thị) · res 9 · 1M điểm cụm đô thị | **Tri-State** | 21 ms | 25 ms (7.38 ms với 12 luồng) | 15 ms | 61 ms | 46 ms | 40 ms | 15 ms | 12 ms | 2.80 ms |
| London (vùng đô thị) · res 9 · 1M điểm cụm đô thị | Juhász | 21 ms | 209 ms (polygonToCells 209 ms) | 14 ms | 245 ms | 244 ms | 224 ms | 14 ms | 216 ms | 2.35 ms |
| London (vùng đô thị) · res 9 · 1M điểm cụm đô thị | GEOS (vector) | — | 0.60 ms | 154 ms | 154 ms | 154 ms | 154 ms | 154 ms | 29 ms | 28 ms |
| London (vùng đô thị) · res 10 · 1M điểm cụm đô thị | **Tri-State** | 21 ms | 66 ms (18 ms với 12 luồng) | 14 ms | 101 ms | 81 ms | 80 ms | 14 ms | 22 ms | 3.37 ms |
| London (vùng đô thị) · res 10 · 1M điểm cụm đô thị | Juhász | 21 ms | 1.18 s (polygonToCells 1.17 s) | 16 ms | 1.21 s | 1.22 s | 1.19 s | 16 ms | 1.19 s | 3.55 ms |
| London (vùng đô thị) · res 10 · 1M điểm cụm đô thị | GEOS (vector) | — | 0.63 ms | 156 ms | 156 ms | 156 ms | 156 ms | 156 ms | 38 ms | 37 ms |
| Brazil · res 5 · 5M điểm Fibonacci toàn cầu | **Tri-State** | 121 ms | 27 ms (8.69 ms với 12 luồng) | 36 ms | 184 ms | 89 ms | 63 ms | 36 ms | 23 ms | 8.95 ms |
| Brazil · res 5 · 5M điểm Fibonacci toàn cầu | Juhász | 121 ms | 1.04 s (polygonToCells 1.04 s) | 64 ms | 1.22 s | 1.21 s | 1.10 s | 64 ms | 1.07 s | 11 ms |
| Brazil · res 5 · 5M điểm Fibonacci toàn cầu | GEOS (vector) | — | 24 ms | 85 ms | 109 ms | 109 ms | 109 ms | 85 ms | 48 ms | 24 ms |
| Brazil · res 6 · 5M điểm Fibonacci toàn cầu | **Tri-State** | 110 ms | 62 ms (18 ms với 12 luồng) | 37 ms | 210 ms | 112 ms | 99 ms | 37 ms | 28 ms | 7.37 ms |
| Brazil · res 6 · 5M điểm Fibonacci toàn cầu | Juhász | 110 ms | 6.47 s (polygonToCells 6.46 s) | 64 ms | 6.64 s | 6.66 s | 6.53 s | 64 ms | 6.50 s | 9.71 ms |
| Brazil · res 6 · 5M điểm Fibonacci toàn cầu | GEOS (vector) | — | 26 ms | 86 ms | 112 ms | 112 ms | 112 ms | 86 ms | 47 ms | 21 ms |
| Nam Phi · res 6 · 5M điểm Fibonacci toàn cầu | **Tri-State** | 114 ms | 13 ms (4.80 ms với 12 luồng) | 34 ms | 161 ms | 61 ms | 48 ms | 34 ms | 16 ms | 9.30 ms |
| Nam Phi · res 6 · 5M điểm Fibonacci toàn cầu | Juhász | 114 ms | 205 ms (polygonToCells 205 ms) | 68 ms | 387 ms | 385 ms | 273 ms | 68 ms | 239 ms | 11 ms |
| Nam Phi · res 6 · 5M điểm Fibonacci toàn cầu | GEOS (vector) | — | 2.10 ms | 72 ms | 74 ms | 74 ms | 74 ms | 72 ms | 21 ms | 19 ms |
| Nam Phi · res 7 · 5M điểm Fibonacci toàn cầu | **Tri-State** | 112 ms | 36 ms (12 ms với 12 luồng) | 38 ms | 186 ms | 78 ms | 74 ms | 38 ms | 21 ms | 7.75 ms |
| Nam Phi · res 7 · 5M điểm Fibonacci toàn cầu | Juhász | 112 ms | 1.26 s (polygonToCells 1.26 s) | 62 ms | 1.44 s | 1.44 s | 1.32 s | 62 ms | 1.29 s | 10 ms |
| Nam Phi · res 7 · 5M điểm Fibonacci toàn cầu | GEOS (vector) | — | 2.10 ms | 70 ms | 72 ms | 72 ms | 72 ms | 70 ms | 19 ms | 17 ms |

GEOS không có pha mã hóa; ở Level 2 hình học của GEOS cũng coi như đã prepare sẵn (chỉ còn join), cho công bằng với phần phủ ô đã dựng sẵn của hai phương pháp DGGS. Cột 12 luồng: mã hóa / join chạy song song ở mọi phương pháp; phủ ô của Tri-State dùng bộ dựng song song (§18), còn `polygonToCells` của libh3 và prepare của GEOS không có bản song song nên giữ thời gian một luồng. Từ §19 bộ dựng Tri-State dùng hộp cung chính xác của từng ô thay cho δ(res) ước lượng bằng lấy mẫu, nên không còn chi phí δ (lượt §15–§18 trong history.zip có thêm số «ước lượng cũ» = thời gian chạy riêng `estimate_delta_deg(res)`, không nằm trong cột phủ ô / dựng).

**Đọc Bảng 4:**

1. **Matched / missed / extra (Fig. 4).** London res 9: Juhász báo 404,576 điểm trong so với 404,845 điểm thật (lệch -269), nhưng tập điểm sai khác 3,634 missed + 3,365 extra. Hai lỗi bù trừ nên con số tổng gần khớp, đúng như bài nhận xét ở Fig. 4. Tri-State: missed = extra = 0 ở mọi cấu hình (kiểm exact trong ô biên).
2. **Encode rate.** `latLngToCell` của libh3 đạt 1.3–1.8M ops/s một luồng (bài báo 1.1M ops/s cho H3); encoder vector của dự án 41–48M ops/s, nhanh hơn ×23–38.
3. **On-the-fly: phủ ô chi phối.** Phủ ô chiếm tới 99% total latency của Juhász (Brazil · res 6 · 1M điểm Fibonacci toàn cầu: polygonToCells 6.46 s). Bộ dựng Tri-State cho cùng đa giác mất 62 ms (hộp cung chính xác của từng ô, §19; không còn bước ước lượng δ). GEOS chỉ cần prepare 0.60 ms–26 ms, nên với một truy vấn đơn lẻ (on-the-fly, tách pha như bài) GEOS nhanh hơn Tri-State ở 12/14 cấu hình và nhanh hơn Juhász ở 14/14 cấu hình: ở kịch bản toàn cầu GEOS loại phần lớn điểm bằng hộp bao, còn pipeline tách pha bắt DGGS mã hóa mọi điểm ở res mịn. Tính theo đường một lệnh của Tri-State (dựng + `contains_batch`, lưới thô loại điểm ở xa trước khi mã hóa), GEOS nhanh hơn ở 9/14 cấu hình ở 1 luồng (BRA res 5 100k, BRA res 6 100k, BRA res 6 1M, BRA res 6 5M, ZAF res 6 100k, ZAF res 6 1M, ZAF res 7 100k, ZAF res 7 1M, ZAF res 7 5M); 5/14 cấu hình ở 12 luồng (ZAF res 6 100k, ZAF res 6 1M, ZAF res 7 100k, ZAF res 7 1M, ZAF res 7 5M). Chỗ còn thua là khi số điểm quá ít để bù chi phí dựng: dựng chỉ mục Tri-State (13 ms–66 ms một luồng) đắt hơn cả truy vấn GEOS, mà prepare của GEOS chỉ 0.60 ms–26 ms; bộ dựng song song (§18) thu hẹp nhưng không xóa được khoảng này. On-the-fly tách pha vẫn nhanh hơn GEOS ở: Tri-State — London (vùng đô thị) · res 9 · 1M điểm cụm đô thị, London (vùng đô thị) · res 10 · 1M điểm cụm đô thị. Khi phần phủ đã dựng sẵn (Level 2), DGGS nhanh hơn GEOS ở 14/14 cấu hình của Tri-State, 14/14 cấu hình của Juhász.
4. **Join speedup.** Tính như bài (truy vấn vector ÷ pha join): Tri-State ×1.87–×32.5, Juhász ×1.08–×21.6. So hai bên cùng đã dựng sẵn (Level 2, GEOS đã prepare): Tri-State ×1.81–×11.2, Juhász ×1.05–×10.8. Con số 566× của bài lớn chủ yếu vì phía vector của bài là DuckDB `ST_Intersects`: 8.7 s cho 1M điểm, tức ~0.11 triệu điểm/s, trong khi GEOS PreparedGeometry gọi trực tiếp ở đây đạt 6.5 triệu điểm/s trên kịch bản đô thị (khác máy và khác đa giác, nên chỉ để thấy cỡ chênh lệch).
5. **Level 2 (chỉ còn join):** thời gian join của Juhász ÷ Tri-State = ×0.97–1.99 (trung vị ×1.70): join của Tri-State nhanh hơn. Join của Juhász ở đây là tra bảng băm từng điểm (không prefetch); join của Tri-State đi qua pipeline lô có prefetch và còn kiểm exact các điểm rơi vào ô biên. Tri-State đúng tuyệt đối, Juhász sai ở biên.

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
- Bảng 3, điểm sát biên: 1M điểm chỉ là 62 khúc, nên ở 12 luồng mỗi luồng nhận ~5.2 khúc (trần hiệu suất chia việc ~86%) và mỗi lượt đo của Tri-State / Juhász chỉ ~10–14 ms; số đo ở đây nhiễu hơn điểm đều (10M điểm), đọc xu hướng hơn là từng bậc.
- Bảng 4 không lặp lại được nguyên cấu hình của bài Juhász:
  - Phía vector của bài là DuckDB `ST_Intersects`; ở đây là GEOS PreparedGeometry gọi trực tiếp, nhanh hơn nhiều, nên join speedup không so thẳng với 566×.
  - Không có ranh giới hành chính London từ OSM: dùng vùng đô thị của Natural Earth.
  - Bài không công bố độ rộng cụm Gaussian và res «thô / mịn»: σ = 0.12 × đường chéo hộp bao và các res ở đây là lựa chọn của dự án.
  - Pipeline của bài chạy qua Python / DuckDB; ở đây mọi pha là C++.
- Bảng 4: pha mã hóa đo 1 luồng và 12 luồng xen kẽ trong cùng vòng xoay (pha join đo riêng từng số luồng), nên số mã hóa một luồng có thể thấp hơn một chút do máy vừa chạy hết lõi; pha phủ ô lấy lần nhanh nhất của tối đa 3 lần dựng (1 lần nếu một vòng > 20 s).
- Điều kiện đo: Xung nhịp lõi ước lượng (canary): hàng một luồng 4.00 GHz (3.89–4.06), hàng nhiều luồng 3.62 GHz (3.20–4.04); AMD Ryzen 5 PRO 7530U, WSL2, AVX2.
