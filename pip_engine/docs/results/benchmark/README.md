# Benchmark chuẩn: Tri-State so với Juhász, GEOS và S2

Một benchmark cố định (phiên bản 3) trên **7 quốc gia thật** (Natural Earth), chạy bằng một lệnh. Máy: AMD Ryzen 5 PRO 7530U, WSL2, AVX2. Thời điểm: 2026-11-23 12:35:45 UTC. Sinh tự động bởi `python/report_benchmark.py` từ `results.csv` trong thư mục này.

## Kết quả chính

1. **Độ chính xác.** Tri-State và GEOS: **0 điểm sai** trên 149,000,000 điểm khác nhau (ground truth chính xác, predicate orient2d; Tri-State được đánh giá 386,000,000 lần vì phần đa luồng và phần theo res đo lại cùng các điểm). 0 điểm khác GEOS trên 92 hàng có kiểm chéo với GEOS (mọi hàng của Tri-State và Tri-State phẳng). S2 (cạnh trắc địa) khác vị từ phẳng ở 14–24% điểm sát biên. Juhász sai 0.008–0.195% (điểm đều trong hộp bao), 0.120–0.573% (điểm đều trong đa giác), 46–50% (điểm sát biên (lệch 1e-3…1e-9°)).
2. **So với các phương pháp exact:** Tri-State nhanh hơn GEOS **×5.4–42.1** và S2 SI1 **×3.44–10.22** (trung vị ×17.6 và ×5.47, gộp mọi khối lượng; S2 nhận S2Point tính sẵn ngoài phép đo).
3. **So với Juhász như bài** (bảng băm tra từng điểm): Tri-State ×5.07 (×2.78–12.67) trên điểm đều trong hộp bao; ×2.78 (×1.73–5.24) trên điểm đều trong đa giác; ×0.97 (×0.53–1.50) trên điểm sát biên (lệch 1e-3…1e-9°). Trên điểm sát biên Tri-State nhanh hơn ở VNM, NOR, IDN, chậm hơn ở các nước còn lại; Juhász sai 46–50% số điểm đó.
4. **Kiểm tra công bằng (Bảng 1b).** (a) *Lưới thô:* Tri-State ÷ chính nó khi tắt lưới thô = ×3.16 (×2.40–4.28) (đều · hộp bao); ×2.07 (×1.61–3.43) (đều · trong đa giác); ×0.98 (×0.94–1.00) (sát biên). Phần lớn lợi thế trên điểm đều đến từ lưới thô, vì nó trả lời điểm ở xa biên mà không cần mã hóa H3; Juhász và GEOS không có thứ bậc ô tương đương. (b) *Bảng băm của Juhász:* cùng tập ô và cùng encoder, nhưng bảng chỉ lưu khóa và tra theo lô có prefetch, nhanh hơn bảng như bài ×1.58 (×1.14–2.33) (đều · hộp bao); ×1.27 (×1.03–1.42) (đều · trong đa giác); ×1.83 (×1.26–1.96) (sát biên) và nhỏ hơn ×1.50. (c) *So với Juhász tối ưu:* Tri-State ×3.09 (×2.33–5.57) (đều · hộp bao); ×1.99 (×1.49–3.80) (đều · trong đa giác); ×0.65 (×0.42–0.79) (sát biên); trên điểm sát biên Tri-State chậm hơn ở mọi nước. Tri-State phẳng ÷ Juhász tối ưu = ×1.13 (×0.80–1.32) (đều · hộp bao); ×0.93 (×0.67–1.11) (đều · trong đa giác): bỏ lưới thô đi thì Tri-State ngang Juhász tối ưu trên điểm không sát biên, và vẫn đúng tuyệt đối.
5. **Cân bằng thời gian · độ chính xác (VNM, Bảng 2):** Juhász giảm độ sai trên điểm đều từ 0.40% (res 7) xuống 0.023% (res 10) bằng cách tăng bộ nhớ 1.57 MB → 403 MB (bảng tối ưu 1.05 MB → 268 MB) và tụt thông lượng 28.5 → 7.5 Mpts/s (bảng tối ưu 33.0 → 21.0); trên điểm sát biên vẫn sai 43–50% ở mọi res. Tri-State ở res 7 đã đúng tuyệt đối với 582 KB và 67.0 Mpts/s.
6. **Bộ nhớ:** Juhász 6.29 MB–403 MB (bảng tối ưu 4.19 MB–268 MB), Tri-State 3.04 MB–26.47 MB; GEOS 300 KB–3.42 MB và S2 1.13 MB–18.11 MB nhỏ nhất (lưu cạnh) nhưng chậm hơn nhiều (hình 4).
7. **Đa luồng (Bảng 3, Hình 5):** với 12 luồng, Tri-State đạt **373 Mpts/s** trên điểm đều (×4.9 so với một luồng) và 68 Mpts/s trên điểm sát biên (×4.6). Ở cùng số luồng, Tri-State ÷ Juhász như bài / Juhász tối ưu / GEOS = ×3.79 / ×2.52 / ×26.4 trên điểm đều và ×0.76 / ×0.54 / ×7.4 trên điểm sát biên (trung vị 7 nước).
8. **Theo thước đo của Juhász (Bảng 4, Hình 6–8):** ở kịch bản đô thị London res 9, Juhász báo 404,576 điểm so với 404,845 điểm thật nhưng sai 3,634 missed + 3,365 extra; Tri-State 0 / 0 ở mọi cấu hình. Join speedup tính như bài: Tri-State ×6.23–×112, Juhász ×1.10–×22.0; nhưng tính cả mã hóa và phủ ô (on-the-fly, tách pha như bài) thì GEOS nhanh hơn ở 12/14 cấu hình của Tri-State, vì phủ ô / dựng chỉ mục là pha đắt nhất; theo đường một lệnh của Tri-State (dựng + `contains_batch`) còn 6/14.

## Định nghĩa benchmark (cố định — muốn đổi thì tạo phiên bản mới)

| Thành phần | Giá trị |
|---|---|
| Dữ liệu | 7 quốc gia Natural Earth (đa giác + lỗ): VNM (4,141 đỉnh, res 9), NOR (15,697 đỉnh, res 9), IDN (19,301 đỉnh, res 8), CHL (17,034 đỉnh, res 8), USA (35,637 đỉnh, res 6), RUS (36,542 đỉnh, res 6), CAN (67,781 đỉnh, res 8) |
| Khối lượng | **điểm đều trong hộp bao** (10M điểm, seed 101; phần lớn điểm nằm ngoài đa giác — tỉ lệ điểm trong ở cột «% trong» của Bảng 1) · **điểm đều trong đa giác** (10M điểm, seed 105; lấy mẫu loại bỏ bằng vị từ exact, mọi điểm nằm trong) · **điểm sát biên** (1M điểm lệch 1e-3…1e-9° khỏi biên, gồm điểm trùng đỉnh và nằm trên cạnh; seed 102) |
| Phương pháp | **Tri-State** (cấu hình mặc định hiện tại, exact; bố cục kho ô biên `succinct`) · **Juhász** (polyfill H3 theo tâm ô + hash-join, xấp xỉ; dùng CÙNG encoder H3 vector với Tri-State, nên chỉ khác ở cấu trúc dữ liệu; bảng băm khóa → giá trị tra từng điểm như mô tả của bài) · **GEOS 3.13 PreparedGeometry** (thư viện exact chuẩn mà PostGIS / Shapely dùng) · **S2ShapeIndex SI1** (s2geometry 0.12, tối đa 1 cạnh mỗi ô chỉ mục, S2ContainsPointQuery CLOSED; exact trên cầu với cạnh trắc địa nối cùng các đỉnh; S2Point tính sẵn ngoài phép đo như ACT) |
| Kiểm tra công bằng (§22) | **Tri-State phẳng** = cùng chỉ mục, tắt lưới thô (§17) trong lúc đo: tách phần lợi thế của thứ bậc ô · **Juhász tối ưu** = cùng tập ô và cùng encoder, bảng chỉ lưu khóa (8 byte/khe, tải ≤ 0.7) tra theo lô có prefetch: kiểm xem tỉ số với Tri-State có dựa vào một bảng băm chưa tối ưu hay không. Hai bảng của Juhász cho kết quả giống hệt (cùng độ sai) |
| Độ đúng | so với ground truth chính xác (x-bucket + orient2d) trên **mọi** điểm; GEOS làm oracle độc lập thứ hai cho mọi hàng của các phương pháp exact (kể cả Bảng 2) |
| Đo | Bảng 1–2 một luồng; làm nóng rồi **7 lượt xoay vòng** (mỗi lượt chạy mọi phương pháp, thứ tự xoay), số báo cáo là **trung vị** (lượt nhanh nhất và tứ phân vị ở cột throughput_best / _q1 / _q3 của results.csv); xung nhịp lõi ghi ở mỗi hàng (`canary_ghz`) |
| Bảng 2 | VNM, res 7, 8, 9, 10; 1M điểm đều trong hộp bao (seed 103) + 1M điểm sát biên (seed 104) |
| Bảng 3 (đa luồng, §14) | cùng dữ liệu như Bảng 1, khối lượng đều trong hộp bao và sát biên; 1, 6, 12 luồng; MỌI phương pháp qua cùng sơ đồ chia khúc động (16384 điểm/khúc, bộ đếm nguyên tử); GEOS mỗi luồng một bản hình học riêng (context GEOS không dùng chung giữa các luồng được) |
| Bảng 4 (thước đo Juhász, §15) | urban: vùng đô thị London (Natural Earth), 1M điểm hỗn hợp Gaussian 5 cụm (seed 201), res 9, 10; global: lưới Fibonacci toàn cầu 100k, 1M, 5M điểm, BRA res 5, 6; ZAF res 6, 7; mỗi pha (mã hóa / phủ ô / join) đo riêng ở 1 và 12 luồng, cộng đường một lệnh `contains_batch`; phủ ô một luồng, riêng Tri-State có thêm bộ dựng song song ở hàng nhiều luồng |
| Tái lập | `bash scripts/run_benchmark.sh` (WSL; thời gian xem bench_log.txt; máy cắm sạc và mở nắp) — đo và sinh lại toàn bộ thư mục này |

## Bảng 1 — Tốc độ (Mpts/s, một luồng) và độ chính xác

Tri-State, GEOS: tổng 0 điểm sai trên mọi dòng; «S2 khác» = % điểm S2 phân khác vị từ phẳng. «÷» = thông lượng Tri-State ÷ phương pháp đó (> 1 là Tri-State nhanh hơn). Juhász ở bảng này là bảng băm như bài; bản tối ưu ở Bảng 1b. «% trong» = tỉ lệ điểm thật sự nằm trong đa giác.

| Quốc gia | res | Khối lượng | % trong | **Tri-State** | Juhász | Juhász sai | GEOS | S2 | S2 khác | Tri ÷ Juhász | Tri ÷ GEOS | Tri ÷ S2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| VNM (4,141 đỉnh) | 9 | đều · hộp bao | 25.7% | **125.0** | 9.9 | 0.059% | 5.74 | 12.23 | 0.000% | ×12.67 | ×21.8 | ×10.22 |
| VNM (4,141 đỉnh) | 9 | đều · trong đa giác | 100.0% | **101.3** | 19.3 | 0.12% | 5.75 | 10.40 | 0.000% | ×5.24 | ×17.6 | ×9.74 |
| VNM (4,141 đỉnh) | 9 | sát biên | 55.2% | **20.8** | 13.9 | 45.9% | 3.83 | 4.26 | 17.8% | ×1.50 | ×5.4 | ×4.88 |
| NOR (15,697 đỉnh) | 9 | đều · hộp bao | 1.5% | **110.2** | 9.3 | 0.008% | 9.86 | 20.37 | 0.000% | ×11.87 | ×11.2 | ×5.41 |
| NOR (15,697 đỉnh) | 9 | đều · trong đa giác | 100.0% | **43.7** | 14.7 | 0.29% | 3.04 | 7.99 | 0.006% | ×2.96 | ×14.4 | ×5.47 |
| NOR (15,697 đỉnh) | 9 | sát biên | 55.1% | **13.9** | 9.5 | 46.5% | 2.16 | 4.04 | 23.1% | ×1.46 | ×6.4 | ×3.44 |
| IDN (19,301 đỉnh) | 8 | đều · hộp bao | 19.8% | **73.8** | 11.0 | 0.12% | 1.78 | 10.64 | 0.000% | ×6.71 | ×41.4 | ×6.93 |
| IDN (19,301 đỉnh) | 8 | đều · trong đa giác | 100.0% | **55.2** | 19.8 | 0.31% | 1.41 | 8.52 | 0.000% | ×2.78 | ×39.3 | ×6.48 |
| IDN (19,301 đỉnh) | 8 | sát biên | 55.1% | **18.5** | 13.9 | 48.3% | 1.29 | 3.82 | 14.4% | ×1.33 | ×14.4 | ×4.85 |
| CHL (17,034 đỉnh) | 8 | đều · hộp bao | 4.6% | **97.4** | 19.2 | 0.053% | 3.90 | 15.16 | 0.000% | ×5.07 | ×25.0 | ×6.42 |
| CHL (17,034 đỉnh) | 8 | đều · trong đa giác | 100.0% | **46.0** | 24.2 | 0.57% | 4.20 | 8.42 | 0.001% | ×1.90 | ×11.0 | ×5.47 |
| CHL (17,034 đỉnh) | 8 | sát biên | 55.1% | **18.1** | 19.6 | 48.6% | 2.17 | 3.99 | 21.5% | ×0.92 | ×8.3 | ×4.55 |
| USA (35,637 đỉnh) | 6 | đều · hộp bao | 5.9% | **84.1** | 25.4 | 0.068% | 3.73 | 15.33 | 0.000% | ×3.31 | ×22.5 | ×5.49 |
| USA (35,637 đỉnh) | 6 | đều · trong đa giác | 100.0% | **54.5** | 31.5 | 0.55% | 3.08 | 10.73 | 0.000% | ×1.73 | ×17.7 | ×5.08 |
| USA (35,637 đỉnh) | 6 | sát biên | 55.1% | **12.8** | 24.1 | 49.9% | 1.70 | 3.39 | 21.3% | ×0.53 | ×7.6 | ×3.79 |
| RUS (36,542 đỉnh) | 6 | đều · hộp bao | 20.0% | **66.9** | 24.1 | 0.20% | 2.03 | 11.66 | 0.000% | ×2.78 | ×32.9 | ×5.74 |
| RUS (36,542 đỉnh) | 6 | đều · trong đa giác | 100.0% | **57.0** | 31.0 | 0.50% | 2.19 | 9.75 | 0.001% | ×1.84 | ×26.0 | ×5.85 |
| RUS (36,542 đỉnh) | 6 | sát biên | 55.1% | **12.9** | 23.9 | 49.8% | 1.60 | 3.41 | 24.2% | ×0.54 | ×8.1 | ×3.78 |
| CAN (67,781 đỉnh) | 8 | đều · hộp bao | 46.2% | **61.7** | 15.4 | 0.18% | 1.56 | 8.58 | 0.001% | ×4.00 | ×39.6 | ×7.19 |
| CAN (67,781 đỉnh) | 8 | đều · trong đa giác | 100.0% | **60.2** | 21.3 | 0.20% | 1.43 | 8.30 | 0.001% | ×2.83 | ×42.1 | ×7.26 |
| CAN (67,781 đỉnh) | 8 | sát biên | 55.1% | **14.0** | 14.5 | 48.8% | 1.16 | 2.63 | 23.2% | ×0.97 | ×12.1 | ×5.33 |
| **trung vị** | | đều · hộp bao | 19.8% | **84.1** | 15.4 | 0.068% | 3.73 | 12.23 | 0.000% | ×5.07 | ×25.0 | ×6.42 |
| **trung vị** | | đều · trong đa giác | 100.0% | **55.2** | 21.3 | 0.31% | 3.04 | 8.52 | 0.001% | ×2.78 | ×17.7 | ×5.85 |
| **trung vị** | | sát biên | 55.1% | **14.0** | 14.5 | 48.6% | 1.70 | 3.82 | 21.5% | ×0.97 | ×8.1 | ×4.55 |

## Bảng 1b — Kiểm tra công bằng: lưới thô và bảng băm của Juhász (Mpts/s, một luồng)

Cùng lượt đo và cùng vòng xoay với Bảng 1. **Tri-State phẳng** = cùng chỉ mục nhưng tắt lưới thô (§17), tức Tri-State không có thứ bậc ô. **Juhász tối ưu** = cùng tập ô, cùng encoder, bảng chỉ lưu khóa tra theo lô có prefetch (cùng kết quả, cùng độ sai với Juhász như bài).

| Quốc gia | Khối lượng | **Tri-State** | Tri-State phẳng | Juhász như bài | Juhász tối ưu | Tri ÷ phẳng | Juhász tối ưu ÷ như bài | **Tri ÷ Juhász tối ưu** | Tri phẳng ÷ Juhász tối ưu |
|---|---|---|---|---|---|---|---|---|---|
| VNM · res 9 | đều · hộp bao | **125.0** | 29.2 | 9.9 | 23.0 | ×4.28 | ×2.33 | **×5.44** | ×1.27 |
| VNM · res 9 | đều · trong đa giác | **101.3** | 29.5 | 19.3 | 26.7 | ×3.43 | ×1.38 | **×3.80** | ×1.11 |
| VNM · res 9 | sát biên | **20.8** | 20.7 | 13.9 | 26.4 | ×1.00 | ×1.90 | **×0.79** | ×0.78 |
| NOR · res 9 | đều · hộp bao | **110.2** | 26.1 | 9.3 | 19.8 | ×4.22 | ×2.13 | **×5.57** | ×1.32 |
| NOR · res 9 | đều · trong đa giác | **43.7** | 18.9 | 14.7 | 18.7 | ×2.31 | ×1.27 | **×2.34** | ×1.01 |
| NOR · res 9 | sát biên | **13.9** | 14.2 | 9.5 | 18.6 | ×0.98 | ×1.96 | **×0.75** | ×0.76 |
| IDN · res 8 | đều · hộp bao | **73.8** | 28.2 | 11.0 | 23.8 | ×2.62 | ×2.17 | **×3.09** | ×1.18 |
| IDN · res 8 | đều · trong đa giác | **55.2** | 26.7 | 19.8 | 26.5 | ×2.07 | ×1.34 | **×2.08** | ×1.01 |
| IDN · res 8 | sát biên | **18.5** | 18.9 | 13.9 | 27.0 | ×0.98 | ×1.93 | **×0.69** | ×0.70 |
| CHL · res 8 | đều · hộp bao | **97.4** | 29.7 | 19.2 | 26.4 | ×3.28 | ×1.37 | **×3.70** | ×1.13 |
| CHL · res 8 | đều · trong đa giác | **46.0** | 28.6 | 24.2 | 30.8 | ×1.61 | ×1.27 | **×1.49** | ×0.93 |
| CHL · res 8 | sát biên | **18.1** | 18.5 | 19.6 | 27.9 | ×0.98 | ×1.42 | **×0.65** | ×0.66 |
| USA · res 6 | đều · hộp bao | **84.1** | 29.2 | 25.4 | 29.0 | ×2.88 | ×1.14 | **×2.90** | ×1.01 |
| USA · res 6 | đều · trong đa giác | **54.5** | 30.1 | 31.5 | 32.3 | ×1.81 | ×1.03 | **×1.69** | ×0.93 |
| USA · res 6 | sát biên | **12.8** | 12.9 | 24.1 | 30.5 | ×1.00 | ×1.27 | **×0.42** | ×0.42 |
| RUS · res 6 | đều · hộp bao | **66.9** | 27.9 | 24.1 | 28.7 | ×2.40 | ×1.19 | **×2.33** | ×0.97 |
| RUS · res 6 | đều · trong đa giác | **57.0** | 29.5 | 31.0 | 34.3 | ×1.93 | ×1.11 | **×1.66** | ×0.86 |
| RUS · res 6 | sát biên | **12.9** | 13.1 | 23.9 | 30.0 | ×0.99 | ×1.26 | **×0.43** | ×0.43 |
| CAN · res 8 | đều · hộp bao | **61.7** | 19.5 | 15.4 | 24.4 | ×3.16 | ×1.58 | **×2.53** | ×0.80 |
| CAN · res 8 | đều · trong đa giác | **60.2** | 20.2 | 21.3 | 30.3 | ×2.99 | ×1.42 | **×1.99** | ×0.67 |
| CAN · res 8 | sát biên | **14.0** | 14.9 | 14.5 | 26.5 | ×0.94 | ×1.83 | **×0.53** | ×0.56 |
| **trung vị** | đều · hộp bao | **84.1** | 28.2 | 15.4 | 24.4 | ×3.16 | ×1.58 | **×3.09** | ×1.13 |
| **trung vị** | đều · trong đa giác | **55.2** | 28.6 | 21.3 | 30.3 | ×2.07 | ×1.27 | **×1.99** | ×0.93 |
| **trung vị** | sát biên | **14.0** | 14.9 | 14.5 | 27.0 | ×0.98 | ×1.83 | **×0.65** | ×0.66 |

Bộ nhớ bảng của Juhász: như bài 6.29 MB–403 MB, tối ưu 4.19 MB–268 MB. Tri-State phẳng nhỏ hơn Tri-State một chút (không có lưới thô). Juhász tối ưu là bản hash-join tốt hơn mà dự án tự cài cho cùng phương pháp; chưa thử các cấu trúc khác (vd. bảng băm cuckoo, dò SIMD theo nhóm, mảng ô sắp xếp), nên đây là cận dưới của một Juhász tối ưu hoàn toàn, không phải cận trên.

## Bảng 2 — Đánh đổi thời gian · độ chính xác · bộ nhớ theo res (VNM)

GEOS không phụ thuộc res (một dòng). Sai = % điểm phân loại sai so với ground truth. Hàng Tri-State còn được kiểm chéo với đầu ra GEOS trên cùng điểm.

| Phương pháp | res | Bộ nhớ chỉ mục | Điểm đều: Mpts/s | Điểm đều: sai | Sát biên: Mpts/s | Sát biên: sai |
|---|---|---|---|---|---|---|
| **Tri-State** | 7 | 582 KB | 67.0 | 0% | 17.6 | 0% |
| **Tri-State** | 8 | 1.25 MB | 95.5 | 0% | 19.7 | 0% |
| **Tri-State** | 9 | 4.57 MB | 114.0 | 0% | 20.7 | 0% |
| **Tri-State** | 10 | 24.00 MB | 99.7 | 0% | 17.1 | 0% |
| Juhász | 7 | 1.57 MB | 28.5 | 0.40% | 28.2 | 49.7% |
| Juhász | 8 | 12.58 MB | 26.2 | 0.15% | 26.4 | 48.5% |
| Juhász | 9 | 50.33 MB | 9.6 | 0.061% | 14.8 | 45.7% |
| Juhász | 10 | 403 MB | 7.5 | 0.023% | 9.9 | 43.2% |
| Juhász tối ưu | 7 | 1.05 MB | 33.0 | 0.40% | 31.9 | 49.7% |
| Juhász tối ưu | 8 | 8.39 MB | 31.0 | 0.15% | 31.4 | 48.5% |
| Juhász tối ưu | 9 | 33.55 MB | 22.9 | 0.061% | 26.5 | 45.7% |
| Juhász tối ưu | 10 | 268 MB | 21.0 | 0.023% | 24.4 | 43.2% |
| GEOS | — | 208 KB | 5.6 | 0% | 3.8 | 0% |

## Bảng 3 — Đa luồng: thông lượng theo số luồng (Mpts/s, trung vị 7 nước)

Mỗi ô: thông lượng tổng (×so với một luồng của chính phương pháp đó). «Tri ÷» = Tri-State ÷ phương pháp đó ở CÙNG số luồng. Laptop hạ xung nhịp khi chạy toàn lõi; 4 phép đo nhiều luồng có xung nhịp đổi > 15% trong lúc đo (vẫn giữ: chúng phản ánh máy khi chạy hết lõi; các phương pháp chạy xen kẽ trong cùng phép đo nên tỉ số vẫn công bằng). Độ lặp lại trong lượt: cùng cấu hình một luồng đo hai lần (Bảng 1 và hàng 1 luồng ở đây, cách nhau vài phút) cho tỉ số trung vị ×1.00, khoảng ×0.89–1.08 trên 56 cặp. Vì vậy hệ số «×» của từng nước có thể lệch cỡ đó (kể cả vượt số luồng khi phép đo một luồng gặp nhiễu); bảng chỉ dùng trung vị 7 nước.

**điểm đều trong hộp bao**

| Luồng | **Tri-State** | Juhász | Juhász tối ưu | GEOS | Tri ÷ Juhász | Tri ÷ Juhász tối ưu | Tri ÷ GEOS |
|---|---|---|---|---|---|---|---|
| 1 | **85.1 (×1.0)** | 15.4 (×1.0) | 24.4 (×1.0) | 3.7 (×1.0) | ×5.38 | ×3.06 | ×25.0 |
| 6 | **368.4 (×4.2)** | 72.8 (×5.1) | 114.9 (×4.7) | 14.3 (×4.1) | ×4.65 | ×2.91 | ×25.7 |
| 12 | **373.3 (×4.9)** | 99.8 (×6.9) | 147.4 (×5.9) | 14.1 (×4.7) | ×3.79 | ×2.52 | ×26.4 |

**điểm sát biên (lệch 1e-3…1e-9°)**

| Luồng | **Tri-State** | Juhász | Juhász tối ưu | GEOS | Tri ÷ Juhász | Tri ÷ Juhász tối ưu | Tri ÷ GEOS |
|---|---|---|---|---|---|---|---|
| 1 | **13.8 (×1.0)** | 15.0 (×1.0) | 27.9 (×1.0) | 1.6 (×1.0) | ×1.03 | ×0.64 | ×8.1 |
| 6 | **53.4 (×4.0)** | 71.5 (×4.8) | 118.1 (×4.2) | 7.1 (×4.2) | ×0.79 | ×0.56 | ×7.2 |
| 12 | **67.6 (×4.6)** | 98.2 (×6.2) | 147.2 (×5.4) | 8.1 (×5.7) | ×0.76 | ×0.54 | ×7.4 |

## Bảng 4 — Theo thước đo của Juhász (Fig. 3–5 của bài demo)

Bài demo của Juhász (SIGSPATIAL '26) đo pipeline DGGS bằng các chỉ số **total latency, encode rate, vector matched, DGGS matched (missed / extra), join speedup** và ba kịch bản: **on-the-fly** (mã hóa điểm + phủ ô đa giác + join), **pre-indexed Level 1** (điểm đã mã hóa sẵn) và **Level 2** (điểm lẫn phần phủ đã có sẵn, chỉ còn join). Phần này đo đúng các chỉ số đó cho ba phương pháp, trên dữ liệu gần với bài nhất có trong Natural Earth:
- **urban** (như Fig. 3–4): vùng đô thị London (`ne_10m_urban_areas`) và điểm hỗn hợp Gaussian 5 cụm, H3 res 9 và 10;
- **global** (như Fig. 5): Brazil và Nam Phi với lưới Fibonacci toàn cầu 100k / 1M / 5M điểm, res thô và mịn (≈30K và ≈220K ô phủ).

Mỗi pha đo riêng (lượt nhanh nhất của nhiều lượt xoay vòng). Phủ ô của Juhász là `polygonToCells` của libh3, đúng hàm mà phía H3 trong dashboard của bài gọi, cộng bước dựng bảng băm. Tập ô này **trùng tuyệt đối** với tập «tâm ô trong đa giác» của Tri-State (lệch 0 ô ở mọi cấu hình). «Juhász · encoder libh3» là cùng phương pháp nhưng mã hóa điểm bằng `latLngToCell` của libh3 như bài; «Juhász» dùng encoder vector của dự án, giống Tri-State; «Juhász · bảng tối ưu» (§22) dùng cùng phủ và cùng encoder nhưng bảng của bước join chỉ lưu khóa và tra theo lô có prefetch (cùng kết quả). Phía vector là GEOS PreparedGeometry gọi thẳng từ C++, không phải DuckDB `ST_Intersects`. Bảng ở 1 luồng.

**Bảng 4a — Các chỉ số trên bảng telemetry của bài** (Fig. 3 và 5)

| Kịch bản | Phương pháp | Total latency (on-the-fly, tách pha) | On-the-fly một lệnh | Encode rate | Vector matched | DGGS matched | Missed / Extra | Join speedup (cách bài) | So với GEOS, đầu–cuối (tách pha / một lệnh) |
|---|---|---|---|---|---|---|---|---|---|
| London (vùng đô thị) · res 9 · 1M điểm cụm đô thị | **Tri-State** | 57 ms | 42 ms | 47.1M ops/s | 404,845 | 404,845 | 0 / 0 | ×11.0 | ×2.84 / ×3.81 |
| London (vùng đô thị) · res 9 · 1M điểm cụm đô thị | Juhász | 245 ms | 245 ms | 47.1M ops/s | 404,845 | 404,576 | 3,634 / 3,365 | ×11.2 | ×0.66 / ×0.66 |
| London (vùng đô thị) · res 9 · 1M điểm cụm đô thị | Juhász · bảng tối ưu | 241 ms | 240 ms | 47.1M ops/s | 404,845 | 404,576 | 3,634 / 3,365 | ×15.6 | ×0.67 / ×0.68 |
| London (vùng đô thị) · res 9 · 1M điểm cụm đô thị | Juhász · encoder libh3 | 962 ms | — | 1.4M ops/s | 404,845 | 404,576 | 3,634 / 3,365 | ×11.2 | ×0.17 |
| London (vùng đô thị) · res 9 · 1M điểm cụm đô thị | GEOS (vector) | 162 ms | 162 ms | — | 404,845 | 404,845 (exact) | 0 / 0 | mốc | mốc |
| London (vùng đô thị) · res 10 · 1M điểm cụm đô thị | **Tri-State** | 89 ms | 68 ms | 47.0M ops/s | 404,845 | 404,845 | 0 / 0 | ×11.8 | ×1.79 / ×2.34 |
| London (vùng đô thị) · res 10 · 1M điểm cụm đô thị | Juhász | 1.22 s | 1.22 s | 47.0M ops/s | 404,845 | 404,818 | 1,347 / 1,320 | ×10.5 | ×0.13 / ×0.13 |
| London (vùng đô thị) · res 10 · 1M điểm cụm đô thị | Juhász · bảng tối ưu | 1.21 s | 1.21 s | 47.0M ops/s | 404,845 | 404,818 | 1,347 / 1,320 | ×15.3 | ×0.13 / ×0.13 |
| London (vùng đô thị) · res 10 · 1M điểm cụm đô thị | Juhász · encoder libh3 | 1.97 s | — | 1.3M ops/s | 404,845 | 404,818 | 1,347 / 1,320 | ×10.5 | ×0.08 |
| London (vùng đô thị) · res 10 · 1M điểm cụm đô thị | GEOS (vector) | 159 ms | 159 ms | — | 404,845 | 404,845 (exact) | 0 / 0 | mốc | mốc |
| Brazil · res 5 · 5M điểm Fibonacci toàn cầu | **Tri-State** | 148 ms | 42 ms | 46.1M ops/s | 83,354 | 83,354 | 0 / 0 | ×8.17 | ×0.72 / ×2.54 |
| Brazil · res 5 · 5M điểm Fibonacci toàn cầu | Juhász | 1.18 s | 1.18 s | 46.1M ops/s | 83,354 | 83,342 | 486 / 474 | ×1.78 | ×0.09 / ×0.09 |
| Brazil · res 5 · 5M điểm Fibonacci toàn cầu | Juhász · bảng tối ưu | 1.17 s | 1.17 s | 46.1M ops/s | 83,354 | 83,342 | 486 / 474 | ×2.10 | ×0.09 / ×0.09 |
| Brazil · res 5 · 5M điểm Fibonacci toàn cầu | Juhász · encoder libh3 | 3.80 s | — | 1.8M ops/s | 83,354 | 83,342 | 486 / 474 | ×1.78 | ×0.03 |
| Brazil · res 5 · 5M điểm Fibonacci toàn cầu | GEOS (vector) | 107 ms | 107 ms | — | 83,354 | 83,354 (exact) | 0 / 0 | mốc | mốc |
| Brazil · res 6 · 5M điểm Fibonacci toàn cầu | **Tri-State** | 180 ms | 68 ms | 44.4M ops/s | 83,354 | 83,354 | 0 / 0 | ×7.88 | ×0.60 / ×1.59 |
| Brazil · res 6 · 5M điểm Fibonacci toàn cầu | Juhász | 6.09 s | 6.09 s | 44.4M ops/s | 83,354 | 83,344 | 220 / 210 | ×1.75 | ×0.02 / ×0.02 |
| Brazil · res 6 · 5M điểm Fibonacci toàn cầu | Juhász · bảng tối ưu | 6.08 s | 6.08 s | 44.4M ops/s | 83,354 | 83,344 | 220 / 210 | ×2.27 | ×0.02 / ×0.02 |
| Brazil · res 6 · 5M điểm Fibonacci toàn cầu | Juhász · encoder libh3 | 9.02 s | — | 1.6M ops/s | 83,354 | 83,344 | 220 / 210 | ×1.75 | ×0.01 |
| Brazil · res 6 · 5M điểm Fibonacci toàn cầu | GEOS (vector) | 108 ms | 108 ms | — | 83,354 | 83,354 (exact) | 0 / 0 | mốc | mốc |
| Nam Phi · res 6 · 5M điểm Fibonacci toàn cầu | **Tri-State** | 134 ms | 23 ms | 44.8M ops/s | 11,979 | 11,979 | 0 / 0 | ×6.38 | ×0.52 / ×3.00 |
| Nam Phi · res 6 · 5M điểm Fibonacci toàn cầu | Juhász | 367 ms | 366 ms | 44.8M ops/s | 11,979 | 11,974 | 60 / 55 | ×1.10 | ×0.19 / ×0.19 |
| Nam Phi · res 6 · 5M điểm Fibonacci toàn cầu | Juhász · bảng tối ưu | 354 ms | 351 ms | 44.8M ops/s | 11,979 | 11,974 | 60 / 55 | ×1.36 | ×0.20 / ×0.20 |
| Nam Phi · res 6 · 5M điểm Fibonacci toàn cầu | Juhász · encoder libh3 | 3.30 s | — | 1.6M ops/s | 11,979 | 11,974 | 60 / 55 | ×1.10 | ×0.02 |
| Nam Phi · res 6 · 5M điểm Fibonacci toàn cầu | GEOS (vector) | 69 ms | 69 ms | — | 11,979 | 11,979 (exact) | 0 / 0 | mốc | mốc |
| Nam Phi · res 7 · 5M điểm Fibonacci toàn cầu | **Tri-State** | 158 ms | 42 ms | 43.0M ops/s | 11,979 | 11,979 | 0 / 0 | ×6.23 | ×0.44 / ×1.68 |
| Nam Phi · res 7 · 5M điểm Fibonacci toàn cầu | Juhász | 1.41 s | 1.41 s | 43.0M ops/s | 11,979 | 11,975 | 17 / 13 | ×1.15 | ×0.05 / ×0.05 |
| Nam Phi · res 7 · 5M điểm Fibonacci toàn cầu | Juhász · bảng tối ưu | 1.40 s | 1.39 s | 43.0M ops/s | 11,979 | 11,975 | 17 / 13 | ×1.46 | ×0.05 / ×0.05 |
| Nam Phi · res 7 · 5M điểm Fibonacci toàn cầu | Juhász · encoder libh3 | 4.72 s | — | 1.5M ops/s | 11,979 | 11,975 | 17 / 13 | ×1.15 | ×0.01 |
| Nam Phi · res 7 · 5M điểm Fibonacci toàn cầu | GEOS (vector) | 70 ms | 70 ms | — | 11,979 | 11,979 (exact) | 0 / 0 | mốc | mốc |

«Join speedup (cách bài)» = thời gian cả truy vấn vector (GEOS: prepare + join) ÷ chỉ pha join của phương pháp DGGS — đúng cách bài tính 566× (8.7 s ÷ 0.015 s), tức **không** tính mã hóa điểm và phủ ô. Có hai cách tính on-the-fly, cả hai đều không có gì dựng sẵn: **tách pha** = mã hóa mọi điểm + phủ ô + join, như pipeline của bài; **một lệnh** = phủ ô / dựng + một lệnh `contains_batch` nhận lon/lat thô — cách người dùng gọi engine. Với Tri-State, lệnh này dùng lưới thô (§17) loại điểm ở xa đa giác trước khi mã hóa ở res mịn, nên rẻ hơn hẳn khi phần lớn điểm nằm ngoài (kịch bản toàn cầu); với Juhász nó chỉ gộp mã hóa và tra băm (≈ tách pha). GEOS: prepare + join ở cả hai cách. «So với GEOS» = thời gian GEOS ÷ thời gian phương pháp; nhỏ hơn 1 nghĩa là chậm hơn GEOS.

**Bảng 4b — Phân rã theo pha và ba kịch bản** (thanh pipeline breakdown của Fig. 3; Level 2 là Fig. 5)

| Kịch bản | Phương pháp | Mã hóa điểm | Phủ ô / dựng | Join | On-the-fly | On-the-fly một lệnh | Level 1 | Level 2 | On-the-fly một lệnh, 12 luồng | Level 2, 12 luồng |
|---|---|---|---|---|---|---|---|---|---|---|
| London (vùng đô thị) · res 9 · 1M điểm cụm đô thị | **Tri-State** | 21 ms | 21 ms (6.28 ms với 12 luồng) | 15 ms | 57 ms | 42 ms | 36 ms | 15 ms | 11 ms | 3.02 ms |
| London (vùng đô thị) · res 9 · 1M điểm cụm đô thị | Juhász | 21 ms | 209 ms (polygonToCells 209 ms) | 14 ms | 245 ms | 245 ms | 224 ms | 14 ms | 216 ms | 2.66 ms |
| London (vùng đô thị) · res 9 · 1M điểm cụm đô thị | Juhász · bảng tối ưu | 21 ms | 209 ms (polygonToCells 209 ms) | 10 ms | 241 ms | 240 ms | 220 ms | 10 ms | 215 ms | 2.14 ms |
| London (vùng đô thị) · res 9 · 1M điểm cụm đô thị | GEOS (vector) | — | 0.62 ms | 161 ms | 162 ms | 162 ms | 162 ms | 161 ms | 31 ms | 30 ms |
| London (vùng đô thị) · res 10 · 1M điểm cụm đô thị | **Tri-State** | 21 ms | 54 ms (16 ms với 12 luồng) | 14 ms | 89 ms | 68 ms | 68 ms | 14 ms | 20 ms | 2.91 ms |
| London (vùng đô thị) · res 10 · 1M điểm cụm đô thị | Juhász | 21 ms | 1.18 s (polygonToCells 1.18 s) | 15 ms | 1.22 s | 1.22 s | 1.20 s | 15 ms | 1.19 s | 2.92 ms |
| London (vùng đô thị) · res 10 · 1M điểm cụm đô thị | Juhász · bảng tối ưu | 21 ms | 1.18 s (polygonToCells 1.18 s) | 10 ms | 1.21 s | 1.21 s | 1.19 s | 10 ms | 1.19 s | 2.18 ms |
| London (vùng đô thị) · res 10 · 1M điểm cụm đô thị | GEOS (vector) | — | 0.65 ms | 159 ms | 159 ms | 159 ms | 159 ms | 159 ms | 31 ms | 30 ms |
| Brazil · res 5 · 5M điểm Fibonacci toàn cầu | **Tri-State** | 108 ms | 27 ms (7.59 ms với 12 luồng) | 13 ms | 148 ms | 42 ms | 40 ms | 13 ms | 12 ms | 4.50 ms |
| Brazil · res 5 · 5M điểm Fibonacci toàn cầu | Juhász | 108 ms | 1.01 s (polygonToCells 1.01 s) | 60 ms | 1.18 s | 1.18 s | 1.07 s | 60 ms | 1.04 s | 9.20 ms |
| Brazil · res 5 · 5M điểm Fibonacci toàn cầu | Juhász · bảng tối ưu | 108 ms | 1.01 s (polygonToCells 1.01 s) | 51 ms | 1.17 s | 1.17 s | 1.06 s | 51 ms | 1.04 s | 8.15 ms |
| Brazil · res 5 · 5M điểm Fibonacci toàn cầu | GEOS (vector) | — | 25 ms | 82 ms | 107 ms | 107 ms | 107 ms | 82 ms | 46 ms | 21 ms |
| Brazil · res 6 · 5M điểm Fibonacci toàn cầu | **Tri-State** | 113 ms | 53 ms (15 ms với 12 luồng) | 14 ms | 180 ms | 68 ms | 67 ms | 14 ms | 20 ms | 4.26 ms |
| Brazil · res 6 · 5M điểm Fibonacci toàn cầu | Juhász | 113 ms | 5.92 s (polygonToCells 5.91 s) | 62 ms | 6.09 s | 6.09 s | 5.98 s | 62 ms | 5.95 s | 9.78 ms |
| Brazil · res 6 · 5M điểm Fibonacci toàn cầu | Juhász · bảng tối ưu | 113 ms | 5.92 s (polygonToCells 5.91 s) | 48 ms | 6.08 s | 6.08 s | 5.97 s | 48 ms | 5.95 s | 7.69 ms |
| Brazil · res 6 · 5M điểm Fibonacci toàn cầu | GEOS (vector) | — | 24 ms | 84 ms | 108 ms | 108 ms | 108 ms | 84 ms | 44 ms | 19 ms |
| Nam Phi · res 6 · 5M điểm Fibonacci toàn cầu | **Tri-State** | 112 ms | 12 ms (4.65 ms với 12 luồng) | 11 ms | 134 ms | 23 ms | 23 ms | 11 ms | 8.57 ms | 3.99 ms |
| Nam Phi · res 6 · 5M điểm Fibonacci toàn cầu | Juhász | 112 ms | 192 ms (polygonToCells 192 ms) | 63 ms | 367 ms | 366 ms | 255 ms | 63 ms | 220 ms | 8.73 ms |
| Nam Phi · res 6 · 5M điểm Fibonacci toàn cầu | Juhász · bảng tối ưu | 112 ms | 192 ms (polygonToCells 192 ms) | 51 ms | 354 ms | 351 ms | 243 ms | 51 ms | 218 ms | 7.78 ms |
| Nam Phi · res 6 · 5M điểm Fibonacci toàn cầu | GEOS (vector) | — | 1.99 ms | 67 ms | 69 ms | 69 ms | 69 ms | 67 ms | 18 ms | 16 ms |
| Nam Phi · res 7 · 5M điểm Fibonacci toàn cầu | **Tri-State** | 116 ms | 31 ms (11 ms với 12 luồng) | 11 ms | 158 ms | 42 ms | 42 ms | 11 ms | 15 ms | 4.07 ms |
| Nam Phi · res 7 · 5M điểm Fibonacci toàn cầu | Juhász | 116 ms | 1.23 s (polygonToCells 1.23 s) | 61 ms | 1.41 s | 1.41 s | 1.29 s | 61 ms | 1.26 s | 9.84 ms |
| Nam Phi · res 7 · 5M điểm Fibonacci toàn cầu | Juhász · bảng tối ưu | 116 ms | 1.23 s (polygonToCells 1.23 s) | 48 ms | 1.40 s | 1.39 s | 1.28 s | 48 ms | 1.26 s | 8.01 ms |
| Nam Phi · res 7 · 5M điểm Fibonacci toàn cầu | GEOS (vector) | — | 2.05 ms | 68 ms | 70 ms | 70 ms | 70 ms | 68 ms | 20 ms | 18 ms |

GEOS không có pha mã hóa; ở Level 2 hình học của GEOS cũng coi như đã prepare sẵn (chỉ còn join), cho công bằng với phần phủ ô đã dựng sẵn của hai phương pháp DGGS. Cột 12 luồng: mã hóa / join chạy song song ở mọi phương pháp; phủ ô của Tri-State dùng bộ dựng song song (§18), còn `polygonToCells` của libh3 và prepare của GEOS không có bản song song nên giữ thời gian một luồng. Từ §19 bộ dựng Tri-State dùng hộp cung chính xác của từng ô thay cho δ(res) ước lượng bằng lấy mẫu, nên không còn chi phí δ (lượt §15–§18 trong history.zip có thêm số «ước lượng cũ» = thời gian chạy riêng `estimate_delta_deg(res)`, không nằm trong cột phủ ô / dựng).

**Đọc Bảng 4:**

1. **Matched / missed / extra (Fig. 4).** London res 9: Juhász báo 404,576 điểm trong so với 404,845 điểm thật (lệch -269), nhưng tập điểm sai khác 3,634 missed + 3,365 extra. Hai lỗi bù trừ nên con số tổng gần khớp, đúng như bài nhận xét ở Fig. 4. Tri-State: missed = extra = 0 ở mọi cấu hình (kiểm exact trong ô biên).
2. **Encode rate.** `latLngToCell` của libh3 đạt 1.3–1.8M ops/s một luồng (bài báo 1.1M ops/s cho H3); encoder vector của dự án 41–47M ops/s, nhanh hơn ×25–36.
3. **On-the-fly: phủ ô chi phối.** Phủ ô chiếm tới 99% total latency của Juhász (Brazil · res 6 · 1M điểm Fibonacci toàn cầu: polygonToCells 5.91 s). Bộ dựng Tri-State cho cùng đa giác mất 53 ms (hộp cung chính xác của từng ô, §19; không còn bước ước lượng δ). GEOS chỉ cần prepare 0.62 ms–25 ms, nên với một truy vấn đơn lẻ (on-the-fly, tách pha như bài) GEOS nhanh hơn Tri-State ở 12/14 cấu hình và nhanh hơn Juhász ở 14/14 cấu hình: ở kịch bản toàn cầu GEOS loại phần lớn điểm bằng hộp bao, còn pipeline tách pha bắt DGGS mã hóa mọi điểm ở res mịn. Tính theo đường một lệnh của Tri-State (dựng + `contains_batch`, lưới thô loại điểm ở xa trước khi mã hóa), GEOS nhanh hơn ở 6/14 cấu hình ở 1 luồng (BRA res 5 100k, BRA res 6 100k, BRA res 6 1M, ZAF res 6 100k, ZAF res 7 100k, ZAF res 7 1M); 4/14 cấu hình ở 12 luồng (ZAF res 6 100k, ZAF res 6 1M, ZAF res 7 100k, ZAF res 7 1M). Chỗ còn thua là khi số điểm quá ít để bù chi phí dựng: dựng chỉ mục Tri-State (12 ms–54 ms một luồng) đắt hơn cả truy vấn GEOS, mà prepare của GEOS chỉ 0.62 ms–25 ms; bộ dựng song song (§18) thu hẹp nhưng không xóa được khoảng này. On-the-fly tách pha vẫn nhanh hơn GEOS ở: Tri-State — London (vùng đô thị) · res 9 · 1M điểm cụm đô thị, London (vùng đô thị) · res 10 · 1M điểm cụm đô thị. Khi phần phủ đã dựng sẵn (Level 2), DGGS nhanh hơn GEOS ở 14/14 cấu hình của Tri-State, 13/14 cấu hình của Juhász.
4. **Join speedup.** Tính như bài (truy vấn vector ÷ pha join): Tri-State ×6.23–×112, Juhász ×1.10–×22.0. So hai bên cùng đã dựng sẵn (Level 2, GEOS đã prepare): Tri-State ×5.86–×11.7, Juhász ×0.64–×11.2. Con số 566× của bài lớn chủ yếu vì phía vector của bài là DuckDB `ST_Intersects`: 8.7 s cho 1M điểm, tức ~0.11 triệu điểm/s, trong khi GEOS PreparedGeometry gọi trực tiếp ở đây đạt 6.3 triệu điểm/s trên kịch bản đô thị (khác máy và khác đa giác, nên chỉ để thấy cỡ chênh lệch).
5. **Level 2 (chỉ còn join):** thời gian join của Juhász như bài ÷ Tri-State = ×0.97–9.15 (trung vị ×4.94): join của Tri-State nhanh hơn. Join của Juhász như bài là tra bảng băm từng điểm (không prefetch); join của Tri-State đi qua pipeline lô có prefetch và còn kiểm exact các điểm rơi vào ô biên. Với bảng tối ưu (chỉ khóa, tra theo lô có prefetch), Juhász ÷ Tri-State = ×0.70–5.32 (trung vị ×4.02): join của Tri-State nhanh hơn. Tri-State đúng tuyệt đối, Juhász sai ở biên.

## Biểu đồ

**Hình 1 — Thông lượng theo quốc gia.** Dưới tên mỗi quốc gia là độ sai của Juhász.

![Hình 1](figures/fig_b1_throughput.png)

**Hình 2 — Tốc độ và độ chính xác.** Trái: hai phương pháp exact (sai 0); phải: Juhász theo độ sai.

![Hình 2](figures/fig_b2_speed_accuracy.png)

**Hình 3 — Đánh đổi theo res (VNM).** Độ sai, bộ nhớ và thông lượng; GEOS là mốc nằm ngang.

![Hình 3](figures/fig_b3_tradeoff_vnm.png)

**Hình 4 — Bộ nhớ chỉ mục.**

![Hình 4](figures/fig_b4_memory.png)

**Hình 5 — Đa luồng.** Thông lượng theo số luồng, mọi phương pháp ở cùng số luồng (trục log).

![Hình 5](figures/fig_b5_threads.png)

**Hình 6 — Phân rã total latency theo pha** (kịch bản đô thị; như Fig. 3 của Juhász).

![Hình 6](figures/fig_b6_pipeline_breakdown.png)

**Hình 7 — Missed / extra của Juhász ở biên London** (như Fig. 4 của Juhász).

![Hình 7](figures/fig_b7_boundary_map.png)

**Hình 8 — Kịch bản toàn cầu theo số điểm, on-the-fly và Level 2** (như Fig. 5 của Juhász).

![Hình 8](figures/fig_b8_global_scaling.png)

Bảng số liệu của từng hình nằm trong `figures/tables/`.

## Giới hạn

- Một máy; Bảng 1–2 một luồng, Bảng 3 tới 12 luồng; số tuyệt đối đổi theo máy. Thứ hạng giữa các phương pháp đã được kiểm lại trên Intel Xeon 8375C (AVX-512, AWS) ở `docs/spec.md` §10 và §12.5 (trước lưới thô §17 và trước Juhász tối ưu §22).
- S2 trả lời theo mô hình cầu (cạnh trắc địa), nên ở điểm sát biên nó trả lời một câu hỏi khác vị từ phẳng; cột «S2 khác» đo phần đó. Juhász như bài được cài theo mô tả của bài báo và dùng encoder vector nhanh của dự án; bản dùng libh3 gốc chỉ đạt 1.05–1.57 Mpts/s, chậm hơn 8–16 lần (E7 trong `rerun_opt/` của `docs/results/history.zip`).
- Mỗi khối lượng có một mục đích riêng: điểm đều trong hộp bao phần lớn nằm ngoài đa giác (RUS, USA có hộp bao gần trọn 360° kinh độ vì lãnh thổ vắt qua kinh tuyến 180°), nơi lưới thô trả lời rất rẻ; điểm đều trong đa giác bỏ phần đó; điểm sát biên là kịch bản xấu nhất cho cách xấp xỉ theo ô. Tỉ lệ ba loại điểm trong dữ liệu thật phụ thuộc ứng dụng.
- res của mỗi quốc gia cố định như thí nghiệm E7 (để bảng băm của Juhász vừa bộ nhớ), không chọn riêng cho từng phương pháp; ảnh hưởng của res thể hiện ở Bảng 2.
- Mỗi ô là trung vị của 7 lượt xoay vòng; tứ phân vị của từng hàng ở results.csv (throughput_q1 / _q3).
- Bộ nhớ của GEOS là mức tăng heap khi dựng (gồm chi phí bộ cấp phát); các phương pháp khác tính bằng số byte của cấu trúc.
- Bảng 3, điểm sát biên: 1M điểm chỉ là 62 khúc, nên ở 12 luồng mỗi luồng nhận ~5.2 khúc (trần hiệu suất chia việc ~86%) và mỗi lượt đo của Tri-State / Juhász chỉ ~10–15 ms; số đo ở đây nhiễu hơn điểm đều (10M điểm), đọc xu hướng hơn là từng bậc.
- Bảng 4 không lặp lại được nguyên cấu hình của bài Juhász:
  - Phía vector của bài là DuckDB `ST_Intersects`; ở đây là GEOS PreparedGeometry gọi trực tiếp, nhanh hơn nhiều, nên join speedup không so thẳng với 566×.
  - Không có ranh giới hành chính London từ OSM: dùng vùng đô thị của Natural Earth.
  - Bài không công bố độ rộng cụm Gaussian và res «thô / mịn»: σ = 0.12 × đường chéo hộp bao và các res ở đây là lựa chọn của dự án.
  - Pipeline của bài chạy qua Python / DuckDB; ở đây mọi pha là C++.
- Bảng 4: pha mã hóa đo 1 luồng và 12 luồng xen kẽ trong cùng vòng xoay (pha join đo riêng từng số luồng), nên số mã hóa một luồng có thể thấp hơn một chút do máy vừa chạy hết lõi; pha phủ ô lấy lần nhanh nhất của tối đa 3 lần dựng (1 lần nếu một vòng > 20 s).
- Điều kiện đo: Xung nhịp lõi ước lượng (canary): hàng một luồng 4.04 GHz (3.94–4.11), hàng nhiều luồng 3.87 GHz (3.36–4.00); AMD Ryzen 5 PRO 7530U, WSL2, AVX2.
