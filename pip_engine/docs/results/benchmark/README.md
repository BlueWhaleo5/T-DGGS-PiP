# Benchmark chuẩn: Tri-State so với Juhász, GEOS và slab

Một benchmark cố định (phiên bản 2) trên **7 quốc gia thật** (Natural Earth), chạy bằng một lệnh. Máy: AMD Ryzen 5 PRO 7530U, WSL2, AVX2. Thời điểm: 2026-11-14 13:16:16 UTC. Sinh tự động bởi `python/report_benchmark.py` từ `results.csv` trong thư mục này.

## Kết quả chính

1. **Độ chính xác.** Tri-State, GEOS và slab: **0 điểm sai** trên 149,000,000 điểm khác nhau (ground truth chính xác, predicate orient2d; Tri-State được đánh giá 617,000,000 lần vì phần đa luồng và phần theo res đo lại cùng các điểm). 0 điểm khác GEOS trên 241 hàng có kiểm chéo với GEOS (mọi hàng của Tri-State, slab và Tri-State phẳng). Juhász sai 0.008–0.195% (điểm đều trong hộp bao), 0.120–0.573% (điểm đều trong đa giác), 46–50% (điểm sát biên (lệch 1e-3…1e-9°)).
2. **So với các phương pháp exact cùng loại:** Tri-State nhanh hơn GEOS **×5.3–42.3** và slab **×2.70–22.52** (trung vị ×17.4 và ×9.81, gộp mọi khối lượng).
3. **So với Juhász như bài** (bảng băm tra từng điểm): Tri-State ×5.46 (×2.73–12.53) trên điểm đều trong hộp bao; ×2.76 (×1.69–5.19) trên điểm đều trong đa giác; ×1.05 (×0.54–1.57) trên điểm sát biên (lệch 1e-3…1e-9°). Trên điểm sát biên Tri-State nhanh hơn ở VNM, NOR, IDN, CHL, chậm hơn ở các nước còn lại; Juhász sai 46–50% số điểm đó.
4. **Kiểm tra công bằng (Bảng 1b).** (a) *Lưới thô:* Tri-State ÷ chính nó khi tắt lưới thô = ×3.31 (×2.41–4.31) (đều · hộp bao); ×2.03 (×1.54–3.46) (đều · trong đa giác); ×0.97 (×0.90–1.00) (sát biên). Phần lớn lợi thế trên điểm đều đến từ lưới thô, vì nó trả lời điểm ở xa biên mà không cần mã hóa H3; Juhász, GEOS và slab không có thứ bậc ô tương đương. (b) *Bảng băm của Juhász:* cùng tập ô và cùng encoder, nhưng bảng chỉ lưu khóa và tra theo lô có prefetch, nhanh hơn bảng như bài ×1.55 (×1.16–2.33) (đều · hộp bao); ×1.28 (×1.06–1.41) (đều · trong đa giác); ×1.78 (×1.27–2.12) (sát biên) và nhỏ hơn ×1.50. (c) *So với Juhász tối ưu:* Tri-State ×2.96 (×2.25–5.49) (đều · hộp bao); ×1.95 (×1.48–3.79) (đều · trong đa giác); ×0.62 (×0.42–0.76) (sát biên); trên điểm sát biên Tri-State chậm hơn ở mọi nước. Tri-State phẳng ÷ Juhász tối ưu = ×1.12 (×0.70–1.28) (đều · hộp bao); ×0.95 (×0.58–1.10) (đều · trong đa giác): bỏ lưới thô đi thì Tri-State ngang Juhász tối ưu trên điểm không sát biên, và vẫn đúng tuyệt đối.
5. **Cân bằng thời gian · độ chính xác (VNM, Bảng 2):** Juhász giảm độ sai trên điểm đều từ 0.40% (res 7) xuống 0.023% (res 10) bằng cách tăng bộ nhớ 1.57 MB → 403 MB (bảng tối ưu 1.05 MB → 268 MB) và tụt thông lượng 26.6 → 7.9 Mpts/s (bảng tối ưu 31.2 → 22.0); trên điểm sát biên vẫn sai 43–50% ở mọi res. Tri-State ở res 7 đã đúng tuyệt đối với 582 KB và 63.5 Mpts/s.
6. **Bộ nhớ:** Juhász 6.29 MB–403 MB (bảng tối ưu 4.19 MB–268 MB), Tri-State 3.04 MB–26.47 MB; GEOS 300 KB–3.42 MB và slab 148 KB–2.38 MB nhỏ nhất (chỉ lưu cạnh) nhưng chậm hơn nhiều (hình 4).
7. **Đa luồng (Bảng 3, Hình 5):** với 12 luồng, Tri-State đạt **449 Mpts/s** trên điểm đều (×5.7 so với một luồng) và 67 Mpts/s trên điểm sát biên (×4.6). Ở cùng số luồng, Tri-State ÷ Juhász như bài / Juhász tối ưu / GEOS / slab = ×4.26 / ×2.78 / ×31.3 / ×9.73 trên điểm đều và ×0.78 / ×0.56 / ×7.9 / ×3.59 trên điểm sát biên (trung vị 7 nước).
8. **Theo thước đo của Juhász (Bảng 4, Hình 6–8):** ở kịch bản đô thị London res 9, Juhász báo 404,576 điểm so với 404,845 điểm thật nhưng sai 3,634 missed + 3,365 extra; Tri-State 0 / 0 ở mọi cấu hình. Join speedup tính như bài: Tri-State ×1.78–×30.6, Juhász ×1.10–×21.4; nhưng tính cả mã hóa và phủ ô (on-the-fly, tách pha như bài) thì GEOS nhanh hơn ở 12/14 cấu hình của Tri-State, vì phủ ô / dựng chỉ mục là pha đắt nhất; theo đường một lệnh của Tri-State (dựng + `contains_batch`) còn 9/14.

## Định nghĩa benchmark (cố định — muốn đổi thì tạo phiên bản mới)

| Thành phần | Giá trị |
|---|---|
| Dữ liệu | 7 quốc gia Natural Earth (đa giác + lỗ): VNM (4,141 đỉnh, res 9), NOR (15,697 đỉnh, res 9), IDN (19,301 đỉnh, res 8), CHL (17,034 đỉnh, res 8), USA (35,637 đỉnh, res 6), RUS (36,542 đỉnh, res 6), CAN (67,781 đỉnh, res 8) |
| Khối lượng | **điểm đều trong hộp bao** (10M điểm, seed 101; phần lớn điểm nằm ngoài đa giác — tỉ lệ điểm trong ở cột «% trong» của Bảng 1) · **điểm đều trong đa giác** (10M điểm, seed 105; lấy mẫu loại bỏ bằng vị từ exact, mọi điểm nằm trong) · **điểm sát biên** (1M điểm lệch 1e-3…1e-9° khỏi biên, gồm điểm trùng đỉnh và nằm trên cạnh; seed 102) |
| Phương pháp | **Tri-State** (cấu hình mặc định hiện tại, exact; bố cục kho ô biên `succinct`) · **Juhász** (polyfill H3 theo tâm ô + hash-join, xấp xỉ; dùng CÙNG encoder H3 vector với Tri-State, nên chỉ khác ở cấu trúc dữ liệu; bảng băm khóa → giá trị tra từng điểm như mô tả của bài) · **GEOS 3.13 PreparedGeometry** (thư viện exact chuẩn mà PostGIS / Shapely dùng) · **Slab theo x** (AVX2; cài đặt của dự án theo hướng phân dải, số dải cố định ~√số cạnh, không dò tham số — không phải Simba) |
| Kiểm tra công bằng (§22) | **Tri-State phẳng** = cùng chỉ mục, tắt lưới thô (§17) trong lúc đo: tách phần lợi thế của thứ bậc ô · **Juhász tối ưu** = cùng tập ô và cùng encoder, bảng chỉ lưu khóa (8 byte/khe, tải ≤ 0.7) tra theo lô có prefetch: kiểm xem tỉ số với Tri-State có dựa vào một bảng băm chưa tối ưu hay không. Hai bảng của Juhász cho kết quả giống hệt (cùng độ sai) |
| Độ đúng | so với ground truth chính xác (x-bucket + orient2d) trên **mọi** điểm; GEOS làm oracle độc lập thứ hai cho mọi hàng của các phương pháp exact (kể cả Bảng 2) |
| Đo | Bảng 1–2 một luồng; làm nóng rồi **5 lượt xoay vòng** (mỗi lượt chạy mọi phương pháp, thứ tự xoay), lấy lượt nhanh nhất (không ghi độ phân tán giữa các lượt); xung nhịp lõi ghi ở mỗi hàng (`canary_ghz`) |
| Bảng 2 | VNM, res 7, 8, 9, 10; 1M điểm đều trong hộp bao (seed 103) + 1M điểm sát biên (seed 104) |
| Bảng 3 (đa luồng, §14) | cùng dữ liệu như Bảng 1, khối lượng đều trong hộp bao và sát biên; 1, 2, 4, 6, 8, 12 luồng; MỌI phương pháp qua cùng sơ đồ chia khúc động (16384 điểm/khúc, bộ đếm nguyên tử); GEOS mỗi luồng một bản hình học riêng (context GEOS không dùng chung giữa các luồng được) |
| Bảng 4 (thước đo Juhász, §15) | urban: vùng đô thị London (Natural Earth), 1M điểm hỗn hợp Gaussian 5 cụm (seed 201), res 9, 10; global: lưới Fibonacci toàn cầu 100k, 1M, 5M điểm, BRA res 5, 6; ZAF res 6, 7; mỗi pha (mã hóa / phủ ô / join) đo riêng ở 1 và 12 luồng, cộng đường một lệnh `contains_batch`; phủ ô một luồng, riêng Tri-State có thêm bộ dựng song song ở hàng nhiều luồng |
| Tái lập | `bash scripts/run_benchmark.sh` (WSL; ~27 phút ở ~4 GHz, máy cắm sạc và mở nắp) — đo và sinh lại toàn bộ thư mục này |

## Bảng 1 — Tốc độ (Mpts/s, một luồng) và độ chính xác

Tri-State, GEOS, slab: tổng 0 điểm sai trên mọi dòng. «÷» = thông lượng Tri-State ÷ phương pháp đó (> 1 là Tri-State nhanh hơn). Juhász ở bảng này là bảng băm như bài; bản tối ưu ở Bảng 1b. «% trong» = tỉ lệ điểm thật sự nằm trong đa giác.

| Quốc gia | res | Khối lượng | % trong | **Tri-State** | Juhász | Juhász sai | GEOS | Slab | Tri ÷ Juhász | Tri ÷ GEOS | Tri ÷ slab |
|---|---|---|---|---|---|---|---|---|---|---|---|
| VNM (4,141 đỉnh) | 9 | đều · hộp bao | 25.7% | **122.9** | 9.8 | 0.059% | 5.89 | 11.0 | ×12.48 | ×20.9 | ×11.13 |
| VNM (4,141 đỉnh) | 9 | đều · trong đa giác | 100.0% | **102.1** | 19.7 | 0.12% | 5.87 | 10.4 | ×5.19 | ×17.4 | ×9.81 |
| VNM (4,141 đỉnh) | 9 | sát biên | 55.2% | **21.0** | 15.5 | 45.9% | 3.96 | 7.8 | ×1.35 | ×5.3 | ×2.70 |
| NOR (15,697 đỉnh) | 9 | đều · hộp bao | 1.5% | **112.5** | 9.0 | 0.008% | 10.47 | 6.4 | ×12.53 | ×10.7 | ×17.51 |
| NOR (15,697 đỉnh) | 9 | đều · trong đa giác | 100.0% | **44.1** | 14.6 | 0.29% | 3.03 | 3.9 | ×3.02 | ×14.5 | ×11.31 |
| NOR (15,697 đỉnh) | 9 | sát biên | 55.1% | **14.0** | 8.9 | 46.5% | 2.10 | 3.4 | ×1.57 | ×6.7 | ×4.08 |
| IDN (19,301 đỉnh) | 8 | đều · hộp bao | 19.8% | **70.9** | 11.4 | 0.12% | 1.79 | 7.6 | ×6.20 | ×39.7 | ×9.35 |
| IDN (19,301 đỉnh) | 8 | đều · trong đa giác | 100.0% | **54.4** | 19.6 | 0.31% | 1.38 | 8.0 | ×2.77 | ×39.5 | ×6.81 |
| IDN (19,301 đỉnh) | 8 | sát biên | 55.1% | **18.2** | 14.0 | 48.3% | 1.25 | 5.9 | ×1.31 | ×14.5 | ×3.11 |
| CHL (17,034 đỉnh) | 8 | đều · hộp bao | 4.6% | **98.2** | 18.0 | 0.053% | 3.96 | 9.0 | ×5.46 | ×24.8 | ×10.87 |
| CHL (17,034 đỉnh) | 8 | đều · trong đa giác | 100.0% | **45.4** | 23.9 | 0.57% | 4.16 | 2.0 | ×1.89 | ×10.9 | ×22.52 |
| CHL (17,034 đỉnh) | 8 | sát biên | 55.1% | **17.9** | 16.9 | 48.6% | 2.16 | 1.5 | ×1.05 | ×8.2 | ×12.19 |
| USA (35,637 đỉnh) | 6 | đều · hộp bao | 5.9% | **82.8** | 25.6 | 0.068% | 3.68 | 12.9 | ×3.23 | ×22.5 | ×6.42 |
| USA (35,637 đỉnh) | 6 | đều · trong đa giác | 100.0% | **54.3** | 32.1 | 0.55% | 3.00 | 5.2 | ×1.69 | ×18.1 | ×10.42 |
| USA (35,637 đỉnh) | 6 | sát biên | 55.1% | **12.8** | 23.8 | 49.9% | 1.69 | 2.7 | ×0.54 | ×7.6 | ×4.71 |
| RUS (36,542 đỉnh) | 6 | đều · hộp bao | 20.0% | **65.1** | 23.9 | 0.20% | 2.01 | 9.4 | ×2.73 | ×32.4 | ×6.94 |
| RUS (36,542 đỉnh) | 6 | đều · trong đa giác | 100.0% | **57.9** | 30.8 | 0.50% | 2.11 | 4.5 | ×1.88 | ×27.5 | ×12.77 |
| RUS (36,542 đỉnh) | 6 | sát biên | 55.1% | **12.8** | 23.9 | 49.8% | 1.56 | 3.7 | ×0.54 | ×8.2 | ×3.47 |
| CAN (67,781 đỉnh) | 8 | đều · hộp bao | 46.2% | **58.3** | 15.7 | 0.18% | 1.51 | 2.8 | ×3.72 | ×38.7 | ×20.84 |
| CAN (67,781 đỉnh) | 8 | đều · trong đa giác | 100.0% | **58.9** | 21.4 | 0.20% | 1.39 | 2.7 | ×2.76 | ×42.3 | ×22.13 |
| CAN (67,781 đỉnh) | 8 | sát biên | 55.1% | **12.3** | 15.2 | 48.8% | 1.14 | 2.2 | ×0.81 | ×10.8 | ×5.51 |
| **trung vị** | | đều · hộp bao | 19.8% | **82.8** | 15.7 | 0.068% | 3.68 | 9.0 | ×5.46 | ×24.8 | ×10.87 |
| **trung vị** | | đều · trong đa giác | 100.0% | **54.4** | 21.4 | 0.31% | 3.00 | 4.5 | ×2.76 | ×18.1 | ×11.31 |
| **trung vị** | | sát biên | 55.1% | **14.0** | 15.5 | 48.6% | 1.69 | 3.4 | ×1.05 | ×8.2 | ×4.08 |

Slab chậm bất thường ở CHL đều · trong đa giác (2.0 Mpts/s, Tri ÷ slab ×22.52). Phân dải theo x kém khi đa giác hẹp theo kinh độ nhưng dài theo vĩ độ (Chile dài khoảng 38° vĩ độ): mỗi dải chứa rất nhiều cạnh. Con số này lặp lại ở các phiên đo trước (E7 của Pha 5 và §12.5).

## Bảng 1b — Kiểm tra công bằng: lưới thô và bảng băm của Juhász (Mpts/s, một luồng)

Cùng lượt đo và cùng vòng xoay với Bảng 1. **Tri-State phẳng** = cùng chỉ mục nhưng tắt lưới thô (§17), tức Tri-State không có thứ bậc ô. **Juhász tối ưu** = cùng tập ô, cùng encoder, bảng chỉ lưu khóa tra theo lô có prefetch (cùng kết quả, cùng độ sai với Juhász như bài).

| Quốc gia | Khối lượng | **Tri-State** | Tri-State phẳng | Juhász như bài | Juhász tối ưu | Tri ÷ phẳng | Juhász tối ưu ÷ như bài | **Tri ÷ Juhász tối ưu** | Tri phẳng ÷ Juhász tối ưu |
|---|---|---|---|---|---|---|---|---|---|
| VNM · res 9 | đều · hộp bao | **122.9** | 28.5 | 9.8 | 22.9 | ×4.31 | ×2.33 | **×5.37** | ×1.24 |
| VNM · res 9 | đều · trong đa giác | **102.1** | 29.6 | 19.7 | 27.0 | ×3.46 | ×1.37 | **×3.79** | ×1.10 |
| VNM · res 9 | sát biên | **21.0** | 21.3 | 15.5 | 27.6 | ×0.98 | ×1.78 | **×0.76** | ×0.77 |
| NOR · res 9 | đều · hộp bao | **112.5** | 26.3 | 9.0 | 20.5 | ×4.28 | ×2.28 | **×5.49** | ×1.28 |
| NOR · res 9 | đều · trong đa giác | **44.1** | 17.4 | 14.6 | 18.4 | ×2.53 | ×1.26 | **×2.39** | ×0.95 |
| NOR · res 9 | sát biên | **14.0** | 14.5 | 8.9 | 18.9 | ×0.97 | ×2.12 | **×0.74** | ×0.77 |
| IDN · res 8 | đều · hộp bao | **70.9** | 28.2 | 11.4 | 24.0 | ×2.52 | ×2.09 | **×2.96** | ×1.18 |
| IDN · res 8 | đều · trong đa giác | **54.4** | 26.8 | 19.6 | 26.5 | ×2.03 | ×1.35 | **×2.06** | ×1.01 |
| IDN · res 8 | sát biên | **18.2** | 18.7 | 14.0 | 27.8 | ×0.97 | ×1.99 | **×0.66** | ×0.67 |
| CHL · res 8 | đều · hộp bao | **98.2** | 29.6 | 18.0 | 26.5 | ×3.31 | ×1.47 | **×3.71** | ×1.12 |
| CHL · res 8 | đều · trong đa giác | **45.4** | 29.5 | 23.9 | 30.7 | ×1.54 | ×1.28 | **×1.48** | ×0.96 |
| CHL · res 8 | sát biên | **17.9** | 18.4 | 16.9 | 28.8 | ×0.97 | ×1.70 | **×0.62** | ×0.64 |
| USA · res 6 | đều · hộp bao | **82.8** | 29.6 | 25.6 | 29.6 | ×2.79 | ×1.16 | **×2.79** | ×1.00 |
| USA · res 6 | đều · trong đa giác | **54.3** | 29.7 | 32.1 | 34.0 | ×1.83 | ×1.06 | **×1.60** | ×0.87 |
| USA · res 6 | sát biên | **12.8** | 12.9 | 23.8 | 30.8 | ×1.00 | ×1.30 | **×0.42** | ×0.42 |
| RUS · res 6 | đều · hộp bao | **65.1** | 27.0 | 23.9 | 28.9 | ×2.41 | ×1.21 | **×2.25** | ×0.93 |
| RUS · res 6 | đều · trong đa giác | **57.9** | 30.3 | 30.8 | 33.7 | ×1.91 | ×1.10 | **×1.72** | ×0.90 |
| RUS · res 6 | sát biên | **12.8** | 13.0 | 23.9 | 30.4 | ×0.99 | ×1.27 | **×0.42** | ×0.43 |
| CAN · res 8 | đều · hộp bao | **58.3** | 17.0 | 15.7 | 24.3 | ×3.44 | ×1.55 | **×2.40** | ×0.70 |
| CAN · res 8 | đều · trong đa giác | **58.9** | 17.6 | 21.4 | 30.2 | ×3.35 | ×1.41 | **×1.95** | ×0.58 |
| CAN · res 8 | sát biên | **12.3** | 13.6 | 15.2 | 27.7 | ×0.90 | ×1.82 | **×0.44** | ×0.49 |
| **trung vị** | đều · hộp bao | **82.8** | 28.2 | 15.7 | 24.3 | ×3.31 | ×1.55 | **×2.96** | ×1.12 |
| **trung vị** | đều · trong đa giác | **54.4** | 29.5 | 21.4 | 30.2 | ×2.03 | ×1.28 | **×1.95** | ×0.95 |
| **trung vị** | sát biên | **14.0** | 14.5 | 15.5 | 27.8 | ×0.97 | ×1.78 | **×0.62** | ×0.64 |

Bộ nhớ bảng của Juhász: như bài 6.29 MB–403 MB, tối ưu 4.19 MB–268 MB. Tri-State phẳng nhỏ hơn Tri-State một chút (không có lưới thô). Juhász tối ưu là bản hash-join tốt hơn mà dự án tự cài cho cùng phương pháp; chưa thử các cấu trúc khác (vd. bảng băm cuckoo, dò SIMD theo nhóm, mảng ô sắp xếp), nên đây là cận dưới của một Juhász tối ưu hoàn toàn, không phải cận trên.

## Bảng 2 — Đánh đổi thời gian · độ chính xác · bộ nhớ theo res (VNM)

GEOS và slab không phụ thuộc res (một dòng mỗi phương pháp). Sai = % điểm phân loại sai so với ground truth. Hàng Tri-State còn được kiểm chéo với đầu ra GEOS trên cùng điểm.

| Phương pháp | res | Bộ nhớ chỉ mục | Điểm đều: Mpts/s | Điểm đều: sai | Sát biên: Mpts/s | Sát biên: sai |
|---|---|---|---|---|---|---|
| **Tri-State** | 7 | 582 KB | 63.5 | 0% | 17.6 | 0% |
| **Tri-State** | 8 | 1.25 MB | 93.7 | 0% | 19.1 | 0% |
| **Tri-State** | 9 | 4.57 MB | 114.7 | 0% | 20.8 | 0% |
| **Tri-State** | 10 | 24.00 MB | 106.5 | 0% | 17.0 | 0% |
| Juhász | 7 | 1.57 MB | 26.6 | 0.40% | 27.3 | 49.7% |
| Juhász | 8 | 12.58 MB | 26.0 | 0.15% | 24.9 | 48.5% |
| Juhász | 9 | 50.33 MB | 9.7 | 0.061% | 14.7 | 45.7% |
| Juhász | 10 | 403 MB | 7.9 | 0.023% | 8.9 | 43.2% |
| Juhász tối ưu | 7 | 1.05 MB | 31.2 | 0.40% | 32.2 | 49.7% |
| Juhász tối ưu | 8 | 8.39 MB | 32.1 | 0.15% | 30.0 | 48.5% |
| Juhász tối ưu | 9 | 33.55 MB | 23.2 | 0.061% | 27.3 | 45.7% |
| Juhász tối ưu | 10 | 268 MB | 22.0 | 0.023% | 23.9 | 43.2% |
| GEOS | — | 209 KB | 6.1 | 0% | 4.0 | 0% |
| Slab | — | 148 KB | 11.1 | 0% | 7.7 | 0% |

## Bảng 3 — Đa luồng: thông lượng theo số luồng (Mpts/s, trung vị 7 nước)

Mỗi ô: thông lượng tổng (×so với một luồng của chính phương pháp đó). «Tri ÷» = Tri-State ÷ phương pháp đó ở CÙNG số luồng. Laptop hạ xung nhịp khi chạy toàn lõi; 60 phép đo nhiều luồng có xung nhịp đổi > 15% trong lúc đo (vẫn giữ: chúng phản ánh máy khi chạy hết lõi; các phương pháp chạy xen kẽ trong cùng phép đo nên tỉ số vẫn công bằng). Độ lặp lại trong lượt: cùng cấu hình một luồng đo hai lần (Bảng 1 và hàng 1 luồng ở đây, cách nhau vài phút) cho tỉ số trung vị ×0.99, khoảng ×0.90–1.12 trên 70 cặp. Vì vậy hệ số «×» của từng nước có thể lệch cỡ đó (kể cả vượt số luồng khi phép đo một luồng gặp nhiễu); bảng chỉ dùng trung vị 7 nước.

**điểm đều trong hộp bao**

| Luồng | **Tri-State** | Juhász | Juhász tối ưu | GEOS | Slab | Tri ÷ Juhász | Tri ÷ Juhász tối ưu | Tri ÷ GEOS | Tri ÷ slab |
|---|---|---|---|---|---|---|---|---|---|
| 1 | **81.6 (×1.0)** | 15.2 (×1.0) | 24.1 (×1.0) | 3.5 (×1.0) | 9.1 (×1.0) | ×5.43 | ×3.02 | ×23.7 | ×10.22 |
| 2 | **158.5 (×1.9)** | 30.6 (×2.0) | 46.7 (×2.0) | 6.8 (×1.9) | 17.1 (×1.8) | ×5.60 | ×3.19 | ×24.1 | ×10.21 |
| 4 | **261.6 (×3.3)** | 57.9 (×3.8) | 86.8 (×3.5) | 10.8 (×3.1) | 26.4 (×3.0) | ×5.16 | ×2.98 | ×26.3 | ×12.29 |
| 6 | **336.7 (×4.1)** | 68.9 (×5.0) | 114.1 (×4.4) | 13.9 (×3.9) | 32.7 (×4.1) | ×4.52 | ×2.92 | ×23.3 | ×10.68 |
| 8 | **374.4 (×4.9)** | 83.8 (×5.5) | 115.4 (×4.9) | 14.7 (×4.1) | 40.8 (×4.6) | ×4.56 | ×3.03 | ×25.1 | ×10.18 |
| 12 | **448.8 (×5.7)** | 98.8 (×7.3) | 151.8 (×6.0) | 14.4 (×4.1) | 46.4 (×5.4) | ×4.26 | ×2.78 | ×31.3 | ×9.73 |

**điểm sát biên (lệch 1e-3…1e-9°)**

| Luồng | **Tri-State** | Juhász | Juhász tối ưu | GEOS | Slab | Tri ÷ Juhász | Tri ÷ Juhász tối ưu | Tri ÷ GEOS | Tri ÷ slab |
|---|---|---|---|---|---|---|---|---|---|
| 1 | **13.7 (×1.0)** | 14.9 (×1.0) | 26.9 (×1.0) | 1.6 (×1.0) | 3.4 (×1.0) | ×1.05 | ×0.64 | ×8.1 | ×4.04 |
| 2 | **26.4 (×1.9)** | 32.9 (×2.0) | 52.9 (×1.9) | 3.2 (×1.9) | 6.1 (×1.9) | ×1.01 | ×0.62 | ×8.1 | ×4.36 |
| 4 | **44.1 (×3.2)** | 57.4 (×3.7) | 90.6 (×3.3) | 5.3 (×3.0) | 9.6 (×3.0) | ×0.90 | ×0.60 | ×8.2 | ×4.19 |
| 6 | **62.0 (×4.1)** | 72.4 (×4.7) | 115.8 (×4.3) | 5.9 (×3.8) | 13.1 (×4.0) | ×0.99 | ×0.62 | ×8.7 | ×4.34 |
| 8 | **57.2 (×4.2)** | 90.5 (×5.6) | 122.8 (×4.8) | 6.3 (×4.0) | 15.1 (×4.5) | ×0.87 | ×0.59 | ×7.8 | ×3.29 |
| 12 | **67.3 (×4.6)** | 96.5 (×6.2) | 141.8 (×5.3) | 7.0 (×5.1) | 17.4 (×5.5) | ×0.78 | ×0.56 | ×7.9 | ×3.59 |

## Bảng 4 — Theo thước đo của Juhász (Fig. 3–5 của bài demo)

Bài demo của Juhász (SIGSPATIAL '26) đo pipeline DGGS bằng các chỉ số **total latency, encode rate, vector matched, DGGS matched (missed / extra), join speedup** và ba kịch bản: **on-the-fly** (mã hóa điểm + phủ ô đa giác + join), **pre-indexed Level 1** (điểm đã mã hóa sẵn) và **Level 2** (điểm lẫn phần phủ đã có sẵn, chỉ còn join). Phần này đo đúng các chỉ số đó cho ba phương pháp, trên dữ liệu gần với bài nhất có trong Natural Earth:
- **urban** (như Fig. 3–4): vùng đô thị London (`ne_10m_urban_areas`) và điểm hỗn hợp Gaussian 5 cụm, H3 res 9 và 10;
- **global** (như Fig. 5): Brazil và Nam Phi với lưới Fibonacci toàn cầu 100k / 1M / 5M điểm, res thô và mịn (≈30K và ≈220K ô phủ).

Mỗi pha đo riêng (lượt nhanh nhất của nhiều lượt xoay vòng). Phủ ô của Juhász là `polygonToCells` của libh3, đúng hàm mà phía H3 trong dashboard của bài gọi, cộng bước dựng bảng băm. Tập ô này **trùng tuyệt đối** với tập «tâm ô trong đa giác» của Tri-State (lệch 0 ô ở mọi cấu hình). «Juhász · encoder libh3» là cùng phương pháp nhưng mã hóa điểm bằng `latLngToCell` của libh3 như bài; «Juhász» dùng encoder vector của dự án, giống Tri-State; «Juhász · bảng tối ưu» (§22) dùng cùng phủ và cùng encoder nhưng bảng của bước join chỉ lưu khóa và tra theo lô có prefetch (cùng kết quả). Phía vector là GEOS PreparedGeometry gọi thẳng từ C++, không phải DuckDB `ST_Intersects`. Bảng ở 1 luồng.

**Bảng 4a — Các chỉ số trên bảng telemetry của bài** (Fig. 3 và 5)

| Kịch bản | Phương pháp | Total latency (on-the-fly, tách pha) | On-the-fly một lệnh | Encode rate | Vector matched | DGGS matched | Missed / Extra | Join speedup (cách bài) | So với GEOS, đầu–cuối (tách pha / một lệnh) |
|---|---|---|---|---|---|---|---|---|---|
| London (vùng đô thị) · res 9 · 1M điểm cụm đô thị | **Tri-State** | 63 ms | 49 ms | 47.7M ops/s | 404,845 | 404,845 | 0 / 0 | ×11.1 | ×2.65 / ×3.41 |
| London (vùng đô thị) · res 9 · 1M điểm cụm đô thị | Juhász | 249 ms | 250 ms | 47.7M ops/s | 404,845 | 404,576 | 3,634 / 3,365 | ×11.7 | ×0.67 / ×0.67 |
| London (vùng đô thị) · res 9 · 1M điểm cụm đô thị | Juhász · bảng tối ưu | 246 ms | 245 ms | 47.7M ops/s | 404,845 | 404,576 | 3,634 / 3,365 | ×15.6 | ×0.68 / ×0.68 |
| London (vùng đô thị) · res 9 · 1M điểm cụm đô thị | Juhász · encoder libh3 | 991 ms | — | 1.3M ops/s | 404,845 | 404,576 | 3,634 / 3,365 | ×11.7 | ×0.17 |
| London (vùng đô thị) · res 9 · 1M điểm cụm đô thị | GEOS (vector) | 166 ms | 166 ms | — | 404,845 | 404,845 (exact) | 0 / 0 | mốc | mốc |
| London (vùng đô thị) · res 10 · 1M điểm cụm đô thị | **Tri-State** | 106 ms | 86 ms | 47.3M ops/s | 404,845 | 404,845 | 0 / 0 | ×12.0 | ×1.57 / ×1.95 |
| London (vùng đô thị) · res 10 · 1M điểm cụm đô thị | Juhász | 1.26 s | 1.27 s | 47.3M ops/s | 404,845 | 404,818 | 1,347 / 1,320 | ×10.4 | ×0.13 / ×0.13 |
| London (vùng đô thị) · res 10 · 1M điểm cụm đô thị | Juhász · bảng tối ưu | 1.26 s | 1.26 s | 47.3M ops/s | 404,845 | 404,818 | 1,347 / 1,320 | ×14.6 | ×0.13 / ×0.13 |
| London (vùng đô thị) · res 10 · 1M điểm cụm đô thị | Juhász · encoder libh3 | 2.04 s | — | 1.3M ops/s | 404,845 | 404,818 | 1,347 / 1,320 | ×10.4 | ×0.08 |
| London (vùng đô thị) · res 10 · 1M điểm cụm đô thị | GEOS (vector) | 167 ms | 167 ms | — | 404,845 | 404,845 (exact) | 0 / 0 | mốc | mốc |
| Brazil · res 5 · 5M điểm Fibonacci toàn cầu | **Tri-State** | 174 ms | 91 ms | 46.2M ops/s | 83,354 | 83,354 | 0 / 0 | ×2.93 | ×0.63 / ×1.21 |
| Brazil · res 5 · 5M điểm Fibonacci toàn cầu | Juhász | 1.19 s | 1.20 s | 46.2M ops/s | 83,354 | 83,342 | 486 / 474 | ×1.81 | ×0.09 / ×0.09 |
| Brazil · res 5 · 5M điểm Fibonacci toàn cầu | Juhász · bảng tối ưu | 1.19 s | 1.18 s | 46.2M ops/s | 83,354 | 83,342 | 486 / 474 | ×2.10 | ×0.09 / ×0.09 |
| Brazil · res 5 · 5M điểm Fibonacci toàn cầu | Juhász · encoder libh3 | 3.91 s | — | 1.8M ops/s | 83,354 | 83,342 | 486 / 474 | ×1.81 | ×0.03 |
| Brazil · res 5 · 5M điểm Fibonacci toàn cầu | GEOS (vector) | 110 ms | 110 ms | — | 83,354 | 83,354 (exact) | 0 / 0 | mốc | mốc |
| Brazil · res 6 · 5M điểm Fibonacci toàn cầu | **Tri-State** | 209 ms | 109 ms | 45.4M ops/s | 83,354 | 83,354 | 0 / 0 | ×2.84 | ×0.52 / ×0.99 |
| Brazil · res 6 · 5M điểm Fibonacci toàn cầu | Juhász | 6.46 s | 6.46 s | 45.4M ops/s | 83,354 | 83,344 | 220 / 210 | ×1.80 | ×0.02 / ×0.02 |
| Brazil · res 6 · 5M điểm Fibonacci toàn cầu | Juhász · bảng tối ưu | 6.45 s | 6.45 s | 45.4M ops/s | 83,354 | 83,344 | 220 / 210 | ×2.22 | ×0.02 / ×0.02 |
| Brazil · res 6 · 5M điểm Fibonacci toàn cầu | Juhász · encoder libh3 | 9.49 s | — | 1.6M ops/s | 83,354 | 83,344 | 220 / 210 | ×1.80 | ×0.01 |
| Brazil · res 6 · 5M điểm Fibonacci toàn cầu | GEOS (vector) | 109 ms | 109 ms | — | 83,354 | 83,354 (exact) | 0 / 0 | mốc | mốc |
| Nam Phi · res 6 · 5M điểm Fibonacci toàn cầu | **Tri-State** | 164 ms | 62 ms | 44.3M ops/s | 11,979 | 11,979 | 0 / 0 | ×1.95 | ×0.44 / ×1.17 |
| Nam Phi · res 6 · 5M điểm Fibonacci toàn cầu | Juhász | 382 ms | 386 ms | 44.3M ops/s | 11,979 | 11,974 | 60 / 55 | ×1.10 | ×0.19 / ×0.19 |
| Nam Phi · res 6 · 5M điểm Fibonacci toàn cầu | Juhász · bảng tối ưu | 370 ms | 371 ms | 44.3M ops/s | 11,979 | 11,974 | 60 / 55 | ×1.36 | ×0.20 / ×0.20 |
| Nam Phi · res 6 · 5M điểm Fibonacci toàn cầu | Juhász · encoder libh3 | 3.40 s | — | 1.6M ops/s | 11,979 | 11,974 | 60 / 55 | ×1.10 | ×0.02 |
| Nam Phi · res 6 · 5M điểm Fibonacci toàn cầu | GEOS (vector) | 73 ms | 73 ms | — | 11,979 | 11,979 (exact) | 0 / 0 | mốc | mốc |
| Nam Phi · res 7 · 5M điểm Fibonacci toàn cầu | **Tri-State** | 196 ms | 80 ms | 42.7M ops/s | 11,979 | 11,979 | 0 / 0 | ×1.78 | ×0.37 / ×0.91 |
| Nam Phi · res 7 · 5M điểm Fibonacci toàn cầu | Juhász | 1.48 s | 1.48 s | 42.7M ops/s | 11,979 | 11,975 | 17 / 13 | ×1.16 | ×0.05 / ×0.05 |
| Nam Phi · res 7 · 5M điểm Fibonacci toàn cầu | Juhász · bảng tối ưu | 1.47 s | 1.47 s | 42.7M ops/s | 11,979 | 11,975 | 17 / 13 | ×1.44 | ×0.05 / ×0.05 |
| Nam Phi · res 7 · 5M điểm Fibonacci toàn cầu | Juhász · encoder libh3 | 4.90 s | — | 1.4M ops/s | 11,979 | 11,975 | 17 / 13 | ×1.16 | ×0.01 |
| Nam Phi · res 7 · 5M điểm Fibonacci toàn cầu | GEOS (vector) | 73 ms | 73 ms | — | 11,979 | 11,979 (exact) | 0 / 0 | mốc | mốc |

«Join speedup (cách bài)» = thời gian cả truy vấn vector (GEOS: prepare + join) ÷ chỉ pha join của phương pháp DGGS — đúng cách bài tính 566× (8.7 s ÷ 0.015 s), tức **không** tính mã hóa điểm và phủ ô. Có hai cách tính on-the-fly, cả hai đều không có gì dựng sẵn: **tách pha** = mã hóa mọi điểm + phủ ô + join, như pipeline của bài; **một lệnh** = phủ ô / dựng + một lệnh `contains_batch` nhận lon/lat thô — cách người dùng gọi engine. Với Tri-State, lệnh này dùng lưới thô (§17) loại điểm ở xa đa giác trước khi mã hóa ở res mịn, nên rẻ hơn hẳn khi phần lớn điểm nằm ngoài (kịch bản toàn cầu); với Juhász nó chỉ gộp mã hóa và tra băm (≈ tách pha). GEOS: prepare + join ở cả hai cách. «So với GEOS» = thời gian GEOS ÷ thời gian phương pháp; nhỏ hơn 1 nghĩa là chậm hơn GEOS.

**Bảng 4b — Phân rã theo pha và ba kịch bản** (thanh pipeline breakdown của Fig. 3; Level 2 là Fig. 5)

| Kịch bản | Phương pháp | Mã hóa điểm | Phủ ô / dựng | Join | On-the-fly | On-the-fly một lệnh | Level 1 | Level 2 | On-the-fly một lệnh, 12 luồng | Level 2, 12 luồng |
|---|---|---|---|---|---|---|---|---|---|---|
| London (vùng đô thị) · res 9 · 1M điểm cụm đô thị | **Tri-State** | 21 ms | 27 ms (6.96 ms với 12 luồng) | 15 ms | 63 ms | 49 ms | 42 ms | 15 ms | 11 ms | 2.84 ms |
| London (vùng đô thị) · res 9 · 1M điểm cụm đô thị | Juhász | 21 ms | 214 ms (polygonToCells 214 ms) | 14 ms | 249 ms | 250 ms | 228 ms | 14 ms | 220 ms | 2.23 ms |
| London (vùng đô thị) · res 9 · 1M điểm cụm đô thị | Juhász · bảng tối ưu | 21 ms | 214 ms (polygonToCells 214 ms) | 11 ms | 246 ms | 245 ms | 225 ms | 11 ms | 220 ms | 2.13 ms |
| London (vùng đô thị) · res 9 · 1M điểm cụm đô thị | GEOS (vector) | — | 0.66 ms | 166 ms | 166 ms | 166 ms | 166 ms | 166 ms | 30 ms | 30 ms |
| London (vùng đô thị) · res 10 · 1M điểm cụm đô thị | **Tri-State** | 21 ms | 71 ms (19 ms với 12 luồng) | 14 ms | 106 ms | 86 ms | 85 ms | 14 ms | 23 ms | 3.02 ms |
| London (vùng đô thị) · res 10 · 1M điểm cụm đô thị | Juhász | 21 ms | 1.23 s (polygonToCells 1.22 s) | 16 ms | 1.26 s | 1.27 s | 1.24 s | 16 ms | 1.23 s | 2.81 ms |
| London (vùng đô thị) · res 10 · 1M điểm cụm đô thị | Juhász · bảng tối ưu | 21 ms | 1.23 s (polygonToCells 1.22 s) | 11 ms | 1.26 s | 1.26 s | 1.24 s | 11 ms | 1.23 s | 2.36 ms |
| London (vùng đô thị) · res 10 · 1M điểm cụm đô thị | GEOS (vector) | — | 0.65 ms | 166 ms | 167 ms | 167 ms | 167 ms | 166 ms | 33 ms | 32 ms |
| Brazil · res 5 · 5M điểm Fibonacci toàn cầu | **Tri-State** | 108 ms | 28 ms (8.58 ms với 12 luồng) | 37 ms | 174 ms | 91 ms | 65 ms | 37 ms | 21 ms | 7.63 ms |
| Brazil · res 5 · 5M điểm Fibonacci toàn cầu | Juhász | 108 ms | 1.02 s (polygonToCells 1.02 s) | 61 ms | 1.19 s | 1.20 s | 1.09 s | 61 ms | 1.05 s | 8.24 ms |
| Brazil · res 5 · 5M điểm Fibonacci toàn cầu | Juhász · bảng tối ưu | 108 ms | 1.02 s (polygonToCells 1.02 s) | 52 ms | 1.19 s | 1.18 s | 1.08 s | 52 ms | 1.05 s | 8.08 ms |
| Brazil · res 5 · 5M điểm Fibonacci toàn cầu | GEOS (vector) | — | 25 ms | 85 ms | 110 ms | 110 ms | 110 ms | 85 ms | 45 ms | 20 ms |
| Brazil · res 6 · 5M điểm Fibonacci toàn cầu | **Tri-State** | 110 ms | 61 ms (18 ms với 12 luồng) | 38 ms | 209 ms | 109 ms | 99 ms | 38 ms | 28 ms | 7.22 ms |
| Brazil · res 6 · 5M điểm Fibonacci toàn cầu | Juhász | 110 ms | 6.29 s (polygonToCells 6.28 s) | 60 ms | 6.46 s | 6.46 s | 6.35 s | 60 ms | 6.32 s | 9.63 ms |
| Brazil · res 6 · 5M điểm Fibonacci toàn cầu | Juhász · bảng tối ưu | 110 ms | 6.29 s (polygonToCells 6.28 s) | 49 ms | 6.45 s | 6.45 s | 6.34 s | 49 ms | 6.31 s | 7.46 ms |
| Brazil · res 6 · 5M điểm Fibonacci toàn cầu | GEOS (vector) | — | 26 ms | 83 ms | 109 ms | 109 ms | 109 ms | 83 ms | 44 ms | 19 ms |
| Nam Phi · res 6 · 5M điểm Fibonacci toàn cầu | **Tri-State** | 113 ms | 14 ms (5.15 ms với 12 luồng) | 37 ms | 164 ms | 62 ms | 51 ms | 37 ms | 16 ms | 7.61 ms |
| Nam Phi · res 6 · 5M điểm Fibonacci toàn cầu | Juhász | 113 ms | 203 ms (polygonToCells 203 ms) | 66 ms | 382 ms | 386 ms | 269 ms | 66 ms | 235 ms | 9.90 ms |
| Nam Phi · res 6 · 5M điểm Fibonacci toàn cầu | Juhász · bảng tối ưu | 113 ms | 203 ms (polygonToCells 203 ms) | 54 ms | 370 ms | 371 ms | 257 ms | 54 ms | 233 ms | 8.70 ms |
| Nam Phi · res 6 · 5M điểm Fibonacci toàn cầu | GEOS (vector) | — | 2.07 ms | 71 ms | 73 ms | 73 ms | 73 ms | 71 ms | 21 ms | 19 ms |
| Nam Phi · res 7 · 5M điểm Fibonacci toàn cầu | **Tri-State** | 117 ms | 38 ms (12 ms với 12 luồng) | 41 ms | 196 ms | 80 ms | 79 ms | 41 ms | 23 ms | 8.79 ms |
| Nam Phi · res 7 · 5M điểm Fibonacci toàn cầu | Juhász | 117 ms | 1.30 s (polygonToCells 1.29 s) | 63 ms | 1.48 s | 1.48 s | 1.36 s | 63 ms | 1.33 s | 11 ms |
| Nam Phi · res 7 · 5M điểm Fibonacci toàn cầu | Juhász · bảng tối ưu | 117 ms | 1.30 s (polygonToCells 1.29 s) | 50 ms | 1.47 s | 1.47 s | 1.35 s | 50 ms | 1.33 s | 8.66 ms |
| Nam Phi · res 7 · 5M điểm Fibonacci toàn cầu | GEOS (vector) | — | 2.12 ms | 71 ms | 73 ms | 73 ms | 73 ms | 71 ms | 23 ms | 20 ms |

GEOS không có pha mã hóa; ở Level 2 hình học của GEOS cũng coi như đã prepare sẵn (chỉ còn join), cho công bằng với phần phủ ô đã dựng sẵn của hai phương pháp DGGS. Cột 12 luồng: mã hóa / join chạy song song ở mọi phương pháp; phủ ô của Tri-State dùng bộ dựng song song (§18), còn `polygonToCells` của libh3 và prepare của GEOS không có bản song song nên giữ thời gian một luồng. Từ §19 bộ dựng Tri-State dùng hộp cung chính xác của từng ô thay cho δ(res) ước lượng bằng lấy mẫu, nên không còn chi phí δ (lượt §15–§18 trong history.zip có thêm số «ước lượng cũ» = thời gian chạy riêng `estimate_delta_deg(res)`, không nằm trong cột phủ ô / dựng).

**Đọc Bảng 4:**

1. **Matched / missed / extra (Fig. 4).** London res 9: Juhász báo 404,576 điểm trong so với 404,845 điểm thật (lệch -269), nhưng tập điểm sai khác 3,634 missed + 3,365 extra. Hai lỗi bù trừ nên con số tổng gần khớp, đúng như bài nhận xét ở Fig. 4. Tri-State: missed = extra = 0 ở mọi cấu hình (kiểm exact trong ô biên).
2. **Encode rate.** `latLngToCell` của libh3 đạt 1.3–1.8M ops/s một luồng (bài báo 1.1M ops/s cho H3); encoder vector của dự án 42–48M ops/s, nhanh hơn ×25–38.
3. **On-the-fly: phủ ô chi phối.** Phủ ô chiếm tới 99% total latency của Juhász (Brazil · res 6 · 1M điểm Fibonacci toàn cầu: polygonToCells 6.28 s). Bộ dựng Tri-State cho cùng đa giác mất 61 ms (hộp cung chính xác của từng ô, §19; không còn bước ước lượng δ). GEOS chỉ cần prepare 0.65 ms–26 ms, nên với một truy vấn đơn lẻ (on-the-fly, tách pha như bài) GEOS nhanh hơn Tri-State ở 12/14 cấu hình và nhanh hơn Juhász ở 14/14 cấu hình: ở kịch bản toàn cầu GEOS loại phần lớn điểm bằng hộp bao, còn pipeline tách pha bắt DGGS mã hóa mọi điểm ở res mịn. Tính theo đường một lệnh của Tri-State (dựng + `contains_batch`, lưới thô loại điểm ở xa trước khi mã hóa), GEOS nhanh hơn ở 9/14 cấu hình ở 1 luồng (BRA res 5 100k, BRA res 6 100k, BRA res 6 1M, BRA res 6 5M, ZAF res 6 100k, ZAF res 6 1M, ZAF res 7 100k, ZAF res 7 1M, ZAF res 7 5M); 5/14 cấu hình ở 12 luồng (ZAF res 6 100k, ZAF res 6 1M, ZAF res 7 100k, ZAF res 7 1M, ZAF res 7 5M). Chỗ còn thua là khi số điểm quá ít để bù chi phí dựng: dựng chỉ mục Tri-State (14 ms–71 ms một luồng) đắt hơn cả truy vấn GEOS, mà prepare của GEOS chỉ 0.65 ms–26 ms; bộ dựng song song (§18) thu hẹp nhưng không xóa được khoảng này. On-the-fly tách pha vẫn nhanh hơn GEOS ở: Tri-State — London (vùng đô thị) · res 9 · 1M điểm cụm đô thị, London (vùng đô thị) · res 10 · 1M điểm cụm đô thị. Khi phần phủ đã dựng sẵn (Level 2), DGGS nhanh hơn GEOS ở 14/14 cấu hình của Tri-State, 13/14 cấu hình của Juhász.
4. **Join speedup.** Tính như bài (truy vấn vector ÷ pha join): Tri-State ×1.78–×30.6, Juhász ×1.10–×21.4. So hai bên cùng đã dựng sẵn (Level 2, GEOS đã prepare): Tri-State ×1.70–×11.9, Juhász ×0.98–×11.7. Con số 566× của bài lớn chủ yếu vì phía vector của bài là DuckDB `ST_Intersects`: 8.7 s cho 1M điểm, tức ~0.11 triệu điểm/s, trong khi GEOS PreparedGeometry gọi trực tiếp ở đây đạt 6.0 triệu điểm/s trên kịch bản đô thị (khác máy và khác đa giác, nên chỉ để thấy cỡ chênh lệch).
5. **Level 2 (chỉ còn join):** thời gian join của Juhász như bài ÷ Tri-State = ×0.95–2.22 (trung vị ×1.63): join của Tri-State nhanh hơn. Join của Juhász như bài là tra bảng băm từng điểm (không prefetch); join của Tri-State đi qua pipeline lô có prefetch và còn kiểm exact các điểm rơi vào ô biên. Với bảng tối ưu (chỉ khóa, tra theo lô có prefetch), Juhász ÷ Tri-State = ×0.71–1.48 (trung vị ×1.29): join của Tri-State nhanh hơn. Tri-State đúng tuyệt đối, Juhász sai ở biên.

## Biểu đồ

**Hình 1 — Thông lượng theo quốc gia.** Dưới tên mỗi quốc gia là độ sai của Juhász.

![Hình 1](figures/fig_b1_throughput.png)

**Hình 2 — Tốc độ và độ chính xác.** Trái: ba phương pháp exact (sai 0); phải: Juhász theo độ sai.

![Hình 2](figures/fig_b2_speed_accuracy.png)

**Hình 3 — Đánh đổi theo res (VNM).** Độ sai, bộ nhớ và thông lượng; GEOS và slab là mốc nằm ngang.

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
- Slab là cài đặt của dự án, không phải Simba, và chưa dò số dải. Juhász như bài được cài theo mô tả của bài báo và dùng encoder vector nhanh của dự án; bản dùng libh3 gốc chỉ đạt 1.05–1.57 Mpts/s, chậm hơn 8–16 lần (E7 trong `rerun_opt/` của `docs/results/history.zip`).
- Mỗi khối lượng có một mục đích riêng: điểm đều trong hộp bao phần lớn nằm ngoài đa giác (RUS, USA có hộp bao gần trọn 360° kinh độ vì lãnh thổ vắt qua kinh tuyến 180°), nơi lưới thô trả lời rất rẻ; điểm đều trong đa giác bỏ phần đó; điểm sát biên là kịch bản xấu nhất cho cách xấp xỉ theo ô. Tỉ lệ ba loại điểm trong dữ liệu thật phụ thuộc ứng dụng.
- res của mỗi quốc gia cố định như thí nghiệm E7 (để bảng băm của Juhász vừa bộ nhớ), không chọn riêng cho từng phương pháp; ảnh hưởng của res thể hiện ở Bảng 2.
- Mỗi ô là lượt nhanh nhất của 5 lượt; độ phân tán giữa các lượt không được ghi. Nhiễu giữa hai lượt đo cùng điều kiện là 5–10% (`docs/spec.md` §14), với tỉ số gần 1 (Tri ÷ Juhász trên điểm sát biên) trung vị 7 nước dao động tới ±15%.
- Bộ nhớ của GEOS là mức tăng heap khi dựng (gồm chi phí bộ cấp phát); các phương pháp khác tính bằng số byte của cấu trúc.
- Bảng 3, điểm sát biên: 1M điểm chỉ là 62 khúc, nên ở 12 luồng mỗi luồng nhận ~5.2 khúc (trần hiệu suất chia việc ~86%) và mỗi lượt đo của Tri-State / Juhász chỉ ~10–15 ms; số đo ở đây nhiễu hơn điểm đều (10M điểm), đọc xu hướng hơn là từng bậc.
- Bảng 4 không lặp lại được nguyên cấu hình của bài Juhász:
  - Phía vector của bài là DuckDB `ST_Intersects`; ở đây là GEOS PreparedGeometry gọi trực tiếp, nhanh hơn nhiều, nên join speedup không so thẳng với 566×.
  - Không có ranh giới hành chính London từ OSM: dùng vùng đô thị của Natural Earth.
  - Bài không công bố độ rộng cụm Gaussian và res «thô / mịn»: σ = 0.12 × đường chéo hộp bao và các res ở đây là lựa chọn của dự án.
  - Pipeline của bài chạy qua Python / DuckDB; ở đây mọi pha là C++.
- Bảng 4: pha mã hóa đo 1 luồng và 12 luồng xen kẽ trong cùng vòng xoay (pha join đo riêng từng số luồng), nên số mã hóa một luồng có thể thấp hơn một chút do máy vừa chạy hết lõi; pha phủ ô lấy lần nhanh nhất của tối đa 3 lần dựng (1 lần nếu một vòng > 20 s).
- Điều kiện đo: Xung nhịp lõi ước lượng (canary): hàng một luồng 3.96 GHz (3.59–4.07), hàng nhiều luồng 3.64 GHz (3.12–3.96); AMD Ryzen 5 PRO 7530U, WSL2, AVX2.
