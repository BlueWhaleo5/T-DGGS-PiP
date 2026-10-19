# Benchmark chuẩn: Tri-State so với Juhász, GEOS và slab

Một benchmark cố định (phiên bản 2) trên **7 quốc gia thật** (Natural Earth), chạy bằng một lệnh. Máy: AMD Ryzen 5 PRO 7530U, WSL2, AVX2. Thời điểm: 2026-10-19 05:50:44 UTC. Sinh tự động bởi `python/report_benchmark.py` từ `results.csv` trong thư mục này.

## Kết quả chính

1. **Độ chính xác.** Tri-State, GEOS và slab: **0 điểm sai** trên 149,000,000 điểm khác nhau (ground truth chính xác, predicate orient2d; Tri-State được đánh giá 617,000,000 lần vì phần đa luồng và phần theo res đo lại cùng các điểm). 0 điểm khác GEOS trên 241 hàng có kiểm chéo với GEOS (mọi hàng của Tri-State, slab và Tri-State phẳng). Juhász sai 0.008–0.195% (điểm đều trong hộp bao), 0.120–0.573% (điểm đều trong đa giác), 46–50% (điểm sát biên (lệch 1e-3…1e-9°)).
2. **So với các phương pháp exact cùng loại:** Tri-State nhanh hơn GEOS **×5.2–42.8** và slab **×2.67–22.72** (trung vị ×17.2 và ×9.77, gộp mọi khối lượng).
3. **So với Juhász như bài** (bảng băm tra từng điểm): Tri-State ×5.74 (×2.78–13.45) trên điểm đều trong hộp bao; ×2.75 (×1.70–5.37) trên điểm đều trong đa giác; ×1.04 (×0.54–1.51) trên điểm sát biên (lệch 1e-3…1e-9°). Trên điểm sát biên Tri-State nhanh hơn ở VNM, NOR, IDN, CHL, chậm hơn ở các nước còn lại; Juhász sai 46–50% số điểm đó.
4. **Kiểm tra công bằng (Bảng 1b).** (a) *Lưới thô:* Tri-State ÷ chính nó khi tắt lưới thô = ×3.23 (×2.46–4.42) (đều · hộp bao); ×2.03 (×1.63–3.54) (đều · trong đa giác); ×0.99 (×0.98–1.01) (sát biên). Phần lớn lợi thế trên điểm đều đến từ lưới thô, vì nó trả lời điểm ở xa biên mà không cần mã hóa H3; Juhász, GEOS và slab không có thứ bậc ô tương đương. (b) *Bảng băm của Juhász:* cùng tập ô và cùng encoder, nhưng bảng chỉ lưu khóa và tra theo lô có prefetch, nhanh hơn bảng như bài ×1.59 (×1.15–2.39) (đều · hộp bao); ×1.31 (×1.05–1.38) (đều · trong đa giác); ×1.81 (×1.24–2.07) (sát biên) và nhỏ hơn ×1.50. (c) *So với Juhász tối ưu:* Tri-State ×3.09 (×2.32–5.62) (đều · hộp bao); ×1.99 (×1.53–3.89) (đều · trong đa giác); ×0.64 (×0.42–0.78) (sát biên); trên điểm sát biên Tri-State chậm hơn ở mọi nước. Tri-State phẳng ÷ Juhász tối ưu = ×1.11 (×0.73–1.30) (đều · hộp bao); ×0.94 (×0.60–1.10) (đều · trong đa giác): bỏ lưới thô đi thì Tri-State ngang Juhász tối ưu trên điểm không sát biên, và vẫn đúng tuyệt đối.
5. **Cân bằng thời gian · độ chính xác (VNM, Bảng 2):** Juhász giảm độ sai trên điểm đều từ 0.40% (res 7) xuống 0.023% (res 10) bằng cách tăng bộ nhớ 1.57 MB → 403 MB (bảng tối ưu 1.05 MB → 268 MB) và tụt thông lượng 28.2 → 7.7 Mpts/s (bảng tối ưu 33.2 → 21.5); trên điểm sát biên vẫn sai 43–50% ở mọi res. Tri-State ở res 7 đã đúng tuyệt đối với 582 KB và 67.9 Mpts/s.
6. **Bộ nhớ:** Juhász 6.29 MB–403 MB (bảng tối ưu 4.19 MB–268 MB), Tri-State 3.04 MB–26.47 MB; GEOS 300 KB–3.42 MB và slab 148 KB–2.38 MB nhỏ nhất (chỉ lưu cạnh) nhưng chậm hơn nhiều (hình 4).
7. **Đa luồng (Bảng 3, Hình 5):** với 12 luồng, Tri-State đạt **434 Mpts/s** trên điểm đều (×5.4 so với một luồng) và 68 Mpts/s trên điểm sát biên (×4.7). Ở cùng số luồng, Tri-State ÷ Juhász như bài / Juhász tối ưu / GEOS / slab = ×4.23 / ×3.09 / ×28.2 / ×11.18 trên điểm đều và ×0.77 / ×0.55 / ×8.5 / ×3.90 trên điểm sát biên (trung vị 7 nước).
8. **Theo thước đo của Juhász (Bảng 4, Hình 6–8):** ở kịch bản đô thị London res 9, Juhász báo 404,576 điểm so với 404,845 điểm thật nhưng sai 3,634 missed + 3,365 extra; Tri-State 0 / 0 ở mọi cấu hình. Join speedup tính như bài: Tri-State ×1.82–×32.4, Juhász ×1.09–×20.8; nhưng tính cả mã hóa và phủ ô (on-the-fly, tách pha như bài) thì GEOS nhanh hơn ở 12/14 cấu hình của Tri-State, vì phủ ô / dựng chỉ mục là pha đắt nhất; theo đường một lệnh của Tri-State (dựng + `contains_batch`) còn 8/14.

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
| VNM (4,141 đỉnh) | 9 | đều · hộp bao | 25.7% | **122.6** | 9.1 | 0.059% | 6.00 | 11.0 | ×13.45 | ×20.4 | ×11.17 |
| VNM (4,141 đỉnh) | 9 | đều · trong đa giác | 100.0% | **101.1** | 18.8 | 0.12% | 5.87 | 10.3 | ×5.37 | ×17.2 | ×9.77 |
| VNM (4,141 đỉnh) | 9 | sát biên | 55.2% | **20.6** | 13.6 | 45.9% | 3.98 | 7.7 | ×1.51 | ×5.2 | ×2.67 |
| NOR (15,697 đỉnh) | 9 | đều · hộp bao | 1.5% | **107.9** | 9.7 | 0.008% | 10.85 | 6.4 | ×11.16 | ×9.9 | ×16.99 |
| NOR (15,697 đỉnh) | 9 | đều · trong đa giác | 100.0% | **40.5** | 14.6 | 0.29% | 3.01 | 3.9 | ×2.77 | ×13.4 | ×10.45 |
| NOR (15,697 đỉnh) | 9 | sát biên | 55.1% | **13.0** | 8.9 | 46.5% | 2.14 | 3.4 | ×1.46 | ×6.1 | ×3.86 |
| IDN (19,301 đỉnh) | 8 | đều · hộp bao | 19.8% | **71.7** | 10.5 | 0.12% | 1.78 | 7.5 | ×6.82 | ×40.3 | ×9.53 |
| IDN (19,301 đỉnh) | 8 | đều · trong đa giác | 100.0% | **52.6** | 19.2 | 0.31% | 1.40 | 7.9 | ×2.75 | ×37.5 | ×6.66 |
| IDN (19,301 đỉnh) | 8 | sát biên | 55.1% | **16.9** | 12.8 | 48.3% | 1.26 | 5.7 | ×1.32 | ×13.4 | ×2.97 |
| CHL (17,034 đỉnh) | 8 | đều · hộp bao | 4.6% | **91.7** | 16.0 | 0.053% | 3.98 | 9.1 | ×5.74 | ×23.1 | ×10.06 |
| CHL (17,034 đỉnh) | 8 | đều · trong đa giác | 100.0% | **46.1** | 22.9 | 0.57% | 4.24 | 2.0 | ×2.01 | ×10.9 | ×22.72 |
| CHL (17,034 đỉnh) | 8 | sát biên | 55.1% | **17.9** | 17.2 | 48.6% | 2.18 | 1.5 | ×1.04 | ×8.2 | ×12.22 |
| USA (35,637 đỉnh) | 6 | đều · hộp bao | 5.9% | **82.6** | 24.9 | 0.068% | 3.78 | 12.5 | ×3.32 | ×21.9 | ×6.61 |
| USA (35,637 đỉnh) | 6 | đều · trong đa giác | 100.0% | **55.4** | 32.5 | 0.55% | 3.13 | 5.0 | ×1.70 | ×17.7 | ×11.11 |
| USA (35,637 đỉnh) | 6 | sát biên | 55.1% | **12.7** | 23.6 | 49.9% | 1.71 | 2.6 | ×0.54 | ×7.5 | ×4.93 |
| RUS (36,542 đỉnh) | 6 | đều · hộp bao | 20.0% | **68.0** | 24.4 | 0.20% | 2.09 | 9.4 | ×2.78 | ×32.5 | ×7.27 |
| RUS (36,542 đỉnh) | 6 | đều · trong đa giác | 100.0% | **56.5** | 30.2 | 0.50% | 2.21 | 4.5 | ×1.87 | ×25.6 | ×12.46 |
| RUS (36,542 đỉnh) | 6 | sát biên | 55.1% | **12.9** | 24.0 | 49.8% | 1.61 | 3.6 | ×0.54 | ×8.0 | ×3.54 |
| CAN (67,781 đỉnh) | 8 | đều · hộp bao | 46.2% | **56.0** | 15.6 | 0.18% | 1.57 | 2.9 | ×3.59 | ×35.6 | ×19.63 |
| CAN (67,781 đỉnh) | 8 | đều · trong đa giác | 100.0% | **60.6** | 21.6 | 0.20% | 1.42 | 2.8 | ×2.81 | ×42.8 | ×21.84 |
| CAN (67,781 đỉnh) | 8 | sát biên | 55.1% | **12.6** | 15.3 | 48.8% | 1.17 | 2.4 | ×0.82 | ×10.7 | ×5.25 |
| **trung vị** | | đều · hộp bao | 19.8% | **82.6** | 15.6 | 0.068% | 3.78 | 9.1 | ×5.74 | ×23.1 | ×10.06 |
| **trung vị** | | đều · trong đa giác | 100.0% | **55.4** | 21.6 | 0.31% | 3.01 | 4.5 | ×2.75 | ×17.7 | ×11.11 |
| **trung vị** | | sát biên | 55.1% | **13.0** | 15.3 | 48.6% | 1.71 | 3.4 | ×1.04 | ×8.0 | ×3.86 |

Slab chậm bất thường ở CHL đều · trong đa giác (2.0 Mpts/s, Tri ÷ slab ×22.72). Phân dải theo x kém khi đa giác hẹp theo kinh độ nhưng dài theo vĩ độ (Chile dài khoảng 38° vĩ độ): mỗi dải chứa rất nhiều cạnh. Con số này lặp lại ở các phiên đo trước (E7 của Pha 5 và §12.5).

## Bảng 1b — Kiểm tra công bằng: lưới thô và bảng băm của Juhász (Mpts/s, một luồng)

Cùng lượt đo và cùng vòng xoay với Bảng 1. **Tri-State phẳng** = cùng chỉ mục nhưng tắt lưới thô (§17), tức Tri-State không có thứ bậc ô. **Juhász tối ưu** = cùng tập ô, cùng encoder, bảng chỉ lưu khóa tra theo lô có prefetch (cùng kết quả, cùng độ sai với Juhász như bài).

| Quốc gia | Khối lượng | **Tri-State** | Tri-State phẳng | Juhász như bài | Juhász tối ưu | Tri ÷ phẳng | Juhász tối ưu ÷ như bài | **Tri ÷ Juhász tối ưu** | Tri phẳng ÷ Juhász tối ưu |
|---|---|---|---|---|---|---|---|---|---|
| VNM · res 9 | đều · hộp bao | **122.6** | 27.8 | 9.1 | 21.8 | ×4.42 | ×2.39 | **×5.62** | ×1.27 |
| VNM · res 9 | đều · trong đa giác | **101.1** | 28.6 | 18.8 | 26.0 | ×3.54 | ×1.38 | **×3.89** | ×1.10 |
| VNM · res 9 | sát biên | **20.6** | 20.8 | 13.6 | 26.5 | ×0.99 | ×1.95 | **×0.78** | ×0.78 |
| NOR · res 9 | đều · hộp bao | **107.9** | 25.4 | 9.7 | 19.5 | ×4.25 | ×2.01 | **×5.54** | ×1.30 |
| NOR · res 9 | đều · trong đa giác | **40.5** | 17.0 | 14.6 | 18.0 | ×2.38 | ×1.23 | **×2.25** | ×0.94 |
| NOR · res 9 | sát biên | **13.0** | 13.2 | 8.9 | 17.6 | ×0.98 | ×1.98 | **×0.74** | ×0.75 |
| IDN · res 8 | đều · hộp bao | **71.7** | 25.9 | 10.5 | 23.2 | ×2.76 | ×2.21 | **×3.09** | ×1.12 |
| IDN · res 8 | đều · trong đa giác | **52.6** | 25.9 | 19.2 | 26.5 | ×2.03 | ×1.38 | **×1.99** | ×0.98 |
| IDN · res 8 | sát biên | **16.9** | 17.3 | 12.8 | 26.4 | ×0.98 | ×2.07 | **×0.64** | ×0.65 |
| CHL · res 8 | đều · hộp bao | **91.7** | 28.2 | 16.0 | 25.4 | ×3.25 | ×1.59 | **×3.62** | ×1.11 |
| CHL · res 8 | đều · trong đa giác | **46.1** | 28.2 | 22.9 | 30.2 | ×1.63 | ×1.31 | **×1.53** | ×0.94 |
| CHL · res 8 | sát biên | **17.9** | 18.4 | 17.2 | 27.7 | ×0.98 | ×1.61 | **×0.65** | ×0.66 |
| USA · res 6 | đều · hộp bao | **82.6** | 28.7 | 24.9 | 28.6 | ×2.88 | ×1.15 | **×2.89** | ×1.00 |
| USA · res 6 | đều · trong đa giác | **55.4** | 30.9 | 32.5 | 34.1 | ×1.79 | ×1.05 | **×1.62** | ×0.90 |
| USA · res 6 | sát biên | **12.7** | 12.8 | 23.6 | 30.1 | ×0.99 | ×1.28 | **×0.42** | ×0.43 |
| RUS · res 6 | đều · hộp bao | **68.0** | 27.6 | 24.4 | 29.3 | ×2.46 | ×1.20 | **×2.32** | ×0.94 |
| RUS · res 6 | đều · trong đa giác | **56.5** | 29.2 | 30.2 | 33.2 | ×1.93 | ×1.10 | **×1.70** | ×0.88 |
| RUS · res 6 | sát biên | **12.9** | 13.1 | 24.0 | 29.7 | ×0.99 | ×1.24 | **×0.43** | ×0.44 |
| CAN · res 8 | đều · hộp bao | **56.0** | 17.3 | 15.6 | 23.9 | ×3.23 | ×1.53 | **×2.35** | ×0.73 |
| CAN · res 8 | đều · trong đa giác | **60.6** | 18.0 | 21.6 | 29.8 | ×3.37 | ×1.38 | **×2.03** | ×0.60 |
| CAN · res 8 | sát biên | **12.6** | 12.5 | 15.3 | 27.8 | ×1.01 | ×1.81 | **×0.45** | ×0.45 |
| **trung vị** | đều · hộp bao | **82.6** | 27.6 | 15.6 | 23.9 | ×3.23 | ×1.59 | **×3.09** | ×1.11 |
| **trung vị** | đều · trong đa giác | **55.4** | 28.2 | 21.6 | 29.8 | ×2.03 | ×1.31 | **×1.99** | ×0.94 |
| **trung vị** | sát biên | **13.0** | 13.2 | 15.3 | 27.7 | ×0.99 | ×1.81 | **×0.64** | ×0.65 |

Bộ nhớ bảng của Juhász: như bài 6.29 MB–403 MB, tối ưu 4.19 MB–268 MB. Tri-State phẳng nhỏ hơn Tri-State một chút (không có lưới thô). Juhász tối ưu là bản hash-join tốt hơn mà dự án tự cài cho cùng phương pháp; chưa thử các cấu trúc khác (vd. bảng băm cuckoo, dò SIMD theo nhóm, mảng ô sắp xếp), nên đây là cận dưới của một Juhász tối ưu hoàn toàn, không phải cận trên.

## Bảng 2 — Đánh đổi thời gian · độ chính xác · bộ nhớ theo res (VNM)

GEOS và slab không phụ thuộc res (một dòng mỗi phương pháp). Sai = % điểm phân loại sai so với ground truth. Hàng Tri-State còn được kiểm chéo với đầu ra GEOS trên cùng điểm.

| Phương pháp | res | Bộ nhớ chỉ mục | Điểm đều: Mpts/s | Điểm đều: sai | Sát biên: Mpts/s | Sát biên: sai |
|---|---|---|---|---|---|---|
| **Tri-State** | 7 | 582 KB | 67.9 | 0% | 17.8 | 0% |
| **Tri-State** | 8 | 1.25 MB | 95.6 | 0% | 19.8 | 0% |
| **Tri-State** | 9 | 4.57 MB | 116.8 | 0% | 21.2 | 0% |
| **Tri-State** | 10 | 24.00 MB | 105.0 | 0% | 17.5 | 0% |
| Juhász | 7 | 1.57 MB | 28.2 | 0.40% | 27.7 | 49.7% |
| Juhász | 8 | 12.58 MB | 25.0 | 0.15% | 26.0 | 48.5% |
| Juhász | 9 | 50.33 MB | 9.4 | 0.061% | 14.9 | 45.7% |
| Juhász | 10 | 403 MB | 7.7 | 0.023% | 9.8 | 43.2% |
| Juhász tối ưu | 7 | 1.05 MB | 33.2 | 0.40% | 32.1 | 49.7% |
| Juhász tối ưu | 8 | 8.39 MB | 31.9 | 0.15% | 31.3 | 48.5% |
| Juhász tối ưu | 9 | 33.55 MB | 22.4 | 0.061% | 27.3 | 45.7% |
| Juhász tối ưu | 10 | 268 MB | 21.5 | 0.023% | 25.2 | 43.2% |
| GEOS | — | 208 KB | 6.0 | 0% | 4.2 | 0% |
| Slab | — | 148 KB | 11.2 | 0% | 8.3 | 0% |

## Bảng 3 — Đa luồng: thông lượng theo số luồng (Mpts/s, trung vị 7 nước)

Mỗi ô: thông lượng tổng (×so với một luồng của chính phương pháp đó). «Tri ÷» = Tri-State ÷ phương pháp đó ở CÙNG số luồng. Laptop hạ xung nhịp khi chạy toàn lõi; 30 phép đo nhiều luồng có xung nhịp đổi > 15% trong lúc đo (vẫn giữ: chúng phản ánh máy khi chạy hết lõi; các phương pháp chạy xen kẽ trong cùng phép đo nên tỉ số vẫn công bằng). Độ lặp lại trong lượt: cùng cấu hình một luồng đo hai lần (Bảng 1 và hàng 1 luồng ở đây, cách nhau vài phút) cho tỉ số trung vị ×1.00, khoảng ×0.81–1.11 trên 70 cặp. Vì vậy hệ số «×» của từng nước có thể lệch cỡ đó (kể cả vượt số luồng khi phép đo một luồng gặp nhiễu); bảng chỉ dùng trung vị 7 nước.

**điểm đều trong hộp bao**

| Luồng | **Tri-State** | Juhász | Juhász tối ưu | GEOS | Slab | Tri ÷ Juhász | Tri ÷ Juhász tối ưu | Tri ÷ GEOS | Tri ÷ slab |
|---|---|---|---|---|---|---|---|---|---|
| 1 | **80.4 (×1.0)** | 15.7 (×1.0) | 24.2 (×1.0) | 3.7 (×1.0) | 9.0 (×1.0) | ×5.78 | ×3.13 | ×23.7 | ×10.50 |
| 2 | **159.8 (×2.0)** | 30.7 (×2.1) | 46.9 (×2.0) | 7.0 (×1.9) | 16.9 (×1.9) | ×5.35 | ×3.07 | ×26.7 | ×10.90 |
| 4 | **292.1 (×3.6)** | 57.9 (×3.9) | 85.6 (×3.5) | 11.5 (×3.0) | 25.4 (×3.0) | ×5.72 | ×3.09 | ×27.9 | ×12.62 |
| 6 | **385.5 (×4.0)** | 68.0 (×5.2) | 102.0 (×4.4) | 13.7 (×3.7) | 32.7 (×3.7) | ×4.51 | ×3.38 | ×30.5 | ×10.69 |
| 8 | **404.9 (×4.7)** | 74.1 (×5.7) | 121.7 (×5.0) | 13.8 (×4.1) | 37.0 (×4.3) | ×4.74 | ×2.94 | ×29.4 | ×10.89 |
| 12 | **433.5 (×5.4)** | 104.2 (×7.1) | 144.1 (×6.0) | 15.4 (×4.5) | 43.1 (×5.5) | ×4.23 | ×3.09 | ×28.2 | ×11.18 |

**điểm sát biên (lệch 1e-3…1e-9°)**

| Luồng | **Tri-State** | Juhász | Juhász tối ưu | GEOS | Slab | Tri ÷ Juhász | Tri ÷ Juhász tối ưu | Tri ÷ GEOS | Tri ÷ slab |
|---|---|---|---|---|---|---|---|---|---|
| 1 | **14.4 (×1.0)** | 14.4 (×1.0) | 27.2 (×1.0) | 1.6 (×1.0) | 3.4 (×1.0) | ×1.02 | ×0.63 | ×8.0 | ×4.23 |
| 2 | **28.3 (×1.9)** | 28.5 (×2.0) | 52.6 (×1.9) | 3.1 (×1.9) | 6.6 (×1.9) | ×1.01 | ×0.63 | ×8.0 | ×4.27 |
| 4 | **50.5 (×3.4)** | 52.6 (×3.6) | 92.5 (×3.4) | 5.1 (×3.2) | 11.0 (×3.0) | ×0.98 | ×0.63 | ×8.7 | ×4.41 |
| 6 | **63.9 (×4.2)** | 70.9 (×4.8) | 106.1 (×4.0) | 6.2 (×3.8) | 13.3 (×3.9) | ×0.91 | ×0.62 | ×8.3 | ×4.41 |
| 8 | **58.3 (×4.3)** | 78.7 (×5.4) | 122.5 (×4.6) | 6.8 (×4.6) | 14.6 (×4.7) | ×0.90 | ×0.63 | ×8.3 | ×3.67 |
| 12 | **68.5 (×4.7)** | 98.8 (×6.1) | 135.0 (×4.8) | 6.8 (×4.3) | 16.6 (×5.2) | ×0.77 | ×0.55 | ×8.5 | ×3.90 |

## Bảng 4 — Theo thước đo của Juhász (Fig. 3–5 của bài demo)

Bài demo của Juhász (SIGSPATIAL '26) đo pipeline DGGS bằng các chỉ số **total latency, encode rate, vector matched, DGGS matched (missed / extra), join speedup** và ba kịch bản: **on-the-fly** (mã hóa điểm + phủ ô đa giác + join), **pre-indexed Level 1** (điểm đã mã hóa sẵn) và **Level 2** (điểm lẫn phần phủ đã có sẵn, chỉ còn join). Phần này đo đúng các chỉ số đó cho ba phương pháp, trên dữ liệu gần với bài nhất có trong Natural Earth:
- **urban** (như Fig. 3–4): vùng đô thị London (`ne_10m_urban_areas`) và điểm hỗn hợp Gaussian 5 cụm, H3 res 9 và 10;
- **global** (như Fig. 5): Brazil và Nam Phi với lưới Fibonacci toàn cầu 100k / 1M / 5M điểm, res thô và mịn (≈30K và ≈220K ô phủ).

Mỗi pha đo riêng (lượt nhanh nhất của nhiều lượt xoay vòng). Phủ ô của Juhász là `polygonToCells` của libh3, đúng hàm mà phía H3 trong dashboard của bài gọi, cộng bước dựng bảng băm. Tập ô này **trùng tuyệt đối** với tập «tâm ô trong đa giác» của Tri-State (lệch 0 ô ở mọi cấu hình). «Juhász · encoder libh3» là cùng phương pháp nhưng mã hóa điểm bằng `latLngToCell` của libh3 như bài; «Juhász» dùng encoder vector của dự án, giống Tri-State; «Juhász · bảng tối ưu» (§22) dùng cùng phủ và cùng encoder nhưng bảng của bước join chỉ lưu khóa và tra theo lô có prefetch (cùng kết quả). Phía vector là GEOS PreparedGeometry gọi thẳng từ C++, không phải DuckDB `ST_Intersects`. Bảng ở 1 luồng. 1/14 cấu hình có canary đầu và cuối phép đo lệch > 15% (Nam Phi · res 7 · 1M điểm Fibonacci toàn cầu): giữa hai lần đo canary có phần 12 luồng làm laptop hạ xung, như ở Bảng 3; các phương pháp vẫn đo xoay vòng trong cùng điều kiện nên tỉ số giữa chúng vẫn dùng được.

**Bảng 4a — Các chỉ số trên bảng telemetry của bài** (Fig. 3 và 5)

| Kịch bản | Phương pháp | Total latency (on-the-fly, tách pha) | On-the-fly một lệnh | Encode rate | Vector matched | DGGS matched | Missed / Extra | Join speedup (cách bài) | So với GEOS, đầu–cuối (tách pha / một lệnh) |
|---|---|---|---|---|---|---|---|---|---|
| London (vùng đô thị) · res 9 · 1M điểm cụm đô thị | **Tri-State** | 62 ms | 48 ms | 47.9M ops/s | 404,845 | 404,845 | 0 / 0 | ×10.7 | ×2.63 / ×3.42 |
| London (vùng đô thị) · res 9 · 1M điểm cụm đô thị | Juhász | 254 ms | 255 ms | 47.9M ops/s | 404,845 | 404,576 | 3,634 / 3,365 | ×10.9 | ×0.65 / ×0.65 |
| London (vùng đô thị) · res 9 · 1M điểm cụm đô thị | Juhász · bảng tối ưu | 250 ms | 250 ms | 47.9M ops/s | 404,845 | 404,576 | 3,634 / 3,365 | ×15.1 | ×0.66 / ×0.66 |
| London (vùng đô thị) · res 9 · 1M điểm cụm đô thị | Juhász · encoder libh3 | 1.01 s | — | 1.3M ops/s | 404,845 | 404,576 | 3,634 / 3,365 | ×10.9 | ×0.16 |
| London (vùng đô thị) · res 9 · 1M điểm cụm đô thị | GEOS (vector) | 164 ms | 164 ms | — | 404,845 | 404,845 (exact) | 0 / 0 | mốc | mốc |
| London (vùng đô thị) · res 10 · 1M điểm cụm đô thị | **Tri-State** | 105 ms | 84 ms | 47.2M ops/s | 404,845 | 404,845 | 0 / 0 | ×11.3 | ×1.48 / ×1.85 |
| London (vùng đô thị) · res 10 · 1M điểm cụm đô thị | Juhász | 1.28 s | 1.28 s | 47.2M ops/s | 404,845 | 404,818 | 1,347 / 1,320 | ×9.95 | ×0.12 / ×0.12 |
| London (vùng đô thị) · res 10 · 1M điểm cụm đô thị | Juhász · bảng tối ưu | 1.27 s | 1.27 s | 47.2M ops/s | 404,845 | 404,818 | 1,347 / 1,320 | ×14.4 | ×0.12 / ×0.12 |
| London (vùng đô thị) · res 10 · 1M điểm cụm đô thị | Juhász · encoder libh3 | 2.05 s | — | 1.3M ops/s | 404,845 | 404,818 | 1,347 / 1,320 | ×9.95 | ×0.08 |
| London (vùng đô thị) · res 10 · 1M điểm cụm đô thị | GEOS (vector) | 156 ms | 156 ms | — | 404,845 | 404,845 (exact) | 0 / 0 | mốc | mốc |
| Brazil · res 5 · 5M điểm Fibonacci toàn cầu | **Tri-State** | 170 ms | 89 ms | 46.9M ops/s | 83,354 | 83,354 | 0 / 0 | ×2.97 | ×0.64 / ×1.22 |
| Brazil · res 5 · 5M điểm Fibonacci toàn cầu | Juhász | 1.19 s | 1.20 s | 46.9M ops/s | 83,354 | 83,342 | 486 / 474 | ×1.75 | ×0.09 / ×0.09 |
| Brazil · res 5 · 5M điểm Fibonacci toàn cầu | Juhász · bảng tối ưu | 1.18 s | 1.18 s | 46.9M ops/s | 83,354 | 83,342 | 486 / 474 | ×2.14 | ×0.09 / ×0.09 |
| Brazil · res 5 · 5M điểm Fibonacci toàn cầu | Juhász · encoder libh3 | 3.74 s | — | 1.9M ops/s | 83,354 | 83,342 | 486 / 474 | ×1.75 | ×0.03 |
| Brazil · res 5 · 5M điểm Fibonacci toàn cầu | GEOS (vector) | 109 ms | 109 ms | — | 83,354 | 83,354 (exact) | 0 / 0 | mốc | mốc |
| Brazil · res 6 · 5M điểm Fibonacci toàn cầu | **Tri-State** | 203 ms | 106 ms | 46.3M ops/s | 83,354 | 83,354 | 0 / 0 | ×3.22 | ×0.61 / ×1.16 |
| Brazil · res 6 · 5M điểm Fibonacci toàn cầu | Juhász | 6.27 s | 6.28 s | 46.3M ops/s | 83,354 | 83,344 | 220 / 210 | ×2.00 | ×0.02 / ×0.02 |
| Brazil · res 6 · 5M điểm Fibonacci toàn cầu | Juhász · bảng tối ưu | 6.26 s | 6.26 s | 46.3M ops/s | 83,354 | 83,344 | 220 / 210 | ×2.53 | ×0.02 / ×0.02 |
| Brazil · res 6 · 5M điểm Fibonacci toàn cầu | Juhász · encoder libh3 | 9.19 s | — | 1.7M ops/s | 83,354 | 83,344 | 220 / 210 | ×2.00 | ×0.01 |
| Brazil · res 6 · 5M điểm Fibonacci toàn cầu | GEOS (vector) | 123 ms | 123 ms | — | 83,354 | 83,354 (exact) | 0 / 0 | mốc | mốc |
| Nam Phi · res 6 · 5M điểm Fibonacci toàn cầu | **Tri-State** | 159 ms | 63 ms | 45.1M ops/s | 11,979 | 11,979 | 0 / 0 | ×2.02 | ×0.45 / ×1.14 |
| Nam Phi · res 6 · 5M điểm Fibonacci toàn cầu | Juhász | 381 ms | 381 ms | 45.1M ops/s | 11,979 | 11,974 | 60 / 55 | ×1.09 | ×0.19 / ×0.19 |
| Nam Phi · res 6 · 5M điểm Fibonacci toàn cầu | Juhász · bảng tối ưu | 368 ms | 363 ms | 45.1M ops/s | 11,979 | 11,974 | 60 / 55 | ×1.36 | ×0.19 / ×0.20 |
| Nam Phi · res 6 · 5M điểm Fibonacci toàn cầu | Juhász · encoder libh3 | 3.28 s | — | 1.7M ops/s | 11,979 | 11,974 | 60 / 55 | ×1.09 | ×0.02 |
| Nam Phi · res 6 · 5M điểm Fibonacci toàn cầu | GEOS (vector) | 71 ms | 71 ms | — | 11,979 | 11,979 (exact) | 0 / 0 | mốc | mốc |
| Nam Phi · res 7 · 5M điểm Fibonacci toàn cầu | **Tri-State** | 188 ms | 78 ms | 44.3M ops/s | 11,979 | 11,979 | 0 / 0 | ×1.82 | ×0.37 / ×0.90 |
| Nam Phi · res 7 · 5M điểm Fibonacci toàn cầu | Juhász | 1.50 s | 1.50 s | 44.3M ops/s | 11,979 | 11,975 | 17 / 13 | ×1.17 | ×0.05 / ×0.05 |
| Nam Phi · res 7 · 5M điểm Fibonacci toàn cầu | Juhász · bảng tối ưu | 1.49 s | 1.49 s | 44.3M ops/s | 11,979 | 11,975 | 17 / 13 | ×1.49 | ×0.05 / ×0.05 |
| Nam Phi · res 7 · 5M điểm Fibonacci toàn cầu | Juhász · encoder libh3 | 4.74 s | — | 1.5M ops/s | 11,979 | 11,975 | 17 / 13 | ×1.17 | ×0.01 |
| Nam Phi · res 7 · 5M điểm Fibonacci toàn cầu | GEOS (vector) | 70 ms | 70 ms | — | 11,979 | 11,979 (exact) | 0 / 0 | mốc | mốc |

«Join speedup (cách bài)» = thời gian cả truy vấn vector (GEOS: prepare + join) ÷ chỉ pha join của phương pháp DGGS — đúng cách bài tính 566× (8.7 s ÷ 0.015 s), tức **không** tính mã hóa điểm và phủ ô. Có hai cách tính on-the-fly, cả hai đều không có gì dựng sẵn: **tách pha** = mã hóa mọi điểm + phủ ô + join, như pipeline của bài; **một lệnh** = phủ ô / dựng + một lệnh `contains_batch` nhận lon/lat thô — cách người dùng gọi engine. Với Tri-State, lệnh này dùng lưới thô (§17) loại điểm ở xa đa giác trước khi mã hóa ở res mịn, nên rẻ hơn hẳn khi phần lớn điểm nằm ngoài (kịch bản toàn cầu); với Juhász nó chỉ gộp mã hóa và tra băm (≈ tách pha). GEOS: prepare + join ở cả hai cách. «So với GEOS» = thời gian GEOS ÷ thời gian phương pháp; nhỏ hơn 1 nghĩa là chậm hơn GEOS.

**Bảng 4b — Phân rã theo pha và ba kịch bản** (thanh pipeline breakdown của Fig. 3; Level 2 là Fig. 5)

| Kịch bản | Phương pháp | Mã hóa điểm | Phủ ô / dựng | Join | On-the-fly | On-the-fly một lệnh | Level 1 | Level 2 | On-the-fly một lệnh, 12 luồng | Level 2, 12 luồng |
|---|---|---|---|---|---|---|---|---|---|---|
| London (vùng đô thị) · res 9 · 1M điểm cụm đô thị | **Tri-State** | 21 ms | 26 ms (7.17 ms với 12 luồng) | 15 ms | 62 ms | 48 ms | 42 ms | 15 ms | 12 ms | 2.92 ms |
| London (vùng đô thị) · res 9 · 1M điểm cụm đô thị | Juhász | 21 ms | 218 ms (polygonToCells 218 ms) | 15 ms | 254 ms | 255 ms | 233 ms | 15 ms | 226 ms | 2.46 ms |
| London (vùng đô thị) · res 9 · 1M điểm cụm đô thị | Juhász · bảng tối ưu | 21 ms | 218 ms (polygonToCells 218 ms) | 11 ms | 250 ms | 250 ms | 229 ms | 11 ms | 225 ms | 2.48 ms |
| London (vùng đô thị) · res 9 · 1M điểm cụm đô thị | GEOS (vector) | — | 0.63 ms | 164 ms | 164 ms | 164 ms | 164 ms | 164 ms | 33 ms | 32 ms |
| London (vùng đô thị) · res 10 · 1M điểm cụm đô thị | **Tri-State** | 21 ms | 70 ms (18 ms với 12 luồng) | 14 ms | 105 ms | 84 ms | 84 ms | 14 ms | 22 ms | 2.76 ms |
| London (vùng đô thị) · res 10 · 1M điểm cụm đô thị | Juhász | 21 ms | 1.24 s (polygonToCells 1.24 s) | 16 ms | 1.28 s | 1.28 s | 1.26 s | 16 ms | 1.25 s | 2.69 ms |
| London (vùng đô thị) · res 10 · 1M điểm cụm đô thị | Juhász · bảng tối ưu | 21 ms | 1.24 s (polygonToCells 1.24 s) | 11 ms | 1.27 s | 1.27 s | 1.25 s | 11 ms | 1.25 s | 2.53 ms |
| London (vùng đô thị) · res 10 · 1M điểm cụm đô thị | GEOS (vector) | — | 0.62 ms | 155 ms | 156 ms | 156 ms | 156 ms | 155 ms | 33 ms | 32 ms |
| Brazil · res 5 · 5M điểm Fibonacci toàn cầu | **Tri-State** | 107 ms | 27 ms (8.09 ms với 12 luồng) | 37 ms | 170 ms | 89 ms | 64 ms | 37 ms | 20 ms | 7.52 ms |
| Brazil · res 5 · 5M điểm Fibonacci toàn cầu | Juhász | 107 ms | 1.03 s (polygonToCells 1.03 s) | 62 ms | 1.19 s | 1.20 s | 1.09 s | 62 ms | 1.05 s | 8.50 ms |
| Brazil · res 5 · 5M điểm Fibonacci toàn cầu | Juhász · bảng tối ưu | 107 ms | 1.03 s (polygonToCells 1.03 s) | 51 ms | 1.18 s | 1.18 s | 1.08 s | 51 ms | 1.05 s | 7.53 ms |
| Brazil · res 5 · 5M điểm Fibonacci toàn cầu | GEOS (vector) | — | 25 ms | 84 ms | 109 ms | 109 ms | 109 ms | 84 ms | 44 ms | 20 ms |
| Brazil · res 6 · 5M điểm Fibonacci toàn cầu | **Tri-State** | 108 ms | 57 ms (18 ms với 12 luồng) | 38 ms | 203 ms | 106 ms | 95 ms | 38 ms | 27 ms | 7.77 ms |
| Brazil · res 6 · 5M điểm Fibonacci toàn cầu | Juhász | 108 ms | 6.10 s (polygonToCells 6.10 s) | 62 ms | 6.27 s | 6.28 s | 6.16 s | 62 ms | 6.13 s | 9.33 ms |
| Brazil · res 6 · 5M điểm Fibonacci toàn cầu | Juhász · bảng tối ưu | 108 ms | 6.10 s (polygonToCells 6.10 s) | 49 ms | 6.26 s | 6.26 s | 6.15 s | 49 ms | 6.13 s | 7.82 ms |
| Brazil · res 6 · 5M điểm Fibonacci toàn cầu | GEOS (vector) | — | 25 ms | 98 ms | 123 ms | 123 ms | 123 ms | 98 ms | 45 ms | 20 ms |
| Nam Phi · res 6 · 5M điểm Fibonacci toàn cầu | **Tri-State** | 111 ms | 13 ms (4.78 ms với 12 luồng) | 35 ms | 159 ms | 63 ms | 49 ms | 35 ms | 15 ms | 7.00 ms |
| Nam Phi · res 6 · 5M điểm Fibonacci toàn cầu | Juhász | 111 ms | 205 ms (polygonToCells 204 ms) | 65 ms | 381 ms | 381 ms | 270 ms | 65 ms | 234 ms | 9.55 ms |
| Nam Phi · res 6 · 5M điểm Fibonacci toàn cầu | Juhász · bảng tối ưu | 111 ms | 205 ms (polygonToCells 204 ms) | 52 ms | 368 ms | 363 ms | 257 ms | 52 ms | 232 ms | 7.71 ms |
| Nam Phi · res 6 · 5M điểm Fibonacci toàn cầu | GEOS (vector) | — | 2.08 ms | 69 ms | 71 ms | 71 ms | 71 ms | 69 ms | 19 ms | 17 ms |
| Nam Phi · res 7 · 5M điểm Fibonacci toàn cầu | **Tri-State** | 113 ms | 37 ms (12 ms với 12 luồng) | 39 ms | 188 ms | 78 ms | 76 ms | 39 ms | 21 ms | 7.33 ms |
| Nam Phi · res 7 · 5M điểm Fibonacci toàn cầu | Juhász | 113 ms | 1.33 s (polygonToCells 1.33 s) | 60 ms | 1.50 s | 1.50 s | 1.39 s | 60 ms | 1.36 s | 9.24 ms |
| Nam Phi · res 7 · 5M điểm Fibonacci toàn cầu | Juhász · bảng tối ưu | 113 ms | 1.33 s (polygonToCells 1.33 s) | 47 ms | 1.49 s | 1.49 s | 1.38 s | 47 ms | 1.36 s | 7.82 ms |
| Nam Phi · res 7 · 5M điểm Fibonacci toàn cầu | GEOS (vector) | — | 2.12 ms | 68 ms | 70 ms | 70 ms | 70 ms | 68 ms | 18 ms | 16 ms |

GEOS không có pha mã hóa; ở Level 2 hình học của GEOS cũng coi như đã prepare sẵn (chỉ còn join), cho công bằng với phần phủ ô đã dựng sẵn của hai phương pháp DGGS. Cột 12 luồng: mã hóa / join chạy song song ở mọi phương pháp; phủ ô của Tri-State dùng bộ dựng song song (§18), còn `polygonToCells` của libh3 và prepare của GEOS không có bản song song nên giữ thời gian một luồng. Từ §19 bộ dựng Tri-State dùng hộp cung chính xác của từng ô thay cho δ(res) ước lượng bằng lấy mẫu, nên không còn chi phí δ (lượt §15–§18 trong history.zip có thêm số «ước lượng cũ» = thời gian chạy riêng `estimate_delta_deg(res)`, không nằm trong cột phủ ô / dựng).

**Đọc Bảng 4:**

1. **Matched / missed / extra (Fig. 4).** London res 9: Juhász báo 404,576 điểm trong so với 404,845 điểm thật (lệch -269), nhưng tập điểm sai khác 3,634 missed + 3,365 extra. Hai lỗi bù trừ nên con số tổng gần khớp, đúng như bài nhận xét ở Fig. 4. Tri-State: missed = extra = 0 ở mọi cấu hình (kiểm exact trong ô biên).
2. **Encode rate.** `latLngToCell` của libh3 đạt 1.3–1.9M ops/s một luồng (bài báo 1.1M ops/s cho H3); encoder vector của dự án 41–48M ops/s, nhanh hơn ×25–37.
3. **On-the-fly: phủ ô chi phối.** Phủ ô chiếm tới 99% total latency của Juhász (Brazil · res 6 · 1M điểm Fibonacci toàn cầu: polygonToCells 6.10 s). Bộ dựng Tri-State cho cùng đa giác mất 57 ms (hộp cung chính xác của từng ô, §19; không còn bước ước lượng δ). GEOS chỉ cần prepare 0.62 ms–25 ms, nên với một truy vấn đơn lẻ (on-the-fly, tách pha như bài) GEOS nhanh hơn Tri-State ở 12/14 cấu hình và nhanh hơn Juhász ở 14/14 cấu hình: ở kịch bản toàn cầu GEOS loại phần lớn điểm bằng hộp bao, còn pipeline tách pha bắt DGGS mã hóa mọi điểm ở res mịn. Tính theo đường một lệnh của Tri-State (dựng + `contains_batch`, lưới thô loại điểm ở xa trước khi mã hóa), GEOS nhanh hơn ở 8/14 cấu hình ở 1 luồng (BRA res 5 100k, BRA res 6 100k, BRA res 6 1M, ZAF res 6 100k, ZAF res 6 1M, ZAF res 7 100k, ZAF res 7 1M, ZAF res 7 5M); 5/14 cấu hình ở 12 luồng (ZAF res 6 100k, ZAF res 6 1M, ZAF res 7 100k, ZAF res 7 1M, ZAF res 7 5M). Chỗ còn thua là khi số điểm quá ít để bù chi phí dựng: dựng chỉ mục Tri-State (13 ms–70 ms một luồng) đắt hơn cả truy vấn GEOS, mà prepare của GEOS chỉ 0.62 ms–25 ms; bộ dựng song song (§18) thu hẹp nhưng không xóa được khoảng này. On-the-fly tách pha vẫn nhanh hơn GEOS ở: Tri-State — London (vùng đô thị) · res 9 · 1M điểm cụm đô thị, London (vùng đô thị) · res 10 · 1M điểm cụm đô thị. Khi phần phủ đã dựng sẵn (Level 2), DGGS nhanh hơn GEOS ở 14/14 cấu hình của Tri-State, 13/14 cấu hình của Juhász.
4. **Join speedup.** Tính như bài (truy vấn vector ÷ pha join): Tri-State ×1.82–×32.4, Juhász ×1.09–×20.8. So hai bên cùng đã dựng sẵn (Level 2, GEOS đã prepare): Tri-State ×1.65–×11.2, Juhász ×0.58–×10.9. Con số 566× của bài lớn chủ yếu vì phía vector của bài là DuckDB `ST_Intersects`: 8.7 s cho 1M điểm, tức ~0.11 triệu điểm/s, trong khi GEOS PreparedGeometry gọi trực tiếp ở đây đạt 6.3 triệu điểm/s trên kịch bản đô thị (khác máy và khác đa giác, nên chỉ để thấy cỡ chênh lệch).
5. **Level 2 (chỉ còn join):** thời gian join của Juhász như bài ÷ Tri-State = ×0.98–2.93 (trung vị ×1.66): join của Tri-State nhanh hơn. Join của Juhász như bài là tra bảng băm từng điểm (không prefetch); join của Tri-State đi qua pipeline lô có prefetch và còn kiểm exact các điểm rơi vào ô biên. Với bảng tối ưu (chỉ khóa, tra theo lô có prefetch), Juhász ÷ Tri-State = ×0.71–1.57 (trung vị ×1.28): join của Tri-State nhanh hơn. Tri-State đúng tuyệt đối, Juhász sai ở biên.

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
- Điều kiện đo: Xung nhịp lõi ước lượng (canary): hàng một luồng 3.98 GHz (3.48–4.09), hàng nhiều luồng 3.69 GHz (3.04–3.98); AMD Ryzen 5 PRO 7530U, WSL2, AVX2.
