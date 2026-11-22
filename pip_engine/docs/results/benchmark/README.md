# Benchmark chuẩn: Tri-State so với Juhász, GEOS và slab

Một benchmark cố định (phiên bản 2) trên **7 quốc gia thật** (Natural Earth), chạy bằng một lệnh. Máy: AMD Ryzen 5 PRO 7530U, WSL2, AVX2. Thời điểm: 2026-11-22 15:29:48 UTC. Sinh tự động bởi `python/report_benchmark.py` từ `results.csv` trong thư mục này.

## Kết quả chính

1. **Độ chính xác.** Tri-State, GEOS và slab: **0 điểm sai** trên 149,000,000 điểm khác nhau (ground truth chính xác, predicate orient2d; Tri-State được đánh giá 617,000,000 lần vì phần đa luồng và phần theo res đo lại cùng các điểm). 0 điểm khác GEOS trên 241 hàng có kiểm chéo với GEOS (mọi hàng của Tri-State, slab và Tri-State phẳng). Juhász sai 0.008–0.195% (điểm đều trong hộp bao), 0.120–0.573% (điểm đều trong đa giác), 46–50% (điểm sát biên (lệch 1e-3…1e-9°)).
2. **So với các phương pháp exact cùng loại:** Tri-State nhanh hơn GEOS **×5.2–41.3** và slab **×2.67–23.15** (trung vị ×17.3 và ×9.66, gộp mọi khối lượng).
3. **So với Juhász như bài** (bảng băm tra từng điểm): Tri-State ×5.68 (×3.12–13.83) trên điểm đều trong hộp bao; ×2.56 (×1.81–5.30) trên điểm đều trong đa giác; ×1.11 (×0.53–1.54) trên điểm sát biên (lệch 1e-3…1e-9°). Trên điểm sát biên Tri-State nhanh hơn ở VNM, NOR, IDN, CHL, chậm hơn ở các nước còn lại; Juhász sai 46–50% số điểm đó.
4. **Kiểm tra công bằng (Bảng 1b).** (a) *Lưới thô:* Tri-State ÷ chính nó khi tắt lưới thô = ×3.35 (×2.42–4.89) (đều · hộp bao); ×2.04 (×1.62–3.67) (đều · trong đa giác); ×0.98 (×0.94–1.00) (sát biên). Phần lớn lợi thế trên điểm đều đến từ lưới thô, vì nó trả lời điểm ở xa biên mà không cần mã hóa H3; Juhász, GEOS và slab không có thứ bậc ô tương đương. (b) *Bảng băm của Juhász:* cùng tập ô và cùng encoder, nhưng bảng chỉ lưu khóa và tra theo lô có prefetch, nhanh hơn bảng như bài ×1.56 (×1.14–2.46) (đều · hộp bao); ×1.30 (×1.09–1.42) (đều · trong đa giác); ×1.95 (×1.30–2.16) (sát biên) và nhỏ hơn ×1.50. (c) *So với Juhász tối ưu:* Tri-State ×3.21 (×2.20–5.71) (đều · hộp bao); ×1.80 (×1.50–3.87) (đều · trong đa giác); ×0.64 (×0.40–0.77) (sát biên); trên điểm sát biên Tri-State chậm hơn ở mọi nước. Tri-State phẳng ÷ Juhász tối ưu = ×1.13 (×0.62–1.34) (đều · hộp bao); ×0.89 (×0.49–1.09) (đều · trong đa giác): bỏ lưới thô đi thì Tri-State ngang Juhász tối ưu trên điểm không sát biên, và vẫn đúng tuyệt đối.
5. **Cân bằng thời gian · độ chính xác (VNM, Bảng 2):** Juhász giảm độ sai trên điểm đều từ 0.40% (res 7) xuống 0.023% (res 10) bằng cách tăng bộ nhớ 1.57 MB → 403 MB (bảng tối ưu 1.05 MB → 268 MB) và tụt thông lượng 26.3 → 7.2 Mpts/s (bảng tối ưu 31.5 → 20.3); trên điểm sát biên vẫn sai 43–50% ở mọi res. Tri-State ở res 7 đã đúng tuyệt đối với 582 KB và 63.4 Mpts/s.
6. **Bộ nhớ:** Juhász 6.29 MB–403 MB (bảng tối ưu 4.19 MB–268 MB), Tri-State 3.04 MB–26.47 MB; GEOS 300 KB–3.42 MB và slab 148 KB–2.38 MB nhỏ nhất (chỉ lưu cạnh) nhưng chậm hơn nhiều (hình 4).
7. **Đa luồng (Bảng 3, Hình 5):** với 12 luồng, Tri-State đạt **445 Mpts/s** trên điểm đều (×5.2 so với một luồng) và 59 Mpts/s trên điểm sát biên (×4.6). Ở cùng số luồng, Tri-State ÷ Juhász như bài / Juhász tối ưu / GEOS / slab = ×4.43 / ×3.04 / ×31.5 / ×10.73 trên điểm đều và ×0.81 / ×0.56 / ×8.8 / ×3.79 trên điểm sát biên (trung vị 7 nước).
8. **Theo thước đo của Juhász (Bảng 4, Hình 6–8):** ở kịch bản đô thị London res 9, Juhász báo 404,576 điểm so với 404,845 điểm thật nhưng sai 3,634 missed + 3,365 extra; Tri-State 0 / 0 ở mọi cấu hình. Join speedup tính như bài: Tri-State ×6.36–×105, Juhász ×1.10–×21.3; nhưng tính cả mã hóa và phủ ô (on-the-fly, tách pha như bài) thì GEOS nhanh hơn ở 12/14 cấu hình của Tri-State, vì phủ ô / dựng chỉ mục là pha đắt nhất; theo đường một lệnh của Tri-State (dựng + `contains_batch`) còn 5/14.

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
| VNM (4,141 đỉnh) | 9 | đều · hộp bao | 25.7% | **114.6** | 8.3 | 0.059% | 5.50 | 10.2 | ×13.83 | ×20.8 | ×11.25 |
| VNM (4,141 đỉnh) | 9 | đều · trong đa giác | 100.0% | **97.3** | 18.4 | 0.12% | 5.61 | 10.1 | ×5.30 | ×17.3 | ×9.66 |
| VNM (4,141 đỉnh) | 9 | sát biên | 55.2% | **20.0** | 13.3 | 45.9% | 3.81 | 7.5 | ×1.50 | ×5.2 | ×2.67 |
| NOR (15,697 đỉnh) | 9 | đều · hộp bao | 1.5% | **104.9** | 8.8 | 0.008% | 10.02 | 6.3 | ×11.94 | ×10.5 | ×16.70 |
| NOR (15,697 đỉnh) | 9 | đều · trong đa giác | 100.0% | **39.7** | 14.0 | 0.29% | 2.90 | 3.8 | ×2.83 | ×13.7 | ×10.47 |
| NOR (15,697 đỉnh) | 9 | sát biên | 55.1% | **12.4** | 8.0 | 46.5% | 2.08 | 3.4 | ×1.54 | ×5.9 | ×3.65 |
| IDN (19,301 đỉnh) | 8 | đều · hộp bao | 19.8% | **71.3** | 10.2 | 0.12% | 1.73 | 7.5 | ×6.98 | ×41.3 | ×9.51 |
| IDN (19,301 đỉnh) | 8 | đều · trong đa giác | 100.0% | **52.8** | 18.9 | 0.31% | 1.38 | 7.9 | ×2.79 | ×38.2 | ×6.69 |
| IDN (19,301 đỉnh) | 8 | sát biên | 55.1% | **17.4** | 12.2 | 48.3% | 1.27 | 5.7 | ×1.42 | ×13.6 | ×3.04 |
| CHL (17,034 đỉnh) | 8 | đều · hộp bao | 4.6% | **94.8** | 16.7 | 0.053% | 3.93 | 9.0 | ×5.68 | ×24.1 | ×10.52 |
| CHL (17,034 đỉnh) | 8 | đều · trong đa giác | 100.0% | **43.7** | 22.3 | 0.57% | 4.04 | 1.9 | ×1.96 | ×10.8 | ×23.15 |
| CHL (17,034 đỉnh) | 8 | sát biên | 55.1% | **16.7** | 15.1 | 48.6% | 2.12 | 1.4 | ×1.11 | ×7.9 | ×11.64 |
| USA (35,637 đỉnh) | 6 | đều · hộp bao | 5.9% | **80.3** | 24.1 | 0.068% | 3.62 | 10.7 | ×3.32 | ×22.2 | ×7.48 |
| USA (35,637 đỉnh) | 6 | đều · trong đa giác | 100.0% | **52.5** | 29.0 | 0.55% | 2.92 | 4.2 | ×1.81 | ×18.0 | ×12.44 |
| USA (35,637 đỉnh) | 6 | sát biên | 55.1% | **11.9** | 22.5 | 49.9% | 1.62 | 2.2 | ×0.53 | ×7.3 | ×5.32 |
| RUS (36,542 đỉnh) | 6 | đều · hộp bao | 20.0% | **63.9** | 20.5 | 0.20% | 1.99 | 8.5 | ×3.12 | ×32.2 | ×7.56 |
| RUS (36,542 đỉnh) | 6 | đều · trong đa giác | 100.0% | **54.2** | 26.4 | 0.50% | 2.09 | 3.9 | ×2.05 | ×25.9 | ×13.72 |
| RUS (36,542 đỉnh) | 6 | sát biên | 55.1% | **12.0** | 20.4 | 49.8% | 1.51 | 3.2 | ×0.59 | ×7.9 | ×3.75 |
| CAN (67,781 đỉnh) | 8 | đều · hộp bao | 46.2% | **50.7** | 14.7 | 0.18% | 1.45 | 2.8 | ×3.44 | ×35.1 | ×18.21 |
| CAN (67,781 đỉnh) | 8 | đều · trong đa giác | 100.0% | **52.4** | 20.4 | 0.20% | 1.33 | 2.7 | ×2.56 | ×39.5 | ×19.54 |
| CAN (67,781 đỉnh) | 8 | sát biên | 55.1% | **10.0** | 12.9 | 48.8% | 1.09 | 2.2 | ×0.77 | ×9.2 | ×4.49 |
| **trung vị** | | đều · hộp bao | 19.8% | **80.3** | 14.7 | 0.068% | 3.62 | 8.5 | ×5.68 | ×24.1 | ×10.52 |
| **trung vị** | | đều · trong đa giác | 100.0% | **52.5** | 20.4 | 0.31% | 2.90 | 3.9 | ×2.56 | ×18.0 | ×12.44 |
| **trung vị** | | sát biên | 55.1% | **12.4** | 13.3 | 48.6% | 1.62 | 3.2 | ×1.11 | ×7.9 | ×3.75 |

Slab chậm bất thường ở CHL đều · trong đa giác (1.9 Mpts/s, Tri ÷ slab ×23.15). Phân dải theo x kém khi đa giác hẹp theo kinh độ nhưng dài theo vĩ độ (Chile dài khoảng 38° vĩ độ): mỗi dải chứa rất nhiều cạnh. Con số này lặp lại ở các phiên đo trước (E7 của Pha 5 và §12.5).

## Bảng 1b — Kiểm tra công bằng: lưới thô và bảng băm của Juhász (Mpts/s, một luồng)

Cùng lượt đo và cùng vòng xoay với Bảng 1. **Tri-State phẳng** = cùng chỉ mục nhưng tắt lưới thô (§17), tức Tri-State không có thứ bậc ô. **Juhász tối ưu** = cùng tập ô, cùng encoder, bảng chỉ lưu khóa tra theo lô có prefetch (cùng kết quả, cùng độ sai với Juhász như bài).

| Quốc gia | Khối lượng | **Tri-State** | Tri-State phẳng | Juhász như bài | Juhász tối ưu | Tri ÷ phẳng | Juhász tối ưu ÷ như bài | **Tri ÷ Juhász tối ưu** | Tri phẳng ÷ Juhász tối ưu |
|---|---|---|---|---|---|---|---|---|---|
| VNM · res 9 | đều · hộp bao | **114.6** | 23.4 | 8.3 | 20.4 | ×4.89 | ×2.46 | **×5.62** | ×1.15 |
| VNM · res 9 | đều · trong đa giác | **97.3** | 27.4 | 18.4 | 25.1 | ×3.55 | ×1.37 | **×3.87** | ×1.09 |
| VNM · res 9 | sát biên | **20.0** | 20.3 | 13.3 | 26.1 | ×0.98 | ×1.97 | **×0.77** | ×0.78 |
| NOR · res 9 | đều · hộp bao | **104.9** | 24.6 | 8.8 | 18.4 | ×4.26 | ×2.09 | **×5.71** | ×1.34 |
| NOR · res 9 | đều · trong đa giác | **39.7** | 15.0 | 14.0 | 17.6 | ×2.65 | ×1.25 | **×2.26** | ×0.85 |
| NOR · res 9 | sát biên | **12.4** | 12.3 | 8.0 | 17.3 | ×1.00 | ×2.15 | **×0.72** | ×0.71 |
| IDN · res 8 | đều · hộp bao | **71.3** | 25.3 | 10.2 | 22.2 | ×2.82 | ×2.18 | **×3.21** | ×1.14 |
| IDN · res 8 | đều · trong đa giác | **52.8** | 25.9 | 18.9 | 25.6 | ×2.04 | ×1.35 | **×2.06** | ×1.01 |
| IDN · res 8 | sát biên | **17.4** | 17.8 | 12.2 | 26.4 | ×0.98 | ×2.16 | **×0.66** | ×0.67 |
| CHL · res 8 | đều · hộp bao | **94.8** | 28.3 | 16.7 | 25.0 | ×3.35 | ×1.50 | **×3.79** | ×1.13 |
| CHL · res 8 | đều · trong đa giác | **43.7** | 27.1 | 22.3 | 29.0 | ×1.62 | ×1.30 | **×1.50** | ×0.93 |
| CHL · res 8 | sát biên | **16.7** | 17.2 | 15.1 | 26.2 | ×0.97 | ×1.74 | **×0.64** | ×0.65 |
| USA · res 6 | đều · hộp bao | **80.3** | 28.1 | 24.1 | 27.6 | ×2.86 | ×1.14 | **×2.90** | ×1.02 |
| USA · res 6 | đều · trong đa giác | **52.5** | 27.8 | 29.0 | 31.8 | ×1.89 | ×1.09 | **×1.65** | ×0.88 |
| USA · res 6 | sát biên | **11.9** | 12.2 | 22.5 | 29.2 | ×0.97 | ×1.30 | **×0.41** | ×0.42 |
| RUS · res 6 | đều · hộp bao | **63.9** | 26.4 | 20.5 | 26.7 | ×2.42 | ×1.30 | **×2.40** | ×0.99 |
| RUS · res 6 | đều · trong đa giác | **54.2** | 28.2 | 26.4 | 31.6 | ×1.92 | ×1.20 | **×1.72** | ×0.89 |
| RUS · res 6 | sát biên | **12.0** | 12.2 | 20.4 | 28.3 | ×0.98 | ×1.39 | **×0.42** | ×0.43 |
| CAN · res 8 | đều · hộp bao | **50.7** | 14.3 | 14.7 | 23.0 | ×3.53 | ×1.56 | **×2.20** | ×0.62 |
| CAN · res 8 | đều · trong đa giác | **52.4** | 14.3 | 20.4 | 29.0 | ×3.67 | ×1.42 | **×1.80** | ×0.49 |
| CAN · res 8 | sát biên | **10.0** | 10.6 | 12.9 | 25.1 | ×0.94 | ×1.95 | **×0.40** | ×0.42 |
| **trung vị** | đều · hộp bao | **80.3** | 25.3 | 14.7 | 23.0 | ×3.35 | ×1.56 | **×3.21** | ×1.13 |
| **trung vị** | đều · trong đa giác | **52.5** | 27.1 | 20.4 | 29.0 | ×2.04 | ×1.30 | **×1.80** | ×0.89 |
| **trung vị** | sát biên | **12.4** | 12.3 | 13.3 | 26.2 | ×0.98 | ×1.95 | **×0.64** | ×0.65 |

Bộ nhớ bảng của Juhász: như bài 6.29 MB–403 MB, tối ưu 4.19 MB–268 MB. Tri-State phẳng nhỏ hơn Tri-State một chút (không có lưới thô). Juhász tối ưu là bản hash-join tốt hơn mà dự án tự cài cho cùng phương pháp; chưa thử các cấu trúc khác (vd. bảng băm cuckoo, dò SIMD theo nhóm, mảng ô sắp xếp), nên đây là cận dưới của một Juhász tối ưu hoàn toàn, không phải cận trên.

## Bảng 2 — Đánh đổi thời gian · độ chính xác · bộ nhớ theo res (VNM)

GEOS và slab không phụ thuộc res (một dòng mỗi phương pháp). Sai = % điểm phân loại sai so với ground truth. Hàng Tri-State còn được kiểm chéo với đầu ra GEOS trên cùng điểm.

| Phương pháp | res | Bộ nhớ chỉ mục | Điểm đều: Mpts/s | Điểm đều: sai | Sát biên: Mpts/s | Sát biên: sai |
|---|---|---|---|---|---|---|
| **Tri-State** | 7 | 582 KB | 63.4 | 0% | 16.5 | 0% |
| **Tri-State** | 8 | 1.25 MB | 91.3 | 0% | 18.9 | 0% |
| **Tri-State** | 9 | 4.57 MB | 108.2 | 0% | 18.9 | 0% |
| **Tri-State** | 10 | 24.00 MB | 100.6 | 0% | 15.3 | 0% |
| Juhász | 7 | 1.57 MB | 26.3 | 0.40% | 26.1 | 49.7% |
| Juhász | 8 | 12.58 MB | 22.3 | 0.15% | 24.3 | 48.5% |
| Juhász | 9 | 50.33 MB | 7.7 | 0.061% | 10.3 | 45.7% |
| Juhász | 10 | 403 MB | 7.2 | 0.023% | 8.5 | 43.2% |
| Juhász tối ưu | 7 | 1.05 MB | 31.5 | 0.40% | 30.3 | 49.7% |
| Juhász tối ưu | 8 | 8.39 MB | 29.3 | 0.15% | 29.8 | 48.5% |
| Juhász tối ưu | 9 | 33.55 MB | 19.2 | 0.061% | 23.8 | 45.7% |
| Juhász tối ưu | 10 | 268 MB | 20.3 | 0.023% | 23.3 | 43.2% |
| GEOS | — | 208 KB | 5.7 | 0% | 3.8 | 0% |
| Slab | — | 148 KB | 10.5 | 0% | 7.4 | 0% |

## Bảng 3 — Đa luồng: thông lượng theo số luồng (Mpts/s, trung vị 7 nước)

Mỗi ô: thông lượng tổng (×so với một luồng của chính phương pháp đó). «Tri ÷» = Tri-State ÷ phương pháp đó ở CÙNG số luồng. Laptop hạ xung nhịp khi chạy toàn lõi; 60 phép đo nhiều luồng có xung nhịp đổi > 15% trong lúc đo (vẫn giữ: chúng phản ánh máy khi chạy hết lõi; các phương pháp chạy xen kẽ trong cùng phép đo nên tỉ số vẫn công bằng). Độ lặp lại trong lượt: cùng cấu hình một luồng đo hai lần (Bảng 1 và hàng 1 luồng ở đây, cách nhau vài phút) cho tỉ số trung vị ×0.99, khoảng ×0.76–1.08 trên 70 cặp. Vì vậy hệ số «×» của từng nước có thể lệch cỡ đó (kể cả vượt số luồng khi phép đo một luồng gặp nhiễu); bảng chỉ dùng trung vị 7 nước.

**điểm đều trong hộp bao**

| Luồng | **Tri-State** | Juhász | Juhász tối ưu | GEOS | Slab | Tri ÷ Juhász | Tri ÷ Juhász tối ưu | Tri ÷ GEOS | Tri ÷ slab |
|---|---|---|---|---|---|---|---|---|---|
| 1 | **80.5 (×1.0)** | 15.0 (×1.0) | 23.1 (×1.0) | 3.7 (×1.0) | 8.3 (×1.0) | ×5.96 | ×3.26 | ×24.0 | ×10.58 |
| 2 | **155.3 (×1.9)** | 29.5 (×2.1) | 43.4 (×2.0) | 6.8 (×1.9) | 15.2 (×1.8) | ×5.54 | ×3.14 | ×23.6 | ×11.00 |
| 4 | **292.2 (×3.3)** | 50.1 (×3.7) | 76.3 (×3.4) | 10.5 (×2.9) | 23.8 (×2.8) | ×5.89 | ×3.10 | ×30.1 | ×13.24 |
| 6 | **335.4 (×4.3)** | 70.4 (×5.0) | 98.8 (×4.3) | 12.6 (×3.6) | 28.0 (×3.7) | ×4.70 | ×3.28 | ×29.8 | ×11.00 |
| 8 | **344.8 (×4.9)** | 80.6 (×5.7) | 113.3 (×4.9) | 12.8 (×3.8) | 34.0 (×4.2) | ×4.31 | ×2.78 | ×26.9 | ×10.41 |
| 12 | **444.7 (×5.2)** | 91.1 (×7.0) | 127.8 (×5.8) | 14.1 (×4.1) | 36.2 (×4.9) | ×4.43 | ×3.04 | ×31.5 | ×10.73 |

**điểm sát biên (lệch 1e-3…1e-9°)**

| Luồng | **Tri-State** | Juhász | Juhász tối ưu | GEOS | Slab | Tri ÷ Juhász | Tri ÷ Juhász tối ưu | Tri ÷ GEOS | Tri ÷ slab |
|---|---|---|---|---|---|---|---|---|---|
| 1 | **12.1 (×1.0)** | 12.9 (×1.0) | 25.2 (×1.0) | 1.6 (×1.0) | 3.2 (×1.0) | ×1.15 | ×0.61 | ×7.9 | ×3.68 |
| 2 | **23.4 (×1.9)** | 28.3 (×2.0) | 50.0 (×2.0) | 3.0 (×1.9) | 5.9 (×1.9) | ×1.07 | ×0.63 | ×8.1 | ×3.97 |
| 4 | **39.2 (×3.2)** | 46.9 (×3.6) | 86.0 (×3.2) | 4.9 (×3.0) | 9.4 (×2.9) | ×0.97 | ×0.61 | ×8.3 | ×4.12 |
| 6 | **54.5 (×4.0)** | 64.6 (×4.7) | 103.1 (×4.0) | 6.0 (×3.8) | 11.5 (×3.8) | ×1.03 | ×0.58 | ×8.0 | ×4.25 |
| 8 | **55.3 (×4.5)** | 77.2 (×5.4) | 117.4 (×4.6) | 6.5 (×4.4) | 12.5 (×4.0) | ×0.84 | ×0.55 | ×8.5 | ×4.34 |
| 12 | **59.4 (×4.6)** | 81.0 (×6.0) | 124.4 (×4.9) | 6.8 (×4.5) | 13.7 (×4.8) | ×0.81 | ×0.56 | ×8.8 | ×3.79 |

## Bảng 4 — Theo thước đo của Juhász (Fig. 3–5 của bài demo)

Bài demo của Juhász (SIGSPATIAL '26) đo pipeline DGGS bằng các chỉ số **total latency, encode rate, vector matched, DGGS matched (missed / extra), join speedup** và ba kịch bản: **on-the-fly** (mã hóa điểm + phủ ô đa giác + join), **pre-indexed Level 1** (điểm đã mã hóa sẵn) và **Level 2** (điểm lẫn phần phủ đã có sẵn, chỉ còn join). Phần này đo đúng các chỉ số đó cho ba phương pháp, trên dữ liệu gần với bài nhất có trong Natural Earth:
- **urban** (như Fig. 3–4): vùng đô thị London (`ne_10m_urban_areas`) và điểm hỗn hợp Gaussian 5 cụm, H3 res 9 và 10;
- **global** (như Fig. 5): Brazil và Nam Phi với lưới Fibonacci toàn cầu 100k / 1M / 5M điểm, res thô và mịn (≈30K và ≈220K ô phủ).

Mỗi pha đo riêng (lượt nhanh nhất của nhiều lượt xoay vòng). Phủ ô của Juhász là `polygonToCells` của libh3, đúng hàm mà phía H3 trong dashboard của bài gọi, cộng bước dựng bảng băm. Tập ô này **trùng tuyệt đối** với tập «tâm ô trong đa giác» của Tri-State (lệch 0 ô ở mọi cấu hình). «Juhász · encoder libh3» là cùng phương pháp nhưng mã hóa điểm bằng `latLngToCell` của libh3 như bài; «Juhász» dùng encoder vector của dự án, giống Tri-State; «Juhász · bảng tối ưu» (§22) dùng cùng phủ và cùng encoder nhưng bảng của bước join chỉ lưu khóa và tra theo lô có prefetch (cùng kết quả). Phía vector là GEOS PreparedGeometry gọi thẳng từ C++, không phải DuckDB `ST_Intersects`. Bảng ở 1 luồng. 3/14 cấu hình có canary đầu và cuối phép đo lệch > 15% (Nam Phi · res 6 · 100k điểm Fibonacci toàn cầu, Nam Phi · res 6 · 5M điểm Fibonacci toàn cầu, Nam Phi · res 7 · 1M điểm Fibonacci toàn cầu): giữa hai lần đo canary có phần 12 luồng làm laptop hạ xung, như ở Bảng 3; các phương pháp vẫn đo xoay vòng trong cùng điều kiện nên tỉ số giữa chúng vẫn dùng được.

**Bảng 4a — Các chỉ số trên bảng telemetry của bài** (Fig. 3 và 5)

| Kịch bản | Phương pháp | Total latency (on-the-fly, tách pha) | On-the-fly một lệnh | Encode rate | Vector matched | DGGS matched | Missed / Extra | Join speedup (cách bài) | So với GEOS, đầu–cuối (tách pha / một lệnh) |
|---|---|---|---|---|---|---|---|---|---|
| London (vùng đô thị) · res 9 · 1M điểm cụm đô thị | **Tri-State** | 59 ms | 44 ms | 46.9M ops/s | 404,845 | 404,845 | 0 / 0 | ×10.2 | ×2.70 / ×3.59 |
| London (vùng đô thị) · res 9 · 1M điểm cụm đô thị | Juhász | 261 ms | 262 ms | 46.9M ops/s | 404,845 | 404,576 | 3,634 / 3,365 | ×10.9 | ×0.61 / ×0.61 |
| London (vùng đô thị) · res 9 · 1M điểm cụm đô thị | Juhász · bảng tối ưu | 258 ms | 257 ms | 46.9M ops/s | 404,845 | 404,576 | 3,634 / 3,365 | ×14.4 | ×0.62 / ×0.62 |
| London (vùng đô thị) · res 9 · 1M điểm cụm đô thị | Juhász · encoder libh3 | 992 ms | — | 1.3M ops/s | 404,845 | 404,576 | 3,634 / 3,365 | ×10.9 | ×0.16 |
| London (vùng đô thị) · res 9 · 1M điểm cụm đô thị | GEOS (vector) | 160 ms | 160 ms | — | 404,845 | 404,845 (exact) | 0 / 0 | mốc | mốc |
| London (vùng đô thị) · res 10 · 1M điểm cụm đô thị | **Tri-State** | 93 ms | 72 ms | 45.8M ops/s | 404,845 | 404,845 | 0 / 0 | ×11.0 | ×1.72 / ×2.23 |
| London (vùng đô thị) · res 10 · 1M điểm cụm đô thị | Juhász | 1.31 s | 1.31 s | 45.8M ops/s | 404,845 | 404,818 | 1,347 / 1,320 | ×9.97 | ×0.12 / ×0.12 |
| London (vùng đô thị) · res 10 · 1M điểm cụm đô thị | Juhász · bảng tối ưu | 1.30 s | 1.30 s | 45.8M ops/s | 404,845 | 404,818 | 1,347 / 1,320 | ×14.3 | ×0.12 / ×0.12 |
| London (vùng đô thị) · res 10 · 1M điểm cụm đô thị | Juhász · encoder libh3 | 2.10 s | — | 1.2M ops/s | 404,845 | 404,818 | 1,347 / 1,320 | ×9.97 | ×0.08 |
| London (vùng đô thị) · res 10 · 1M điểm cụm đô thị | GEOS (vector) | 160 ms | 160 ms | — | 404,845 | 404,845 (exact) | 0 / 0 | mốc | mốc |
| Brazil · res 5 · 5M điểm Fibonacci toàn cầu | **Tri-State** | 152 ms | 43 ms | 44.8M ops/s | 83,354 | 83,354 | 0 / 0 | ×8.17 | ×0.75 / ×2.63 |
| Brazil · res 5 · 5M điểm Fibonacci toàn cầu | Juhász | 1.24 s | 1.24 s | 44.8M ops/s | 83,354 | 83,342 | 486 / 474 | ×1.78 | ×0.09 / ×0.09 |
| Brazil · res 5 · 5M điểm Fibonacci toàn cầu | Juhász · bảng tối ưu | 1.23 s | 1.23 s | 44.8M ops/s | 83,354 | 83,342 | 486 / 474 | ×2.09 | ×0.09 / ×0.09 |
| Brazil · res 5 · 5M điểm Fibonacci toàn cầu | Juhász · encoder libh3 | 3.98 s | — | 1.8M ops/s | 83,354 | 83,342 | 486 / 474 | ×1.78 | ×0.03 |
| Brazil · res 5 · 5M điểm Fibonacci toàn cầu | GEOS (vector) | 114 ms | 114 ms | — | 83,354 | 83,354 (exact) | 0 / 0 | mốc | mốc |
| Brazil · res 6 · 5M điểm Fibonacci toàn cầu | **Tri-State** | 186 ms | 70 ms | 43.1M ops/s | 83,354 | 83,354 | 0 / 0 | ×7.95 | ×0.61 / ×1.61 |
| Brazil · res 6 · 5M điểm Fibonacci toàn cầu | Juhász | 6.57 s | 6.58 s | 43.1M ops/s | 83,354 | 83,344 | 220 / 210 | ×1.80 | ×0.02 / ×0.02 |
| Brazil · res 6 · 5M điểm Fibonacci toàn cầu | Juhász · bảng tối ưu | 6.56 s | 6.56 s | 43.1M ops/s | 83,354 | 83,344 | 220 / 210 | ×2.24 | ×0.02 / ×0.02 |
| Brazil · res 6 · 5M điểm Fibonacci toàn cầu | Juhász · encoder libh3 | 9.69 s | — | 1.5M ops/s | 83,354 | 83,344 | 220 / 210 | ×1.80 | ×0.01 |
| Brazil · res 6 · 5M điểm Fibonacci toàn cầu | GEOS (vector) | 113 ms | 113 ms | — | 83,354 | 83,354 (exact) | 0 / 0 | mốc | mốc |
| Nam Phi · res 6 · 5M điểm Fibonacci toàn cầu | **Tri-State** | 141 ms | 25 ms | 42.9M ops/s | 11,979 | 11,979 | 0 / 0 | ×6.50 | ×0.54 / ×3.06 |
| Nam Phi · res 6 · 5M điểm Fibonacci toàn cầu | Juhász | 400 ms | 404 ms | 42.9M ops/s | 11,979 | 11,974 | 60 / 55 | ×1.10 | ×0.19 / ×0.19 |
| Nam Phi · res 6 · 5M điểm Fibonacci toàn cầu | Juhász · bảng tối ưu | 386 ms | 386 ms | 42.9M ops/s | 11,979 | 11,974 | 60 / 55 | ×1.37 | ×0.20 / ×0.20 |
| Nam Phi · res 6 · 5M điểm Fibonacci toàn cầu | Juhász · encoder libh3 | 3.77 s | — | 1.4M ops/s | 11,979 | 11,974 | 60 / 55 | ×1.10 | ×0.02 |
| Nam Phi · res 6 · 5M điểm Fibonacci toàn cầu | GEOS (vector) | 76 ms | 76 ms | — | 11,979 | 11,979 (exact) | 0 / 0 | mốc | mốc |
| Nam Phi · res 7 · 5M điểm Fibonacci toàn cầu | **Tri-State** | 159 ms | 44 ms | 43.6M ops/s | 11,979 | 11,979 | 0 / 0 | ×6.36 | ×0.47 / ×1.69 |
| Nam Phi · res 7 · 5M điểm Fibonacci toàn cầu | Juhász | 1.57 s | 1.57 s | 43.6M ops/s | 11,979 | 11,975 | 17 / 13 | ×1.21 | ×0.05 / ×0.05 |
| Nam Phi · res 7 · 5M điểm Fibonacci toàn cầu | Juhász · bảng tối ưu | 1.55 s | 1.56 s | 43.6M ops/s | 11,979 | 11,975 | 17 / 13 | ×1.51 | ×0.05 / ×0.05 |
| Nam Phi · res 7 · 5M điểm Fibonacci toàn cầu | Juhász · encoder libh3 | 5.14 s | — | 1.4M ops/s | 11,979 | 11,975 | 17 / 13 | ×1.21 | ×0.01 |
| Nam Phi · res 7 · 5M điểm Fibonacci toàn cầu | GEOS (vector) | 75 ms | 75 ms | — | 11,979 | 11,979 (exact) | 0 / 0 | mốc | mốc |

«Join speedup (cách bài)» = thời gian cả truy vấn vector (GEOS: prepare + join) ÷ chỉ pha join của phương pháp DGGS — đúng cách bài tính 566× (8.7 s ÷ 0.015 s), tức **không** tính mã hóa điểm và phủ ô. Có hai cách tính on-the-fly, cả hai đều không có gì dựng sẵn: **tách pha** = mã hóa mọi điểm + phủ ô + join, như pipeline của bài; **một lệnh** = phủ ô / dựng + một lệnh `contains_batch` nhận lon/lat thô — cách người dùng gọi engine. Với Tri-State, lệnh này dùng lưới thô (§17) loại điểm ở xa đa giác trước khi mã hóa ở res mịn, nên rẻ hơn hẳn khi phần lớn điểm nằm ngoài (kịch bản toàn cầu); với Juhász nó chỉ gộp mã hóa và tra băm (≈ tách pha). GEOS: prepare + join ở cả hai cách. «So với GEOS» = thời gian GEOS ÷ thời gian phương pháp; nhỏ hơn 1 nghĩa là chậm hơn GEOS.

**Bảng 4b — Phân rã theo pha và ba kịch bản** (thanh pipeline breakdown của Fig. 3; Level 2 là Fig. 5)

| Kịch bản | Phương pháp | Mã hóa điểm | Phủ ô / dựng | Join | On-the-fly | On-the-fly một lệnh | Level 1 | Level 2 | On-the-fly một lệnh, 12 luồng | Level 2, 12 luồng |
|---|---|---|---|---|---|---|---|---|---|---|
| London (vùng đô thị) · res 9 · 1M điểm cụm đô thị | **Tri-State** | 21 ms | 22 ms (6.63 ms với 12 luồng) | 16 ms | 59 ms | 44 ms | 38 ms | 16 ms | 12 ms | 2.82 ms |
| London (vùng đô thị) · res 9 · 1M điểm cụm đô thị | Juhász | 21 ms | 225 ms (polygonToCells 225 ms) | 15 ms | 261 ms | 262 ms | 240 ms | 15 ms | 232 ms | 2.43 ms |
| London (vùng đô thị) · res 9 · 1M điểm cụm đô thị | Juhász · bảng tối ưu | 21 ms | 225 ms (polygonToCells 225 ms) | 11 ms | 258 ms | 257 ms | 236 ms | 11 ms | 232 ms | 2.17 ms |
| London (vùng đô thị) · res 9 · 1M điểm cụm đô thị | GEOS (vector) | — | 0.72 ms | 159 ms | 160 ms | 160 ms | 160 ms | 159 ms | 33 ms | 32 ms |
| London (vùng đô thị) · res 10 · 1M điểm cụm đô thị | **Tri-State** | 22 ms | 57 ms (18 ms với 12 luồng) | 15 ms | 93 ms | 72 ms | 71 ms | 15 ms | 22 ms | 3.43 ms |
| London (vùng đô thị) · res 10 · 1M điểm cụm đô thị | Juhász | 22 ms | 1.27 s (polygonToCells 1.27 s) | 16 ms | 1.31 s | 1.31 s | 1.29 s | 16 ms | 1.28 s | 3.30 ms |
| London (vùng đô thị) · res 10 · 1M điểm cụm đô thị | Juhász · bảng tối ưu | 22 ms | 1.27 s (polygonToCells 1.27 s) | 11 ms | 1.30 s | 1.30 s | 1.28 s | 11 ms | 1.28 s | 2.46 ms |
| London (vùng đô thị) · res 10 · 1M điểm cụm đô thị | GEOS (vector) | — | 0.71 ms | 159 ms | 160 ms | 160 ms | 160 ms | 159 ms | 38 ms | 38 ms |
| Brazil · res 5 · 5M điểm Fibonacci toàn cầu | **Tri-State** | 112 ms | 27 ms (8.37 ms với 12 luồng) | 14 ms | 152 ms | 43 ms | 41 ms | 14 ms | 13 ms | 4.76 ms |
| Brazil · res 5 · 5M điểm Fibonacci toàn cầu | Juhász | 112 ms | 1.06 s (polygonToCells 1.06 s) | 64 ms | 1.24 s | 1.24 s | 1.13 s | 64 ms | 1.09 s | 10 ms |
| Brazil · res 5 · 5M điểm Fibonacci toàn cầu | Juhász · bảng tối ưu | 112 ms | 1.06 s (polygonToCells 1.06 s) | 55 ms | 1.23 s | 1.23 s | 1.12 s | 55 ms | 1.09 s | 8.46 ms |
| Brazil · res 5 · 5M điểm Fibonacci toàn cầu | GEOS (vector) | — | 26 ms | 87 ms | 114 ms | 114 ms | 114 ms | 87 ms | 49 ms | 22 ms |
| Brazil · res 6 · 5M điểm Fibonacci toàn cầu | **Tri-State** | 116 ms | 55 ms (16 ms với 12 luồng) | 14 ms | 186 ms | 70 ms | 70 ms | 14 ms | 21 ms | 4.81 ms |
| Brazil · res 6 · 5M điểm Fibonacci toàn cầu | Juhász | 116 ms | 6.39 s (polygonToCells 6.39 s) | 63 ms | 6.57 s | 6.58 s | 6.45 s | 63 ms | 6.43 s | 10 ms |
| Brazil · res 6 · 5M điểm Fibonacci toàn cầu | Juhász · bảng tối ưu | 116 ms | 6.39 s (polygonToCells 6.39 s) | 51 ms | 6.56 s | 6.56 s | 6.44 s | 51 ms | 6.42 s | 9.00 ms |
| Brazil · res 6 · 5M điểm Fibonacci toàn cầu | GEOS (vector) | — | 26 ms | 87 ms | 113 ms | 113 ms | 113 ms | 87 ms | 48 ms | 22 ms |
| Nam Phi · res 6 · 5M điểm Fibonacci toàn cầu | **Tri-State** | 116 ms | 13 ms (4.69 ms với 12 luồng) | 12 ms | 141 ms | 25 ms | 24 ms | 12 ms | 9.16 ms | 4.62 ms |
| Nam Phi · res 6 · 5M điểm Fibonacci toàn cầu | Juhász | 116 ms | 215 ms (polygonToCells 214 ms) | 69 ms | 400 ms | 404 ms | 283 ms | 69 ms | 248 ms | 9.74 ms |
| Nam Phi · res 6 · 5M điểm Fibonacci toàn cầu | Juhász · bảng tối ưu | 116 ms | 214 ms (polygonToCells 214 ms) | 55 ms | 386 ms | 386 ms | 270 ms | 55 ms | 245 ms | 8.64 ms |
| Nam Phi · res 6 · 5M điểm Fibonacci toàn cầu | GEOS (vector) | — | 2.24 ms | 73 ms | 76 ms | 76 ms | 76 ms | 73 ms | 21 ms | 18 ms |
| Nam Phi · res 7 · 5M điểm Fibonacci toàn cầu | **Tri-State** | 115 ms | 33 ms (12 ms với 12 luồng) | 12 ms | 159 ms | 44 ms | 45 ms | 12 ms | 16 ms | 4.32 ms |
| Nam Phi · res 7 · 5M điểm Fibonacci toàn cầu | Juhász | 115 ms | 1.39 s (polygonToCells 1.38 s) | 62 ms | 1.57 s | 1.57 s | 1.45 s | 62 ms | 1.42 s | 11 ms |
| Nam Phi · res 7 · 5M điểm Fibonacci toàn cầu | Juhász · bảng tối ưu | 115 ms | 1.39 s (polygonToCells 1.38 s) | 50 ms | 1.55 s | 1.56 s | 1.44 s | 50 ms | 1.42 s | 8.46 ms |
| Nam Phi · res 7 · 5M điểm Fibonacci toàn cầu | GEOS (vector) | — | 2.20 ms | 73 ms | 75 ms | 75 ms | 75 ms | 73 ms | 20 ms | 18 ms |

GEOS không có pha mã hóa; ở Level 2 hình học của GEOS cũng coi như đã prepare sẵn (chỉ còn join), cho công bằng với phần phủ ô đã dựng sẵn của hai phương pháp DGGS. Cột 12 luồng: mã hóa / join chạy song song ở mọi phương pháp; phủ ô của Tri-State dùng bộ dựng song song (§18), còn `polygonToCells` của libh3 và prepare của GEOS không có bản song song nên giữ thời gian một luồng. Từ §19 bộ dựng Tri-State dùng hộp cung chính xác của từng ô thay cho δ(res) ước lượng bằng lấy mẫu, nên không còn chi phí δ (lượt §15–§18 trong history.zip có thêm số «ước lượng cũ» = thời gian chạy riêng `estimate_delta_deg(res)`, không nằm trong cột phủ ô / dựng).

**Đọc Bảng 4:**

1. **Matched / missed / extra (Fig. 4).** London res 9: Juhász báo 404,576 điểm trong so với 404,845 điểm thật (lệch -269), nhưng tập điểm sai khác 3,634 missed + 3,365 extra. Hai lỗi bù trừ nên con số tổng gần khớp, đúng như bài nhận xét ở Fig. 4. Tri-State: missed = extra = 0 ở mọi cấu hình (kiểm exact trong ô biên).
2. **Encode rate.** `latLngToCell` của libh3 đạt 1.2–1.8M ops/s một luồng (bài báo 1.1M ops/s cho H3); encoder vector của dự án 38–47M ops/s, nhanh hơn ×25–37.
3. **On-the-fly: phủ ô chi phối.** Phủ ô chiếm tới 99% total latency của Juhász (Brazil · res 6 · 1M điểm Fibonacci toàn cầu: polygonToCells 6.39 s). Bộ dựng Tri-State cho cùng đa giác mất 55 ms (hộp cung chính xác của từng ô, §19; không còn bước ước lượng δ). GEOS chỉ cần prepare 0.71 ms–26 ms, nên với một truy vấn đơn lẻ (on-the-fly, tách pha như bài) GEOS nhanh hơn Tri-State ở 12/14 cấu hình và nhanh hơn Juhász ở 14/14 cấu hình: ở kịch bản toàn cầu GEOS loại phần lớn điểm bằng hộp bao, còn pipeline tách pha bắt DGGS mã hóa mọi điểm ở res mịn. Tính theo đường một lệnh của Tri-State (dựng + `contains_batch`, lưới thô loại điểm ở xa trước khi mã hóa), GEOS nhanh hơn ở 5/14 cấu hình ở 1 luồng (BRA res 6 100k, BRA res 6 1M, ZAF res 6 100k, ZAF res 7 100k, ZAF res 7 1M); 3/14 cấu hình ở 12 luồng (ZAF res 6 100k, ZAF res 7 100k, ZAF res 7 1M). Chỗ còn thua là khi số điểm quá ít để bù chi phí dựng: dựng chỉ mục Tri-State (13 ms–57 ms một luồng) đắt hơn cả truy vấn GEOS, mà prepare của GEOS chỉ 0.71 ms–26 ms; bộ dựng song song (§18) thu hẹp nhưng không xóa được khoảng này. On-the-fly tách pha vẫn nhanh hơn GEOS ở: Tri-State — London (vùng đô thị) · res 9 · 1M điểm cụm đô thị, London (vùng đô thị) · res 10 · 1M điểm cụm đô thị. Khi phần phủ đã dựng sẵn (Level 2), DGGS nhanh hơn GEOS ở 14/14 cấu hình của Tri-State, 13/14 cấu hình của Juhász.
4. **Join speedup.** Tính như bài (truy vấn vector ÷ pha join): Tri-State ×6.36–×105, Juhász ×1.10–×21.3. So hai bên cùng đã dựng sẵn (Level 2, GEOS đã prepare): Tri-State ×5.67–×10.9, Juhász ×0.68–×10.8. Con số 566× của bài lớn chủ yếu vì phía vector của bài là DuckDB `ST_Intersects`: 8.7 s cho 1M điểm, tức ~0.11 triệu điểm/s, trong khi GEOS PreparedGeometry gọi trực tiếp ở đây đạt 6.3 triệu điểm/s trên kịch bản đô thị (khác máy và khác đa giác, nên chỉ để thấy cỡ chênh lệch).
5. **Level 2 (chỉ còn join):** thời gian join của Juhász như bài ÷ Tri-State = ×0.94–8.48 (trung vị ×4.86): join của Tri-State nhanh hơn. Join của Juhász như bài là tra bảng băm từng điểm (không prefetch); join của Tri-State đi qua pipeline lô có prefetch và còn kiểm exact các điểm rơi vào ô biên. Với bảng tối ưu (chỉ khóa, tra theo lô có prefetch), Juhász ÷ Tri-State = ×0.71–5.36 (trung vị ×4.06): join của Tri-State nhanh hơn. Tri-State đúng tuyệt đối, Juhász sai ở biên.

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
- Bảng 3, điểm sát biên: 1M điểm chỉ là 62 khúc, nên ở 12 luồng mỗi luồng nhận ~5.2 khúc (trần hiệu suất chia việc ~86%) và mỗi lượt đo của Tri-State / Juhász chỉ ~12–17 ms; số đo ở đây nhiễu hơn điểm đều (10M điểm), đọc xu hướng hơn là từng bậc.
- Bảng 4 không lặp lại được nguyên cấu hình của bài Juhász:
  - Phía vector của bài là DuckDB `ST_Intersects`; ở đây là GEOS PreparedGeometry gọi trực tiếp, nhanh hơn nhiều, nên join speedup không so thẳng với 566×.
  - Không có ranh giới hành chính London từ OSM: dùng vùng đô thị của Natural Earth.
  - Bài không công bố độ rộng cụm Gaussian và res «thô / mịn»: σ = 0.12 × đường chéo hộp bao và các res ở đây là lựa chọn của dự án.
  - Pipeline của bài chạy qua Python / DuckDB; ở đây mọi pha là C++.
- Bảng 4: pha mã hóa đo 1 luồng và 12 luồng xen kẽ trong cùng vòng xoay (pha join đo riêng từng số luồng), nên số mã hóa một luồng có thể thấp hơn một chút do máy vừa chạy hết lõi; pha phủ ô lấy lần nhanh nhất của tối đa 3 lần dựng (1 lần nếu một vòng > 20 s).
- Điều kiện đo: Xung nhịp lõi ước lượng (canary): hàng một luồng 3.91 GHz (3.64–3.99), hàng nhiều luồng 3.52 GHz (3.02–3.95); AMD Ryzen 5 PRO 7530U, WSL2, AVX2.
