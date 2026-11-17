# Tổng quan tài liệu, vòng 1 (2026-11-15)

Mục đích: xác định bài báo được tuyên bố gì là mới (điểm kiểm 2). Mức đọc của từng nguồn ghi rõ ở cột «Đã đọc»: **toàn văn** (tôi
đọc văn bản bài), **tóm lược toàn văn** (một công cụ đọc toàn văn và trả lời câu hỏi; chi tiết cần kiểm lại trước khi trích), **tóm tắt**
(chỉ abstract hoặc trang giới thiệu), **tài liệu chính thức** (trang hướng dẫn của thư viện). Tìm kiếm không thấy không có nghĩa là không tồn tại.

## 1. Các công trình gần nhất

| Công trình | Đã đọc | Ý chính liên quan | Khác gì với dự án |
|---|---|---|---|
| **ACT** — Kipf và cộng sự, *Adaptive Main-Memory Indexing for High-Performance Point-Polygon Joins*, EDBT 2020, tr. 347–358, doi 10.5441/002/edbt.2020.31 | Toàn văn | Phủ đa giác bằng ô S2 nhiều cấp, «true hit filtering» (điểm ở ô trong được nhận ngay), lưu mã ô trong radix tree. Hai bản: xấp xỉ có cận khoảng cách (< 4 m, > 50 M điểm/s mỗi lõi) và chính xác (kiểm PIP cho ô biên; chậm hơn bản xấp xỉ 75.3% trên NYC neighborhoods; huấn luyện chỉ mục bằng 1 M điểm lịch sử thì đạt 29.1 M điểm/s). So với S2ShapeIndex: nhanh hơn ×6.96 (neighborhoods), ×5.79 (census). Máy: 2 × Xeon E5-2680 v4. Dữ liệu: 1.23 tỉ điểm taxi NYC; boroughs (5 đa giác, trung bình 662 đỉnh), neighborhoods (289 / 29.6), census (39 184 / 12.5) | (1) **Mã ô của điểm được tính trước khi đo**: «we load its lat/lng coordinate and convert it to an S2Point … and to an S2CellId prior to performing any experiments» — thông lượng không gồm chi phí mã hóa. (2) Ô biên dùng PIP trên cả đa giác (của S2), không phải cạnh cục bộ của ô. (3) Hình học cầu của S2, không phải ngữ nghĩa phẳng kiểu GEOS. (4) Nhiều đa giác nhỏ; dự án đo một đa giác lớn (4K–68K đỉnh) |
| **Adaptive Geospatial Joins for Modern Hardware** — Kipf và cộng sự, arXiv 1802.09488 (2018); bản ICDE 2018 «Approximate Geospatial Joins with Precision Guarantees», tr. 1360–1363 | Tóm lược toàn văn (phần đầu) | Tiền thân của ACT. Vector hóa bằng AVX-512 phần **dò radix tree** (8 lane 64 bit), không phải phép PIP hay phép tính mã ô; PIP tinh chỉnh dùng của S2 | Như ACT |
| **S2ShapeIndex / S2ContainsPointQuery** — thư viện Google S2 | Tài liệu chính thức | Mỗi ô chỉ mục giữ id các cạnh cắt ô và cờ «tâm ô nằm trong hình»; «the edges themselves are not clipped; we always use the original edges for intersection tests»; chỉ mục dựng lười ở truy vấn đầu | Cùng ý với cách quyết định ô biên của dự án (cạnh gốc + trạng thái tham chiếu). Khác: lưới S2, hình học cầu; không có đường «ô trong → trả lời bằng một lần tra bảng» tách khỏi cấu trúc cạnh; không có số đo hiệu năng trong tài liệu |
| **IDEAL** — Teng, Baig, Sun, Kong, Wang, MDM 2021, doi 10.1109/mdm52706.2021.00024; bản tạp chí GeoInformatica 2023, doi 10.1007/s10707-023-00508-2 | Tóm lược toàn văn (bản MDM) | Raster hóa từng đa giác trên lưới đều trong MBR của nó; pixel trong / ngoài / biên; pixel biên giữ **dãy cạnh dưới dạng (vị trí đầu, độ dài) trỏ vào mảng đỉnh gốc**; PIP: tia sang phải tới biên pixel rồi đếm nút giao trên các đường lưới. OSM, đa giác > 500 cạnh (221 476 đa giác), 73 M tweet; so với GEOS 3.7.3, lưới nhiều cấp, MSSQL | Gần nhất về «đa giác lớn + cạnh cục bộ không chép tọa độ». Khác: lưới riêng từng đa giác (không phải khóa DGGS toàn cầu, không dùng được với dữ liệu đã có mã ô); nút giao trên đường lưới là tọa độ tính ra; **không bàn về độ bền số học**; không SIMD; nhiều đa giác thì lọc bằng R-tree |
| **Raster Intervals / APRIL** — Georgiadis, Tzirita Zacharatou, Mamoulis, The VLDB Journal 34, 8 (2025), doi 10.1007/s00778-024-00887-4 (arXiv 2307.01716) | Tóm tắt | Xấp xỉ raster Full / Partial thành danh sách khoảng; bộ lọc trung gian cho join **đa giác–đa giác**, vẫn có bước tinh chỉnh | Khác bài toán (không phải điểm–đa giác) |
| **RasterJoin** — Tzirita Zacharatou, Doraiswamy, Ailamaki, Silva, Freire, PVLDB 11(3), 2017, doi 10.14778/3157794.3157803 | Tóm tắt + slide của tác giả | GPU: vẽ đa giác lên canvas; bản chính xác kiểm PIP cho điểm ở pixel biên; bản có cận dùng khoảng cách Hausdorff | GPU, gộp theo đa giác; ý ba trạng thái đã có |
| **The Case for Distance-Bounded Spatial Approximations** — Tzirita Zacharatou và cộng sự, CIDR 2021 (arXiv 2010.12548) | Tóm tắt | Bài định hướng: bỏ hẳn phép hình học chính xác, trả lời chỉ bằng xấp xỉ có cận khoảng cách | Lập trường ngược với dự án: họ chấp nhận sai có cận, dự án đo giá của việc không sai |
| **Juhász**, *Accelerating Point-in-Polygon Predicates via Algebraic Hash-Joins and Discrete Global Grids at Scale: An Interactive Benchmark*, SIGSPATIAL '26 (demo 4 trang; arXiv 2607.08956) | Toàn văn | Hash-join trên mã ô DGGS trong DuckDB; nêu chi phí mã hóa on-the-fly là nút thắt; xấp xỉ (báo missed / extra) | Điểm xuất phát của dự án |
| **Žalik & Kolingerová** 2001, Computers & Geosciences 27(10) | Chưa đọc lại (ghi theo spec §17.1) | Lưới đều, nhãn ô trong / ngoài / biên | Gốc của ý ba trạng thái |
| **RayJoin** — Geng, Lee, Zhang, ICS '24, doi 10.1145/3650200.3656610; **Laass**, SIGSPATIAL '21 (2 trang), doi 10.1145/3474717.3486796 | Tóm tắt (RayJoin); toàn văn (Laass) | PIP bằng lõi dò tia của GPU; RayJoin xử lý việc phần cứng chỉ có FP32 trong khi dữ liệu cần FP64; Laass nêu lỗi z-fighting | Bằng chứng rằng độ chính xác số học là vấn đề được cộng đồng quan tâm khi tăng tốc bằng phần cứng |
| **Baumann, Japke, Rese, Bermbach**, *Spatial Analysis on Value-Based Quadtrees of Rasterized Vector Data*, arXiv 2603.23105, hội thảo SIDS tại MDM 2026 | Tóm tắt | Quadtree theo giá trị nối dữ liệu vector và raster; giảm 90% độ trễ trung vị của PIP «giữ nguyên độ chính xác» | Chưa rõ phương pháp; cần đọc toàn văn |
| **Kepner và cộng sự**, *Fast Mapping onto Census Blocks*, IEEE HPEC 2020 (arXiv 2005.03156) | Tóm tắt | Chiếu hàng tỉ điểm lên khối điều tra dân số bằng hộp bao phân cấp + đếm giao cắt, vector hóa | Không dùng lưới toàn cầu |
| Vị từ bền vững: **Shewchuk** 1997; **Bartels, Fisikopoulos, Weiser**, *Fast Floating-Point Filters for Robust Predicates*, arXiv 2208.00497 (2022); bộ lọc bán tĩnh của Ozaki và cộng sự | Tóm tắt | Bộ lọc dấu phẩy động + đường chính xác | Một lượt tìm không thấy bài nào vector hóa các bộ lọc này cho PIP |
| Encoder H3: **h3o** (Rust; tác giả báo nhanh hơn libh3 20–60% trên lục giác, bài viết 2023); bản fork H3 có API SIMD theo lô (2026, tự báo ~×2; hai trang của tác giả mâu thuẫn về việc có trùng bit hay không) | Bài viết của tác giả | — | Không tìm thấy bài báo nào về mã hóa H3 / S2 / geohash vector hóa |

## 2. Từng đóng góp dự kiến đứng ở đâu

| Đóng góp | Kết luận sau vòng 1 | Căn cứ |
|---|---|---|
| Ba trạng thái ô, trả lời ngay ở ô trong / ngoài | **Không mới** | Žalik 2001, RasterJoin 2017, ACT 2020, IDEAL 2021, S2 |
| Quyết định ô biên bằng cạnh gốc, không cắt cạnh | **Không mới về ý** | S2ShapeIndex làm đúng như vậy; IDEAL trỏ vào mảng đỉnh gốc |
| Mã hóa theo nhu cầu của phép join: lượt thô float32 trả lời trước khi mã hóa mịn | **Chưa thấy công trình trước** | ACT tính đủ mã ô rồi dò theo tiền tố, và loại chi phí mã hóa khỏi phép đo; S2 dựng chỉ mục lười nhưng không mã hóa lười; một lượt tìm theo «lazy / partial / progressive» không ra kết quả |
| Encoder H3 SIMD trùng bit với libh3, ×25–38 | **Chưa thấy bài báo nào**; có hai cài đặt cạnh tranh | h3o, bản fork SIMD: phải đo trực tiếp |
| Tính chính xác có kiểm chứng trên lưới trắc địa với ngữ nghĩa phẳng, gồm phát hiện libh3 tự mâu thuẫn quanh tâm mặt (spec §25) | **Chưa thấy công trình trước** | IDEAL không bàn độ bền số; ACT giao cho S2; RayJoin và Laass cho thấy đề tài được quan tâm |
| Bảng khối 49 ô với rank trên mặt nạ | Mới ở mức cài đặt | Cần so bộ nhớ với trie của ACT (25.9–143 MiB cho neighborhoods) |
| So sánh công bằng với hash-join xấp xỉ, kết quả hai chiều | Đóng góp thực nghiệm | Chưa thấy bài nào đo cùng lúc hash-join xấp xỉ và join chính xác trên cùng lưới, cùng encoder |

## 3. Ma trận khoảng trống

| Khoảng trống | Tầm quan trọng | Tài liệu đã phủ tới đâu | Dự án đã có gì |
|---|---|---|---|
| G1. Chi phí mã hóa điểm thành mã ô bị loại khỏi phép đo hoặc chỉ được nêu như vấn đề | Cao: quyết định kịch bản on-the-fly | ACT loại khỏi phép đo; Juhász gọi tên («tooling gap») nhưng không giải | Encoder ×25–38 và lượt thô ×3.3 [đã đo] |
| G2. Bảo đảm chính xác dưới số học dấu phẩy động cho PIP trên lưới | Vừa đến cao | IDEAL: không bàn; ACT: dựa vào S2; GPU: mới xử lý FP32 / FP64 | Vị từ có bộ lọc + phép kiểm phản chứng §25 [đã đo] |
| G3. Join chính xác trên chính khóa DGGS mà kho dữ liệu đã lưu (H3) | Cao về thực tiễn | Hàm `polygonToCells` của các hệ thống chỉ có chế độ tâm / phủ kín / chồng lấn; không thấy mẫu «tinh chỉnh ô biên» được tài liệu hóa | `contains_batch_cells` nhận mã ô có sẵn [đã có, chưa đo như một kịch bản riêng] |
| G4. Đa giác rất lớn (1e4–1e5 đỉnh) so với nhiều đa giác nhỏ | Vừa | ACT: nhiều đa giác nhỏ; IDEAL: đa giác lớn | Dự án mới đo một đa giác lớn mỗi truy vấn — **thiếu kịch bản nhiều đa giác** |

## 4. Hệ quả cho bài báo

1. **Được tuyên bố:** (a) mã hóa theo nhu cầu của phép join, (b) encoder H3 vector hóa có kiểm chứng, (c) tính chính xác có kiểm chứng trên lưới
   trắc địa, (d) phép so sánh công bằng với hash-join. Mỗi tuyên bố về tính mới phải viết kèm «theo hiểu biết của chúng tôi» cho tới khi
   vòng 2 đọc xong các nguồn còn ở mức tóm tắt.
2. **Không được tuyên bố là mới:** ý ba trạng thái, true hit filtering, giữ cạnh gốc ở ô biên. Phải trích ACT, S2ShapeIndex, IDEAL, RasterJoin
   ở phần liên quan và nói rõ dự án kế thừa.
3. **Baseline bắt buộc:** S2ShapeIndex (đối thủ chính xác trực tiếp; ACT đã dùng nó làm mốc). Nên có: h3o và bản fork SIMD (cho encoder), ACT
   nếu có mã nguồn công khai, IDEAL nếu có mã nguồn. Mọi so sánh với S2 phải nêu khác biệt ngữ nghĩa: S2 dùng cạnh trắc địa trên cầu, dự
   án dùng cạnh thẳng trong (kinh độ, vĩ độ) như GEOS — hai bên đều «chính xác» theo mô hình của mình nhưng có thể khác nhau ở điểm sát cạnh dài.
4. **Dữ liệu bắt buộc:** taxi NYC × boroughs / neighborhoods / census — bộ mà ACT dùng và cộng đồng quen; cần cả phép đo **có** và **không**
   tính chi phí mã hóa, vì đó chính là điểm phân biệt của bài.
5. **Ước lượng cần kiểm bằng phép đo, chưa phải kết quả:** từ số của ACT, S2ShapeIndex đạt cỡ 2 M điểm/s mỗi lõi trên neighborhoods (ACT chính
   xác chưa huấn luyện ≈ 29.1 / 2.18 ≈ 13 M điểm/s, chia 6.96). Đây là suy ra từ bài của họ trên máy và dữ liệu của họ.

## 5. Bổ sung vòng 2 (2026-11-15)

- **S2, đọc mã nguồn v0.12.0** (`s2predicates.h`, `s2contains_point_query.h`). Vị từ của S2 là chính xác: «computing conservative error
  bounds and falling back to high precision or even exact arithmetic when the result is uncertain». `ShapeContains` lấy cờ `contains_center`
  của ô rồi đảo theo số lần đoạn (tâm ô → điểm) cắt các cạnh gốc của ô. Vậy S2ShapeIndex là một phương pháp **chính xác theo mô hình cầu**,
  cùng cấu trúc ý tưởng với cách quyết định ô biên của dự án. Mô hình đỉnh CLOSED của S2 chỉ coi ĐỈNH là thuộc hình; điểm nằm trên phần
  trong của cạnh không được xử lý như «trên biên = trong» của GEOS.
- **RayJoin, đọc toàn văn phần độ chính xác.** Lõi dò tia của GPU chỉ có FP32; họ dùng «conservative representation that stores polygons in
  low precision while still delivering exact query results» (nới biên hộp bao bằng cách cộng 1 vào phần định trị để hộp FP32 chắc chắn chứa
  hình FP64). Cùng nguyên tắc với hộp ô có độ nới của dự án: biểu diễn xấp xỉ nhưng bảo thủ, kết quả cuối vẫn chính xác.
- **Bài quadtree 2026** (Baumann và cộng sự, hội thảo tại MDM 2026): raster có độ phân giải (ví dụ 5 m² mỗi ô) nén bằng quadtree theo giá
  trị; độ chính xác «ngang mức» raster, tức phụ thuộc độ phân giải. Không phải join chính xác; không phải đối thủ trực tiếp.
- **Dữ liệu NYC:** tệp parquet của TLC chỉ còn tọa độ ở các năm 2009–2010 (các năm sau đã đổi sang mã vùng). Dự án dùng tháng 1/2010
  (14.9 triệu chuyến). Ranh giới lấy từ dịch vụ ArcGIS của Sở Quy hoạch NYC: boroughs 5 đa giác (trung bình 16 189 đỉnh — chi tiết hơn
  nhiều so với bản 662 đỉnh của ACT), NTA 2010 195 đa giác (ACT: 289 «neighborhoods», nguồn khác), census blocks 2010 38 797 đa giác
  (ACT: 39 184). Vì nguồn ranh giới khác nhau, số của dự án **không so trực tiếp được** với số trong bài ACT; chỉ so được với
  S2ShapeIndex chạy trên cùng máy, cùng dữ liệu.

## 6. Còn phải đọc

- Toàn văn: IDEAL bản tạp chí, APRIL, RasterJoin, RayJoin, bài quadtree 2026, bài DGGS benchmark của Juhász (doi 10.31223/X5B47J — chưa
  tìm được văn bản), mã nguồn `s2contains_point_query.h` và `s2predicates` (để xác nhận S2 dùng vị từ chính xác).
- Tìm thêm: mã hóa mã ô không gian vector hóa (S2, geohash, Hilbert) ở dạng bài báo; join chính xác trên H3 trong Sedona / BigQuery /
  Snowflake; công trình 2024–2026 so với ACT.
- Xếp hạng hội nghị: SIGSPATIAL hạng A và MDM hạng B theo CORE 2023 (đã tra); EDBT, ICDE chưa tra được.
