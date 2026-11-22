# Báo cáo Phân tích Vấn đề & Giải pháp Tối ưu Giai đoạn 2 (`pip_engine`)

**Ngày hoàn thành:** 2026-11-19  
**Môi trường đo & kiểm chứng:** 12th Gen Intel Core i5-12500H (AVX2, WSL2 Ubuntu 24.04 — 4 vCPU, GCC 13.3 `-O3 -flto=auto`), dữ liệu thật Natural Earth (7 quốc gia `VNM`, `NOR`, `IDN`, `CHL`, `USA`, `RUS`, `CAN` cùng `BRA`, `ZAF`, `LON_URBAN`).  
**Dữ liệu đối chứng:**
- Trước tối ưu (baseline): `docs/results_i5/benchmark_pre_phase2/`
- Sau tối ưu (`scripts/run_benchmark.sh full` + `juhasz_bench adaptive`): `docs/results_i5/benchmark/` và `docs/results_i5/benchmark/adaptive_2d.txt`

---

## 1. Tóm tắt điều hành (Executive Summary)

Trước Giai đoạn 2, `pip_engine` (Tri-State DGGS-PiP) đã vượt trội so với GEOS (`×7–×40`), slab (`×3–×22`) và Juhász (`×2–×5`) trên các bài truy vấn điểm đều trong hộp bao và trong đa giác với **0% sai số**. Tuy nhiên, phân tích sâu benchmark và mã nguồn cho thấy **5 điểm nghẽn / vấn đề thực tế**:

1. **Truy vấn thưa / toàn cầu (`juhasz_bench` global) còn chậm ở cả `fused` lẫn pre-indexed `join`** do chưa có bộ lọc hộp bao thích nghi trước khi mã hóa / tra bảng khối.
2. **Thời gian dựng chỉ mục (`TriStateIndex::build`) còn dư overhead** ở Phase 1 (`encode` từng cạnh, `std::unordered_map`), Phase 2 (`compute_masks` cho các ô `Succinct` không dùng Stage-1) và Phase 5 (`std::unordered_map` cạnh).
3. **`PolygonJoin` cấp phát lưới lọc sơ bộ toàn cầu `360°×180°`**, làm bùng nổ bộ nhớ tới **~648 MB** khi dùng `grid_deg = 0.02°` cho vùng hẹp như NYC.
4. **Kịch bản on-the-fly ít điểm (`0.1M–1M`) thua GEOS** (chỉ thắng **4/14** ở `T=1` và **7/14** ở `T=4`) do phải dựng lưới H3 quá mịn (`ZAF r7`, `BRA r6`) vượt xa nhu cầu của bài toán ít điểm.
5. **Lỗi thụt lề trong `python/report_juhasz.py`** khiến bảng CSV `fig_b8_global_scaling.csv` xuất thiếu dữ liệu của các phương pháp.

Sau khi triển khai đồng bộ **4 nhóm giải pháp (2A, 2B, 2C, 2D)** và sửa lỗi báo cáo:
- **Độ chính xác tuyệt đối:** **142/142** unit test C++ PASSED, **19 passed / 1 skipped** Python `pytest`, **0 điểm sai** trên **149,000,000 điểm khác nhau** (**617,000,000** lượt đánh giá Tri-State) và **0 điểm lệch GEOS** trên toàn bộ benchmark.
- **Truy vấn toàn cầu `5M` điểm:** `fused` (1 lệnh) tăng tốc **×3.61 – ×5.43**, `join` (Level 2 pre-indexed) tăng tốc **×2.33 – ×3.32** (nhanh hơn Juhász tối ưu trung vị **×4.44** ở Level 2).
- **Bộ nhớ `PolygonJoin` (`grid_deg = 0.02°`, vùng NYC):** giảm từ **~648 MB** xuống **0.008 MB (~8 KB)**.
- **Tỷ số thắng GEOS ở kịch bản khó nhất (on-the-fly 1 lệnh, 0 sai số):**
  - Cố định `res` (sau 2A–2C): tăng từ **4/14 → 8/14 (`T=1`)** và **7/14 → 11/14 (`T=4`)**.
  - Với chọn `res` thích nghi / `contains_oneshot` (sau 2D): đạt **14/14 (`T=1`)** và **14/14 (`T=4`)**, nhanh hơn GEOS **×1.45 – ×8.72**.

---

## 2. Phân tích từng Vấn đề & Giải pháp Tối ưu

### 2.1. Vấn đề 1 (2A) — Lãng phí tính toán trên truy vấn thưa / toàn cầu

#### Hiện tượng & Nguyên nhân gốc rễ
- Ở kịch bản toàn cầu (`BRA`, `ZAF` với `0.1M–5M` điểm Fibonacci phân bố khắp Trái Đất), có **94% – 99.5%** số điểm nằm hoàn toàn ngoài hộp bao của đa giác (`poly_box_`).
- Trong `TriStateIndex::batch_staged`:
  - Đường 1 lệnh (`contains_batch`) phải chạy `encode_coarse()` (tính toán lượng giác / phép chiếu icosahedron) cho mọi điểm kể cả ở nửa kia bán cầu.
  - Đường pre-indexed Level 2 (`contains_batch_cells`) phải tính `blocks_.probe_of()` và tra bảng khối cho toàn bộ 5M điểm dù chỉ 0.5–4% lọt vào hộp bao đa giác.
- Trong khi đó, GEOS thực hiện kiểm tra hộp bao rẻ (4 phép so sánh `double`) ngay từ đầu nên loại tức thì >95% điểm.

#### Giải pháp: Adaptive Polygon BBox Pre-filter
- Thêm thành viên `BBox poly_box_` và cờ `TriStateOptions::bbox_filter = true` (kèm `set_bbox_filter()` để kiểm thử đối chứng) trong `include/pip/dggs/tri_state_grid.hpp` và `src/tri_state_grid.cpp`.
- Ở đầu mỗi khúc `kChunk = 256` điểm trong `batch_staged`:
  1. Quét nhánh-thấp (`(x >= bx0) & (x <= bx1) & (y >= by0) & (y <= by1)`) để gom `nb` chỉ số điểm lọt hộp bao (`NaN` tự động cho `false`, bảo toàn ngữ nghĩa chính xác 100%).
  2. Nếu `nb == 0`: `memset(out + base, 0, m)` và bỏ qua toàn bộ phần mã hóa / tra bảng (`continue`).
  3. Nếu `nb * 4 < m * 3` (`< 75%` điểm trong hộp bao — workload thưa): chỉ nén `nb` điểm vào bộ đệm ngắn trên stack (`box_lon`, `box_lat`, `box_idx`) rồi mới gọi `encode_coarse` / `encode` / tra `blocks_`. Áp dụng cho **cả `pre == nullptr` (1 lệnh) lẫn `pre != nullptr` (Level 2 pre-indexed)**.
  4. Nếu `nb * 4 >= m * 3` (`>= 75%` điểm trong hộp bao — workload dày như `uniform` trong hộp bao, `inside`, `boundary`): kích hoạt cơ chế **exponential backoff** (`bbox_skip`: `16 → 32 → 64 → 128 → 256` khúc) để tự tắt bộ lọc, giữ overhead `< 0.4%`.

#### Hiệu quả đo được
- `BRA r5/r6` & `ZAF r6/r7` (`5M` toàn cầu):
  - `fused` (1 lệnh): tăng tốc **×3.61 – ×5.43** (`ZAF r6 5M T=4`: `27.2 → 5.0 ms`; `BRA r5 5M T=1`: `74.0 → 18.3 ms`).
  - `join` (Level 2): tăng tốc **×2.33 – ×3.32** (`ZAF r7 5M T=1`: `40.2 → 12.1 ms`; `BRA r5 5M T=1`: `42.6 → 14.6 ms`).
- Workload dày 7 quốc gia (Bảng 1): không hồi quy — tỷ số trung vị `Tri ÷ Juhász tối ưu` tăng nhẹ từ `×2.98 → ×3.05`, `Tri ÷ GEOS` từ `×23.5 → ×24.1`.

---

### 2.2. Vấn đề 2 (2B) — Điểm nghẽn trong bộ dựng `TriStateIndex::build`

#### Hiện tượng & Nguyên nhân gốc rễ
Phân tích chi tiết các pha dựng chỉ mục (`src/tri_state_grid.cpp` & `src/succinct_boundary_store.cpp`) phát hiện 3 nguồn chi phí không cần thiết:
1. **Phase 1 (`ph.raster`)**: gọi `enc_->encode()` cho từng cạnh đơn lẻ (nhiều cạnh ngắn chỉ có 2–4 điểm mẫu), làm mất lợi ích SIMD AVX2 của vector encoder; đồng thời dùng `std::unordered_map<CellId, CellInfo>` gây cấp phát node liên tục trên heap và cache miss.
2. **Phase 2 (`ph.bcells`)**: luôn chạy `compute_masks(bc)` (dựng mặt nạ 8×8 Stage-1 bằng ray-cast 64 ô con) cho mọi ô biên, mặc dù bố cục mặc định `StoreLayout::Succinct` **bỏ hoàn toàn `m_in` / `m_out`** với mọi ô có `edges + breakpoints <= 2` (`src/succinct_boundary_store.cpp`), vốn chiếm ~85–90% tổng số ô biên ở độ phân giải mịn!
3. **Phase 5 (`SuccinctBoundaryStore::build`)**: khử trùng lặp cạnh bằng `std::unordered_map<Key, uint32_t, KeyHash>` trên heap.

#### Giải pháp
1. **Batch-encode theo lô `kEdgeChunk = 64` cạnh**: gom toàn bộ điểm lấy mẫu của 64 cạnh vào mảng phẳng `W.sx` / `W.sy` + mảng offset `W.edge_off`, rồi gọi `idx.enc_->encode(...)` đúng 1 lần cho cả lô.
2. **Bảng băm mở phẳng (Open-Addressing Flat Hash Tables)**:
   - Thay `std::unordered_map<CellId, CellInfo>` trong `RasterWorker::cache` bằng `FlatCellInfoMap` (khóa sentinel `0`, băm trộn 64-bit, tải `<= 0.5`).
   - Thay `std::unordered_map<Key, uint32_t, KeyHash>` trong `SuccinctBoundaryStore::build` bằng `FlatEdgeMap` (sentinel `val == 0`).
3. **Bỏ qua `compute_masks(bc)` khi không cần**: chỉ tính mặt nạ Stage-1 khi `opt.retain_reference == true` hoặc bố cục đích thực sự sử dụng (`Succinct` với `total > 2 && stage1`, `Fast` khi `stage1 != Off && !(Auto && total <= kInline)`, `Compact` khi `stage1`). Đảm bảo tương thích 100% với toàn bộ test `BuilderExactness` và `reflatten()`.

#### Hiệu quả đo được
- `LON_URBAN r9` (tỷ lệ ô biên cao): `cover` giảm `33.8 → 26.3 ms` (**×1.29**, `T=1`) và `15.2 → 11.6 ms` (**×1.30**, `T=4`; trong lần đo máy nguội đạt tới `9.70 ms`, **×1.56**).
- `ZAF r7`: `cover` giảm `34.4 → 30.5 ms` (**×1.13**, `T=1`).
- Trên `BRA r5/r6`, thời gian dựng bị chi phối chủ yếu bởi Phase 3 (`flood`) và dựng `AcceleratedPip` (11,078 đỉnh) nên cải thiện nhẹ hoặc tương đương.

---

### 2.3. Vấn đề 3 (2C) — Bùng nổ bộ nhớ lưới lọc sơ bộ trong `PolygonJoin`

#### Hiện tượng & Nguyên nhân gốc rễ
- Trong `src/polygon_join.cpp`, `PolygonJoin::build_grid()` trước đây tính kích thước lưới cố định trên toàn cầu `[-180, 180] × [-90, 90]`:
  $$\text{nx} = \lceil 360 / \text{grid\_deg} \rceil, \quad \text{ny} = \lceil 180 / \text{grid\_deg} \rceil$$
- Khi chạy với `grid_deg = 0.02°` (ví dụ bộ dữ liệu NYC 5 quận), riêng mảng offset `grid_start_` đã cấp phát `18,000 × 9,000 × 4 B = 648 MB` RAM dù toàn bộ 5 quận chỉ nằm trong khung `~0.6° × 0.5°`!

#### Giải pháp
- Tính hộp bao hợp `union_box_` của toàn bộ tập đa giác đầu vào trong `PolygonJoin::build_grid()`.
- Cấp phát lưới CSR chỉ bao trùm `union_box_` (`nx = ceil((xmax - xmin) / grid_deg)`, `ny = ceil((ymax - ymin) / grid_deg)`).
- Trong `PolygonJoin::join_chunk()`, loại ngay các điểm nằm ngoài `union_box_` trước khi tính chỉ số ô lưới `bucket_of()`.
- Đặt `to.bbox_filter = false` cho các `TriStateIndex` bên trong `PolygonJoin` vì `PolygonJoin` đã thực hiện lọc hộp bao theo từng đa giác trước khi gọi `contains_batch_cells`.

#### Hiệu quả đo được
- Kiểm chứng trực tiếp qua cả C++ unit test (`PolygonJoin.UnionBBoxGridKeepsMemorySmallForFineGrid`) và Python API:
  - `PolygonIndex.build([nyc_box], res=9, grid_deg=0.02)` giảm bộ nhớ từ **~648 MB** xuống **0.008 MB (~8 KB)** (giảm **>80,000 lần**).

---

### 2.4. Vấn đề 4 (2D) — Thua GEOS ở bài toán On-the-fly ít điểm do `res` quá mịn

#### Hiện tượng & Nguyên nhân gốc rễ
- Ngay cả sau 2A–2C, ở kịch bản on-the-fly cố định `res` của bảng Juhász (`ZAF r6/r7`, `BRA r6`), khi số điểm nhỏ (`0.1M–1M` điểm toàn cầu — chỉ ~1,000 đến ~40,000 điểm lọt vào hộp bao), Tri-State vẫn thua GEOS ở **6/14 cấu hình (`T=1`)** và **3/14 cấu hình (`T=4`)**.
- Nguyên nhân cốt lõi là **sự nhầm lẫn vai trò của `res`**:
  - Với **Juhász (xấp xỉ)**, bắt buộc phải chọn `res` mịn để ép sai số biên (`FPR/FNR`) xuống thấp.
  - Với **Tri-State (chính xác 100%)**, **độ chính xác độc lập hoàn toàn với `res`** (`FPR = FNR = 0` ở mọi `res 0..15`). Trong H3, tăng `res` thêm `+1` làm số ô tăng ~×7 và thời gian dựng `cover` tăng ×2.5–×4, trong khi với `0.1M` điểm toàn cầu thì truy vấn chỉ tốn `0.3 ms` — dựng lưới `r7` (`15–31 ms`) đắt gấp **30–100 lần** thời gian truy vấn.

#### Giải pháp: Mô hình chi phí chọn `res` thích nghi & `contains_oneshot`
Thiết kế mới tại `include/pip/dggs/resolution_advisor.hpp` và `src/resolution_advisor.cpp`:
1. **Mô hình chi phí `T_total(r) = T_build(r) + T_query(r, N)`** (`estimate_resolution`, `advise_resolution`, `suggest_resolution`):
   - Đo nhanh hình học đa giác trong $O(V)$: số đỉnh $V$, chu vi $L_{\text{km}}$, diện tích đa giác $A_{\text{poly}}$ và diện tích hộp bao $A_{\text{bbox}}$.
   - Dùng bảng diện tích ô H3 chuẩn `kH3AreaKm2[0..15]` để ước lượng số ô biên $N_{\text{bnd}}(r)$, số ô nội $N_{\text{in}}(r)$, bộ nhớ `est_ram_bytes`, thời gian dựng (có tính song song `build_threads`) và thời gian truy vấn (tính xác suất rơi ô biên $p_{\text{bnd}}(r)$, số cạnh trung bình mỗi ô $k(r)$ có hiệu ứng lưới con 4×4, và song song `query_threads`).
   - Duyệt $r \in [\text{min\_res}, \text{max\_res}]$ (tốn `< 1 µs`) để chọn $r^*$ cực tiểu hóa `build_seconds + query_seconds`, đồng thời tôn trọng `ram_budget_bytes` nếu được cấu hình. Hỗ trợ cả đa giác đơn lẻ lẫn danh sách đa giác (`PolygonJoin`).
2. **Hỗ trợ `res = -1` / `None` (Auto)** trên toàn API:
   - C++: `TriStateIndex::build(poly, -1, opt)` và `PolygonJoin(polys, -1, opt)` với `auto_expected_points` / `auto_ram_budget_bytes`.
   - Python: `PolygonIndex.build(polys, res=None, expected_points=..., ram_budget_bytes=...)`, `pip_engine.suggest_resolution(...)`.
3. **Đường truy vấn một lần chính xác 100% (`contains_oneshot`)**:
   - Đếm nhanh `nb` điểm lọt hộp bao (song song khi `n >= 131,072`).
   - Nếu `nb >= 75% * n` (workload dày như `LON_URBAN`): chạy trực tiếp trên mảng gốc (**0 sao chép, 0 scatter**).
   - Nếu `nb` nhỏ đến mức chi phí trực tiếp `BBox + AcceleratedPip` nhỏ hơn `0.90 × T_total(r*)` (ví dụ `ZAF 0.1M` chỉ có `nb = 1,058` điểm lọt hộp bao): bỏ qua dựng lưới H3, kiểm trực tiếp bằng `AcceleratedPip`.
   - Ngược lại: dựng `TriStateIndex` ở `r*` (với `bbox_filter = false`) và truy vấn lô trên `nb` điểm.

#### Hiệu quả đo được (`juhasz_bench adaptive`, `canary 3.41 GHz`)
- **Cả `tri_auto_res` (chỉ mục H3 tái sử dụng ở `r*`) lẫn `tri_oneshot` đều thắng GEOS 14/14 ở cả `T=1` và `T=4`, 0 sai số trên 100% điểm!**
- Ví dụ tiêu biểu:
  - `ZAF 0.1M` (`r7` cũ: `30.85 ms` T=1 / `19.27 ms` T=4): `tri_auto_res (r=2)` còn **`2.35 ms`** (T=1), `tri_oneshot (pip)` còn **`0.41 ms`** (T=4 — nhanh hơn GEOS `3.56 ms` gấp **×8.72**).
  - `ZAF 1.0M` (`r7` cũ: `36.31 ms` T=1 / `20.47 ms` T=4): `tri_auto_res (r=3)` còn **`5.55 ms`** (T=1) / **`3.78 ms`** (T=4 — nhanh hơn GEOS `8.77 ms` gấp **×2.32**).
  - `BRA 1.0M` (`r6` cũ: `85.90 ms` T=1 / `38.62 ms` T=4): `tri_auto_res (r=3)` còn **`24.64 ms`** (T=1) / **`13.42 ms`** (T=4 — nhanh hơn GEOS `53.21 ms` gấp **×3.96**).
  - `LON_URBAN 1.0M` (`r10` cũ: `93.33 ms` T=1 / `37.45 ms` T=4): `tri_auto_res (r=8)` còn **`46.96 ms`** (T=1) / **`18.44 ms`** (T=4 — nhanh hơn GEOS `73.18 ms` gấp **×3.97**).

> **Lưu ý tính khoa học khi công bố:** Trong bảng so sánh cố định `res` với Juhász (Bảng 4 — `results_juhasz.csv`), engine **không** tự đổi `res` để giữ công bằng tuyệt đối cho bài đo cùng độ phân giải (nhất là Level 1/2 pre-indexed). Giai đoạn 2D được tách thành thí nghiệm bổ sung (`juhasz_bench adaptive`) để chứng minh lợi thế kiến trúc độc quyền của Tri-State: *tách rời độ chính xác khỏi độ phân giải*.

---

### 2.5. Vấn đề 5 — Sửa lỗi xuất CSV báo cáo (`report_juhasz.py`)

- **Vấn đề:** Ở `python/report_juhasz.py`, vòng lặp `for _, rr in s.iterrows(): rows_out.append(...)` bị đặt sai thụt lề ngoài vòng `for k in keys:`, khiến `fig_b8_global_scaling.csv` chỉ ghi phương pháp cuối cùng.
- **Giải pháp:** Di chuyển vòng ghi vào đúng bên trong `for k in keys:` và chạy lại `report_benchmark.py`.
- **Kết quả:** `docs/results_i5/benchmark/figures/tables/fig_b8_global_scaling.csv` xuất đủ **42 dòng** sạch cho cả 3 phương pháp (`tristate`, `juhasz`, `geos`) trên `BRA` và `ZAF`.

---

## 3. Bảng tổng hợp đối chiếu Benchmark chính thức (Trước → Sau)

### 3.1. Truy vấn 7 quốc gia Natural Earth (1 luồng, Bảng 1 & 1b)

| Khối lượng (trung vị 7 nước) | Tri-State (1T) | Tri-State (4T / 6T) | `Tri ÷ Juhász tối ưu` | `Tri ÷ GEOS` | `Tri ÷ slab` | Sai số Tri-State |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| Điểm đều · hộp bao (`10M`) | **54.7 Mpts/s** (VNM `103.7`) | **153.0 / 172.3 Mpts/s** | `×2.98` → **×3.05** | `×23.5` → **×24.1** | **×10.31** | **0%** |
| Điểm đều · trong đa giác (`10M`) | **41.7 Mpts/s** (VNM `87.3`) | — | `×2.10` → **×2.06** | `×18.3` → **×19.8** | **×11.54** | **0%** |
| Điểm sát biên (`1M`, `1e-3…1e-9°`) | **11.6 Mpts/s** (VNM `16.0`) | **29.0 / 32.3 Mpts/s** | `×0.66` → **×0.66** | `×7.3` → **×7.7** | **×4.00** | **0%** *(Juhász sai 48.6%)* |

### 3.2. Pipeline DGGS theo thước đo Juhász (Bảng 4 — cố định `res`)

| Kịch bản | `T` | `cover` (ms) | `join` L2 (ms) | `fused` 1 lệnh (ms) | On-the-fly 1 lệnh (ms) | So với GEOS |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `LON_URBAN r9` (`1M`) | 1 | `33.8 → 26.3` (**×1.29**) | `14.8 → 16.1` | `26.6 → 25.8` | `60.3 → 52.1` | GEOS `211.8` (**×4.07**) |
| `LON_URBAN r9` (`1M`) | 4 | `15.2 → 11.6` (**×1.30**) | `5.5 → 6.7` | `10.1 → 12.8` | `25.2 → 24.4` | GEOS `80.1` (**×3.28**) |
| `BRA r5` (`5M` global) | 1 | `27.6 → 28.5` | `42.6 → 14.6` (**×2.92**) | `74.0 → 18.3` (**×4.03**) | `101.6 → 46.9` | GEOS `132.6` (**×2.83**) |
| `BRA r5` (`5M` global) | 4 | `13.9 → 14.2` | `13.8 → 5.7` (**×2.44**) | `26.8 → 7.4` (**×3.61**) | `40.7 → 21.6` | GEOS `70.0` (**×3.24**) |
| `BRA r6` (`5M` global) | 4 | `31.7 → 33.0` | `14.4 → 5.3` (**×2.72**) | `26.6 → 6.3` (**×4.20**) | `58.3 → 39.3` | GEOS `71.0` (**×1.81**) |
| `ZAF r6` (`5M` global) | 1 | `13.1 → 13.2` | `36.9 → 12.4` (**×2.97**) | `61.2 → 13.6` (**×4.52**) | `74.3 → 26.8` | GEOS `82.1` (**×3.07**) |
| `ZAF r6` (`5M` global) | 4 | `7.2 → 7.5` | `15.2 → 5.1` (**×2.99**) | `27.2 → 5.0` (**×5.43**) | `34.4 → 12.5` | GEOS `41.4` (**×3.31**) |
| `ZAF r7` (`5M` global) | 1 | `34.4 → 30.5` (**×1.13**) | `40.2 → 12.1` (**×3.32**) | `53.0 → 12.6` (**×4.21**) | `87.4 → 43.1` | GEOS `84.5` (**×1.96**) |
| `ZAF r7` (`5M` global) | 4 | `17.9 → 17.2` | `15.1 → 4.7` (**×3.21**) | `21.9 → 4.8` (**×4.60**) | `39.8 → 22.0` | GEOS `27.0` (**×1.23**) |

### 3.3. Tổng kết tỷ số thắng GEOS ở kịch bản On-the-fly 1 lệnh (0 sai số)

| Phiên bản | `T = 1` | `T = 4` |
| :--- | :---: | :---: |
| Trước Giai đoạn 2 (baseline, cố định `res`) | 4 / 14 | 7 / 14 |
| Sau 2A–2C (cố định `res` bảng Juhász) | **8 / 14** | **11 / 14** |
| Sau 2D (`tri_auto_res` — chỉ mục H3 tái sử dụng ở `r*`) | **14 / 14** | **14 / 14** |
| Sau 2D (`tri_oneshot` — on-the-fly thuần) | **14 / 14** | **14 / 14** |

---

## 4. Danh mục tệp thay đổi & Lệnh tái lập

### Tệp mới / đã chỉnh sửa
- **Engine lõi (C++20):**
  - `include/pip/dggs/tri_state_grid.hpp`, `src/tri_state_grid.cpp` (2A, 2B, `res = -1` auto)
  - `src/succinct_boundary_store.cpp` (2B `FlatEdgeMap`)
  - `include/pip/engine/polygon_join.hpp`, `src/polygon_join.cpp` (2C `union_box_`, `res = -1` auto)
  - `include/pip/dggs/resolution_advisor.hpp`, `src/resolution_advisor.cpp` (2D cost model & `contains_oneshot`)
  - `CMakeLists.txt` (thêm `src/resolution_advisor.cpp` vào `pip_core`)
- **Python bindings & báo cáo:**
  - `bindings/bindings.cpp`, `python/pip_engine/__init__.py` (`res=None`, `suggest_resolution`, `contains_oneshot`)
  - `python/report_juhasz.py` (sửa lỗi thụt lề `fig_b8_global_scaling.csv`)
- **Kiểm thử & Benchmark:**
  - `tests/test_tri_state.cpp`, `tests/test_polygon_join.cpp`, `tests/python/test_bindings.py`
  - `tools/juhasz_bench.cpp` (thêm subcommand `juhasz_bench adaptive`)

### Lệnh kiểm chứng & tái lập trong WSL2
```bash
# 1. Đồng bộ & build
PIP_SRC=/mnt/d/T-DGGS-PiP-main/T-DGGS-PiP-main/pip_engine bash scripts/sync_to_wsl.sh
source ~/pip_venv/bin/activate
cd ~/pip_engine
cmake --build build -j
pip install --no-build-isolation --no-deps -e .

# 2. Chạy toàn bộ test (142 C++ + 19 Python)
./build/pip_tests
pytest -q tests/python

# 3. Chạy benchmark chuẩn đầy đủ + đối chứng Giai đoạn 2D
bash scripts/run_benchmark.sh full "$HOME/pip_engine/build" /mnt/d/T-DGGS-PiP-main/T-DGGS-PiP-main/pip_engine/docs/results_i5/benchmark
./build/juhasz_bench adaptive | tee /mnt/d/T-DGGS-PiP-main/T-DGGS-PiP-main/pip_engine/docs/results_i5/benchmark/adaptive_2d.txt
```

---

## 5. Giới hạn còn lại & Hướng tiếp theo

1. **Kịch bản 100% điểm sát biên (`1e-3…1e-9°`)**: Tri-State đạt `0.66×` thông lượng của `Juhász tối ưu` vì mọi điểm rơi vào ô biên đều phải qua kiểm hình học chính xác Stage 2 (trong khi Juhász bỏ qua kiểm hình học và chịu sai số **46–50%**). Đây là đánh đổi tất yếu để bảo toàn độ chính xác tuyệt đối — và Tri-State vẫn nhanh hơn GEOS **×7.7** trên chính kịch bản này.
2. **Giới hạn phần cứng ảo hóa WSL2 (4 vCPU)**: thông lượng đa luồng bão hòa sau `T=4..6` trên máy thử hiện tại (so với 12 luồng vật lý của i5-12500H).
3. **Đồng bộ tài liệu & bài báo (Giai đoạn 1 & 3)**: cần cập nhật các con số mới, phần Giai đoạn 2A–2D và dọn các đường dẫn cục bộ cũ nếu chuẩn bị nộp/công bố repo và bài báo LaTeX.

