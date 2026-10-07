# Kế hoạch triển khai: Tri-State DGGS PiP Join Engine (H3, C++20, WSL)

> Tài liệu này thay thế bản "implementation suggest" cũ. Nó vừa là đặc tả kỹ thuật, vừa là kế hoạch theo pha, mỗi pha có **tiêu chí nghiệm thu** cụ thể. Không chuyển sang pha sau khi pha trước chưa qua nghiệm thu.

**Vai trò khi triển khai:** Expert C++20 Systems Engineer + Spatial Database Researcher.
**Bài báo gốc:** "Exact Algebraic Point-in-Polygon Joins via Tri-State Discrete Global Grids and Succinct Bitwise Boundary Encoding" (`docs/`), baseline: Juhász et al., SIGSPATIAL 2024 (`docs/Accelerating Point-in-Polygon Predicates via Algebraic.pdf`).

---

## 0. Quyết định đã chốt

| Hạng mục | Quyết định |
|---|---|
| DGGS | **H3** (uber/h3 v4.x, FetchContent). Dùng `libh3` làm **oracle** kiểm chứng encoder và làm baseline Juhász |
| Toolchain | **WSL2 Ubuntu 22.04/24.04**, g++-13 hoặc clang-17, CMake ≥ 3.25, Ninja |
| Vị trí repo | Build trong filesystem WSL (`~/pip_engine`), **không** build trên `/mnt/d` (chậm, sai timing benchmark). Giữ docs/data ở `d:\Code\T-DGGS-PiP`, đồng bộ qua `rsync`/git |
| Hình học đa giác | **Phẳng trong (lon, lat) độ**, giống GEOS/Natural Earth. Cạnh là đoạn thẳng trong (lon,lat). Đa giác cắt antimeridian/chứa cực phải được **tách trước** (ngoài phạm vi engine) |
| Ngữ nghĩa | Điểm **nằm trên biên được tính là inside** (đúng định nghĩa PiP trong bài báo: "bên trong hoặc trên biên") |
| SIMD | **Máy dev (AMD Ryzen 5 PRO 7530U, Zen 3) KHÔNG có AVX-512** (đã kiểm tra trong WSL: chỉ có avx2, bmi2, popcnt). Đường **AVX2 (4 double/lệnh, 2 lệnh cho 8 cạnh) là đường chạy và đo được**; scalar là đường tham chiếu; AVX-512 vẫn được viết đúng theo bài báo nhưng chỉ kiểm chứng **tính đúng** bằng Intel SDE (emulator), **không đo hiệu năng**. Chọn đường lúc chạy (runtime dispatch) |
| Phạm vi | **Chỉ hoàn thành phần nghiên cứu (Pha 0–6).** Extension DuckDB và mọi mở rộng khác nằm ngoài phạm vi cho đến khi Pha 0–6 nghiệm thu |
| Trực quan hóa | Pandas + Streamlit/Matplotlib/Seaborn. **Không dùng/nhắc PowerBI hay Tableau** |

Kiểm tra AVX-512: `grep -o 'avx512[a-z]*' /proc/cpuinfo | sort -u` (đã chạy trên máy này: không có kết quả). Hệ quả:
- Số liệu throughput/chu kỳ trong báo cáo là của **AVX2 và scalar**. Không được trích số AVX-512 của bài báo như thể đã tái hiện.
- Code AVX-512 vẫn phải **biên dịch được** (`-mavx512f -mavx512dq -mavx512bw`, TU riêng) và chạy đúng dưới **Intel SDE** (`sde64 -skx -- ./tests`) trong test; SDE chậm nên chỉ dùng cho kiểm tra tính đúng.
- Nếu sau này có máy Intel Xeon/Core có AVX-512 (hoặc Zen 4+), chỉ cần chạy lại benchmark, không cần sửa code.
- Kiến trúc kernel Stage 2 viết theo mẫu "8 cạnh/khối" để AVX2 (2×4) và AVX-512 (1×8) dùng chung logic padding và parity.

---

## 1. Đặc tả cần chốt (Pha 0, bắt buộc trước khi viết code)

Bài báo có một số chỗ sai hoặc thiếu. Phải xử lý như sau, ghi vào `docs/spec.md` và có test chứng minh.

### 1.1 Vị từ "exact" nghĩa là gì
- **Ground truth** = vị từ ray-casting scalar dùng `orient2d` chính xác (Shewchuk adaptive, hoặc `long double`/expansion), có quy tắc nửa mở `[x_start, x_end)` và quy tắc biên (on-boundary ⇒ true).
- Đường SIMD tính `y_eval = fma(m, px - x0, y0)` bằng double nên có sai số làm tròn. Mỗi lane có **bộ lọc an toàn**: nếu `|y_eval - py| ≤ tol` (tol suy ra từ cận sai số FMA, tỉ lệ với `|m|·|px−x0| + |y0| + |py|`) thì lane đó **rơi về đường scalar exact**. Như vậy kết quả khớp ground truth trên mọi điểm, kể cả điểm sát cạnh.
- **[Pha 4 hiện thực khác thiết kế này: mỗi lane dùng thẳng vị từ định hướng với bộ lọc tĩnh của Shewchuk trên đầu mút gốc, lane không chắc chắn rơi về `orient2d` chính xác; không còn mảng độ dốc M và không cần dung sai `tol` — xem `pip_engine/docs/spec.md` §8.2.]**
- Cạnh đứng: lưu `m = 0`, `x_start = x_end` ⇒ `mask_valid = 0`. **Bỏ phép quay ε = 1e-7** của bài báo (làm đổi hình học, và không cần vì quy tắc nửa mở đã xử lý cạnh đứng, `m = ∞` gây NaN).
- Đỉnh trùng điểm, cạnh nằm ngang, điểm đúng trên cạnh/đỉnh: có test riêng (mục 7).

### 1.2 Ray-casting trong ô biên chưa đủ — cần trạng thái "đỉnh ô"
Bài báo chỉ đếm giao cắt với các cạnh *trong ô*. Tia hướng lên từ p còn cắt cạnh ở ô phía trên, nên parity trong ô một mình không đủ. Thiết kế đề xuất:

- **[Đã chốt và kiểm chứng ở Pha 0 — xem `pip_engine/docs/spec.md` §2, `BBoxEdgeSet`.]** Phương án "clip cạnh + top_state" ban đầu bị loại vì clip và hoành độ giao cắt đều tạo số làm tròn, làm mất tính exact.
- Mỗi ô biên có **bbox trục song song** (nới δ, xem 1.4). Danh sách của ô chứa mọi cạnh có **bbox giao bbox ô**, lưu **nguyên tọa độ gốc** (không clip).
- Các cạnh còn lại hoặc nằm hẳn dưới ô (không đóng góp) hoặc hẳn trên ô; đóng góp của nhóm "trên" là hàm bậc thang `U(px) = u0 XOR parity(#{b ≤ px})` với `b` là các **tọa độ x đỉnh gốc** (không làm tròn). Kernel Stage 2 = slab 8 cạnh như bài báo + một phép `cmp + popcnt` trên mảng breakpoints. **[Pha 4: kho Fast mã hóa breakpoint thành cạnh giả nằm ngang nên kernel chỉ còn một loại dữ liệu — spec §8.3.]**
- Đã test: >100k điểm trên đa giác số nguyên với mọi trường hợp hòa, cùng đa giác 2000 đỉnh với điểm bám biên: khớp ground truth 100%.
- **Rủi ro breakpoints đã giải quyết ở Pha 1:** sau khi sắp xếp và triệt tiêu theo cặp giá trị bằng nhau, `#breakpoints ≤ 2K` (chứng minh trong `pip_engine/docs/spec.md` §2.4). Đo trên Natural Earth 10m: trung bình ≤ 0.58/ô, tối đa 5, chiếm ≤ 1.2% bộ nhớ ô biên; răng lược đối kháng 11,998 → 0. Điểm nghẽn bộ nhớ thật là bảng băm Cin và việc nhân bản cạnh qua nhiều ô.

### 1.3 Stage 1 (mặt nạ 64-bit) với ô lục giác
Lưới con 8×8 chuẩn hóa không xác định được trên hexagon. Chốt: **lưới con 8×8 được áp lên bbox của ô** (không phải lên hexagon).
- `M_in` bit k = 1 nếu hình chữ nhật con k nằm hoàn toàn trong đa giác; `M_out` bit k = 1 nếu nằm hoàn toàn ngoài (kiểm bằng test hình chữ nhật–đa giác chính xác, có nới `δ`). Điều kiện **không** phụ thuộc hexagon, nên vẫn đúng với mọi điểm được gán vào ô này.
- `idx = (v<<3)|u`, `u=⌊8·(px−xmin)/(xmax−xmin)⌋` (kẹp vào [0,7]).
- Tỉ lệ 88–92% trong bài báo là **giả thuyết cần đo**, không phải giả định. Báo cáo tỉ lệ thực đo được theo từng res.

### 1.4 Khác biệt giữa hexagon H3 (geodesic) và đa giác phẳng
Cạnh ô H3 là geodesic, còn Build coi ô là đa giác phẳng nối các đỉnh, nên có một sliver sai khác nhỏ. Để không sai:
- Tính **cận độ lệch** `δ(res)` giữa geodesic và dây cung trong (lon,lat) (đo bằng cách lấy mẫu `cellToBoundary` dày, nhân hệ số an toàn 2).
- Phân loại **bảo thủ**: ô chỉ là `Cin` nếu hexagon **nới δ** nằm hoàn toàn trong đa giác; `Cout` nếu hexagon nới δ không giao đa giác; còn lại là `Cbound`.

### 1.5 Encoder và "guard band"
- Bài báo nói sin bậc 7 đạt sai số < 1e-11 rad: **không đúng**. Sin bậc 7 trên [−π/4, π/4] chỉ đạt khoảng 1e-8–1e-7. Dùng đa thức **bậc 13 (hoặc 11)**, hệ số minimax (Remez) tự sinh bằng script Python/mpmath trong `tools/`.
- Phép cos và atan2/asin cũng phải được vector hóa (cos bằng đa thức chẵn riêng; atan2 bằng range-reduction + đa thức hữu tỉ/Chebyshev).
- Cody-Waite 3 phần (π/4 chia thành hằng hi/mid/lo) để giảm sai số khử miền.
- Số liệu "ô cách nhau ≈ 1e-6 rad ở res 15" trong bài sai: 0.5 m ≈ 8e-8 rad.
- **Guard band:** encoder tính cả tọa độ cục bộ trong ô; nếu điểm nằm cách biên ô nhỏ hơn `ε_enc` (cận sai số đo được) thì **gọi lại `latLngToCell` của libh3** cho điểm đó. Nhờ vậy cell ID khớp libh3 100% mà không phụ thuộc vào số liệu trong bài báo.
- Phạm vi hỗ trợ H3 của encoder tự viết: tất cả 122 ô base và các cấp res 0–15; ô ngũ giác được xử lý bằng bảng tra (nếu quá tốn công, chấp nhận fallback libh3 cho điểm thuộc ô ngũ giác, và ghi rõ trong báo cáo).

### 1.6 Phân loại Tri-State: sửa thuật toán Build
- **Rasterization biên:** *không* dùng Bresenham (không bảo toàn). Với mỗi cạnh, liệt kê các ô H3 mà đoạn thẳng giao với hexagon (đã nới δ), bằng thăm dò theo `gridPathCells`/`gridDisk` kết hợp test giao đoạn–đa giác chính xác. Mọi ô bị chạm (kể cả chỉ chạm góc) là `Cbound`.
- **Flood fill → gán nhãn thành phần liên thông:** các ô không biên được nhóm thành các thành phần liên thông (BFS qua `gridDisk(1)` không vượt `Cbound`). **Mỗi thành phần** được gán in/out bằng **một PiP exact trên tâm một ô đại diện**. Cách này xử lý được **lỗ (holes)** và **multipolygon**, điều mà flood-fill từ viền MBR trong bài báo làm sai.
- MBR là bbox lon/lat của đa giác; tập ô duyệt dùng `polygonToCells` với chế độ bao phủ chồng lấn (`CONTAINMENT_OVERLAPPING`) trên hình chữ nhật đó.

### 1.7 Chỉ mục tinh gọn
- **Jacobson chỉ cho Rank.** Select O(1) cần cấu trúc riêng: lấy mẫu vị trí bit 1 thứ `kS` + tìm trong khối bằng `pdep`/`tzcnt` (BMI2). Gọi tên đúng là "Rank/Select directory", không gọi là "Jacobson" cho Select.
- Cấp bù bộ nhớ **phải đo thật** (bits phụ trợ / L); bài báo hứa ≤ 0.05L, thực tế rank hai cấp thường 3–25% tùy tham số. Báo cáo con số đo được. Công thức `L·log2|C|` của bài báo không có nghĩa, bỏ.
- Cần ánh xạ `cell_id → k` (thứ tự ô biên): dùng **flat open-addressing hash** (không `std::unordered_map`), entry gói `{state:2 bit, k hoặc component id}` + polygon id. Hỗ trợ một ô là biên của nhiều đa giác bằng CSR danh sách.
- Với ablation: cài thêm **CSR offsets thuần** (mảng `uint32 offset[k]`) để so với bitvector.

### 1.8 Bố cục SoA (sửa số liệu bài báo)
- Năm mảng `X0, Y0, Xstart, Xend, M` (double) ⇒ **40 byte/cạnh**, không phải 32. Một lần nạp 8 cạnh chạm **5 cache line** (mỗi mảng một dòng).
- Mỗi ô biên được **pad về bội số của 8** cạnh với phần tử sentinel (`Xstart=+inf, Xend=-inf` ⇒ `mask_valid=0`) và căn 64B. Offset trong bitvector phải tính trên chỉ số **đã pad**.
- K > 8: vòng lặp `⌈K/8⌉` khối, XOR parity (công thức 18 của bài báo là đúng).

### 1.9 Join nhiều đa giác
Engine nhận M đa giác, trả về các cặp `(point_idx, polygon_id)`. Tra cứu `cell_id → danh sách (polygon_id, state, k)`. Điểm có thể thuộc nhiều đa giác chồng lấn. Benchmark chính dùng một đa giác lớn mỗi lượt (đúng các cấu hình của bài báo), nhưng API phải hỗ trợ M > 1.

---

## 2. Kiến trúc thư mục

```
pip_engine/
├── CMakeLists.txt
├── CMakePresets.json              # presets: release, release-avx512, asan, ubsan
├── README.md
├── docs/spec.md                   # đặc tả Pha 0 (mục 1)
├── include/pip/
│   ├── core/
│   │   ├── types.hpp              # CellId(uint64), Point, Polygon(rings, holes), Pair
│   │   ├── cpu_dispatch.hpp       # cpuid + chọn avx512/avx2/scalar lúc chạy
│   │   ├── simd_avx512.hpp        # wrapper: loadu, fmadd, cmp_mask, kand, popcnt
│   │   ├── simd_avx2.hpp
│   │   └── exact_predicates.hpp   # orient2d adaptive (Shewchuk) + ray-casting scalar ground truth
│   ├── dggs/
│   │   ├── h3_encoder.hpp         # encoder vector hóa (Cody-Waite + đa thức) + guard band + fallback libh3
│   │   ├── tri_state_grid.hpp     # Build: phân loại Cin/Cout/Cbound (mục 1.6) + bbox + M_in/M_out
│   │   └── delta_bound.hpp        # cận δ(res) geodesic vs phẳng
│   ├── index/
│   │   ├── succinct_bitvec.hpp    # BitVector + Rank/Select directory
│   │   ├── flat_soa.hpp           # SoA 5 mảng, pad 8, căn 64B
│   │   ├── cell_hash.hpp          # flat open-addressing hash cell_id → entry
│   │   └── csr_index.hpp          # biến thể CSR (ablation)
│   └── engine/
│       ├── juhasz_baseline.hpp    # baseline hash-join + luật đa số (libh3)
│       ├── rtree_baseline.hpp     # R-tree + ray-casting exact (Boost.Geometry/GEOS)
│       ├── scalar_slab_baseline.hpp
│       ├── tri_state_join.hpp     # pipeline 2 giai đoạn
│       └── metrics.hpp            # bộ đếm: điểm/giây, tỉ lệ Stage1, fallback, v.v.
├── src/                           # .cpp tương ứng; TU AVX-512 biên dịch riêng với -mavx512*
├── bindings/bindings.cpp          # pybind11 → module pip_engine
├── tests/                         # GoogleTest + property tests (mục 7)
├── tools/
│   ├── gen_poly_coeffs.py         # sinh hệ số Remez cho sin/cos/atan
│   └── make_datasets.py           # Natural Earth, OSM, điểm synthetic
├── benchmark/
│   ├── benchmark_main.cpp         # Google Benchmark
│   ├── ground_truth.cpp           # exact ground truth có tăng tốc / lấy mẫu
│   └── data_generator.cpp         # đa giác & điểm synthetic
├── python/
│   ├── pipeline.py                # ETL pandas → engine → DataFrame
│   ├── app.py                     # Streamlit
│   └── visualize_results.py
├── monitoring/
│   ├── docker-compose.yml
│   ├── prometheus/prometheus.yml
│   └── grafana/provisioning/{datasources,dashboards}/...
└── scripts/
    ├── setup_wsl.sh               # apt install + venv + kiểm tra AVX-512
    └── run_benchmarks.sh
```

---

## 3. Yêu cầu cốt lõi (tóm tắt so với bài báo)

1. **Encoder vector hóa:** phép chiếu mặt nhị thập diện (tích vô hướng 20 mặt bằng FMA, chọn mặt bằng `reduce_max`/blend), Cody-Waite 3 phần, đa thức bậc 13, **guard band + fallback libh3**. Kiểm chứng: 100M điểm ngẫu nhiên + tập điểm bám sát biên ô, cell ID khớp libh3 100%, báo cáo tỉ lệ fallback.
2. **Tri-State Build:** theo mục 1.6 (biên bảo toàn, thành phần liên thông, hỗ trợ lỗ).
3. **Succinct index + Flat SoA:** theo mục 1.7–1.8. `Select1(B,k)` O(1), trỏ vào offset trong SoA đã pad.
4. **Pipeline 2 giai đoạn:** hash lookup → `Cin`: true, `Cout`: false, `Cbound`: Stage 1 mặt nạ → Stage 2 SIMD (`loadu_pd`, `fmadd_pd`, `cmp_pd_mask`, `kand`, `popcnt`) kèm `top_state` (mục 1.2) và lane fallback exact (mục 1.1). Xử lý theo lô điểm; sắp xếp/nhóm theo cell nếu giúp cache (đo trước khi làm).
5. **Baseline:**
   - *Juhász:* đã đọc bài gốc (4 trang, 1 tác giả, SIGSPATIAL '26 demo; **không** phải "Juhász et al., SIGSPATIAL 2024" như bài Tri-State trích dẫn). Baseline của họ là polyfill mặc định của H3 (ô thuộc tập khi **tâm ô** nằm trong đa giác) rồi equi-join `pt.cell_id == poly.cell_id`. Không có "luật đa số" trong bài họ; đã cài đặt đúng theo quy tắc tâm ô (`juhasz_baseline.hpp`). Bài của họ chỉ báo số điểm "extra/missed", không báo FPR/FNR; số FPR/FNR trong đánh giá của ta là do ta tự tính.
   - *R-tree + ray-casting exact* (Boost.Geometry hoặc GEOS) — baseline bắt buộc của RQ1.
   - *Scalar slab clipping không lưới* — thay thế khả thi cho Simba (mã nguồn Simba không có sẵn); ghi rõ là "xấp xỉ Simba".
6. **Tách đóng góp encoder khỏi thuật toán:** chạy mỗi baseline với **cả hai** encoder (libh3 và encoder tự viết) để thấy phần tăng tốc do mã hóa và do cấu trúc dữ liệu.

---

## 4. Benchmark & đánh giá (RQ1–RQ4)

- **Tham số:** đỉnh đa giác {1K, 10K, 100K}; luồng điểm {1M, 10M, 100M}; res H3 {7…12} cho RQ2.
- **Dữ liệu:** synthetic (đa giác sao/fractal có lỗ) **và dữ liệu thật** — dùng ngay `data/natural_earth/*` (ne_10m countries, urban areas) đã có trong repo; điểm: phân phối đều, cụm Gaussian, và tập **điểm bám biên** (cách cạnh 1e-9…1e-3 độ) để thử đúng chỗ khó.
- **Chỉ số:** throughput (Mpts/s), chu kỳ/điểm (`rdtsc` với tần số cố định, ghi chú nếu có AVX-512 downclock), FPR, FNR, RAM (đo RSS và kích thước cấu trúc), tỉ lệ Stage 1 phân định, tỉ lệ lane fallback exact.
- **Ground truth khả thi:** 100M điểm × 100K đỉnh = ~1e13 phép tính, không chạy được đầy đủ. Quy ước:
  - ≤ 10M điểm: ground truth exact có tăng tốc (grid/bbox + `orient2d`).
  - 100M điểm: so khớp trên **mẫu 1M điểm ngẫu nhiên + toàn bộ điểm bám biên**; ghi rõ trong bảng kết quả.
- **FPR/FNR:** tính trên tất cả điểm có ground truth; Tri-State kỳ vọng 0/0 tuyệt đối. Với Juhász, báo cáo theo từng res.
- **RQ3 (bộ nhớ):** so Tri-State vs R-tree vs bảng băm DGGS thuần khi số đỉnh tăng.
- **RQ4 (ablation):** bật/tắt Stage 1, Stage 2 AVX-512 (vs AVX2 vs scalar), encoder vector hóa (vs libh3), bitvector (vs CSR).
- **Xuất `results.csv`** với schema cố định:
  `method, encoder, simd, res, n_vertices, n_points, throughput_mpts, cycles_per_point, fpr, fnr, ram_bytes, stage1_resolved_ratio, fallback_ratio, ground_truth_mode`.

---

## 5. Trực quan hóa (`python/visualize_results.py`)

Pandas xử lý `results.csv`, Streamlit (hoặc Matplotlib/Seaborn tĩnh). Hai biểu đồ bắt buộc:
1. **Bar chart throughput** (pts/s): Juhász vs Tri-State theo số đỉnh (1K/10K/100K).
2. **Grouped bar chart độ chính xác** (FPR & FNR): nêu bật sai số của Juhász so với 0% của Tri-State.

Biểu đồ phụ (nên có): throughput theo res, ablation (RQ4), RAM (RQ3).

---

## 6. Python binding, ETL, giám sát

- **`bindings/bindings.cpp` (pybind11):** nhận `numpy` (lon, lat) float64 liên tục, **không sao chép**, trả `numpy` mảng chỉ số/polygon id. Nhả GIL trong lúc join. Có API: `PolygonIndex.build(polygons, res)`, `.join(lon, lat) -> (pt_idx, poly_id)`, `.stats()` (bộ đếm từ `metrics.hpp`). Module tên `pip_engine`, cài bằng `pip install -e .` (scikit-build-core) trong WSL.
- **`python/pipeline.py`:** pandas đọc (CSV/Parquet), làm sạch (loại NaN, lon/lat ngoài miền, trùng lặp), chia batch cấu hình được, gọi engine, trả `DataFrame` đã join; xuất các metric Prometheus bằng `prometheus_client` (HTTP server cổng 8000): `pip_points_total`, `pip_throughput_mpts`, `pip_latency_seconds` (histogram theo batch), `pip_stage1_ratio`, `pip_fallback_ratio`, thời gian từng bước ETL (để thấy nút thắt cổ chai).
- **`python/app.py` (Streamlit):** bản đồ (pydeck hoặc folium) hiển thị đa giác, ô H3 theo trạng thái Cin/Cout/Cbound (màu khác nhau), điểm theo kết quả join; chọn đa giác, res, tải điểm; hiển thị chỉ số exactness so với ground truth.
- **`monitoring/docker-compose.yml`:** Prometheus + Grafana, kèm `prometheus.yml` (scrape `host.docker.internal:8000` — cấu hình `extra_hosts` cho Docker trong WSL), provisioning datasource và một dashboard JSON sẵn (throughput, latency p50/p95/p99, tỉ lệ Stage 1/fallback, thời gian từng bước).

---

## 7. Kiểm thử (GoogleTest + property test)

- **Encoder:** khớp `latLngToCell` 100% trên ≥ 1e8 điểm ngẫu nhiên và trên tập điểm bám biên ô; sai số đa thức so với `libm` trong ngưỡng đã công bố.
- **Rank/Select:** so với cài đặt ngây thơ trên bitvector ngẫu nhiên và các trường hợp đặc biệt (toàn 0, toàn 1, rỗng).
- **Predicate hình học:** điểm trên đỉnh, trên cạnh, cạnh đứng, cạnh ngang, đỉnh trùng, đa giác có lỗ, multipolygon, ô có K > 8, K không chia hết cho 8.
- **Property test:** với đa giác ngẫu nhiên và điểm ngẫu nhiên + điểm bám biên, `tri_state_join == ground_truth` trên **mọi** điểm; và đường AVX-512 == AVX2 == scalar.
- **Build:** phân loại Cin/Cout/Cbound khớp kiểm tra brute force trên đa giác nhỏ; không có ô biên bị sót (kiểm bằng lấy mẫu dày các điểm dọc cạnh).
- Chạy dưới ASan/UBSan.

---

## 8. Kế hoạch theo pha và tiêu chí nghiệm thu

| Pha | Nội dung | Nghiệm thu |
|---|---|---|
| **0** | Thiết lập WSL (`setup_wsl.sh`), CMake + FetchContent (h3, benchmark, gtest, pybind11), viết `docs/spec.md` theo mục 1, `exact_predicates` + ground truth scalar, `data_generator`, `delta_bound` | Build sạch bằng cả 2 compiler; ground truth khớp GEOS/shapely trên 1M điểm; spec có chứng minh/test cho `top_state` |
| **1** ✅ | Lõi scalar đúng: Build Tri-State (1.6), hash, Stage 1 + Stage 2 **scalar**, baseline Juhász (libh3). *R-tree/GEOS baseline chuyển sang Pha 5 (cần cho RQ1, không cần để kiểm đúng).* | **Đạt:** 24 test pass (g++-13 và clang-17); Tri-State FPR=FNR=0 và 0 BoxViolation trên 10 đa giác Natural Earth thật (VNM, NOR, IDN, CHL, CAN, RUS, USA) ở res 6–9, gồm điểm bám biên và đa giác cắt antimeridian (đường Fallback); Juhász FPR/FNR > 0 (điểm đều: FNR 0.13%–2.1%, FPR 0.004%–1.1%; điểm bám biên: ~45%). Breakpoints: xem spec §2.4 |
| **2** ✅ | Encoder vector hóa (Cody-Waite + đa thức Chebyshev bậc 13/14 + guard band + fallback libh3), kèm bản ghép chữ số số nguyên thuần (phát sinh từ phát hiện nút thắt) | **Đạt:** 35 test pass (g++-13, clang-17; encoder dưới ASan/UBSan sạch). Khớp libh3 **0 lệch** trên hơn 70M phép so khớp cell id (11.5M trong test đơn vị ở res 0–15: ngẫu nhiên, sát biên ô/mặt/tâm mặt, cực, antimeridian, ô ngũ giác, đầu vào không hợp lệ; 60M trong benchmark ở res 3/6/9/12/15) và 6.0M phép ghép chữ số. `sincos` sai số 1.53 ulp; biên an toàn của guard band 16× (gần tâm mặt) / 25–31× (xa tâm mặt). Fallback: 0 đến res 11, 7e-7 ở res 15. **Tăng tốc encode 8.4–9.4×** so với `latLngToCell` (6–18 Mpts/s, AVX2); riêng phần lượng giác+chiếu nhanh 17–21×; đầu-cuối Tri-State 4.3–5.2×. Chi tiết: `pip_engine/docs/spec.md` §6 |
| **3** ✅ | Succinct index (Rank/Select) + SoA pad + CSR biến thể; **bảng khối chữ số H3** thay bảng băm Cin; danh sách cạnh giao-chính-xác | **Đạt:** 46 test pass (g++, clang; thành phần mới sạch dưới ASan/UBSan). Rank/Select khớp ngây thơ ở mọi i/k; phụ trợ thực **2.1–3.5%** (< 5% bài hứa), 2.5–3.0% trên chỉ mục thật. Kết quả join không đổi (0 lệch ground truth ở cả 4 bố cục; số ô Cin/Cbound trùng Pha 1). **Bộ nhớ giảm 2.6–9.9×** (Canada res 8: 449.7 → 45.4 MB; bảng ô Cin 402.7 → 15.8 MB, 14–26×); dựng nhanh hơn 2.8–4.5×; thông lượng đầu-cuối 1.5–2.0× so với Pha 2. Phát hiện: offset Rank/Select chỉ 0.2–0.3% bộ nhớ và chậm hơn CSR 12–72% ở Stage 2; đệm 8 khe làm mảng cạnh phình 2–5.7×. Chi tiết: `pip_engine/docs/spec.md` §7 |
| **4** ✅ | SIMD: AVX2 (đo được) + AVX-512 (kiểm đúng bằng SDE) + runtime dispatch + lane fallback exact; **vector hóa vòng lặp chữ số H3 theo nhiều điểm** (đang chiếm 70–85% thời gian encode, ~8 ns/cấp) và tối ưu kernel chọn mặt (gather); **Stage 2 trên SoA với tải có mặt nạ** (không cần đệm); **nhúng ≤ 2 cạnh vào bản ghi ô** (~85–90% ô có K ≤ 2) và thu nhỏ `BoundaryRec` để bỏ 4 lần trượt cache/truy vấn (xem spec §7.8) | **Đạt:** 61/61 test pass với g++-13 **và clang-17**; **24 test pass dưới Intel SDE `-skx` (AVX-512F/DQ/BW/VL)**, gồm tổ hợp 60 cấu hình × ~1500 điểm (bố cục × mức SIMD × chế độ lô × encoder × Stage 1) bằng ground truth; ASan + UBSan sạch trên **toàn bộ** 61 test. Ba đường (scalar, AVX2, AVX-512 qua SDE) cho kết quả **giống hệt**; **0 điểm lệch ground truth** ở 10 đa giác/độ phân giải × 11 cấu hình × 2 khối lượng, đa giác sao 100K đỉnh res 7–10 (K̄ tới 702) và 14 cấu hình Stage 1. **Đo trên máy thật (AVX2, một luồng, mọi đường cơ sở đo trong cùng phiên):** encoder **54–73 ns/điểm = 19–40× libh3, 2.0–4.5× encoder Pha 2, 2.8–3.4× scalar + FMA công bằng**; kernel Stage 2 AVX2 nhanh hơn bộ lọc scalar 1.5–2.1× (biên thật) … 3.2–6.5× (xấu nhất), 7–12× so với `orient2d` mỗi cạnh của Pha 3 (xấu nhất); bảng khối nhóm-16 + thẻ 16 bit nhanh 1.9–3.3× và nhỏ hơn 17%; đầu-cuối **2.3–3.0× (điểm đều) và 2.3–3.6× (điểm bám biên) so với cấu hình Pha 3**, nhưng scalar + FMA → AVX2 chỉ **2.2–2.6× / 1.7–2.0×** (phần còn lại — bảng khối, bộ nhớ, nhánh — không phụ thuộc SIMD); chế độ K lớn (100K đỉnh): 2.1–3.7× so với Pha 3 và tới 3.3–3.4× so với scalar + FMA ở K̄ = 702. Phát hiện: bỏ được mảng độ dốc M (−20% mảng cạnh); Stage 1 tái hiện 88–92% chỉ ở ô ≤ 2 cạnh (87.5–96.3%), **sụp đổ theo K** (≤ 5% khi K > 64) và làm chậm 25–56% ở ô ≤ 2 cạnh ⇒ `Stage1Mode::Auto`; hai lỗi đo (ODR giữa TU có cờ khác nhau; đường scalar ngây thơ) từng làm tăng tốc SIMD trông gấp ~3×. **AVX-512 mới kiểm đúng, chưa đo hiệu năng (Pha 5b).** Chi tiết: `pip_engine/docs/spec.md` §8; nhật ký: `pip_engine/docs/results/phase4_*` |
| **5** ✅ | Benchmark đủ RQ1–RQ4 trên máy dev (scalar + AVX2), xuất `results.csv`, hai biểu đồ bắt buộc — gồm baseline GEOS 3.13.1 / R-tree / slab (≈ Simba), đa giác fractal 1K–300K đỉnh + 7 nước Natural Earth, thời gian dựng chỉ mục, biến thể Tri-State toàn vô hướng | **Đạt:** `docs/results/results.csv` 640 hàng, **14 cột bắt buộc đúng thứ tự** + 14 cột mở rộng (cần vì schema thiếu cột khối lượng điểm: `workload`, `polygon`, `fp/fn`, `vs_geos_mismatch`, `canary_ghz`…), mọi hàng ghi `ground_truth_mode` (`exact_all`; `exact_sample1M` ở 100M điểm); **0 điểm sai và 0 điểm khác GEOS ở mọi phương pháp exact**; hai biểu đồ bắt buộc + 5 biểu đồ phụ (nền sáng / tối / họa tiết, bảng CSV đi kèm, `summary.md`) tái tạo bằng `scripts/run_phase5_bench.sh full` (32 phút) + `scripts/make_figures.sh` (52 s); 70/70 test với g++-13, clang-17 và ASan/UBSan sạch. **Kết quả (AVX2, một luồng, lõi ≈ 3.95 GHz; spec §9):** Tri-State 24–27 Mpts/s, phẳng theo số đỉnh và số điểm; ÷GEOS 3.5–7.5×, ÷R-tree 3.7–25.8×, ÷slab (≈ Simba) 1.2–4.6× (1K→100K đỉnh), nhưng chỉ 1.0–1.1× so với Juhász ở điểm đều và 0.16–0.79× ở điểm bám biên (Juhász sai 37–62% ở mọi res); lợi thế chủ yếu đến từ encoder vector hóa (với libh3 Tri-State chỉ 1.27 Mpts/s, chậm hơn GEOS 2.6–6.2×); bộ nhớ không nhỏ hơn R-tree, Rank/Select ≤ 4% so với CSR; Stage 1 trong nhiễu. Sự cố đã xử lý: xung nhịp lõi đổi 2↔4 GHz giữa phiên (thêm `canary_ghz`, chạy lại một lần duy nhất; bản 2 GHz lưu ở `docs/results/archive/`) và điểm ngoài miền lon/lat trong bộ sinh (đã sửa + test). Còn lại: AVX-512 thật (5b) |
| **5b** ✅ | **Benchmark AVX-512 trên cloud:** thuê instance Intel AVX-512 vài giờ (ưu tiên AWS c6i/m6i, Xeon Platinum 8375C như bài báo; hoặc c7i/GCP C3), chạy lại benchmark, bổ sung dòng `simd=avx512` vào `results.csv` | Kiểm tra `/proc/cpuinfo` có `avx512f/dq/bw`; kết quả AVX-512 == AVX2 == scalar; ghi rõ loại instance, tần số, kernel trong báo cáo; tắt instance ngay sau khi chạy xong. **Đạt (2026-10-04, spec §10):** AWS `c7i.xlarge` = Xeon Platinum 8488C (Sapphire Rapids, **không phải** 8375C), cờ AVX-512 đầy đủ; 70/70 test pass chạy thật trên AVX-512; 746 hàng, 0 FP/FN, 0 khác GEOS; xung nhịp lõi 3.29–3.46 GHz (dao động 5.2%). Tri-State AVX-512 27.8–30.3 Mpts/s = **1.33–1.37× AVX2** và 3.3–3.4× vô hướng; mức tăng đến từ **encoder** (1.32–1.38×), Stage 2 AVX-512 / AVX2 chỉ 0.99–1.12×. Thứ hạng so với baseline không đổi (÷GEOS 3.9–9.7×, ÷R-tree 4.9–33×, ÷slab 1.2–4.9×; ≈ Juhász ở điểm đều). **Khác kế hoạch:** kết quả ở `docs/results/avx512_c7i/` (không trộn vào `results.csv` vì khác máy); chưa dùng c6i (8375C); **chưa ghi phiên bản kernel**. Đã terminate instance và xóa toàn bộ hạ tầng (VPC, SG, key…), kiểm tra lại không còn tài nguyên; chi phí ước tính ≈ 0.3 USD. **Bổ sung (2026-10-05, spec §10.9): chạy thêm trên c6i.xlarge = Xeon Platinum 8375C (Ice Lake, đúng CPU của kế hoạch), có ghi kernel 7.0.0-1013-aws**: 70/70 test, 746 hàng, 0 FP/FN, xung nhịp dao động 0.4%; AVX-512 ÷ AVX2 1.27–1.31× (vẫn chỉ nhờ encoder; Stage 2 1.00–1.09×), thứ hạng baseline không đổi; kết quả ở `docs/results/avx512_c6i/`; hạ tầng đã xóa, ≈ 0.16 USD |
| **6** ✅ | pybind11, `pipeline.py`, `app.py`, `docker-compose` + Grafana | `import pip_engine` chạy; pipeline xử lý được file mẫu; Grafana hiển thị metric thời gian thực. **Đạt (2026-10-05, spec §11):** module `pip_engine` (pybind11 + scikit-build-core, `pip install -e .`): `PolygonIndex.build/join/contains/stats/cells`, lon/lat float64 liên tục không sao chép, kết quả không sao chép, GIL nhả (4 luồng ×3.17); lõi C++ mới `PolygonJoin` (join nhiều đa giác: lọc hộp bao lưới 1°, mã hóa H3 một lần/điểm, `contains_batch_cells`; bộ đếm `metrics.hpp`, thống kê mẫu 1/32 kèm tự kiểm tra). `pipeline.py`: CSV/Parquet → làm sạch (NaN, ngoài miền, trùng lặp) → lô → join → DataFrame → ghi; 14 metric Prometheus (`pip_points_total`, `pip_throughput_mpts`, `pip_latency_seconds`, `pip_stage1_ratio`, `pip_fallback_ratio`, thời gian từng bước ETL và từng bước engine…); file mẫu 2M dòng (16 000 dòng lỗi cố ý) chạy hết 3.4 s, join chỉ 0.13 s. `app.py` (Streamlit + pydeck): ô Cin/Cbound, điểm theo kết quả, FP/FN Tri-State và Juhász so với ground truth. `monitoring/` (Prometheus v3.5 + Grafana 12.1, datasource + dashboard 10 panel cấp sẵn): đã kiểm qua HTTP API — target up, cả 10 panel có số liệu sống. Hiệu năng (máy dev AVX2): một đa giác 14.4 Mpts/s = 69% đường C++ trực tiếp; ASEAN 11 nước 15.2; 242 nước 7.0 Mpts/s. Kiểm chứng: 74/74 test C++ (g++, clang, ASan/UBSan 0 báo cáo) + 15/15 pytest. **Chưa làm:** đa luồng bên trong engine; xem app bằng trình duyệt (chỉ kiểm bằng AppTest + health) |
| ~~7~~ | *Ngoài phạm vi hiện tại:* extension DuckDB (contribution 5 của bài). Chỉ xem xét sau khi Pha 0–6 nghiệm thu và được yêu cầu | — |

---

## 9. Rủi ro và cách xử lý

| Rủi ro | Xử lý |
|---|---|
| Máy dev không có AVX-512 (xác nhận: Ryzen 5 PRO 7530U) | Đường chính là AVX2; AVX-512 kiểm đúng bằng Intel SDE; không báo cáo số hiệu năng AVX-512 **từ máy dev**; nêu rõ hạn chế này trong phần đánh giá. *(Cập nhật Pha 5b: số AVX-512 đã đo riêng trên Xeon 8488C ở spec §10; chỉ so tỉ số trong cùng phiên, không so tuyệt đối giữa hai máy hay với bài báo.)* |
| Encoder tự viết không khớp libh3 ở một số cạnh/ô ngũ giác | Guard band + fallback libh3 (1.5); báo cáo tỉ lệ fallback |
| `top_state` quá phức tạp | **Đã giải quyết:** `BBoxEdgeSet` (Pha 0–1) thay `top_state`; ở Pha 4 breakpoint được mã hóa thành cạnh giả nằm ngang trong kho Fast (spec §8.3), không còn mảng breakpoint riêng |
| Số liệu bài báo (88–92% Stage 1, "1 chu kỳ", 4–6× encoder) không tái hiện | Báo cáo số đo thực; coi các con số trong bài là giả thuyết cần kiểm chứng |
| Ground truth đầy đủ ở 100M điểm quá tốn | Lấy mẫu có quy ước (mục 4) |
| Hiệu năng sai do build trên `/mnt/d` | Luôn build/benchmark trong `~/pip_engine` |
