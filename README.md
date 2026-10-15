# Join điểm-trong-đa-giác chính xác trên lưới H3 ba trạng thái

Đây là bản cài đặt bằng C++20 của bài báo *Exact Algebraic Point-in-Polygon Joins via Tri-State Discrete Global Grids and
Succinct Bitwise Boundary Encoding*.

Bài toán: có hàng triệu điểm (lon, lat) và một hoặc nhiều đa giác, cần biết điểm nào nằm trong đa giác nào. Kết quả phải đúng với
mọi điểm, kể cả điểm nằm ngay trên cạnh hay trên đỉnh, và phải chạy nhanh hơn các thư viện hình học hay dùng.

Ngoài phần lõi C++, repo còn có module Python, một pipeline ETL gắn Prometheus/Grafana, một dashboard Streamlit (bản đồ + so sánh theo kiểu demo của Juhász), và một bộ
benchmark chạy bằng một lệnh để so với cách làm của Juhász, GEOS và slab SIMD.

## Kết quả

Đo trên laptop AMD Ryzen 5 PRO 7530U (AVX2, WSL2) với 7 quốc gia lấy từ Natural Earth. Số liệu chi tiết xem ở
[`docs/results/benchmark/README.md`](docs/results/benchmark/README.md).

- Không sai điểm nào trong 547 triệu điểm đã đo. Cách của Juhász sai 0.008–0.2% với điểm rải đều và 46–50% với điểm sát biên.
- Nhanh hơn GEOS PreparedGeometry 2.5–15.5 lần (trung vị 8.9 lần) và nhanh hơn slab SIMD 2.3–13.1 lần (trung vị 3.8 lần), chạy một luồng.
- So với Juhász: với điểm rải đều thì nhanh hơn khoảng 1.8 lần (trung vị). Với điểm sát biên thì gần ngang nhau (trung vị 1.22 lần), nhưng Juhász trả lời sai gần nửa số điểm.
- Chạy 12 luồng được 167 triệu điểm/giây, gấp 5.9 lần chạy một luồng.
- Lưới thô phân cấp (§17, bật mặc định, thêm sau các số trên): với điểm rải đều, nhanh hơn khoảng 3 lần khi chạy một luồng (benchmark chuẩn cắm sạc 4.04 GHz, 7 quốc gia: 2.6–4.2 lần, trung vị 3.19 lần; Tri-State 28.8 → 85.0 Mpts/s, nhanh hơn Juhász 5.5 lần và GEOS 25 lần ở điểm đều; 12 luồng 167 → 452 Mpts/s), vì điểm nằm sâu trong vùng đồng nhất được trả lời ngay từ một lượt float32 rẻ, không cần mã hóa H3 đầy đủ. Điểm sát biên không đổi (trung vị 0.97 lần), nên chỗ yếu so với Juhász ở USA, RUS, CAN trên điểm sát biên vẫn còn. Kết quả giống hệt (0 điểm khác trên 104 triệu điểm so sánh). Chi tiết ở spec §17.7; các số khác ở trên là Tri-State phẳng (§16.8).
- Dựng chỉ mục song song (§18, tùy chọn `TriStateOptions::build_threads`, mặc định 1 luồng): thời gian dựng giảm 3.2–4.8 lần với 12 luồng (CAN res 8: 2.6 s → 0.71 s; NOR res 9: 1.47 s → 0.37 s; London res 10: 66 → 18 ms), chỉ mục thu được giống hệt từng khối và từng ô biên. Kiểm bằng 4 test mới, ThreadSanitizer sạch.
- Hộp ô chứng minh được thay cho δ(res) ước lượng, và điểm có tọa độ ngoài miền được xét đúng như tọa độ phẳng (§19). Lượt benchmark chuẩn mới nhất (15/10/2026, sau §19) không chậm đi: Tri-State một luồng 87.4 Mpts/s điểm đều và 16.2 điểm sát biên (trung vị 7 quốc gia), 0 điểm sai trên 547 triệu điểm (spec §19.7). Lượt chuẩn sau §20 (engine không đổi) cho 83.9 / 15.9 Mpts/s, nằm trong nhiễu giữa các lượt (spec §20.5).
- Đo theo cách của bài Juhász thì có hai trường hợp:
  - Chỉ mục đã dựng sẵn: Tri-State nhanh hơn GEOS ở cả 14 cấu hình.
  - Mỗi truy vấn phải dựng chỉ mục lại từ đầu (on-the-fly): tính tách pha như bài (mã hóa mọi điểm + dựng + join), GEOS nhanh hơn ở 12/14 cấu hình. Tính theo cách gọi engine thật (dựng + một lệnh `contains_batch`, lưới thô loại điểm ở xa trước khi mã hóa), GEOS chỉ còn nhanh hơn ở 8–9/14 cấu hình khi chạy một luồng (cấu hình BRA res 6, 5M điểm hòa trong nhiễu) và 5/14 khi chạy 12 luồng với bộ dựng song song (§20.1, §21.5). Chỗ còn thua là khi có quá ít điểm để bù thời gian dựng chỉ mục.
- Phần «succinct» của bài nằm trên đường chính (§21): kho ô biên mặc định chỉ giữ bản ghi 32 byte trỏ vào bảng cạnh dùng chung (mỗi cạnh lưu một lần). Bộ nhớ Tri-State giảm 1.5–2.3 lần (CAN 47.3 → 26.5 MB, NOR 26.5 → 11.7 MB), nhỏ hơn cả bố cục Compact bám đúng dạng Rank/Select của bài, mà tốc độ điểm đều, thời gian dựng và điểm sát biên ở res mịn không đổi. Cái giá: điểm sát biên ở res thô (USA, RUS res 6) chậm thêm khoảng 15–19%; bố cục Fast vẫn có cho ai cần tốc độ tối đa. Lượt benchmark chuẩn sau §21: 0 điểm sai, điểm đều 84.9 Mpts/s, điểm sát biên 13.5 Mpts/s (trung vị 7 nước, spec §21.5).
- Đã thử thu hẹp khoảng cách với Juhász trên điểm sát biên ở USA/RUS (§20.2–20.3): chia ô biên nhỏ hơn bằng lưới con hoặc dựng ở res mịn hơn đều không nhanh hơn. Phần chênh là chi phí của phép kiểm chính xác, đúng phần Juhász bỏ qua (Juhász sai ~50% số điểm sát biên).

## Cách hoạt động

Vùng dữ liệu được phủ bằng các ô lục giác H3 ở một độ phân giải (res). Lúc dựng chỉ mục, mỗi ô được xếp vào một trong ba loại:

- Cin: ô nằm hẳn bên trong đa giác. Điểm nào rơi vào ô này thì chắc chắn nằm trong, không cần tính gì thêm.
- Cout: ô nằm hẳn bên ngoài. Loại này không cần lưu; điểm rơi vào đây là nằm ngoài.
- Cbound: ô bị đường biên cắt qua. Ô này giữ lại các cạnh của đa giác đi qua nó để xét từng điểm.

Cạnh của ô H3 là cung tròn lớn, trong khi đa giác được coi là phẳng trong hệ (lon, lat). Vì vậy mỗi ô được xếp loại theo một hộp
(lon, lat) chắc chắn bao trọn vùng ô: khoảng kinh độ của các đỉnh, cộng độ phồng vĩ độ của từng cạnh tính bằng một cận chứng minh được
(§19; trước đây là một độ nới δ(res) chung ước lượng bằng lấy mẫu).

Khi truy vấn, mỗi điểm đi qua các bước sau:

1. Lưới thô (§17): một lượt float32 tính ô res−2 (một khối) của điểm. Nếu cả 7 khối quanh ô đó đều vắng (hoặc đều đầy) thì điểm chắc chắn nằm ngoài (hoặc trong) và có kết quả luôn. Điểm còn lại đi tiếp.
2. Tính mã ô H3 của điểm bằng encoder vector hóa (AVX2).
3. Tra mã ô trong bảng. Nếu là Cin hoặc Cout thì có kết quả luôn.
4. Nếu là Cbound, thử mặt nạ 8×8 trong hộp bao của ô (Stage 1). Phần lớn điểm rải đều được quyết định ở bước này.
5. Nếu chưa quyết định được, đếm số cạnh mà tia +y từ điểm cắt qua (Stage 2, chạy SIMD).
6. Với vài điểm nằm quá sát cạnh, dùng `orient2d` chính xác của Shewchuk để không bị sai do làm tròn.

Một số chỗ làm khác bài báo (giải thích và chứng minh trong [`docs/spec.md`](docs/spec.md)):

- Ở ô biên, dùng `BBoxEdgeSet` thay vì cắt cạnh theo ô. Không cắt cạnh thì không sinh tọa độ mới, nên không có sai số làm tròn (§2).
- Encoder H3 tự viết cho ra mã ô giống hệt `latLngToCell` của libh3 nhưng nhanh hơn 23–32 lần (§6, §15).
- Bố cục bộ nhớ khác: bảng theo khối chữ số thay cho bảng băm từng ô (chỉ số ô biên là rank trên bitvector ô biên: `rank_base + popcount`), xử lý theo lô có prefetch (§7–§8). Kho ô biên mặc định là bố cục Succinct (§21): mỗi ô biên chỉ còn bản ghi 32 byte trỏ vào một bảng cạnh dùng chung, mỗi cạnh của đa giác lưu đúng một lần. Bố cục Fast (bản ghi 128 byte, nhanh nhất) và Compact (đúng dạng Rank/Select của bài) vẫn giữ làm tùy chọn.
- Các tối ưu thêm sau bài báo: đường dự phòng chính xác rẻ hơn, chia nhỏ ô biên có nhiều cạnh, kernel quét lai, LTO, chạy nhiều luồng (§12, §14); dựng chỉ mục nhanh hơn ×2–3.5 (bỏ bước ước lượng δ lúc dựng, loang vùng trong theo khối, §16).
- Tri-State phân cấp (§17): thêm một mức thô ở khối (ô res−2), cùng ý với S2 (tập ô nhiều cấp), ACT (Kipf và cộng sự, EDBT 2020) và lưới trong / ngoài / biên của Žalik–Kolingerová. Tính đúng chứng minh từ cấu trúc aperture-7 của H3 và kiểm trên hàng triệu điểm với libh3; tắt bằng `TriStateOptions::coarse = false`.

## Cấu trúc thư mục

| Đường dẫn | Nội dung |
|---|---|
| `include/pip/core/` | Kiểu dữ liệu, `orient2d`, `BBoxEdgeSet`, SIMD, `parallel_chunks` |
| `include/pip/dggs/`, `src/` | Encoder H3, hộp ô (`delta_bound`), `TriStateIndex` (dựng chỉ mục và truy vấn) |
| `include/pip/index/` | Bảng ô, kho ô biên, bitvector Rank/Select, kernel Stage 2 |
| `include/pip/engine/` | `PolygonJoin` cho nhiều đa giác, và các cách làm khác để so sánh: Juhász, GEOS, slab, R-tree |
| `bindings/` | Module pybind11 `pip_engine._core` |
| `python/pip_engine/` | Gói Python và các hàm đọc đa giác (shapefile, GeoJSON, shapely, txt) |
| `python/pipeline.py`, `python/app.py` | Pipeline ETL và dashboard Streamlit (5 kịch bản, xem mục «Pipeline, app và giám sát») |
| `python/report_*.py`, `visualize_results.py`, `visualize_rerun.py` | Vẽ biểu đồ và viết báo cáo benchmark. Hai file `visualize_*` chứa phần định dạng biểu đồ mà các file report dùng lại |
| `python/summarize_*.py`, `visualize_avx512.py` | Script tổng hợp của các thí nghiệm cũ (§10, §12, §14). Dữ liệu của chúng nằm trong `docs/results/history.zip` |
| `tools/` | Chương trình đo (`phase5_bench`, `juhasz_bench`, các `*_probe`), script xuất dữ liệu Natural Earth, script sinh bảng hằng số cho encoder |
| `benchmark/` | Sinh dữ liệu điểm để đo |
| `tests/` | Test C++ (GoogleTest) và test Python (pytest) |
| `scripts/` | Cài đặt, đồng bộ sang WSL, chạy benchmark, chạy kiểm tra |
| `monitoring/` | Docker Compose cho Prometheus và Grafana |
| `docs/spec.md` | Ghi chép kỹ thuật đầy đủ, mỗi giai đoạn một mục (§1–§21) |
| `docs/results/` | Kết quả cuối (`benchmark/`) và dữ liệu cũ (`history.zip`) |

Trong thư mục cha `T-DGGS-PiP/` có thêm: `data/natural_earth/` (shapefile gốc), `docs/` (file PDF bài báo và kế hoạch làm),
`pip_engine_rs/` (bản viết lại bằng Rust để thử, không liên quan tới bản C++).

## Cài đặt

Dự án build và chạy trong WSL2 (Ubuntu 22.04 hoặc 24.04). Code gốc để trên ổ Windows, khi build thì chép sang `~/pip_engine`
vì build hay đo trực tiếp trên `/mnt/d` vừa chậm vừa làm số đo kém tin cậy.

Cần có: CPU hỗ trợ AVX2 (nếu có AVX-512 thì chương trình tự dùng), `g++-13`, `git`, Python 3.10 trở lên. libh3 4.1, GEOS 3.13
và GoogleTest do CMake tự tải về.

```bash
bash scripts/setup_wsl.sh                 # tạo ~/pip_venv, cài cmake, ninja, pybind11, numpy, pandas, shapely
bash scripts/sync_to_wsl.sh               # chép /mnt/d/Code/T-DGGS-PiP/pip_engine sang ~/pip_engine
source ~/pip_venv/bin/activate            # phải có bước này, vì cmake chỉ được cài trong venv
cd ~/pip_engine
cmake -S . -B build -G Ninja -DCMAKE_CXX_COMPILER=g++-13 -DCMAKE_C_COMPILER=gcc-13
cmake --build build -j
```

Các tùy chọn CMake:

| Tùy chọn | Mặc định | Ý nghĩa |
|---|---|---|
| `PIP_ENABLE_LTO` | ON | Bật LTO khi build Release |
| `PIP_WITH_GEOS` | ON | Build kèm GEOS để so sánh |
| `PIP_BUILD_TESTS` | ON | Build test C++ |
| `PIP_ENABLE_SANITIZERS` | OFF | Bật ASan và UBSan |
| `PIP_BUILD_PYTHON` | OFF | Build module Python. Thường không cần bật tay vì `pip install` tự lo |

Cài module Python:

```bash
pip install --no-build-isolation -e .          # chỉ build module, không kèm GEOS và test
pip install -e ".[pipeline,app,test]"          # cài thêm thư viện cho pipeline, app và test
```

Các chương trình đo đọc đa giác từ `~/pip_data/<MÃ>.txt`. File có dạng: dòng đầu là số vòng, sau đó mỗi vòng gồm một dòng số đỉnh
và các dòng `lon lat`. Tạo các file này bằng:

```bash
python tools/export_ne.py --shp ../data/natural_earth/ne_10m/ne_10m_admin_0_countries.shp --out ~/pip_data \
    VNM NOR IDN CHL USA RUS CAN BRA ZAF
python tools/export_ne.py --shp ../data/natural_earth/urban/ne_10m_urban_areas.shp --out ~/pip_data \
    --at=-0.1276,51.5072 --name LON_URBAN
```

## Cách dùng

C++, một đa giác:

```cpp
#include "pip/dggs/tri_state_grid.hpp"

pip::Polygon poly = load_polygon_txt("VNM.txt");               // hàm trong tools/polygon_io.hpp
auto idx = pip::TriStateIndex::build(poly, /*res=*/9);
std::vector<std::uint8_t> out(n);
idx.contains_batch(lon, lat, n, out.data());                    // out[i] = 1 nếu điểm i nằm trong
idx.contains_batch_mt(lon, lat, n, out.data(), /*threads=*/0);  // như trên nhưng dùng mọi luồng, kết quả giống hệt
```

Đa giác có nhiều vòng được xét theo quy tắc chẵn-lẻ, nên lỗ và đa giác nhiều mảnh đều xử lý được. Khi cần join với nhiều đa giác
thì dùng `pip::PolygonJoin` (`include/pip/engine/polygon_join.hpp`). Lớp này lọc điểm theo hộp bao, tính mã ô H3 cho mỗi điểm một
lần, rồi trả về các cặp (điểm, đa giác).

Python:

```python
import pip_engine as pe
polys, names = pe.load_natural_earth("ne_50m_admin_0_countries.shp", ["VNM", "THA"])
idx = pe.PolygonIndex.build(polys, res=8, names=names)
pt_idx, poly_id = idx.join(lon, lat)      # lon, lat là mảng numpy float64; không bị sao chép
idx.stats()                               # số điểm, số cặp, thời gian từng bước...
```

Muốn so kết quả trên một đa giác thì gọi `idx.contains(i, lon, lat, method=...)` với `method` là `"tristate"` (mặc định),
`"exact"` (tính trực tiếp, dùng làm đáp án chuẩn) hoặc `"juhasz"` (cách xấp xỉ của Juhász). Danh sách hàm đầy đủ ở spec §11.2.

Pipeline, app và giám sát:

```bash
python python/pipeline.py make-sample --out ~/pip_phase6/sample_points.parquet --n 2000000
python python/pipeline.py run --points ~/pip_phase6/sample_points.parquet --res 8 --out joined.parquet
streamlit run python/app.py               # dashboard kiểu Juhász; mở http://localhost:8501
bash scripts/run_phase6_demo.sh           # bật Prometheus + Grafana (Docker) và cho pipeline chạy liên tục
```

Dashboard `python/app.py` so ST_Intersects, Juhász (tâm ô + hash-join) và Tri-State trên cùng đa giác và cùng tập điểm. Có năm kịch bản:
On-the-Fly Global, On-the-Fly Urban, Pure SQL (một CTE DuckDB với extension `h3` và `spatial`), Pre-Indexed Level 1 và Level 2. Nguồn điểm
có thể đổi sang «bám biên» hoặc tải file CSV / Parquet. Giao diện hiện chỉ số matched / missed / extra, thời gian theo pha
(encode / cover / join) và bản đồ biên có ô phủ và ô gap. Cần `pip install -e ".[app]"` (streamlit, pydeck, plotly, shapely, duckdb);
kịch bản Pure SQL cần mạng ở lần chạy đầu để DuckDB tải extension. Ở Level 1 và 2, Tri-State dùng
`PolygonIndex.join(lon, lat, cells=...)` trên ô H3 đã mã hóa sẵn (cùng độ phân giải với chỉ mục) nên không mã hóa lại.

**Cách trực quan hóa thứ hai: Grafana (giám sát thời gian thực).** Streamlit ở trên dùng để so sánh kết quả và xem bản đồ; Grafana dùng để
theo dõi pipeline đang chạy liên tục. Pipeline xuất metric Prometheus ở `:8000/metrics`, Prometheus thu thập, Grafana hiển thị.

```bash
bash scripts/run_phase6_demo.sh [số giây=600] [res=8]   # chạy trong WSL; Ctrl+C để dừng pipeline
# Grafana:    http://localhost:3000   (dashboard «pip_engine» là trang chủ, đã cấp sẵn; xem ẩn danh được, tài khoản admin/admin)
# Prometheus: http://localhost:9090
# Metric thô: http://localhost:8000/metrics
docker compose -f monitoring/docker-compose.yml down     # tắt Prometheus + Grafana (thêm -v để xóa dữ liệu)
```

Dashboard `pip_engine` có 10 panel lấy từ các metric của pipeline (`pip_throughput_mpts`, `pip_latency_seconds`, `pip_etl_step_seconds`,
`pip_rows_dropped`, `pip_sample_mismatch`, `pip_stage1_ratio`, ...): thông lượng, độ trễ theo lô, thời gian từng bước ETL, dòng bị loại
theo lý do, tự kiểm tra (số mẫu lệch, mong đợi 0). Cần Docker (Docker Desktop trên Windows hoặc Docker Engine trong WSL). Cấu hình nằm ở
`monitoring/`. Dùng Grafana khi muốn theo dõi pipeline chạy liên tục; dùng Streamlit khi muốn xem bản đồ và so sánh ba phương pháp trên
cùng dữ liệu.

## Kiểm tra

| Lệnh | Nội dung |
|---|---|
| `build/pip_tests` | 96 test C++. Kiểm `orient2d`, kiểm encoder cho ra giống libh3, kiểm Tri-State khớp đáp án chuẩn ở mọi cấu hình, kiểm chạy nhiều luồng ra giống một luồng |
| `pytest -q tests/python` | 16 test cho module Python, pipeline và app |
| `bash scripts/run_verification.sh <tag>` | Chạy toàn bộ test với g++-13, clang-17 và ASan/UBSan, ghi kết quả ra `docs/results/<tag>_verification.txt`. Cần cấu hình sẵn `build/`, `build-clang/`, `build-asan/` |
| `bash scripts/run_sde_tests.sh` | Chạy test phần AVX-512 bằng Intel SDE trên máy không có AVX-512. Chỉ để kiểm đúng sai, không dùng để đo tốc độ |

## Benchmark

```bash
bash scripts/run_benchmark.sh             # khoảng 21 phút; bản rút gọn: bash scripts/run_benchmark.sh quick
```

Lệnh này đo lại từ đầu và ghi lại toàn bộ thư mục `docs/results/benchmark/` (file CSV, `README.md` và 8 biểu đồ). Kết quả cũ sẽ
bị ghi đè. Nếu muốn giữ, hãy cho lượt cũ vào `archive/<tên lượt>/` trong `docs/results/history.zip` trước khi chạy.

Lưu ý khi đo:

- Không chạy việc nặng khác cùng lúc. Cắm sạc và để mở nắp máy trong suốt lúc đo.
- Đo xong, mở nhật ký System của Windows và xem khoảng thời gian giữa dòng «bench start» và «bench end». Nếu có sự kiện
  Kernel-Power 42, 105 hoặc 506 (máy ngủ, đổi nguồn điện, standby) thì phải đo lại.
- Mỗi dòng kết quả có cột `canary_ghz` là xung nhịp CPU ước lượng lúc đo. Chỉ nên so các con số trong cùng một lượt đo.

## Hạn chế

- Đa giác được coi là phẳng trong hệ (lon, lat). Đa giác vắt qua kinh tuyến 180° hoặc chứa cực thì phải tách ra trước.
- Hộp của mỗi ô dựa trên hình học của H3. Điều này được lập luận theo từng hàm của libh3 v4.1.0, phép làm tròn lục giác được chứng minh
  bằng máy với số hữu tỉ, và mọi ô ở res 0–4 được kiểm vét cạn quanh biên (spec §19.6). Đây vẫn không phải chứng minh hình thức trên mã C
  và số học dấu phẩy động, và phải đọc lại nếu đổi phiên bản libh3.
- Tọa độ điểm ngoài lon [-180, 180] × lat [-90, 90] (hoặc NaN) không được quấn lại: chúng được xét đúng như tọa độ phẳng đã cho (như
  GEOS), tức là nằm ngoài mọi đa giác hợp lệ (spec §19.3).
- Nếu chỉ truy vấn một lần rồi bỏ chỉ mục thì GEOS vẫn nhanh hơn ở phần lớn cấu hình; Tri-State có lợi khi dựng một lần rồi dùng lại
  nhiều lần.
- Phần lớn số liệu đo trên một laptop AMD. Thứ tự nhanh chậm giữa các cách làm đã được đo lại trên Xeon AVX-512 của AWS và vẫn giữ
  nguyên (spec §10, §12.5).
