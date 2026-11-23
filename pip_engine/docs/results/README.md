# Kết quả: bắt đầu ở đây

**Kết quả cuối cùng nằm ở [`benchmark/README.md`](benchmark/README.md).** Đó là benchmark chuẩn cố định (phiên bản 3, spec §30; khối
lượng như phiên bản 2, §22; mọi số là trung vị của 7 lượt xoay vòng, tứ phân vị trong `results.csv`):
- 4 phương pháp: Tri-State so với Juhász, GEOS PreparedGeometry (exact) và Google S2ShapeIndex SI1 (exact trên cầu, cạnh trắc địa — báo
  riêng phần khác vị từ phẳng); thêm hai phép kiểm công bằng: Tri-State tắt lưới thô và Juhász với bảng băm tối ưu;
- dữ liệu: 7 quốc gia thật, điểm đều trong hộp bao, điểm đều trong đa giác và điểm sát biên; London đô thị và Brazil / Nam Phi toàn cầu cho
  phần theo thước đo Juhász;
- 5 bảng (tốc độ / độ chính xác; kiểm tra công bằng; đánh đổi theo res; đa luồng 1 / 6 / 12 luồng; theo đúng thước đo của bài Juhász: total latency,
  encode rate, vector / DGGS matched, join speedup, ba kịch bản on-the-fly / pre-indexed) và 8 biểu đồ;
- tái lập bằng một lệnh: `bash scripts/run_benchmark.sh`.

| Tệp | Nội dung |
|---|---|
| `benchmark/README.md` | Báo cáo: bảng, biểu đồ, cách đọc, giới hạn |
| `benchmark/results.csv` | Dữ liệu thô Bảng 1–3 |
| `benchmark/results_juhasz.csv` | Dữ liệu thô Bảng 4 (thước đo Juhász) |
| `benchmark/juhasz_map_*.csv` | Điểm / ô biên London cho Hình 7 |
| `benchmark/adaptive.csv`, `adaptive_log.txt` | §27: on-the-fly với res cố định / res tự chọn / `contains_oneshot` so với GEOS (14 cấu hình, 1 và 12 luồng), và Level 2 / đường gộp với bộ lọc hộp bao ở CẢ Tri-State lẫn Juhász tối ưu (`juhasz_bench adaptive`, chạy lại 16:07 UTC sau khi sửa quy tắc luồng cho việc nhỏ) |
| `benchmark/figures/` | 8 biểu đồ; `tables/` là số liệu của từng biểu đồ |
| `benchmark/*_env.txt`, `bench_log.txt` | Môi trường máy và nhật ký lượt đo |
| `exactness/` | Kiểm phản chứng tính chính xác (spec §25, `build/exactness_probe`): 1.03 tỉ điểm sát cạnh ô H3 ở res 0–15 và 722 triệu điểm trên chỉ mục 7 quốc gia; `encoder_box.csv`, `box_vs_radius.csv`, `index.csv`, `env.txt`, `log.txt`; §27: `index_res.csv` = chỉ mục 10 đa giác ở res 0–4 (res mà chế độ tự chọn hay dùng), 1.03 tỉ điểm. Kết quả hiện tại: 0 phản ví dụ |
| `nyc/` | Join nhiều đa giác trên taxi NYC × boroughs / neighborhoods / census so với S2ShapeIndex (spec §26, §28–§30: `tools/nyc_bench`, cần `-DPIP_WITH_S2=ON`; lượt hiện tại §30, trung vị 7 lượt) |
| `history.zip` | Toàn bộ dữ liệu của các pha phát triển (Pha 2–6, A/B tối ưu §12–§14, AVX-512 AWS, các lượt đo cũ trong `archive/`; tool và script của các thí nghiệm đã xong trong `tools_archive/`, `scripts_archive/`, §24), giữ nguyên đường dẫn tương đối mà `docs/spec.md` nhắc tới. Không cần để hiểu kết quả; giải nén tại thư mục này khi muốn kiểm chứng một mục cũ |

Quy ước chung: số tuyệt đối chỉ so được **trong cùng một tệp, cùng một phiên đo**. Mỗi hàng có `canary_ghz` (xung nhịp lõi ước lượng).
