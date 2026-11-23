# Bài báo (LaTeX, khuôn ACM sigconf — SSTD 2027)

Bản tiếng Anh theo khuôn `acmart` (`sigconf`) cho SSTD 2027 (giới hạn 10 trang không kể tài liệu tham khảo, phản biện single-blind). Bản
IEEE trước đó: `archive/main_ieee.tex`, `archive/preamble_ieee.tex`, `archive/title_ieee.tex`. Bản thảo gốc tiếng Việt: `archive/main_v0.tex`.

## Cấu trúc

| Đường dẫn | Nội dung |
|---|---|
| `main.tex` | Chỉ ghép các phần: khuôn, preamble, số liệu, tiêu đề, các mục, tài liệu tham khảo |
| `preamble.tex` | Gói, macro (`\Cin`, `\Cbnd`, `\orient`, `\vn{}` cho chữ tiếng Việt ở phần tác giả) |
| `frontmatter/title.tex` | Tiêu đề và tác giả (tên thật — SSTD phản biện single-blind) |
| `sections/00_abstract.tex` … `09_conclusion.tex` | Mỗi mục một tệp: tóm tắt, mở đầu, nền tảng, chỉ mục, truy vấn, tính đúng, thiết lập thí nghiệm, kết quả, thảo luận, kết luận |
| `figures/fig_architecture.tex` | Hình đường đi của một lô điểm (TikZ) |
| `generated/` | **Sinh tự động, không sửa tay:** `results.tex` (macro `\R{khóa}`), `tab_throughput.tex`, `tab_resolution.tex`, `tab_onthefly.tex`, `tab_nyc.tex` (join nhiều đa giác NYC so với S2, khóa `nyc.*`), `tab_nesting.tex` (số cặp sai của cách tắt `cellToParent` trên mã res 15 lưu sẵn theo cách phân loại ô, khóa `nest.*`), `fig_throughput.pdf`, `fig_threads.pdf` |
| `data/spec_numbers.tex` | Số liệu từ các thí nghiệm riêng trong `pip_engine/docs/spec.md` (profiling, ablation, AWS); sửa tay, mỗi dòng ghi mục spec |
| `scripts/sync_results.py` | Sinh `generated/` từ `pip_engine/docs/results/benchmark/`, `pip_engine/docs/results/nyc/` và `pip_engine/docs/results/nesting/` |
| `scripts/lint_paper.py` | Kiểm tĩnh: trích dẫn, khóa `\R{}`, `\ref`/`\label`, hình, ngoặc, số gõ tay |
| `refs.bib` | Tài liệu tham khảo; mục v0 nghi sai được giữ kèm ghi chú nhưng bài không còn trích |
| `REWRITE_NOTES.md` | Đối chiếu khẳng định của bản gốc với số đo, và cách bản viết lại xử lý từng điểm |

## Quy tắc

- **Không gõ tay số đo.** Số từ benchmark chuẩn dùng `\R{khóa}` (danh sách khóa: cột chú thích của `generated/results.tex`); số từ thí
  nghiệm riêng dùng `\R{spec.khóa}` trong `data/spec_numbers.tex`. Khóa sai hiện `??khóa` màu đỏ.
- Benchmark chạy lại → `python latex/scripts/sync_results.py`; `--check` báo nếu `generated/` đã cũ.
- Trước khi gửi bản nháp: `python latex/scripts/lint_paper.py` phải báo 0 lỗi.

## Biên dịch

Đã biên dịch được với acmart (2026-11-23, abstract mới theo §29): 9 trang; còn 1 dòng tràn lề và các cảnh báo của acmart (CCS concepts, mô tả ảnh) — xử lý khi viết lại nội dung.

- **WSL (máy dev):** TeX Live 2026 cài ở `~/texlive` (scheme-basic + `acmart` và các gói nó cần, `vntex`, `pgf`, `latexmk`, phông
  Libertine; không cần sudo). Chạy `wsl bash latex/scripts/build_wsl.sh`; PDF ở `latex/build/main.pdf` (thư mục `build/` không đưa vào git).
- **Overleaf:** tải cả thư mục `latex/` (gồm `generated/`), tệp chính `main.tex`, trình biên dịch pdfLaTeX.

Lưu ý `refs.bib`: không đặt ký tự `@` trong dòng chú thích — BibTeX coi đó là đầu một mục.
