# Bài báo (LaTeX, khuôn IEEE)

Bản viết lại bằng tiếng Anh theo khuôn `IEEEtran` (conference). Bản thảo gốc tiếng Việt: `archive/main_v0.tex`.

## Cấu trúc

| Đường dẫn | Nội dung |
|---|---|
| `main.tex` | Chỉ ghép các phần: khuôn, preamble, số liệu, tiêu đề, các mục, tài liệu tham khảo |
| `preamble.tex` | Gói, macro (`\Cin`, `\Cbnd`, `\orient`, `\vn{}` cho chữ tiếng Việt ở phần tác giả) |
| `frontmatter/title.tex` | Tiêu đề và tác giả (giữ nguyên từ bản gốc theo quyết định của nhóm) |
| `sections/00_abstract.tex` … `09_conclusion.tex` | Mỗi mục một tệp: tóm tắt, mở đầu, nền tảng, chỉ mục, truy vấn, tính đúng, thiết lập thí nghiệm, kết quả, thảo luận, kết luận |
| `figures/fig_architecture.tex` | Hình đường đi của một lô điểm (TikZ) |
| `generated/` | **Sinh tự động, không sửa tay:** `results.tex` (macro `\R{khóa}`), `tab_throughput.tex`, `tab_resolution.tex`, `tab_onthefly.tex`, `fig_throughput.pdf`, `fig_threads.pdf` |
| `data/spec_numbers.tex` | Số liệu từ các thí nghiệm riêng trong `pip_engine/docs/spec.md` (profiling, ablation, AWS); sửa tay, mỗi dòng ghi mục spec |
| `scripts/sync_results.py` | Sinh `generated/` từ `pip_engine/docs/results/benchmark/` |
| `scripts/lint_paper.py` | Kiểm tĩnh: trích dẫn, khóa `\R{}`, `\ref`/`\label`, hình, ngoặc, số gõ tay |
| `refs.bib` | Tài liệu tham khảo; mục v0 nghi sai được giữ kèm ghi chú nhưng bài không còn trích |
| `REWRITE_NOTES.md` | Đối chiếu khẳng định của bản gốc với số đo, và cách bản viết lại xử lý từng điểm |

## Quy tắc

- **Không gõ tay số đo.** Số từ benchmark chuẩn dùng `\R{khóa}` (danh sách khóa: cột chú thích của `generated/results.tex`); số từ thí
  nghiệm riêng dùng `\R{spec.khóa}` trong `data/spec_numbers.tex`. Khóa sai hiện `??khóa` màu đỏ.
- Benchmark chạy lại → `python latex/scripts/sync_results.py`; `--check` báo nếu `generated/` đã cũ.
- Trước khi gửi bản nháp: `python latex/scripts/lint_paper.py` phải báo 0 lỗi.

## Biên dịch

Đã biên dịch được (2026-11-15): 9 trang, không có tham chiếu chưa giải quyết, không có dòng tràn lề.

- **WSL (máy dev):** TeX Live 2026 cài ở `~/texlive` (scheme-basic + `ieeetran`, `vntex`, `pgf`, `booktabs`, `cite`, `latexmk`, phông Times;
  không cần sudo). Chạy `wsl bash latex/scripts/build_wsl.sh`; PDF ở `latex/build/main.pdf` (thư mục `build/` không đưa vào git).
- **Overleaf:** tải cả thư mục `latex/` (gồm `generated/`), tệp chính `main.tex`, trình biên dịch pdfLaTeX.

Lưu ý `refs.bib`: không đặt ký tự `@` trong dòng chú thích — BibTeX coi đó là đầu một mục.
