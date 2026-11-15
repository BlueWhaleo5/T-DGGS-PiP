# Kiểm phản chứng tính chính xác (spec §25)

Sinh bởi `build/exactness_probe` (không tham số = cả hai phần; seed 25, 12 luồng, ~9 phút). Mã thoát 1 nếu có phản ví dụ.

| Tệp | Nội dung |
|---|---|
| `encoder_box.csv` | Mỗi hàng một (res, tập ô): số điểm; encoder khác libh3 (`final_mismatch`); quyết định thô của kernel khác libh3 (`raw_flip`) và trong đó không có cờ (`raw_flip_unflagged`); phần dải bảo vệ / khe hòa mặt cần tới (`max_g_flip`, `max_gap_flip`); điểm ngoài hộp ô đã nới (`box_outside`); độ vượt hộp chưa nới (`max_excess_deg`) và tỉ lệ với độ nới (`max_excess_over_pad`); libh3 / kernel khác mốc 80 bit (`lib_ne_ref`, `raw_ne_ref`) |
| `box_vs_radius.csv` | Mỗi hàng một (res, bậc 10 của khoảng cách r tới tâm mặt icosahedron gần nhất): độ vượt hộp chưa nới và hằng số K = độ vượt theo cung × sin r / u |
| `index.csv` | Mỗi hàng một (quốc gia, tập ô): `contains_batch` có lưới thô (`mismatch_coarse`) và đường phẳng (`mismatch_flat`) so với vị từ exact; số điểm theo `QueryPath`, gồm `path_box_violation` |
| `env.txt`, `log.txt` | Tham số, hằng số của engine lúc chạy, nhật ký |

Kết quả hiện tại (2026-11-14, sau khi sửa hộp ô): 0 phản ví dụ trên 1 034 007 156 + 722 371 104 điểm. Kết quả trước khi sửa (77 227 điểm
ngoài hộp ở res 12 và 15 quanh tâm mặt) nằm trong `../history.zip`, `exp_s25_exactness_before/`.
