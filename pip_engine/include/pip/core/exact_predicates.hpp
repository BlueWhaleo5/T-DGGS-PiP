#pragma once
#include "pip/core/types.hpp"

namespace pip {

// Dấu CHÍNH XÁC của định thức orientation:
//   > 0 nếu a, b, c ngược chiều kim đồng hồ (c nằm bên trái a->b),
//   < 0 nếu cùng chiều kim đồng hồ, 0 nếu thẳng hàng.
// Bộ lọc dấu phẩy động nhanh + rơi về số học khai triển (expansion arithmetic,
// Shewchuk) khi kết quả không chắc chắn. Không phụ thuộc phần cứng FMA.
int orient2d(Point a, Point b, Point c);

// CÙNG dấu chính xác với orient2d trên mọi đầu vào, nhưng rẻ ở đúng các ca bộ lọc tĩnh không quyết được (dùng cho lane «không chắc»
// của Stage 2 và các baseline chính xác; ground truth vẫn dùng orient2d để giữ oracle độc lập):
//   1. một hiệu tọa độ so với c bằng 0 (c trùng đỉnh, cạnh ngang/đứng đi qua c): định thức chỉ còn MỘT tích, dấu = tích các dấu;
//   2. bộ lọc tĩnh như orient2d;
//   3. bốn hiệu đều tính chính xác (luôn đúng khi c và đầu mút gần nhau, cùng dấu — Sterbenz): định thức = hiệu hai tích của số
//      double, tính chính xác bằng hai tích không sai số (FMA) và một khai triển 4 thành phần;
//   4. còn lại (hiệu không chính xác, hoặc tích gần underflow): khai triển đầy đủ như orient2d.
int orient2d_adaptive(Point a, Point b, Point c);

// p nằm trên đoạn a-b (kể cả đầu mút), chính xác.
bool point_on_segment(Point a, Point b, Point p);

// Đoạn a-b giao hình chữ nhật ĐÓNG r (chính xác, SAT: bbox giao nhau và 4 góc không cùng
// nằm một phía của đường thẳng a-b).
bool segment_intersects_rect(Point a, Point b, const BBox& r);

// Ground truth: ray-casting scalar chính xác.
//  - Tia hướng +y; cạnh (x0,y0)-(x1,y1) với x0<x1 tính khi px ∈ [x0, x1) và p nằm
//    DƯỚI đường thẳng (orient2d < 0). Quy tắc nửa mở xử lý đỉnh và cạnh đứng.
//  - Điểm nằm TRÊN biên (cạnh/đỉnh) được tính là inside (boundary-inclusive).
//  - Mọi vòng dùng chung quy tắc chẵn-lẻ nên lỗ và multipolygon đúng tự nhiên.
bool point_in_polygon_exact(const Polygon& poly, Point p);

}  // namespace pip
