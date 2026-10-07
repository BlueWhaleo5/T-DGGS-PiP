//! Vị từ hình học chính xác (port của src/exact_predicates.cpp) và ground truth tăng tốc `AcceleratedPip` (đường hiếm của chỉ mục:
//! encode lỗi, ô Fallback, vi phạm hộp). Rust không bao giờ tự gộp a*b+c thành FMA, tương đương -ffp-contract=off của bản C++.

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Point {
    pub x: f64,
    pub y: f64,
}

/// Cạnh đã chuẩn hóa: x0 <= x1 (đầu trái trước).
#[derive(Clone, Copy, Debug, Default)]
pub struct Edge {
    pub x0: f64,
    pub y0: f64,
    pub x1: f64,
    pub y1: f64,
}

pub const EPS: f64 = 1.1102230246251565e-16; // 2^-53
pub const CCW_ERR_BOUND_A: f64 = (3.0 + 16.0 * EPS) * EPS;

#[inline(always)]
fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    let bb = s - a;
    (s, (a - (s - bb)) + (b - bb))
}

#[inline(always)]
fn two_product(a: f64, b: f64) -> (f64, f64) {
    let p = a * b;
    (p, a.mul_add(b, -p)) // chính xác (FMA phần cứng hoặc libm)
}

/// Khai triển không chồng lấn, tăng dần theo độ lớn (grow_expansion của Shewchuk, có bỏ phần tử 0).
struct Expansion {
    e: [f64; 16],
    n: usize,
}

impl Expansion {
    fn new() -> Self {
        Self { e: [0.0; 16], n: 0 }
    }
    fn add(&mut self, b: f64) {
        let mut q = b;
        let mut m = 0;
        for i in 0..self.n {
            let (s, h) = two_sum(q, self.e[i]);
            q = s;
            if h != 0.0 {
                self.e[m] = h;
                m += 1;
            }
        }
        if q != 0.0 || m == 0 {
            self.e[m] = q;
            m += 1;
        }
        self.n = m;
    }
    fn sign(&self) -> i32 {
        for i in (0..self.n).rev() {
            if self.e[i] > 0.0 {
                return 1;
            }
            if self.e[i] < 0.0 {
                return -1;
            }
        }
        0
    }
}

/// orient = ax*by - ax*cy + bx*cy - bx*ay + cx*ay - cx*by (khai triển chính xác).
#[cold]
#[inline(never)]
fn orient2d_exact(a: Point, b: Point, c: Point) -> i32 {
    let mut ex = Expansion::new();
    let terms = [(a.x, b.y), (a.x, -c.y), (b.x, c.y), (b.x, -a.y), (c.x, a.y), (c.x, -b.y)];
    for (u, v) in terms {
        let (p, err) = two_product(u, v);
        ex.add(err);
        ex.add(p);
    }
    ex.sign()
}

#[inline(always)]
fn sign_of(det: f64) -> i32 {
    if det > 0.0 {
        1
    } else if det < 0.0 {
        -1
    } else {
        0
    }
}

/// Dấu CHÍNH XÁC của định thức orientation: > 0 nếu c bên trái a->b, < 0 bên phải, 0 thẳng hàng.
pub fn orient2d(a: Point, b: Point, c: Point) -> i32 {
    let detleft = (a.x - c.x) * (b.y - c.y);
    let detright = (a.y - c.y) * (b.x - c.x);
    let det = detleft - detright;
    let detsum;
    if detleft > 0.0 {
        if detright <= 0.0 {
            return sign_of(det);
        }
        detsum = detleft + detright;
    } else if detleft < 0.0 {
        if detright >= 0.0 {
            return sign_of(det);
        }
        detsum = -detleft - detright;
    } else {
        if det != 0.0 {
            return if det > 0.0 { 1 } else { -1 };
        }
        return orient2d_exact(a, b, c);
    }
    let errbound = CCW_ERR_BOUND_A * detsum;
    if det > errbound {
        return 1;
    }
    if -det > errbound {
        return -1;
    }
    orient2d_exact(a, b, c)
}

#[inline(always)]
fn two_diff(a: f64, b: f64) -> (f64, f64) {
    let x = a - b;
    let bvirt = a - x;
    let avirt = x + bvirt;
    let bround = bvirt - b;
    let around = a - avirt;
    (x, around + bround)
}

#[inline(always)]
fn sgn(v: f64) -> i32 {
    (v > 0.0) as i32 - (v < 0.0) as i32
}

/// CÙNG dấu chính xác với orient2d, rẻ ở các ca bộ lọc tĩnh không quyết được (p trùng đỉnh, cạnh ngang/đứng qua p...).
pub fn orient2d_adaptive(a: Point, b: Point, c: Point) -> i32 {
    let (acx, acy, bcx, bcy) = (a.x - c.x, a.y - c.y, b.x - c.x, b.y - c.y);
    if acx == 0.0 || bcy == 0.0 {
        return -(sgn(acy) * sgn(bcx));
    }
    if acy == 0.0 || bcx == 0.0 {
        return sgn(acx) * sgn(bcy);
    }
    let detleft = acx * bcy;
    let detright = acy * bcx;
    let det = detleft - detright;
    if det.abs() > CCW_ERR_BOUND_A * (detleft.abs() + detright.abs()) {
        return sgn(det);
    }
    let (_, tacx) = two_diff(a.x, c.x);
    let (_, tacy) = two_diff(a.y, c.y);
    let (_, tbcx) = two_diff(b.x, c.x);
    let (_, tbcy) = two_diff(b.y, c.y);
    let lim = f64::from_bits(((1023 - 900) as u64) << 52); // 2^-900, như 0x1p-900 của C++
    if tacx == 0.0 && tacy == 0.0 && tbcx == 0.0 && tbcy == 0.0 && detleft.abs() >= lim && detright.abs() >= lim {
        let (pl, el) = two_product(acx, bcy);
        let (pr, er) = two_product(acy, bcx);
        let mut ex = Expansion::new();
        ex.add(el);
        ex.add(pl);
        ex.add(-er);
        ex.add(-pr);
        return ex.sign();
    }
    orient2d_exact(a, b, c)
}

/// p nằm trên đoạn a-b (kể cả đầu mút), chính xác.
pub fn point_on_segment(a: Point, b: Point, p: Point) -> bool {
    if p.x < a.x.min(b.x) || p.x > a.x.max(b.x) {
        return false;
    }
    if p.y < a.y.min(b.y) || p.y > a.y.max(b.y) {
        return false;
    }
    orient2d(a, b, p) == 0
}

/// Chuẩn hóa cạnh a->b (x0 <= x1); cạnh độ dài 0 trả None.
pub fn make_edge(mut a: Point, mut b: Point) -> Option<Edge> {
    if a.x == b.x && a.y == b.y {
        return None;
    }
    if a.x > b.x || (a.x == b.x && a.y > b.y) {
        std::mem::swap(&mut a, &mut b);
    }
    Some(Edge { x0: a.x, y0: a.y, x1: b.x, y1: b.y })
}

/// Chỉ mục xô theo trục x cho các cạnh (port của EdgeXIndex): "mọi cạnh có khoảng x giao [qx0, qx1]".
pub struct EdgeXIndex {
    edges: Vec<Edge>,
    start: Vec<u32>,
    items: Vec<u32>,
    x_min: f64,
    inv_w: f64,
    nb: u32,
}

impl EdgeXIndex {
    pub fn new(rings: &[Vec<Point>], target_per_bucket: usize) -> Self {
        let mut edges = Vec::new();
        for ring in rings {
            let n = ring.len();
            for i in 0..n {
                if let Some(e) = make_edge(ring[i], ring[(i + 1) % n]) {
                    edges.push(e);
                }
            }
        }
        let mut s = Self { edges, start: vec![0, 0], items: Vec::new(), x_min: 0.0, inv_w: 0.0, nb: 1 };
        if s.edges.is_empty() {
            return s;
        }
        let mut xmax = -1e300f64;
        s.x_min = 1e300;
        for e in &s.edges {
            s.x_min = s.x_min.min(e.x0);
            xmax = xmax.max(e.x1);
        }
        let nb = (s.edges.len() / target_per_bucket).clamp(1, 1 << 22);
        s.nb = nb as u32;
        s.inv_w = if xmax > s.x_min { s.nb as f64 / (xmax - s.x_min) } else { 0.0 };
        s.start = vec![0; s.nb as usize + 1];
        for e in &s.edges {
            let (b0, b1) = (s.bucket_of(e.x0), s.bucket_of(e.x1));
            for b in b0..=b1 {
                s.start[b as usize + 1] += 1;
            }
        }
        for b in 0..s.nb as usize {
            s.start[b + 1] += s.start[b];
        }
        s.items = vec![0; s.start[s.nb as usize] as usize];
        let mut fill: Vec<u32> = s.start[..s.nb as usize].to_vec();
        for (id, e) in s.edges.iter().enumerate() {
            let (b0, b1) = (s.bucket_of(e.x0), s.bucket_of(e.x1));
            for b in b0..=b1 {
                s.items[fill[b as usize] as usize] = id as u32;
                fill[b as usize] += 1;
            }
        }
        s
    }

    #[inline]
    fn bucket_of(&self, x: f64) -> u32 {
        if !(x > self.x_min) {
            return 0;
        }
        let b = (x - self.x_min) * self.inv_w;
        if b >= self.nb as f64 {
            return self.nb - 1;
        }
        b as u32
    }

    /// Gọi f(&Edge) đúng một lần cho mỗi cạnh có x0 <= qx1 và x1 >= qx0.
    pub fn query(&self, qx0: f64, qx1: f64, mut f: impl FnMut(&Edge)) {
        if self.edges.is_empty() {
            return;
        }
        let (b0, b1) = (self.bucket_of(qx0), self.bucket_of(qx1));
        for b in b0..=b1 {
            for i in self.start[b as usize]..self.start[b as usize + 1] {
                let e = &self.edges[self.items[i as usize] as usize];
                if e.x1 < qx0 || e.x0 > qx1 {
                    continue;
                }
                if self.bucket_of(e.x0).max(b0) != b {
                    continue; // chỉ báo ở xô đầu tiên trong dải truy vấn
                }
                f(e);
            }
        }
    }

    pub fn bytes(&self) -> usize {
        self.edges.len() * std::mem::size_of::<Edge>() + self.start.len() * 4 + self.items.len() * 4
    }
}

/// Ground truth tăng tốc (boundary-inclusive, chính xác): chỉ duyệt các cạnh có khoảng x chứa px.
pub struct AcceleratedPip {
    index: EdgeXIndex,
}

impl AcceleratedPip {
    pub fn new(rings: &[Vec<Point>]) -> Self {
        Self { index: EdgeXIndex::new(rings, 8) }
    }

    pub fn contains(&self, p: Point) -> bool {
        let mut inside = false;
        let mut on_boundary = false;
        self.index.query(p.x, p.x, |e| {
            let l = Point { x: e.x0, y: e.y0 };
            let r = Point { x: e.x1, y: e.y1 };
            if point_on_segment(l, r, p) {
                on_boundary = true;
                return;
            }
            if e.x0 == e.x1 {
                return;
            }
            if p.x >= e.x0 && p.x < e.x1 && orient2d(l, r, p) < 0 {
                inside = !inside;
            }
        });
        on_boundary || inside
    }

    pub fn bytes(&self) -> usize {
        self.index.bytes()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn orient_basic() {
        let a = Point { x: 0.0, y: 0.0 };
        let b = Point { x: 1.0, y: 0.0 };
        assert_eq!(orient2d(a, b, Point { x: 0.5, y: 1.0 }), 1);
        assert_eq!(orient2d(a, b, Point { x: 0.5, y: -1.0 }), -1);
        assert_eq!(orient2d(a, b, Point { x: 0.5, y: 0.0 }), 0);
        // điểm gần như thẳng hàng: bộ lọc không quyết được, khai triển chính xác phải quyết
        let c = Point { x: 0.1, y: 0.1 };
        let d = Point { x: 0.3, y: 0.3 };
        let e = Point { x: 0.2, y: 0.2 };
        assert_eq!(orient2d(c, d, e), orient2d_adaptive(c, d, e));
    }

    #[test]
    fn adaptive_matches_exact_on_grid() {
        // lưới điểm gần đường chéo, so adaptive với orient2d
        let a = Point { x: 0.5, y: 0.5 };
        let b = Point { x: 12.0, y: 12.0 };
        for i in 0..200 {
            for j in 0..20 {
                let x = 0.5 + i as f64 * 0.0625;
                let y = x + (j as f64 - 10.0) * f64::EPSILON * 4.0;
                let p = Point { x, y };
                assert_eq!(orient2d(a, b, p), orient2d_adaptive(a, b, p), "i={i} j={j}");
            }
        }
    }
}
