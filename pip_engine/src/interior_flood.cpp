#include "pip/dggs/interior_flood.hpp"

#include <h3api.h>

#include <stdexcept>

#include "pip/core/parallel.hpp"

namespace pip {
namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kRad2Deg = 180.0 / kPi;

Point cell_center(CellId c) {
  LatLng ll;
  cellToLatLng(c, &ll);
  return {ll.lng * kRad2Deg, ll.lat * kRad2Deg};
}

CellId ancestor_of(CellId key, int res) {
  CellId a = 0;
  if (cellToParent(key, res - 2, &a) != E_SUCCESS) throw std::runtime_error("interior_flood: cellToParent thất bại");
  return a;
}

CellId block_key_of(CellId ancestor, int res) {
  CellId k = 0;
  if (cellToCenterChild(ancestor, res, &k) != E_SUCCESS) throw std::runtime_error("interior_flood: cellToCenterChild thất bại");
  return k;
}

}  // namespace

std::array<std::uint64_t, 49> block_adjacency(int res) {
  const CellBlockCodec codec(res);
  // tổ tiên lục giác mẫu ở vĩ độ trung bình (xa mọi ngũ giác); quan hệ kề nội khối không phụ thuộc vị trí (kiểm toàn cầu trong test)
  for (double lat : {35.0, 20.0, -30.0, 50.0}) {
    const LatLng ll{lat * kPi / 180.0, 10.0 * kPi / 180.0};
    CellId c = 0;
    if (latLngToCell(&ll, res, &c) != E_SUCCESS) continue;
    const CellId anc = ancestor_of(c, res);
    if (isPentagon(anc)) continue;
    const CellId key = block_key_of(anc, res);
    std::array<std::uint64_t, 49> adj{};
    for (unsigned j = 0; j < 49; ++j) {
      const CellId cj = codec.cell(key, j);
      CellId nb[7] = {};
      if (gridDisk(cj, 1, nb) != E_SUCCESS) throw std::runtime_error("interior_flood: gridDisk thất bại");
      for (CellId n : nb)
        if (n != 0 && n != cj && codec.key(n) == key) adj[j] |= std::uint64_t{1} << codec.local(n);
    }
    return adj;
  }
  throw std::runtime_error("interior_flood: không tìm được tổ tiên mẫu");
}

std::size_t flood_interior_blocks(const FloodInput& in, CellBlockTable& T) {
  const CellBlockCodec& codec = in.codec;
  const int res = in.res;
  if (res < 2) throw std::invalid_argument("flood_interior_blocks cần res >= 2");
  const std::array<std::uint64_t, 49> adj = block_adjacency(res);
  const std::uint64_t kAll = CellBlockTable::kLocalMask;
  auto special = [&](CellId c) { return in.boundary_set.contains(c) || in.fallback_set.contains(c); };

  // ---- khối «lẫn»: chứa ô biên / Fallback, cộng 12 khối có tổ tiên ngũ giác (xử lý từng ô) -------------------------------
  CellHash mixed(in.boundary_ids.size() / 4 + in.fallback_set.size() + 64);
  for (CellId c : in.boundary_ids) mixed.insert(codec.key(c), 1);
  in.fallback_set.for_each([&](CellId c, std::uint32_t) { mixed.insert(codec.key(c), 1); });
  {
    CellId pent[12];
    if (getPentagons(res - 2, pent) != E_SUCCESS) throw std::runtime_error("interior_flood: getPentagons thất bại");
    for (CellId p : pent) mixed.insert(block_key_of(p, res), 1);
  }

  std::size_t n_in = 0;
  std::vector<CellId> mixed_keys;
  mixed_keys.reserve(mixed.size());
  mixed.for_each([&](CellId k, std::uint32_t) { mixed_keys.push_back(k); });

  // §18: mỗi khối lẫn độc lập (chỉ đọc), nên tính mặt nạ Cin của từng khối song song rồi ghi vào bảng theo thứ tự cố định.
  std::vector<std::uint64_t> mixed_bits(mixed_keys.size(), 0);
  parallel_chunks(mixed_keys.size(), 64, in.threads, [&](unsigned, std::size_t lo, std::size_t hi) {
    for (std::size_t m = lo; m < hi; ++m) {
      const CellId key = mixed_keys[m];
      const CellId anc = ancestor_of(key, res);
      std::uint64_t bits = 0;
      if (isPentagon(anc)) {
        CellId kids[49];
        int64_t n = 0;
        cellToChildrenSize(anc, res, &n);
        if (n > 49 || cellToChildren(anc, res, kids) != E_SUCCESS) throw std::runtime_error("interior_flood: cellToChildren thất bại");
        for (int64_t i = 0; i < n; ++i)
          if (kids[i] != 0 && !special(kids[i]) && in.pip.contains(cell_center(kids[i]))) bits |= std::uint64_t{1} << codec.local(kids[i]);
      } else {
        std::uint64_t remaining = kAll;
        for (unsigned j = 0; j < 49; ++j)
          if (special(codec.cell(key, j))) remaining &= ~(std::uint64_t{1} << j);
        while (remaining != 0) {
          const unsigned seed = static_cast<unsigned>(__builtin_ctzll(remaining));
          std::uint64_t comp = std::uint64_t{1} << seed, frontier = comp;
          while (frontier != 0) {  // thành phần liên thông trong khối bằng mặt nạ bit
            std::uint64_t next = 0;
            for (std::uint64_t f = frontier; f != 0; f &= f - 1) next |= adj[__builtin_ctzll(f)];
            frontier = next & remaining & ~comp;
            comp |= frontier;
          }
          remaining &= ~comp;
          if (in.pip.contains(cell_center(codec.cell(key, seed)))) bits |= comp;
        }
      }
      mixed_bits[m] = bits;
    }
  });
  for (std::size_t m = 0; m < mixed_keys.size(); ++m) {
    const std::uint64_t bits = mixed_bits[m];
    if (bits != 0) {
      T.get_or_insert(mixed_keys[m]).in_mask |= bits;
      n_in += static_cast<std::size_t>(__builtin_popcountll(bits));
    }
  }
  std::vector<std::uint64_t>().swap(mixed_bits);

  // ---- khối «thuần»: BFS trên các khối thuần kề nhau (tổ tiên cách 1 vòng), xuất phát từ khối thuần kề một khối lẫn ------------
  // §18: BFS theo tầng. Mỗi tầng: (song song) PiP ở tâm từng khối và, nếu khối ở trong, danh sách khối thuần kề; (tuần tự, theo thứ tự chỉ số)
  // ghi bit Cin và đẩy khối kề chưa thăm sang tầng sau. Thứ tự duyệt tất định, không phụ thuộc số luồng. Tầng nhỏ chạy tuần tự (tạo
  // luồng đắt hơn việc).
  struct Nbrs {
    std::array<CellId, 6> k{};
    std::uint8_t n = 0;
    bool in = false;
  };
  auto neighbor_blocks = [&](CellId key) {
    Nbrs r;
    const CellId anc = ancestor_of(key, res);
    CellId ring[7] = {};
    if (gridDisk(anc, 1, ring) != E_SUCCESS) throw std::runtime_error("interior_flood: gridDisk thất bại");
    for (CellId q : ring) {
      if (q == 0 || q == anc) continue;
      const CellId kq = block_key_of(q, res);
      if (!mixed.contains(kq)) r.k[r.n++] = kq;
    }
    return r;
  };
  constexpr std::size_t kParallelLevel = 2048, kLevelChunk = 128;
  CellHash visited(1 << 12);
  std::vector<CellId> cur, next;
  auto visit = [&](const Nbrs& r, std::vector<CellId>& out) {
    for (unsigned i = 0; i < r.n; ++i)
      if (visited.insert(r.k[i], 1)) out.push_back(r.k[i]);
  };
  {
    std::vector<Nbrs> seeds(mixed_keys.size());
    parallel_chunks(mixed_keys.size(), 256, in.threads, [&](unsigned, std::size_t lo, std::size_t hi) {
      for (std::size_t m = lo; m < hi; ++m) seeds[m] = neighbor_blocks(mixed_keys[m]);
    });
    for (const Nbrs& r : seeds) visit(r, cur);
  }
  std::vector<Nbrs> level;
  while (!cur.empty()) {
    level.assign(cur.size(), Nbrs{});
    parallel_chunks(cur.size(), kLevelChunk, cur.size() >= kParallelLevel ? in.threads : 1U, [&](unsigned, std::size_t lo, std::size_t hi) {
      for (std::size_t i = lo; i < hi; ++i) {
        if (!in.pip.contains(cell_center(cur[i]))) continue;
        level[i] = neighbor_blocks(cur[i]);
        level[i].in = true;
      }
    });
    next.clear();
    for (std::size_t i = 0; i < cur.size(); ++i) {
      if (!level[i].in) continue;
      T.get_or_insert(cur[i]).in_mask |= kAll;
      n_in += 49;
      visit(level[i], next);
    }
    cur.swap(next);
  }
  return n_in;
}

}  // namespace pip
