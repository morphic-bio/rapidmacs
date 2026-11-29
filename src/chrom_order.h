#ifndef RAPIDMACS_CHROM_ORDER_H_
#define RAPIDMACS_CHROM_ORDER_H_

// Internal header (not installed).

#include <algorithm>
#include <cstddef>
#include <numeric>
#include <vector>

namespace chromap {
namespace peaks {

// Indices 0..n-1 ordered by decreasing cost(i) (ties by index). Used as the
// iteration order of `schedule(dynamic, 1)` per-chromosome loops so the largest
// chromosomes start first and do not become a serial tail. Results are always
// written by chromosome index, so the order never affects the output.
template <typename CostFn>
std::vector<size_t> LargestFirstOrder(size_t n, CostFn cost) {
  std::vector<size_t> order(n);
  std::iota(order.begin(), order.end(), static_cast<size_t>(0));
  std::vector<size_t> weight(n);
  for (size_t i = 0; i < n; ++i) weight[i] = static_cast<size_t>(cost(i));
  std::stable_sort(order.begin(), order.end(),
                   [&](size_t a, size_t b) { return weight[a] > weight[b]; });
  return order;
}

}  // namespace peaks
}  // namespace chromap

#endif  // RAPIDMACS_CHROM_ORDER_H_
