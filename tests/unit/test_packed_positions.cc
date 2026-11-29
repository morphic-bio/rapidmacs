// Macs3PackedPositions must behave like the sorted vector it replaces.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <vector>

#include "rapidmacs/macs3_packed_positions.h"

using chromap::peaks::Macs3PackedPositions;

static uint64_t g = 88172645463325252ULL;
static uint32_t Rnd() {
  g ^= g << 13; g ^= g >> 7; g ^= g << 17;
  return static_cast<uint32_t>(g >> 11);
}

int main() {
  int bad = 0;
  for (int iter = 0; iter < 200; ++iter) {
    std::vector<int32_t> v;
    Macs3PackedPositions pk;
    int32_t p = static_cast<int32_t>(Rnd() % 5);
    const int n = static_cast<int>(Rnd() % 2000);
    for (int i = 0; i < n; ++i) {
      // Mostly small gaps, sometimes 255/256/large ones (escapes).
      const uint32_t r = Rnd() % 20;
      p += r == 0 ? 256 : r == 1 ? 255 : r == 2 ? 70000 : 1 + (Rnd() % 40);
      v.push_back(p);
      pk.push_back(p);
    }
    if (pk.size() != v.size() || pk.ToVector() != v) ++bad;
    if (!v.empty() && pk.back() != v.back()) ++bad;
    // Cursor variant: ascending, overlapping, repeated and backwards queries.
    {
      Macs3PackedPositions::Cursor cur;
      int32_t lo = -5;
      for (int q = 0; q < 200; ++q) {
        const uint32_t kind = Rnd() % 8;
        if (kind == 0) lo = static_cast<int32_t>(Rnd() % (p + 100)) - 20;
        else if (kind == 1) lo -= static_cast<int32_t>(Rnd() % 500);
        else lo += static_cast<int32_t>(Rnd() % 400);
        const int32_t hi = lo + static_cast<int32_t>(Rnd() % 3000);
        std::vector<int32_t> want, got;
        for (int32_t x : v) if (x > lo && x < hi) want.push_back(x);
        pk.ForEachBetween(lo, hi, [&](int32_t x) { got.push_back(x); }, &cur);
        if (want != got) ++bad;
      }
    }
    for (int q = 0; q < 50; ++q) {
      const int32_t lo = static_cast<int32_t>(Rnd() % (p + 100)) - 20;
      const int32_t hi = lo + static_cast<int32_t>(Rnd() % 3000);
      std::vector<int32_t> want, got;
      for (int32_t x : v) if (x > lo && x < hi) want.push_back(x);
      pk.ForEachBetween(lo, hi, [&](int32_t x) { got.push_back(x); });
      if (want != got) ++bad;
    }
  }
  Macs3PackedPositions e;
  e.ForEachBetween(0, 10, [&](int32_t) { ++bad; });
  if (bad) {
    std::cerr << "FAIL: packed positions mismatches: " << bad << "\n";
    return 1;
  }
  std::cout << "PASS test_packed_positions\n";
  return 0;
}
