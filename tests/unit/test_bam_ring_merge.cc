// Exercise the cap and merge selector independently of commutative peak outputs.
#include "../../src/bam_merge_sources.h"
#include "../../src/bam_pair_history.h"

#include <cassert>
#include <iostream>
#include <map>
#include <random>
#include <tuple>

using namespace chromap::peaks;

static void CheckHistory(int cap) {
  BamPairHistory history(true);
  std::map<std::pair<int, int>, int> reference;
  auto add = [&](int start, int length) {
    int32_t* got = history.Count(start, start + length);
    int& expected = reference[{start, start + length}];
    assert(got && *got == expected);
    if (*got < cap) ++*got;
    if (expected < cap) ++expected;
  };

  // The fifth end at each start hashes to the same initial bucket. Retire
  // the first and look up the second through the dead entry before reusing it.
  for (int start : {10, 20, 30})
    for (int len = 1; len <= 4; ++len) add(start, len);
  add(10, 11);
  add(20, 7);
  add(10 + kBamPairSlots, 1);
  add(20, 7);
  add(30, 16);
  add(20, 7);
  assert(!history.Count(10, 21));

  // Force growth with many simultaneously live pairs, then wrap each ring
  // index repeatedly. Revisit every pair after the hot table has been rebuilt.
  std::mt19937 rng(42);
  for (int epoch = 0; epoch < 6; ++epoch) {
    const int base = 200 + epoch * kBamPairSlots;
    for (int s = 0; s < 32; ++s)
      for (int len = 1; len <= 200; ++len) add(base + s, len);
    for (int i = 0; i < 30000; ++i) {
      const int s = rng() % 32;
      add(base + s, 1 + rng() % 200);
    }
    for (int s = 0; s < 32; ++s)
      for (int len = 200; len > 0; --len) add(base + s, len);
    if (epoch) assert(!history.Count(base - kBamPairSlots, base - kBamPairSlots + 200));
  }
}

// Sort fully tagged records as the oracle. The same read position can occur
// many times in a file, and the original ID survives gaps and removals.
static void CheckOrder(int files, bool multi_chrom) {
  using Record = std::tuple<int, int, int, int>;  // rank, read POS, file, ordinal
  std::vector<std::vector<Record>> streams(files);
  std::vector<Record> expected;
  std::vector<size_t> ready, next(files, 0);
  for (int file = 0; file < files; ++file) {
    if (files > 3 && file == 1) continue;
    ready.push_back(file);
    for (int rank = 0; rank <= int(multi_chrom); ++rank)
      for (int pos = 0; pos < (file % 4) + 2; ++pos)
        for (int copy = 0; copy < 1 + (file % 2 == 0); ++copy) {
          streams[file].emplace_back(rank, pos, file, int(streams[file].size()));
          expected.push_back(streams[file].back());
        }
  }
  std::sort(expected.begin(), expected.end());
  auto later = [&](size_t i, size_t j) {
    return streams[i][next[i]] > streams[j][next[j]];
  };
  BamMergeSources<decltype(later)> pending(std::move(ready), later);
  for (const auto& record : expected) {
    assert(!pending.Empty());
    const auto file = pending.Take();
    assert(streams[file][next[file]] == record);
    ++next[file];
    pending.Advanced(next[file] < streams[file].size());
  }
  assert(pending.Empty());
}

int main() {
  CheckHistory(1);
  CheckHistory(3);
  CheckHistory(100000);
  for (int n : {0, 1, 2, 3, 4, 5, 6, 24})
    for (bool ranks : {false, true}) CheckOrder(n, ranks);
  std::cout << "PASS short-pair counts against a map, expired histories, stable pooled record order\n";
}
