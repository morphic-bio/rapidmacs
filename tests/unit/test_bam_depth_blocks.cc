#include "../../src/bam_depth_runs.h"
#include <array>
#include <cassert>
#include <cstdint>
#include <limits>
#include <random>
#include <set>
#include <utility>
#include <vector>

using chromap::peaks::BamChromRuns;
using chromap::peaks::BamDepthRuns;

static void CompareReads(const BamChromRuns& runs) {
  BamDepthRuns scalar(runs, 0);
  std::vector<std::pair<int32_t, int64_t>> expected;
  int32_t end;
  int64_t depth;
  while (scalar.NextRaw(&end, &depth)) expected.emplace_back(end, depth);

  for (unsigned limit : {1u, 2u, 63u, 127u, 128u, 129u}) {
    BamDepthRuns blocked(runs, 0);
    std::array<int32_t, 129> ends;
    std::array<int64_t, 129> depths;
    size_t seen = 0;
    assert(blocked.ReadBlock(ends.data(), depths.data(), 0) == 0);
    while (const unsigned n = blocked.ReadBlock(ends.data(), depths.data(), limit)) {
      assert(n <= limit && seen + n <= expected.size());
      for (unsigned i = 0; i < n; ++i, ++seen) {
        assert(ends[i] == expected[seen].first);
        assert(depths[i] == expected[seen].second);
      }
    }
    assert(seen == expected.size());
  }

  // Started after a coordinate, both readers continue with exactly the runs
  // that end after it, each with its depth.
  std::set<int64_t> starts = {std::numeric_limits<int64_t>::min() + 1, -10, -5, -4, -1, 0, 1};
  for (const auto& run : expected)
    for (int64_t d = -1; d <= 1; ++d) starts.insert(int64_t(run.first) + d);
  for (const int64_t through : starts) {
    size_t skip = 0;
    while (skip < expected.size() && expected[skip].first <= through) ++skip;
    BamDepthRuns seeked(runs, 0, through);
    size_t seen = skip;
    while (seeked.NextRaw(&end, &depth)) {
      assert(seen < expected.size());
      assert(end == expected[seen].first && depth == expected[seen].second);
      ++seen;
    }
    assert(seen == expected.size());
    BamDepthRuns blocked(runs, 0, through);
    std::array<int32_t, 7> ends;
    std::array<int64_t, 7> depths;
    seen = skip;
    while (const unsigned n = blocked.ReadBlock(ends.data(), depths.data(), 7)) {
      for (unsigned i = 0; i < n; ++i, ++seen) {
        assert(seen < expected.size());
        assert(ends[i] == expected[seen].first && depths[i] == expected[seen].second);
      }
    }
    assert(seen == expected.size());
  }
}

// Random curves in several pieces with side corrections, including ties,
// cancelling changes, large magnitudes and long gaps.
static void RandomPieces(unsigned seed) {
  std::mt19937 rng(seed);
  BamChromRuns runs;
  auto fill = [&](chromap::peaks::BamDepthCurve& curve, int32_t lo, int32_t hi, int count) {
    int32_t p = lo;
    for (int k = 0; k < count; ++k) {
      p += 1 + int32_t(rng() % (rng() % 8 ? 20 : 5000));
      if (p > hi) break;
      int64_t change = int64_t(rng() % 9) - 4;
      if (rng() % 50 == 0) change *= 100000;
      curve.Append(p, change);
    }
  };
  fill(runs.curves[0], 0, 100000, 400);
  fill(runs.corrections[0], 0, 100000, 40);
  CompareReads(runs);
  for (int k = 0; k < 3; ++k) {
    runs.pieces.emplace_back(new BamChromRuns);
    fill(runs.pieces.back()->curves[0], k * 30000, (k + 1) * 30000 + 50, 300);
    fill(runs.pieces.back()->corrections[0], k * 30000 - 20, k * 30000 + 20, 6);
  }
  CompareReads(runs);
}

int main() {
  BamChromRuns runs;
  CompareReads(runs);
  // A zero-width first interval, a depth above 32 bits, and a final
  // zero-delta coordinate that must still end a run.
  const int64_t wide = int64_t(1) << 35;
  runs.curves[0].Append(0, wide);
  for (int p = 1; p <= 521; ++p)
    runs.curves[0].Append(p, (p & 1) ? -1 : 1);
  runs.curves[0].Append(700, -wide + 1);
  runs.curves[0].Append(std::numeric_limits<int32_t>::max(), 0);
  CompareReads(runs);

  // Cancel main-curve changes at ties and put an independent side event
  // before the origin and between the last two main changes.
  auto& side = runs.corrections[0];
  side.Append(-4, 1);
  side.Append(127, 1);
  side.Append(256, -1);
  side.Append(699, -1);
  CompareReads(runs);

  // Change the active piece on either side of a refill. Several sources
  // contribute at 127, 128 and 521, including a cancelling pair.
  runs.pieces.emplace_back(new BamChromRuns);
  auto& other = *runs.pieces.back();
  other.curves[0].Append(127, 2);
  other.curves[0].Append(128, -1);
  other.curves[0].Append(521, -1);
  other.corrections[0].Append(127, -2);
  other.corrections[0].Append(128, 2);
  CompareReads(runs);

  for (unsigned seed = 1; seed <= 20; ++seed) RandomPieces(seed);
}
