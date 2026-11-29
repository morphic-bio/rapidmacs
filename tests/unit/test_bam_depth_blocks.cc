#include "../../src/bam_depth_runs.h"
#include <array>
#include <cassert>
#include <cstdint>
#include <limits>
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
}
