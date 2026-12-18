// Unit: with --exact-rounding the smoothed slope of --call-summits is an exact
// sum on any window and any pileup. Without the option it is one running sum in
// a double, which is exact on a pileup of whole numbers and on a scaled pileup
// with an ordinary window, and not on a window of thousands of bases over a
// scaled pileup or on values that are far apart: there a slope of 0 comes out
// as a rounding error of either sign, which moves the summit by a base or keeps
// one that the rules drop.
//
// A slope of exactly 0 at a summit c gives the signs + 0 -, which mark c - 1
// and c. The rules of MACS3 3.1.0 drop both marks and report the highest
// position, c; MACS2's rules keep the first, c - 1. A positive slope marks c
// only and a negative one c - 1 only, under both sets of rules. So the two
// sets of rules together tell the three cases apart.
#include "../../src/exact_sum.h"
#include "rapidmacs/bdgpeakcall.h"
#include "rapidmacs/macs3_frag_workspace.h"

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

namespace {

using chromap::peaks::ExactSum;
using chromap::peaks::Macs3BdgTrack;
using chromap::peaks::Macs3FragNarrowPeakRow;

void Fail(const std::string& message) {
  std::fprintf(stderr, "FAIL test_exact_slope_sum: %s\n", message.c_str());
  std::exit(1);
}

double Sum(const std::vector<double>& terms) {
  ExactSum sum;
  for (double x : terms) sum.Add(x);
  return sum.Rounded();
}

// The summits of one peak that covers `island` exactly, as offsets into it.
std::vector<int32_t> Summits(const std::vector<float>& island, int32_t min_length, int rule) {
  const int32_t start = 10000;
  const int32_t end = start + static_cast<int32_t>(island.size());
  Macs3BdgTrack score, treat, lambda;
  score.p = {start, end, end + 10000};
  score.v = {0.f, 10.f, 0.f};
  treat.p = {start};
  treat.v = {0.f};
  for (size_t i = 0; i < island.size(); ++i) {
    treat.p.push_back(start + 1 + static_cast<int32_t>(i));
    treat.v.push_back(island[i]);
  }
  treat.p.push_back(end + 10000);
  treat.v.push_back(0.f);
  lambda.p = {end + 10000};
  lambda.v = {0.02f};
  std::vector<Macs3FragNarrowPeakRow> rows;
  if (!chromap::peaks::CollectMacs3FragNarrowPeakRowsFromTracks(
          "chr1", score, treat, lambda, 5.f, min_length, 0, 0.0, &rows, &treat.p, true,
          nullptr, rule)) {
    Fail("peak calling failed");
  }
  std::vector<int32_t> offsets;
  for (const Macs3FragNarrowPeakRow& row : rows) offsets.push_back(row.summit - start);
  return offsets;
}

std::string Show(const std::vector<int32_t>& offsets) {
  std::string text;
  for (int32_t offset : offsets) text += (text.empty() ? "" : ",") + std::to_string(offset);
  return text.empty() ? "none" : text;
}

// A slope of exactly 0 at offset c; a slope above 0 (sign 1) or below 0 (-1).
void ExpectSlope(const std::string& what, const std::vector<float>& island, int32_t min_length,
                 int32_t c, int sign) {
  const std::vector<int32_t> macs3 = Summits(island, min_length, chromap::peaks::kMacs3ExactSubpeaks);
  const std::vector<int32_t> macs2 = Summits(island, min_length, chromap::peaks::kMacs2ExactSubpeaks);
  const int32_t want3 = sign < 0 ? c - 1 : c;
  const int32_t want2 = sign > 0 ? c : c - 1;
  if (macs3 != std::vector<int32_t>(1, want3) || macs2 != std::vector<int32_t>(1, want2)) {
    Fail(what + ": summits " + Show(macs3) + " (rules of 3.1.0) and " + Show(macs2) +
         " (rules of MACS2), expected " + std::to_string(want3) + " and " + std::to_string(want2));
  }
}

// 2h + 1 bases, symmetric about the centre: 81,920 with 17 low values (11) on
// each side, low edges and a top that rises by one a base to the centre, times
// 0.1 as a float, which is what a control of a twentieth of the treatment makes
// of the pileup.
std::vector<float> WideIsland(uint32_t seed, int32_t h) {
  std::vector<int32_t> side(static_cast<size_t>(h), 81920);
  for (int n = 0; n < 17; ++n) {
    seed = seed * 1103515245u + 12345u;
    side[10 + (seed >> 8) % static_cast<uint32_t>(h - 100)] = 11;
  }
  for (int i = 0; i < 10; ++i) side[static_cast<size_t>(i)] = 11;
  for (int i = 0; i < 90; ++i) side[static_cast<size_t>(h - 90 + i)] += i;
  std::vector<float> island(static_cast<size_t>(2 * h + 1));
  for (int32_t i = 0; i < h; ++i) {
    island[static_cast<size_t>(i)] = island[static_cast<size_t>(2 * h - i)] =
        static_cast<float>(side[static_cast<size_t>(i)]) * 0.1f;
  }
  island[static_cast<size_t>(h)] = static_cast<float>(82010) * 0.1f;
  return island;
}

// 2h + 1 bases (h = 1600) that are not symmetric, with a slope of exactly 0 at
// the centre: outside a symmetric rise of 201 bases, 81,920 at offset +k faces
// 14 at -k for the k up to 1134 other than 620, and 14 faces 81,920 for the
// others. The k of each kind add up to 637,875.
std::vector<float> BalancedIsland() {
  const int32_t h = 1600;
  std::vector<float> island(static_cast<size_t>(2 * h + 1));
  int64_t up_sum = 0, down_sum = 0;
  for (int32_t k = 0; k <= h; ++k) {
    int32_t right = 81920 + (k <= 100 ? 101 - k : 0), left = right;
    if (k > 100) {
      const bool up = k <= 1134 && k != 620;
      (up ? up_sum : down_sum) += k;
      right = up ? 81920 : 14;
      left = up ? 14 : 81920;
    }
    island[static_cast<size_t>(h + k)] = static_cast<float>(right) * 0.1f;
    island[static_cast<size_t>(h - k)] = static_cast<float>(left) * 0.1f;
  }
  if (up_sum != 637875 || down_sum != 637875) Fail("the offsets of the balanced island do not balance");
  return island;
}

// 2h + 1 bases, symmetric, each value 0.8 of its inner neighbour as a float,
// from 65,536 at the centre: at h = 100 the smallest is 2^32 below the largest.
std::vector<float> SteepIsland(int32_t h) {
  std::vector<float> island(static_cast<size_t>(2 * h + 1));
  float value = 65536.f;
  for (int32_t k = 0; k <= h; ++k) {
    island[static_cast<size_t>(h + k)] = island[static_cast<size_t>(h - k)] = value;
    value *= 0.8f;
  }
  return island;
}

}  // namespace

int main() {
  // The summation itself, on sums that one running sum gets wrong.
  const double two53 = 9007199254740992.0;
  if (Sum({}) != 0.0 || Sum({0.0, -0.0}) != 0.0) Fail("an empty sum is not 0");
  if (Sum({1e100, 1.0, -1e100, 1e-100, 1e50, -1.0, -1e50}) != 1e-100) Fail("terms that cancel");
  if (Sum({two53, -0.5, -std::ldexp(1.0, -54)}) != two53 - 1.0) Fail("rounding below 2^53");
  if (Sum({two53, 1.0, std::ldexp(1.0, -100)}) != two53 + 2.0) Fail("half way, decided from below");
  if (Sum({two53 + 10.0, 1.0, std::ldexp(1.0, -100)}) != two53 + 12.0) Fail("half way above 2^53");
  if (Sum({two53 - 4.0, 0.5, std::ldexp(1.0, -54)}) != two53 - 3.0) Fail("half way below 2^53");
  if (Sum({1e16, 1.0, 1e-16}) != 10000000000000002.0) Fail("three magnitudes");
  const double a = 1e16 - 2.0, b = 1.0 - std::ldexp(1.0, -53);
  if (Sum({a, b, -a, -b}) != 0.0) Fail("a sum of 0 is not 0");
  std::vector<double> harmonic, alternating;
  for (int n = 1; n <= 1000; ++n) {
    harmonic.push_back(1.0 / n);
    alternating.push_back((n % 2 ? -1.0 : 1.0) / n);
  }
  if (Sum(harmonic) != std::strtod("0x1.df11f45f4e61ap+2", nullptr) ||
      Sum(alternating) != std::strtod("-0x1.62a2af1bd3624p-1", nullptr)) {
    Fail("a thousand terms");
  }

  // The weighted sum of the balanced island at its centre, in three orders.
  const int32_t h = 1600;
  const std::vector<float> balanced = BalancedIsland();
  ExactSum forward, backward, outward;
  double running = 0.0;
  for (int32_t k = -h; k <= h; ++k) {
    forward.Add(static_cast<double>(k) * balanced[static_cast<size_t>(h + k)]);
    backward.Add(static_cast<double>(-k) * balanced[static_cast<size_t>(h - k)]);
    running += static_cast<double>(k) * balanced[static_cast<size_t>(h + k)];
  }
  for (int32_t k = 1; k <= h; ++k) {
    outward.Add(static_cast<double>(k) * balanced[static_cast<size_t>(h + k)]);
    outward.Add(static_cast<double>(-k) * balanced[static_cast<size_t>(h - k)]);
  }
  if (forward.Rounded() != 0.0 || backward.Rounded() != 0.0 || outward.Rounded() != 0.0) {
    Fail("the weighted sum of the balanced island is not 0 in some order");
  }
  if (running == 0.0) Fail("one running sum is exact on the balanced island: it tests nothing");

  // Peaks. A window of 3,201 bases (a minimum length of 3,200) over a scaled
  // pileup: six symmetric islands, and one of them with the base after or
  // before the centre raised by the least a float can be.
  for (uint32_t seed = 1; seed <= 6; ++seed) {
    ExpectSlope("symmetric island " + std::to_string(seed), WideIsland(seed, h), 2 * h, h, 0);
  }
  std::vector<float> after = WideIsland(1, h), before = after;
  after[static_cast<size_t>(h + 1)] = std::nextafter(after[static_cast<size_t>(h + 1)], 1e30f);
  before[static_cast<size_t>(h - 1)] = std::nextafter(before[static_cast<size_t>(h - 1)], 1e30f);
  ExpectSlope("a slope just above 0", after, 2 * h, h, 1);
  ExpectSlope("a slope just below 0", before, 2 * h, h, -1);
  // The same window over an island that is not symmetric: adding opposite
  // values first does not help here.
  ExpectSlope("balanced island", balanced, 2 * h, h, 0);
  // An ordinary window of 201 bases over values that are far apart.
  ExpectSlope("steep island", SteepIsland(100), 200, 100, 0);
  // On a pileup of whole numbers the running sum is exact, so the rules without
  // the option give the same summits: the first island before its values are
  // scaled.
  std::vector<float> whole = WideIsland(1, h);
  for (float& value : whole) value = std::round(value * 10.f);
  ExpectSlope("whole numbers", whole, 2 * h, h, 0);
  if (Summits(whole, 2 * h, chromap::peaks::kMacs3Subpeaks) != std::vector<int32_t>(1, h) ||
      Summits(whole, 2 * h, chromap::peaks::kMacs2Subpeaks) != std::vector<int32_t>(1, h - 1)) {
    Fail("whole numbers: other summits without the option");
  }

  std::printf("PASS test_exact_slope_sum (the summation; with the exact-rounding rules a slope of 0, above 0 and below 0 on windows of 3,201 and 201 bases)\n");
  return 0;
}
