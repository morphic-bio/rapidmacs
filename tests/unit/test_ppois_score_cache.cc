// Unit: the shared Poisson score cache never changes a score. Tracks built
// with a shared cache (alone, concurrently from several threads, with a table
// small enough to fill up, and with a cache built for another pseudocount or
// mode) equal tracks built with the call-local cache, and two caches in one
// process do not interfere.
#include "rapidmacs/macs3_frag_workspace.h"

#include <omp.h>

#include <cstdint>
#include <cstdio>
#include <cstring>
#include <vector>

namespace {

using chromap::peaks::Macs3BdgTrack;
using chromap::peaks::Macs3PpoisScoreCache;

int g_failed = 0;
void Require(bool ok, const char* what) {
  if (!ok) {
    std::fprintf(stderr, "FAIL: %s\n", what);
    ++g_failed;
  }
}

uint64_t g_state = 88172645463325252ull;
uint32_t Rand() {
  g_state ^= g_state << 13;
  g_state ^= g_state >> 7;
  g_state ^= g_state << 17;
  return static_cast<uint32_t>(g_state >> 11);
}

// Pileup-like integer depths and lambda-like fractional values, many repeats.
Macs3BdgTrack MakeTrack(size_t runs, bool integer_values, float scale) {
  Macs3BdgTrack t;
  int32_t pos = 0;
  for (size_t i = 0; i < runs; ++i) {
    pos += 1 + static_cast<int32_t>(Rand() % 40);
    t.p.push_back(pos);
    if (integer_values) {
      t.v.push_back(static_cast<float>(Rand() % 30));
    } else {
      t.v.push_back(0.05f + scale * static_cast<float>(Rand() % 400) / 100.0f);
    }
  }
  return t;
}

bool SameTrack(const Macs3BdgTrack& a, const Macs3BdgTrack& b) {
  return a.p == b.p && a.v.size() == b.v.size() &&
         (a.v.empty() ||
          std::memcmp(a.v.data(), b.v.data(), a.v.size() * sizeof(float)) == 0);
}

}  // namespace

int main() {
  const int kChroms = 24;
  std::vector<Macs3BdgTrack> treat, lambda;
  for (int c = 0; c < kChroms; ++c) {
    treat.push_back(MakeTrack(60000, true, 0));
    lambda.push_back(MakeTrack(60000, false, 1.0f));
  }
  for (int mode = 0; mode < 2; ++mode) {
    const bool quantize = mode == 1;
    const double pseudo = mode == 1 ? 0.0 : 0.5;
    std::vector<Macs3BdgTrack> ref(kChroms), got(kChroms);
    for (int c = 0; c < kChroms; ++c) {
      Require(chromap::peaks::BuildMacs3FragPpoisTrack(
                  treat[c], lambda[c], pseudo, &ref[c], quantize),
              "reference build");
    }
    // Shared cache, big and tiny (the tiny one fills and stops inserting).
    for (size_t expected : {static_cast<size_t>(1) << 20, static_cast<size_t>(1)}) {
      Macs3PpoisScoreCache cache(pseudo, quantize, expected);
#pragma omp parallel for schedule(dynamic, 1) num_threads(8)
      for (int c = 0; c < kChroms; ++c) {
        chromap::peaks::BuildMacs3FragPpoisTrack(treat[c], lambda[c], pseudo,
                                                 &got[c], quantize, &cache);
      }
      for (int c = 0; c < kChroms; ++c) {
        Require(SameTrack(ref[c], got[c]), "shared cache equals local cache");
      }
      // A second pass over a warm cache, serially, still matches.
      for (int c = 0; c < kChroms; ++c) {
        chromap::peaks::BuildMacs3FragPpoisTrack(treat[c], lambda[c], pseudo,
                                                 &got[c], quantize, &cache);
        Require(SameTrack(ref[c], got[c]), "warm shared cache");
      }
    }
    // A cache built for a different mode or pseudocount is ignored.
    Macs3PpoisScoreCache wrong(pseudo + 1.0, quantize, 1 << 16);
    Macs3PpoisScoreCache wrong_mode(pseudo, !quantize, 1 << 16);
    for (int c = 0; c < 3; ++c) {
      chromap::peaks::BuildMacs3FragPpoisTrack(treat[c], lambda[c], pseudo,
                                               &got[c], quantize, &wrong);
      Require(SameTrack(ref[c], got[c]), "mismatched pseudocount ignored");
      chromap::peaks::BuildMacs3FragPpoisTrack(treat[c], lambda[c], pseudo,
                                               &got[c], quantize, &wrong_mode);
      Require(SameTrack(ref[c], got[c]), "mismatched mode ignored");
    }
  }
  // Two independent pipeline-style callers at once, each with its own cache.
  {
    std::vector<Macs3BdgTrack> ref0(4), ref1(4), g0(4), g1(4);
    for (int c = 0; c < 4; ++c) {
      chromap::peaks::BuildMacs3FragPpoisTrack(treat[c], lambda[c], 0.0, &ref0[c], true);
      chromap::peaks::BuildMacs3FragPpoisTrack(treat[c], lambda[c], 0.5, &ref1[c], false);
    }
#pragma omp parallel sections num_threads(2)
    {
#pragma omp section
      {
        Macs3PpoisScoreCache cache(0.0, true, 1 << 18);
        for (int c = 0; c < 4; ++c)
          chromap::peaks::BuildMacs3FragPpoisTrack(treat[c], lambda[c], 0.0, &g0[c], true, &cache);
      }
#pragma omp section
      {
        Macs3PpoisScoreCache cache(0.5, false, 1 << 18);
        for (int c = 0; c < 4; ++c)
          chromap::peaks::BuildMacs3FragPpoisTrack(treat[c], lambda[c], 0.5, &g1[c], false, &cache);
      }
    }
    for (int c = 0; c < 4; ++c) {
      Require(SameTrack(ref0[c], g0[c]) && SameTrack(ref1[c], g1[c]),
              "two concurrent callers");
    }
  }
  if (g_failed != 0) return 1;
  std::printf("PASS: shared ppois score cache (24 chromosomes x 2 modes)\n");
  return 0;
}
