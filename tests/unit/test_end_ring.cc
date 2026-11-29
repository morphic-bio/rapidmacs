// The ring that orders fragment ends for start-sorted input must give the same
// tracks and summit endpoints as sorting the ends (RAPIDMACS_SORT_ENDS=1).
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <string>
#include <vector>

#include "rapidmacs/macs3_frag_workspace.h"

using namespace chromap::peaks;

static uint64_t g = 0x1234567887654321ULL;
static uint32_t Rnd() {
  g = g * 6364136223846793005ULL + 1442695040888963407ULL;
  return static_cast<uint32_t>(g >> 33);
}
static int32_t Between(int32_t lo, int32_t hi) {
  return lo + static_cast<int32_t>(Rnd() % static_cast<uint32_t>(hi - lo + 1));
}

struct Out {
  bool ok = false;
  std::vector<Macs3BdgTrack> treat, lambda;
  std::vector<std::vector<int32_t>> cs, ce;
};

static Out Run(std::vector<ChromFragments> by_chrom,
               const Macs3FragWorkspaceParams& wp, int threads, bool sort_ends) {
  if (sort_ends) setenv("RAPIDMACS_SORT_ENDS", "1", 1);
  else unsetenv("RAPIDMACS_SORT_ENDS");
  Out o;
  Macs3FragPeakWorkspace ws;
  o.ok = BuildMacs3FragTracksFromSortedFragments(&by_chrom, wp, &ws, threads, false);
  unsetenv("RAPIDMACS_SORT_ENDS");
  if (!o.ok) return o;
  o.treat = ws.treat_tracks;
  o.lambda = ws.lambda_tracks;
  o.cs = ws.pos_array_starts_capture;
  o.ce = ws.pos_array_ends_capture;
  return o;
}

static bool SameTracks(const std::vector<Macs3BdgTrack>& a,
                       const std::vector<Macs3BdgTrack>& b) {
  if (a.size() != b.size()) return false;
  for (size_t i = 0; i < a.size(); ++i) {
    if (a[i].p != b[i].p || a[i].v.size() != b[i].v.size()) return false;
    if (!a[i].v.empty() &&
        std::memcmp(a[i].v.data(), b[i].v.data(), a[i].v.size() * sizeof(float)))
      return false;
  }
  return true;
}

int main() {
  int bad = 0, compared = 0;
  for (int iter = 0; iter < 200; ++iter) {
    std::vector<ChromFragments> bc;
    const int nchrom = Between(1, 3);
    for (int c = 0; c < nchrom; ++c) {
      ChromFragments ch;
      ch.name = "chr" + std::to_string(c);
      const int32_t len = Between(100, 30000);
      ch.reference_length = len;
      const int n = (c == 0 && iter % 7 == 0) ? 1 : Between(1, 600);
      // equal starts, equal ends, short and (sometimes) very long fragments
      const int32_t maxlen = (iter % 3 == 0) ? 9000 : (iter % 3 == 1) ? 300 : 20;
      const int32_t grid = (iter % 2) ? 7 : 1;
      for (int i = 0; i < n; ++i) {
        Fragment f;
        f.start = Between(0, len - 2) / grid * grid;
        f.end = f.start + 1 + Between(0, maxlen) / grid * grid;
        f.count = (iter % 4 == 0) ? Between(1, 4) : 1;
        ch.frags.push_back(f);
      }
      std::sort(ch.frags.begin(), ch.frags.end(),
                [](const Fragment& a, const Fragment& b) {
                  return a.start != b.start ? a.start < b.start : a.end < b.end;
                });
      for (const Fragment& f : ch.frags) ch.max_end = std::max(ch.max_end, f.end);
      bc.push_back(ch);
    }
    Macs3FragWorkspaceParams wp;
    wp.effective_genome_size = Between(5000, 2000000);
    wp.llocal_bp = Between(20, 3000);
    wp.build_treatment_local_lambda_events = (iter % 5 != 0);
    wp.capture_raw_pos_array_endpoints = wp.build_treatment_local_lambda_events;
    wp.byte_parity_summits = true;
    wp.frag_pileup_max_count = (iter % 6 == 0) ? 2 : 0;
    const int threads = (iter % 2) ? 1 : 3;
    Out a = Run(bc, wp, threads, true);
    Out b = Run(bc, wp, threads, false);
    if (a.ok != b.ok) { ++bad; std::cerr << "acceptance differs iter " << iter << "\n"; continue; }
    if (!a.ok) continue;
    ++compared;
    if (!SameTracks(a.treat, b.treat) || !SameTracks(a.lambda, b.lambda) ||
        a.cs != b.cs || a.ce != b.ce) {
      ++bad;
      std::cerr << "FAIL iter " << iter << "\n";
    }
  }
  if (bad || compared < 150) {
    std::cerr << "FAIL: " << bad << " mismatches, " << compared << " compared\n";
    return 1;
  }
  std::cout << "PASS test_end_ring (" << compared << " random cases)\n";
  return 0;
}
