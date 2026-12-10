#include "rapidmacs/bdgpeakcall.h"
#include "rapidmacs/macs3_frag_workspace.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

namespace {

void Fail(const std::string& message) {
  std::fprintf(stderr, "FAIL test_nolambda_call_summits: %s\n",
               message.c_str());
  std::exit(1);
}

std::vector<std::string> ReadNames(const std::string& path) {
  std::ifstream in(path.c_str());
  std::vector<std::string> names;
  std::string line;
  while (std::getline(in, line)) {
    std::stringstream ss(line);
    std::string field;
    for (int i = 0; i < 4 && std::getline(ss, field, '\t'); ++i) {
      if (i == 3) names.push_back(field);
    }
  }
  return names;
}

}  // namespace

int main() {
  using chromap::peaks::ChromFragments;
  using chromap::peaks::Fragment;
  using chromap::peaks::Macs3BdgTrack;
  using chromap::peaks::Macs3FragNarrowPeakRow;
  using chromap::peaks::Macs3FragPeakWorkspace;
  using chromap::peaks::Macs3FragWorkspaceParams;

  // --nolambda must not allocate treatment local-window events and must emit
  // a single constant background segment ending with the treatment track.
  ChromFragments chrom;
  chrom.name = "chr1";
  Fragment first;
  first.start = 100;
  first.end = 200;
  first.count = 2;
  chrom.frags.push_back(first);
  Fragment second;
  second.start = 150;
  second.end = 250;
  second.count = 1;
  chrom.frags.push_back(second);
  std::vector<ChromFragments> fragments(1, chrom);
  Macs3FragWorkspaceParams params;
  params.effective_genome_size = 1000;
  params.build_treatment_local_lambda_events = false;
  params.capture_raw_pos_array_endpoints = false;
  params.byte_parity_summits = true;
  Macs3FragPeakWorkspace workspace;
  if (!chromap::peaks::BuildMacs3FragWorkspaceFromFragments(
          fragments, params, &workspace)) {
    Fail("workspace build failed");
  }
  if (!workspace.events_by_chrom[0].lambda_end_window_events.empty()) {
    Fail("--nolambda retained local-window events");
  }
  if (!chromap::peaks::FinalizeMacs3FragTreatTracks(&workspace) ||
      !chromap::peaks::FinalizeMacs3FragGlobalLambdaTracks(&workspace)) {
    Fail("global-lambda finalization failed");
  }
  if (workspace.lambda_tracks.size() != 1 ||
      workspace.lambda_tracks[0].p.size() != 1 ||
      workspace.lambda_tracks[0].p[0] != 250 ||
      std::fabs(workspace.lambda_tracks[0].v[0] - 0.3f) > 1e-6f) {
    Fail("global lambda is not total_fragment_bp/effective_genome_size");
  }
  if (workspace.pos_array_positions[0] != workspace.treat_tracks[0].p) {
    Fail("--nolambda position array is not the treatment breakpoint array");
  }

  // Frozen subpeak cases. Here the smoothed slope is 0 at offset 106. MACS3
  // 3.1.0 marks 105 and 106, and neither passes the peak-shape filter, so the
  // summit is the midpoint of the 7-read plateau (offset 113) with and without
  // --call-summits. The exact slope gives the same. The rules of MACS2 and of
  // MACS3 through 3.0.4 keep the maximum and call 105.
  Macs3BdgTrack ppois;
  ppois.p = {1000, 1237, 2000};
  ppois.v = {0.f, 10.f, 0.f};
  Macs3BdgTrack treat;
  treat.p = {1000, 1003, 1022, 1040, 1069, 1087, 1139,
             1150, 1153, 1163, 1172, 1190, 1219, 1237, 2000};
  treat.v = {0.f, 2.f, 3.f, 4.f, 5.f, 6.f, 7.f,
             6.f, 5.f, 4.f, 5.f, 4.f, 3.f, 2.f, 0.f};
  Macs3BdgTrack lambda;
  lambda.p = {2000};
  lambda.v = {0.02f};
  const std::vector<int32_t> positions = treat.p;
  std::vector<Macs3FragNarrowPeakRow> single;
  if (!chromap::peaks::CollectMacs3FragNarrowPeakRowsFromTracks(
          "chr1", ppois, treat, lambda, 5.f, 150, 0, 0.0, &single,
          &positions, true, nullptr, false) ||
      single.size() != 1 || single[0].summit != 1113) {
    Fail("single-summit baseline changed");
  }
  std::vector<Macs3FragNarrowPeakRow> subpeaks;
  if (!chromap::peaks::CollectMacs3FragNarrowPeakRowsFromTracks(
          "chr1", ppois, treat, lambda, 5.f, 150, 0, 0.0, &subpeaks,
          &positions, true, nullptr, chromap::peaks::kMacs310Subpeaks) ||
      subpeaks.size() != 1 || subpeaks[0].summit != 1113) {
    Fail("MACS3 3.1.0's peak-shape filter was not reproduced");
  }
  std::vector<Macs3FragNarrowPeakRow> exact;
  if (!chromap::peaks::CollectMacs3FragNarrowPeakRowsFromTracks(
          "chr1", ppois, treat, lambda, 5.f, 150, 0, 0.0, &exact,
          &positions, true, nullptr, true) ||
      exact.size() != 1 || exact[0].summit != 1113) {
    Fail("with the exact slope, a maximum with a smoothed slope of 0 was not dropped");
  }
  std::vector<Macs3FragNarrowPeakRow> macs2;
  if (!chromap::peaks::CollectMacs3FragNarrowPeakRowsFromTracks(
          "chr1", ppois, treat, lambda, 5.f, 150, 0, 0.0, &macs2,
          &positions, true, nullptr, chromap::peaks::kMacs2Subpeaks) ||
      macs2.size() != 1 || macs2[0].summit != 1105) {
    Fail("MACS2's rules did not keep a maximum with a smoothed slope of 0");
  }
  // Two symmetric summits, at every fourth window width from 50 to 130 and at
  // three heights: the slope is exactly 0 at 1100 and at 1300. With the exact
  // slope both are marked twice and dropped at every height, and the peak keeps
  // its single summit. A rounding error keeps one or both at some heights.
  // MACS2's rules keep both, within one position.
  for (int height : {30, 30000, 3000000}) {
    for (int width = 50; width <= 130; width += 4) {
      Macs3BdgTrack s2, t2, l2;
      s2.p = {1000, 1400, 3000};
      s2.v = {0.f, 10.f, 0.f};
      t2.p = {1000};
      t2.v = {0.f};
      for (int x = 0; x < 400; ++x) {
        const int d = std::min(std::abs(x - 100), std::abs(x - 300));
        const float v = static_cast<float>(height / 3 + height * std::max(0, 90 - d) / 90);
        t2.p.push_back(1001 + x);
        t2.v.push_back(v);
      }
      t2.p.push_back(3000);
      t2.v.push_back(0.f);
      l2.p = {3000};
      l2.v = {0.02f};
      std::vector<Macs3FragNarrowPeakRow> both;
      if (!chromap::peaks::CollectMacs3FragNarrowPeakRowsFromTracks(
              "chr1", s2, t2, l2, 5.f, width, 0, 0.0, &both, &t2.p, true, nullptr, true) ||
          both.size() != 1 || both[0].summit != 1100) {
        Fail("with the exact slope, a symmetric summit was kept at some height or width");
      }
      both.clear();
      if (!chromap::peaks::CollectMacs3FragNarrowPeakRowsFromTracks(
              "chr1", s2, t2, l2, 5.f, width, 0, 0.0, &both, &t2.p, true, nullptr,
              chromap::peaks::kMacs2Subpeaks) ||
          both.size() != 2 || both[0].summit < 1099 || both[0].summit > 1100 ||
          both[1].summit < 1299 || both[1].summit > 1300) {
        Fail("MACS2's rules lost or moved a symmetric summit");
      }
    }
  }
  // The smoothed derivative has maxima at offset 55 and at 181, which is the
  // first position after the peak. 3.1.0 leaves the second out and calls 55;
  // with it, no maximum passes the filter.
  Macs3BdgTrack edge_score, edge_treat, edge_lambda;
  edge_score.p = {1000, 1181, 3000};
  edge_score.v = {0.f, 10.f, 0.f};
  edge_treat.p = {1000, 1014, 1028, 1046, 1069, 1083, 1094, 1097, 1119, 1151, 1181, 3000};
  edge_treat.v = {0.f, 9.f, 12.f, 10.f, 10.f, 2.f, 4.f, 2.f, 7.f, 5.f, 10.f, 0.f};
  edge_lambda.p = {3000};
  edge_lambda.v = {0.02f};
  std::vector<Macs3FragNarrowPeakRow> edge;
  if (!chromap::peaks::CollectMacs3FragNarrowPeakRowsFromTracks(
          "chr1", edge_score, edge_treat, edge_lambda, 5.f, 150, 0, 0.0, &edge,
          &edge_treat.p, true, nullptr, true) ||
      edge.size() != 1 || edge[0].summit != 1055) {
    Fail("a maximum at the first position after a peak was not left out");
  }

  // Multiple rows for one region share a peak number and receive MACS3's
  // recursive subpeak suffixes; the following region increments once.
  Macs3FragNarrowPeakRow a = subpeaks[0];
  Macs3FragNarrowPeakRow b = a;
  b.summit += 20;
  b.peak_off += 20;
  Macs3FragNarrowPeakRow c = a;
  c.start = 1400;
  c.end = 1600;
  c.summit = 1500;
  c.peak_off = 100;
  std::vector<Macs3FragNarrowPeakRow> named = {a, b, c};
  const std::string np = "/tmp/rapidmacs_nolambda_subpeaks.narrowPeak";
  const std::string sm = "/tmp/rapidmacs_nolambda_subpeaks.summits.bed";
  std::remove(np.c_str());
  std::remove(sm.c_str());
  if (!chromap::peaks::WriteMacs3FragNarrowPeakRows(
          &named, np, sm, nullptr, "sample", false)) {
    Fail("subpeak writer failed");
  }
  const std::vector<std::string> np_names = ReadNames(np);
  const std::vector<std::string> sm_names = ReadNames(sm);
  const std::vector<std::string> expected = {
      "sample_peak_1a", "sample_peak_1b", "sample_peak_2"};
  if (np_names != expected || sm_names != expected) {
    Fail("subpeak names do not match MACS3 PeakIO naming");
  }
  std::remove(np.c_str());
  std::remove(sm.c_str());
  std::printf("PASS test_nolambda_call_summits\n");
  return 0;
}
