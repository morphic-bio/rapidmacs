// Randomised differential test: the fused controlled-lambda pass must produce
// exactly the tracks (breakpoints, values, scaled treatment, summit position
// union) of the original unfused structure, selected with
// RAPIDMACS_UNFUSED_CONTROL_WINDOWS=1, and the consuming overload must match
// the read-only one.
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <string>
#include <vector>

#include "rapidmacs/macs3_frag_workspace.h"

using namespace chromap::peaks;

namespace {

uint64_t g_state = 0x9e3779b97f4a7c15ULL;
uint32_t Rnd() {
  g_state = g_state * 6364136223846793005ULL + 1442695040888963407ULL;
  return static_cast<uint32_t>(g_state >> 33);
}
int32_t Between(int32_t lo, int32_t hi) {  // inclusive
  return lo + static_cast<int32_t>(Rnd() % static_cast<uint32_t>(hi - lo + 1));
}

std::vector<ChromFragments> RandomFragments(
    const std::vector<std::string>& names, const std::vector<int32_t>& lens,
    int max_frags, int32_t max_len, int32_t max_count, bool skip_last) {
  std::vector<ChromFragments> out;
  for (size_t c = 0; c < names.size(); ++c) {
    if (skip_last && c + 1 == names.size()) continue;
    ChromFragments ch;
    ch.name = names[c];
    ch.reference_length = (Rnd() % 4 == 0) ? 0 : lens[c];
    const int n = Between(1, max_frags);
    for (int i = 0; i < n; ++i) {
      Fragment f;
      f.start = Between(0, lens[c] - 2);
      f.end = std::min<int32_t>(lens[c], f.start + Between(1, max_len));
      if (f.end <= f.start) f.end = f.start + 1;
      f.count = Between(1, max_count);
      ch.frags.push_back(f);
      ch.max_end = std::max(ch.max_end, f.end);
    }
    std::sort(ch.frags.begin(), ch.frags.end(),
              [](const Fragment& a, const Fragment& b) {
                return a.start != b.start ? a.start < b.start : a.end < b.end;
              });
    out.push_back(ch);
  }
  return out;
}

struct Result {
  bool ok = false;
  std::vector<Macs3BdgTrack> treat, lambda;
  std::vector<std::vector<int32_t>> pos;
};

Result Run(const std::vector<ChromFragments>& treat,
           const std::vector<ChromFragments>& control,
           const Macs3FragWorkspaceParams& wp, const Macs3FragControlParams& cp,
           bool unfused, bool consume, int threads) {
  if (unfused) {
    setenv("RAPIDMACS_UNFUSED_CONTROL_WINDOWS", "1", 1);
  } else {
    unsetenv("RAPIDMACS_UNFUSED_CONTROL_WINDOWS");
  }
  Result r;
  Macs3FragPeakWorkspace ws;
  if (!BuildMacs3FragWorkspaceFromFragments(treat, wp, &ws)) return r;
  if (!FinalizeMacs3FragTreatTracks(&ws, threads)) return r;
  std::vector<ChromFragments> ctrl_copy = control;
  bool ok;
  if (consume) {
    ok = FinalizeMacs3FragLambdaTracksWithControl(&ws, &ctrl_copy, cp, threads);
  } else {
    ok = FinalizeMacs3FragLambdaTracksWithControl(&ws, control, cp, threads);
  }
  unsetenv("RAPIDMACS_UNFUSED_CONTROL_WINDOWS");
  r.ok = ok;
  if (!ok) return r;
  r.treat = ws.treat_tracks;
  r.lambda = ws.lambda_tracks;
  for (size_t i = 0; i < ws.chrom_names.size(); ++i) {
    std::vector<int32_t> v;
    if (i < ws.pos_array_packed.size()) v = ws.pos_array_packed[i].ToVector();
    if (v.empty() && i < ws.pos_array_positions.size()) {
      v = ws.pos_array_positions[i];
    }
    r.pos.push_back(v);
  }
  return r;
}

bool SameTracks(const std::vector<Macs3BdgTrack>& a,
                const std::vector<Macs3BdgTrack>& b) {
  if (a.size() != b.size()) return false;
  for (size_t i = 0; i < a.size(); ++i) {
    if (a[i].p != b[i].p) return false;
    if (a[i].v.size() != b[i].v.size()) return false;
    if (!a[i].v.empty() &&
        std::memcmp(a[i].v.data(), b[i].v.data(),
                    a[i].v.size() * sizeof(float)) != 0) {
      return false;
    }
  }
  return true;
}

// One worker handles several chromosomes with full refills, partial refills
// and partial output chunks. A short final chromosome reuses all six buffers.
bool CheckScratchReuse() {
  std::vector<ChromFragments> fragments;
  for (int count : {513, 257, 65, 64, 63, 1}) {
    ChromFragments ch;
    ch.name = "chr" + std::to_string(count);
    for (int i = 0; i < count; ++i) {
      Fragment f;
      f.start = 32 * i + 16;
      f.end = f.start + 8;
      ch.frags.push_back(f);
    }
    ch.max_end = ch.frags.back().end;
    ch.reference_length = ch.max_end + 32;
    fragments.push_back(ch);
  }
  Macs3FragWorkspaceParams wp;
  wp.llocal_bp = 14;
  Macs3FragControlParams cp;
  cp.treatment_fragment_length_bp = 2;
  cp.slocal_bp = 6;
  const auto reference = Run(fragments, fragments, wp, cp, true, false, 1);
  const auto actual = Run(fragments, fragments, wp, cp, false, true, 1);
  return reference.ok && actual.ok && reference.pos == actual.pos &&
         SameTracks(reference.treat, actual.treat) &&
         SameTracks(reference.lambda, actual.lambda);
}

}  // namespace

int main() {
  if (!CheckScratchReuse()) {
    std::cerr << "FAIL: reused window scratch differs from unfused tracks\n";
    return 1;
  }
  int failures = 0, compared = 0, rejected = 0;
  const std::vector<std::string> names = {"chrA", "chrB", "chrC"};
  for (int iter = 0; iter < 300; ++iter) {
    std::vector<int32_t> lens;
    for (size_t c = 0; c < names.size(); ++c) lens.push_back(Between(200, 6000));
    // Window sizes: d <= slocal <= llocal (slocal 0 = absent; llocal ==
    // slocal = no separate llocal window).
    const int32_t d = Between(1, 80);
    int32_t slocal = (Rnd() % 5 == 0) ? 0 : Between(d, 400);
    int32_t llocal = (Rnd() % 5 == 0) ? std::max(slocal, d) : Between(std::max(slocal, d), 2000);
    Macs3FragWorkspaceParams wp;
    wp.effective_genome_size = Between(5000, 2000000);
    wp.llocal_bp = llocal;
    wp.build_treatment_local_lambda_events = false;
    wp.capture_raw_pos_array_endpoints = false;
    wp.byte_parity_summits = (Rnd() % 6 != 0);
    wp.frag_pileup_max_count = (Rnd() % 4 == 0) ? Between(1, 3) : 0;
    Macs3FragControlParams cp;
    cp.slocal_bp = slocal;
    cp.treatment_fragment_length_bp = d + (Rnd() % 2 ? 0.0 : 0.5);
    cp.scale_to_large = Rnd() % 2;
    cp.keep_duplicates_all = Rnd() % 4 == 0;
    // Depth ratio: sometimes treatment deeper, sometimes control.
    const int tmax = (Rnd() % 2) ? 40 : 400;
    const int cmax = (Rnd() % 2) ? 40 : 400;
    std::vector<ChromFragments> treat = RandomFragments(
        names, lens, tmax, Between(1, 150), 3, false);
    std::vector<ChromFragments> control = RandomFragments(
        names, lens, cmax, Between(1, 150), 3, Rnd() % 5 == 0);
    const int threads = (iter % 3 == 0) ? 1 : 3;
    Result fused = Run(treat, control, wp, cp, false, false, threads);
    Result unfused = Run(treat, control, wp, cp, true, false, threads);
    Result consumed = Run(treat, control, wp, cp, false, true, threads);
    if (fused.ok != unfused.ok || fused.ok != consumed.ok) {
      std::cerr << "FAIL iter " << iter << ": acceptance differs\n";
      ++failures;
      continue;
    }
    if (!fused.ok) {
      ++rejected;
      continue;
    }
    ++compared;
    if (!SameTracks(fused.lambda, unfused.lambda) ||
        !SameTracks(fused.treat, unfused.treat) ||
        fused.pos != unfused.pos) {
      std::cerr << "FAIL iter " << iter << ": fused != unfused (d=" << d
                << " slocal=" << slocal << " llocal=" << llocal << ")\n";
      ++failures;
    }
    if (!SameTracks(fused.lambda, consumed.lambda) ||
        !SameTracks(fused.treat, consumed.treat) ||
        fused.pos != consumed.pos) {
      std::cerr << "FAIL iter " << iter << ": consuming != read-only\n";
      ++failures;
    }
  }
  if (compared < 150) {
    std::cerr << "FAIL: only " << compared << " cases compared (" << rejected
              << " rejected)\n";
    return 1;
  }
  if (failures != 0) return 1;
  std::cout << "PASS test_fused_control_lambda (" << compared
            << " random cases compared, " << rejected << " rejected)\n";
  return 0;
}
