#include "rapidmacs/bdgpeakcall.h"

#include "rapidmacs/call_peaks.h"
#include "exact_sum.h"
#include "float_bp_table.h"
#include "macs3_q_rank.h"
#include "rapidmacs/peak_io.h"
#include "rapidmacs/stage_profile.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <map>
#include <mutex>
#include <sstream>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include <omp.h>
#include <zlib.h>

namespace chromap {
namespace peaks {

// (BuildMacs3PqTable is declared in rapidmacs/bdgpeakcall.h)

namespace {

bool StartsWith(const std::string& s, const char* prefix) {
  const size_t n = std::strlen(prefix);
  return s.size() >= n && s.compare(0, n, prefix) == 0;
}

void AddLocMacs3(std::map<std::string, Macs3BdgTrack>* by_chrom,
                 const std::string& chromosome, int32_t startpos, int32_t endpos,
                 float value, float baseline_value) {
  if (endpos <= 0) {
    return;
  }
  if (startpos < 0) {
    startpos = 0;
  }
  Macs3BdgTrack& ch = (*by_chrom)[chromosome];
  if (ch.p.empty()) {
    if (startpos > 0) {
      ch.p.push_back(startpos);
      ch.v.push_back(baseline_value);
    }
    ch.p.push_back(endpos);
    ch.v.push_back(value);
    return;
  }
  const float pre_v = ch.v.back();
  if (pre_v == value) {
    ch.p.back() = endpos;
  } else {
    ch.p.push_back(endpos);
    ch.v.push_back(value);
  }
}

bool ReadBedGraphMacs3Style(const std::string& path, float baseline_value,
                            std::map<std::string, Macs3BdgTrack>* out) {
  std::ifstream in(path.c_str());
  if (!in) {
    return false;
  }
  out->clear();
  std::string line;
  while (std::getline(in, line)) {
    if (line.empty()) {
      continue;
    }
    if (StartsWith(line, "track") || StartsWith(line, "#") ||
        StartsWith(line, "browse")) {
      continue;
    }
    std::istringstream iss(line);
    std::string chrom;
    std::string s1, s2, s3;
    if (!(iss >> chrom >> s1 >> s2 >> s3)) {
      continue;
    }
    const int32_t start = static_cast<int32_t>(std::strtol(s1.c_str(), nullptr, 10));
    const int32_t end = static_cast<int32_t>(std::strtol(s2.c_str(), nullptr, 10));
    const float val = static_cast<float>(std::strtod(s3.c_str(), nullptr));
    if (end <= start) {
      continue;
    }
    AddLocMacs3(out, chrom, start, end, val, baseline_value);
  }
  return in.eof() || !in.bad();
}

struct PeakPiece {
  int32_t start = 0;
  int32_t end = 0;
  float value = 0.f;
};

void ClosePeakMacs3(const std::vector<PeakPiece>& peak_content, int32_t min_length,
                    std::vector<std::pair<int32_t, int32_t>>* out_ivs) {
  if (peak_content.empty()) {
    return;
  }
  const int32_t peak_length = peak_content.back().end - peak_content.front().start;
  if (peak_length < min_length) {
    return;
  }
  out_ivs->emplace_back(peak_content.front().start, peak_content.back().end);
}

// Mirrors MACS3 Signal/BedGraph.py bedGraphTrackI.call_peaks (call_summits ignored
// for interval bounds; summits are not written in diagnostic BED3 mode).
void CallPeaksOnTrack(const Macs3BdgTrack& tr, float cutoff, int32_t min_length,
                      int32_t max_gap,
                      std::vector<std::pair<int32_t, int32_t>>* out_ivs) {
  out_ivs->clear();
  const size_t n = tr.v.size();
  if (n == 0 || tr.p.size() != n) {
    return;
  }
  std::vector<char> above(n);
  size_t n_above = 0;
  for (size_t i = 0; i < n; ++i) {
    // MACS3 BedGraph/ScoreTrack bdgpeakcall includes values equal to the
    // cutoff. This diagnostic path intentionally differs from callpeak's
    // CallPeakUnit thresholding below, which uses a strict comparison.
    above[i] = (tr.v[i] >= cutoff) ? 1 : 0;
    if (above[i]) {
      ++n_above;
    }
  }
  if (n_above == 0) {
    return;
  }
  std::vector<int32_t> endpos;
  std::vector<int32_t> startpos;
  std::vector<float> vals;
  endpos.reserve(n_above);
  startpos.reserve(n_above);
  vals.reserve(n_above);
  for (size_t i = 0; i < n; ++i) {
    if (!above[i]) {
      continue;
    }
    endpos.push_back(tr.p[i]);
    vals.push_back(tr.v[i]);
  }
  for (size_t i = 0; i < n; ++i) {
    if (!above[i]) continue;
    startpos.push_back(i == 0 ? 0 : tr.p[i - 1]);
  }
  if (startpos.size() != endpos.size()) {
    return;
  }
  std::vector<PeakPiece> peak_content;
  peak_content.reserve(endpos.size());
  {
    PeakPiece pc;
    pc.start = startpos[0];
    pc.end = endpos[0];
    pc.value = vals[0];
    peak_content.push_back(pc);
  }
  for (size_t i = 1; i < startpos.size(); ++i) {
    if (startpos[i] - peak_content.back().end <= max_gap) {
      PeakPiece pc;
      pc.start = startpos[i];
      pc.end = endpos[i];
      pc.value = vals[i];
      peak_content.push_back(pc);
    } else {
      ClosePeakMacs3(peak_content, min_length, out_ivs);
      peak_content.clear();
      PeakPiece pc;
      pc.start = startpos[i];
      pc.end = endpos[i];
      pc.value = vals[i];
      peak_content.push_back(pc);
    }
  }
  if (!peak_content.empty()) {
    ClosePeakMacs3(peak_content, min_length, out_ivs);
  }
}

}  // namespace

bool RunMacs3StyleBdgPeakCallFromBedGraph(const std::string& path_bdg,
                                          const std::string& path_bed_out,
                                          float cutoff, int32_t min_length,
                                          int32_t max_gap) {
  if (path_bdg.empty() || path_bed_out.empty() || min_length < 1 || max_gap < 0) {
    return false;
  }
  std::map<std::string, Macs3BdgTrack> tracks;
  if (!ReadBedGraphMacs3Style(path_bdg, 0.f, &tracks)) {
    return false;
  }
  std::vector<std::string> chroms;
  chroms.reserve(tracks.size());
  for (const auto& kv : tracks) {
    chroms.push_back(kv.first);
  }
  std::sort(chroms.begin(), chroms.end());

  std::vector<std::pair<std::string, std::pair<int32_t, int32_t>>> all;
  for (const std::string& c : chroms) {
    const Macs3BdgTrack& tr = tracks[c];
    std::vector<std::pair<int32_t, int32_t>> ivs;
    CallPeaksOnTrack(tr, cutoff, min_length, max_gap, &ivs);
    for (const auto& iv : ivs) {
      all.emplace_back(c, iv);
    }
  }
  std::sort(all.begin(), all.end(),
            [](const std::pair<std::string, std::pair<int32_t, int32_t>>& a,
               const std::pair<std::string, std::pair<int32_t, int32_t>>& b) {
              if (a.first != b.first) {
                return a.first < b.first;
              }
              if (a.second.first != b.second.first) {
                return a.second.first < b.second.first;
              }
              return a.second.second < b.second.second;
            });

  FILE* fp = std::fopen(path_bed_out.c_str(), "w");
  if (fp == nullptr) {
    return false;
  }
  for (const auto& e : all) {
    if (e.second.second <= e.second.first) {
      std::fclose(fp);
      return false;
    }
    if (std::fprintf(fp, "%s\t%d\t%d\n", e.first.c_str(), static_cast<int>(e.second.first),
                     static_cast<int>(e.second.second)) < 0) {
      std::fclose(fp);
      return false;
    }
  }
  if (std::fclose(fp) != 0) {
    return false;
  }
  return true;
}

// --- MACS3-style narrowPeak: bdgpeakcall regions on ppois, summit = max(treat) chunk ---

struct PpoisMergePiece {
  int32_t start = 0;
  int32_t end = 0;
};

struct PpoisMergedRegion {
  int32_t start = 0;
  int32_t end = 0;
  std::vector<PpoisMergePiece> pieces;
};

static double LookupQFromPqTable(const std::map<double, double>& p_to_q,
                                 double p_mlog);

float BdgValueAtOrZero(const Macs3BdgTrack& tr, int32_t pos) {
  if (tr.p.empty() || tr.v.size() != tr.p.size()) {
    return 0.f;
  }
  const auto it = std::upper_bound(tr.p.begin(), tr.p.end(), pos);
  if (it == tr.p.end()) {
    return 0.f;
  }
  const size_t j = static_cast<size_t>(it - tr.p.begin());
  const int32_t left = (j == 0) ? 0 : tr.p[j - 1];
  return (pos >= left) ? tr.v[j] : 0.f;
}

// First index i >= from' with v[i] > value (std::upper_bound over the whole
// vector, when the answer is known to be at or after `from`; otherwise falls
// back to a full bisection), found by galloping forward from `from`.
size_t GallopUpperBound(const std::vector<int32_t>& v, size_t from,
                        int32_t value) {
  const size_t n = v.size();
  if (from > n || (from > 0 && v[from - 1] > value)) {
    return static_cast<size_t>(std::upper_bound(v.begin(), v.end(), value) -
                               v.begin());
  }
  if (from == n || v[from] > value) return from;
  size_t step = 1;
  size_t k = from;  // v[k] <= value
  while (k + step < n && v[k + step] <= value) {
    k += step;
    step <<= 1;
  }
  const size_t hi = std::min(n, k + step + 1);
  return static_cast<size_t>(
      std::upper_bound(v.begin() + k + 1, v.begin() + hi, value) - v.begin());
}

// std::lower_bound over the whole vector, given that the answer is at or after
// `from` (a valid lower bound on it); galloping forward from `from`.
size_t GallopLowerBound(const std::vector<int32_t>& v, size_t from,
                        int32_t value) {
  const size_t n = v.size();
  if (from >= n || v[from] >= value) return from;
  size_t step = 1;
  size_t k = from;  // v[k] < value
  while (k + step < n && v[k + step] < value) {
    k += step;
    step <<= 1;
  }
  const size_t hi = std::min(n, k + step + 1);
  return static_cast<size_t>(
      std::lower_bound(v.begin() + k + 1, v.begin() + hi, value) - v.begin());
}

// BdgValueAtOrZero for a sequence of mostly ascending queries: remembers where
// the last query landed and gallops forward from there, so the many chunks of
// one region cost a few steps each instead of a binary search over the whole
// track. Any query (including a lower one) returns exactly what
// BdgValueAtOrZero returns.
class BdgCursor {
 public:
  explicit BdgCursor(const Macs3BdgTrack& tr) : tr_(tr), j_(0) {}
  float ValueAtOrZero(int32_t pos) {
    const size_t n = tr_.p.size();
    if (n == 0 || tr_.v.size() != n) return 0.f;
    const int32_t* p = tr_.p.data();
    size_t lo = 0;
    if (j_ > 0 && j_ <= n && p[j_ - 1] <= pos) lo = j_;  // answer is >= j_
    // First index in [lo, n) with p[idx] > pos, found by galloping from lo.
    size_t j = lo;
    if (j < n && p[j] <= pos) {
      size_t step = 1;
      size_t k = j;  // invariant: p[k] <= pos
      while (k + step < n && p[k + step] <= pos) {
        k += step;
        step <<= 1;
      }
      const size_t hi = std::min(n, k + step + 1);
      j = static_cast<size_t>(std::upper_bound(p + k + 1, p + hi, pos) - p);
    }
    j_ = j;
    if (j == n) return 0.f;
    const int32_t left = (j == 0) ? 0 : p[j - 1];
    return (pos >= left) ? tr_.v[j] : 0.f;
  }

 private:
  const Macs3BdgTrack& tr_;
  size_t j_;
};

// Same as CallPeaksOnTrack, but also records each above-cutoff segment as a PpoisMergePiece
// (genomic [start, end) from bdg, value = ppois for that run).
void CallPpoisTrackMergedRegions(
    const Macs3BdgTrack& tr, float cutoff, int32_t min_length, int32_t max_gap,
    std::vector<PpoisMergedRegion>* out,
    const std::map<double, double>* p_to_q = nullptr,
    bool pscore_keys_are_float = false) {
  out->clear();
  const size_t n = tr.v.size();
  if (n == 0 || tr.p.size() != n) {
    return;
  }
  double pscore_cutoff = std::numeric_limits<double>::infinity();
  if (p_to_q != nullptr) {
    // qscore is monotone in pscore. Convert the q cutoff once to the lowest
    // pscore key that passes instead of materializing a duplicate q track or
    // performing a map lookup for every genomic run.
    for (const auto& kv : *p_to_q) {
      if (static_cast<float>(kv.second) > cutoff) {
        pscore_cutoff = kv.first;
        break;
      }
    }
  }
  std::vector<char> above(n);
  size_t n_above = 0;
  for (size_t i = 0; i < n; ++i) {
    bool pass = false;
    if (p_to_q == nullptr) {
      // MACS3 CallPeakUnit.apply_multiple_cutoffs uses score > cutoff for
      // both p- and q-value modes. Equality must not enter a peak region.
      pass = tr.v[i] > cutoff;
    } else if (std::isfinite(pscore_cutoff)) {
      const double key =
          pscore_keys_are_float
              ? static_cast<double>(static_cast<float>(tr.v[i]))
              : std::round(static_cast<double>(tr.v[i]) * 1e5) / 1e5;
      pass = key >= pscore_cutoff;
    }
    above[i] = pass ? 1 : 0;
    if (above[i]) {
      ++n_above;
    }
  }
  if (n_above == 0) {
    return;
  }
  std::vector<int32_t> endpos;
  std::vector<int32_t> startpos;
  endpos.reserve(n_above);
  startpos.reserve(n_above);
  for (size_t i = 0; i < n; ++i) {
    if (!above[i]) {
      continue;
    }
    endpos.push_back(tr.p[i]);
  }
  for (size_t i = 0; i < n; ++i) {
    if (!above[i]) continue;
    startpos.push_back(i == 0 ? 0 : tr.p[i - 1]);
  }
  if (startpos.size() != endpos.size()) {
    return;
  }
  struct PeakPiece {
    int32_t start = 0;
    int32_t end = 0;
  };
  auto close_peak = [&](const std::vector<PeakPiece>& pc,
                          std::vector<PpoisMergedRegion>* dst) {
    if (pc.empty()) {
      return;
    }
    const int32_t peak_length = pc.back().end - pc.front().start;
    if (peak_length < min_length) {
      return;
    }
    PpoisMergedRegion r;
    r.start = pc.front().start;
    r.end = pc.back().end;
    r.pieces.reserve(pc.size());
    for (const auto& a : pc) {
      PpoisMergePiece e;
      e.start = a.start;
      e.end = a.end;
      r.pieces.push_back(e);
    }
    dst->push_back(std::move(r));
  };
  std::vector<PeakPiece> peak_content;
  peak_content.reserve(endpos.size());
  {
    PeakPiece pc;
    pc.start = startpos[0];
    pc.end = endpos[0];
    peak_content.push_back(pc);
  }
  for (size_t i = 1; i < startpos.size(); ++i) {
    if (startpos[i] - peak_content.back().end <= max_gap) {
      PeakPiece pc;
      pc.start = startpos[i];
      pc.end = endpos[i];
      peak_content.push_back(pc);
    } else {
      close_peak(peak_content, out);
      peak_content.clear();
      PeakPiece pc;
      pc.start = startpos[i];
      pc.end = endpos[i];
      peak_content.push_back(pc);
    }
  }
  if (!peak_content.empty()) {
    close_peak(peak_content, out);
  }
}

// MACS3 narrowPeak col 5 (score): int(10 * peak[score_column]). With `-p`
// cutoff, score_column is 'pscore' (-log10 pvalue); with `-q` cutoff, it is
// 'qscore'. Python's int() truncates toward zero — NOT round-half-up.
// MACS3 does not clamp this value to the nominal narrowPeak [0,1000] range;
// highly significant peaks can therefore have scores above 1000.
static int NarrowPeakIntScoreQ(double neg_log10_q) {
  if (neg_log10_q < 0.0) {
    return 0;
  }
  int s = static_cast<int>(10.0 * neg_log10_q);
  if (s < 0) {
    s = 0;
  }
  return s;
}

bool RunMacs3FragPpoisNarrowPeaks(
    const std::string& path_ppois_bdg, const std::string& path_treat_bdg,
    const std::string& path_lambda_bdg, float cutoff, int32_t min_length,
    int32_t max_gap, double pseudocount, const std::string& path_narrowpeak,
    const std::string& path_summits_bed, StageProfileCollector* stage_profile,
    int64_t profile_input_frag_rows, const std::string& name_prefix,
    Macs3FragThresholdMode threshold_mode, double qvalue_cutoff) {
  if (path_ppois_bdg.empty() || path_treat_bdg.empty() || path_lambda_bdg.empty() ||
      (path_narrowpeak.empty() && path_summits_bed.empty()) || min_length < 1 ||
      max_gap < 0) {
    return false;
  }
  std::map<std::string, Macs3BdgTrack> m_p;
  std::map<std::string, Macs3BdgTrack> m_t;
  std::map<std::string, Macs3BdgTrack> m_l;
  if (!ReadBedGraphMacs3Style(path_ppois_bdg, 0.f, &m_p) ||
      !ReadBedGraphMacs3Style(path_treat_bdg, 0.f, &m_t) ||
      !ReadBedGraphMacs3Style(path_lambda_bdg, 0.f, &m_l)) {
    return false;
  }
  std::vector<std::string> chrom_names;
  for (const auto& kv : m_p) {
    chrom_names.push_back(kv.first);
  }
  std::sort(chrom_names.begin(), chrom_names.end());
  std::vector<Macs3BdgTrack> ppois_tracks;
  std::vector<Macs3BdgTrack> treat_tracks;
  std::vector<Macs3BdgTrack> lambda_tracks;
  ppois_tracks.reserve(chrom_names.size());
  treat_tracks.reserve(chrom_names.size());
  lambda_tracks.reserve(chrom_names.size());
  for (const std::string& chrom : chrom_names) {
    ppois_tracks.push_back(m_p[chrom]);
    const auto itt = m_t.find(chrom);
    const auto itl = m_l.find(chrom);
    treat_tracks.push_back(itt == m_t.end() ? Macs3BdgTrack() : itt->second);
    lambda_tracks.push_back(itl == m_l.end() ? Macs3BdgTrack() : itl->second);
  }
  return RunMacs3FragPpoisNarrowPeaksFromTracks(
      chrom_names, ppois_tracks, treat_tracks, lambda_tracks, cutoff, min_length,
      max_gap, pseudocount, path_narrowpeak, path_summits_bed, stage_profile,
      profile_input_frag_rows, name_prefix, threshold_mode, qvalue_cutoff);
}

bool RunMacs3FragPpoisNarrowPeaksFromTracks(
    const std::vector<std::string>& chrom_names,
    const std::vector<Macs3BdgTrack>& ppois_tracks,
    const std::vector<Macs3BdgTrack>& treat_tracks,
    const std::vector<Macs3BdgTrack>& lambda_tracks,
    float cutoff, int32_t min_length, int32_t max_gap, double pseudocount,
    const std::string& path_narrowpeak, const std::string& path_summits_bed,
    StageProfileCollector* stage_profile, int64_t profile_input_frag_rows,
    const std::string& name_prefix, Macs3FragThresholdMode threshold_mode,
    double qvalue_cutoff) {
  const bool q_mode = threshold_mode == Macs3FragThresholdMode::kQValue;
  if (threshold_mode != Macs3FragThresholdMode::kPValue && !q_mode) {
    return false;
  }
  if ((!q_mode && (std::isnan(cutoff) || cutoff < 0.f)) ||
      (q_mode && (std::isnan(qvalue_cutoff) || qvalue_cutoff <= 0.0 ||
                  qvalue_cutoff > 1.0))) {
    return false;
  }
  const float effective_cutoff =
      q_mode ? static_cast<float>(-std::log10(qvalue_cutoff)) : cutoff;
  return RunMacs3FragPpoisNarrowPeaksFromTracks(
      chrom_names, ppois_tracks, treat_tracks, lambda_tracks, effective_cutoff,
      min_length, max_gap, pseudocount, path_narrowpeak, path_summits_bed,
      stage_profile, profile_input_frag_rows, name_prefix, q_mode,
      /*macs3_float_qvalue_math=*/true,
      /*pos_array_positions=*/nullptr);
}

bool RunMacs3FragPpoisNarrowPeaksFromTracks(
    const std::vector<std::string>& chrom_names,
    const std::vector<Macs3BdgTrack>& ppois_tracks,
    const std::vector<Macs3BdgTrack>& treat_tracks,
    const std::vector<Macs3BdgTrack>& lambda_tracks,
    float cutoff, int32_t min_length, int32_t max_gap, double pseudocount,
    const std::string& path_narrowpeak, const std::string& path_summits_bed,
    StageProfileCollector* stage_profile, int64_t profile_input_frag_rows,
    const std::string& name_prefix, bool cutoff_is_qvalue,
    bool macs3_float_qvalue_math,
    const std::vector<std::vector<int32_t>>* pos_array_positions,
    int subpeaks, double fold_enrichment_cutoff) {
  if ((path_narrowpeak.empty() && path_summits_bed.empty()) || min_length < 1 ||
      max_gap < 0 || chrom_names.size() != ppois_tracks.size() ||
      chrom_names.size() != treat_tracks.size() ||
      chrom_names.size() != lambda_tracks.size() ||
      std::isnan(fold_enrichment_cutoff) || fold_enrichment_cutoff < 0.0 ||
      (pos_array_positions != nullptr &&
       chrom_names.size() != pos_array_positions->size())) {
    return false;
  }
  StageProfileCollector::Tick t_regions_start{};
  if (stage_profile) {
    t_regions_start = StageProfileCollector::Now();
  }
  // Build the genome-wide pqtable before region collection: q-value mode
  // thresholds the qscore track, while peak p/q columns are still evaluated
  // from the original pscore track at the selected summit.
  std::map<double, double> pqtable;
  BuildMacs3PqTable(ppois_tracks, &pqtable, macs3_float_qvalue_math);
  std::vector<Macs3FragNarrowPeakRow> w;
  w.reserve(256);
  for (size_t ci = 0; ci < chrom_names.size(); ++ci) {
    const std::vector<int32_t>* pap =
        pos_array_positions == nullptr ? nullptr : &pos_array_positions->at(ci);
    if (!CollectMacs3FragNarrowPeakRowsFromTracks(
            chrom_names[ci], ppois_tracks[ci], treat_tracks[ci],
            lambda_tracks[ci],
            cutoff, min_length, max_gap, pseudocount, &w, pap,
            macs3_float_qvalue_math,
            cutoff_is_qvalue ? &pqtable : nullptr,
            subpeaks)) {
      return false;
    }
  }
  FilterMacs3FragNarrowPeakRowsByFoldEnrichment(
      &w, fold_enrichment_cutoff);
  StageProfileCollector::Tick t_np_start{};
  if (stage_profile) {
    const int64_t in_fr =
        profile_input_frag_rows >= 0 ? profile_input_frag_rows : 0;
    stage_profile->Record("bdgpeakcall_regions", t_regions_start,
                          StageProfileCollector::Now(), in_fr,
                          static_cast<int64_t>(w.size()), 0,
                          "in_memory_tracks");
    t_np_start = StageProfileCollector::Now();
  }
  if (!WriteMacs3FragNarrowPeakRows(&w, path_narrowpeak, path_summits_bed,
                                    &pqtable, name_prefix, cutoff_is_qvalue)) {
    return false;
  }
  if (stage_profile) {
    const StageProfileCollector::Tick t_summits_end = StageProfileCollector::Now();
    const StageProfileCollector::Tick tm0 = StageProfileCollector::Now();
    int64_t bbytes = 0, sbytes = 0;
    if (!path_narrowpeak.empty()) {
      (void)StageProfileCollector::FileMetrics(path_narrowpeak, &bbytes, nullptr);
    }
    if (!path_summits_bed.empty()) {
      (void)StageProfileCollector::FileMetrics(path_summits_bed, &sbytes, nullptr);
    }
    const StageProfileCollector::Tick tm1 = StageProfileCollector::Now();
    const int64_t in_fr = profile_input_frag_rows >= 0 ? profile_input_frag_rows : 0;
    stage_profile->Record("narrowpeak_summits", t_np_start, t_summits_end, in_fr,
                          static_cast<int64_t>(w.size()), bbytes + sbytes,
                          "in_memory_tracks");
    stage_profile->Record("profile_file_metrics_narrowpeak_summits", tm0, tm1, 0, 0,
                          bbytes + sbytes, "stat_size_only");
  }
  return true;
}

namespace {

// A MACS3 peak_content chunk after splitting score runs at every position in
// the merged treatment/control position array.
struct Macs3SummitChunk {
  int32_t start = 0;
  int32_t end = 0;
  float treat = 0.f;
  float control = 0.f;
};

int SmoothedDerivativeSign(double x) {
  // SignalProcessing.maxima rounds the Savitzky-Golay derivative to 16
  // decimals before np.sign. nearbyint follows the default ties-to-even mode.
  const double rounded = std::nearbyint(x * 1.0e16) / 1.0e16;
  return (rounded > 0.0) - (rounded < 0.0);
}

// --macs3-legacy-summits: the smoothed slope as MACS3 computes it, in floating
// point. MACS takes the weights from numpy.linalg.pinv, which returns
// k/sum(k^2) with rounding errors that depend on the linear algebra library and
// on the kernels it selects for the processor, and adds the products in that
// library's dot product. RapidMACS carries the weights of one library, OpenBLAS
// 0.3.34 with its Haswell kernels (the library of NumPy 2.5.5's package), for
// the odd windows up to kSavgolMaxWindow, and adds in the order of that kernel.
// With them it writes the files MACS3 3.1.0 writes on that library; with other
// kernels MACS3 itself writes other files (docs/methodology.md, section 8.1).
#include "savgol_openblas_haswell.inc"

struct LegacySlopeTable {
  std::vector<double> weights;  // windows 3, 5, ... one after the other
  std::vector<size_t> start;    // by half window
  bool ok = false;
};

uint64_t LittleEndian(const unsigned char* p, int bytes) {
  uint64_t v = 0;
  for (int i = bytes - 1; i >= 0; --i) v = (v << 8) | p[i];
  return v;
}

const LegacySlopeTable& GetLegacySlopeTable() {
  static LegacySlopeTable table;
  static std::once_flag once;
  std::call_once(once, [] {
    std::vector<unsigned char> raw(kSavgolRawBytes);
    uLongf size = static_cast<uLongf>(raw.size());
    if (uncompress(raw.data(), &size, kSavgolZ, sizeof(kSavgolZ)) != Z_OK || size != raw.size()) return;
    table.start.assign(static_cast<size_t>(kSavgolMaxWindow) / 2 + 1, 0);
    size_t at = 0;
    for (int32_t window = 3; window <= kSavgolMaxWindow; window += 2) {
      const int32_t half = window / 2;
      double denom = 0.0;
      for (int32_t k = -half; k <= half; ++k) denom += static_cast<double>(k) * static_cast<double>(k);
      table.start[static_cast<size_t>(half)] = table.weights.size();
      const uint64_t centre_bits = LittleEndian(raw.data() + at, 8);
      at += 8;
      for (int32_t k = -half; k <= half; ++k) {
        if (k == 0) {
          double centre;
          std::memcpy(&centre, &centre_bits, sizeof(centre));
          table.weights.push_back(centre);
          continue;
        }
        const uint32_t bits = static_cast<uint32_t>(LittleEndian(raw.data() + at, 4));
        at += 4;
        float difference;
        std::memcpy(&difference, &bits, sizeof(difference));
        table.weights.push_back(static_cast<double>(k) / denom + static_cast<double>(difference));
      }
    }
    table.ok = at == raw.size();
  });
  return table;
}

// The weights of an odd window, or nullptr when the table has none.
const double* LegacySlopeWeights(int32_t window) {
  if (window < 3 || window > kSavgolMaxWindow || window % 2 == 0) return nullptr;
  const LegacySlopeTable& table = GetLegacySlopeTable();
  return table.ok ? table.weights.data() + table.start[static_cast<size_t>(window / 2)] : nullptr;
}

// cblas_ddot as OpenBLAS's Haswell kernel adds it: sixteen partial sums, each
// with a fused multiply-add, joined pairwise, then the last n % 16 products
// one after the other without fusing. Equal bit for bit to numpy.convolve on
// that library for every odd window up to 2001 (tools/check_savgol_dot.py).
// std::fma is exact on every machine.
#if defined(__x86_64__) && defined(__GNUC__) && defined(__ELF__) && !defined(RAPIDMACS_NO_TARGET_CLONES)
__attribute__((target_clones("fma", "default")))
#endif
void LegacySlopes(const double* x, size_t outputs, const double* w, int32_t window, double* out) {
  const int32_t blocked = window & -16;
  for (size_t i = 0; i < outputs; ++i) {
    const double* v = x + i;
    double acc[16] = {0.0};
    for (int32_t j = 0; j < blocked; j += 16)
      for (int32_t l = 0; l < 16; ++l) acc[l] = std::fma(v[j + l], w[j + l], acc[l]);
    double h[4][2];
    for (int q = 0; q < 4; ++q) {
      h[q][0] = acc[4 * q] + acc[4 * q + 2];
      h[q][1] = acc[4 * q + 1] + acc[4 * q + 3];
    }
    const double a0 = h[0][0] + h[1][0], a1 = h[0][1] + h[1][1];
    const double b0 = h[2][0] + h[3][0], b1 = h[2][1] + h[3][1];
    double dot = (a0 + b0) + (a1 + b1);
    for (int32_t j = blocked; j < window; ++j) dot = dot + v[j] * w[j];
    out[i] = dot;
  }
}

// True when one running sum of k * value over a window of half width `half`, in
// a double, is exact at every position. Every value is a whole multiple of one
// power of two, q (its lowest bit that is set anywhere), and below 2^top in
// magnitude. The products and every partial sum are then whole multiples of q
// below half * (half + 1) * 2^top, and a double holds each of them while that is
// at most 2^53 q. So it is for a pileup of whole numbers, and for a scaled
// pileup unless the window is wide or the values are far apart: a float has 24
// bits, which leaves 29 of a double's 53 for the sum of the weights and the
// ratio of the values.
bool RunningSlopeSumIsExact(const std::vector<float>& values, int32_t half) {
  int lowest = std::numeric_limits<int>::max();
  int top = std::numeric_limits<int>::min();
  for (const float value : values) {
    uint32_t bits;
    std::memcpy(&bits, &value, sizeof(bits));
    const int field = static_cast<int>((bits >> 23) & 0xffu);
    uint32_t mantissa = bits & 0x7fffffu;
    if (field == 0xff) return false;  // not finite
    if (field == 0 && mantissa == 0) continue;
    // value = mantissa * 2^exponent
    int exponent = -149;
    if (field != 0) {
      mantissa |= 0x800000u;
      exponent = field - 150;
    }
    top = std::max(top, exponent + 24);
    lowest = std::min(lowest, exponent + __builtin_ctz(mantissa));
  }
  if (top < lowest) return true;  // nothing but zeros
  const int span = top - lowest;
  if (span > 53) return false;
  return static_cast<int64_t>(half) * (static_cast<int64_t>(half) + 1) <= (int64_t{1} << (53 - span));
}

// SignalProcessing.maxima of MACS. The slope is computed with integer weights,
// the products added in one running sum in a double. That sum is exact, so a
// slope of 0 is 0, on a pileup of whole numbers and on a scaled pileup with an
// ordinary window. With a window of thousands of bases over a scaled pileup, or
// values that are far apart, it is not, and a slope of 0 can come out as a
// rounding error.
// exact_sum (--exact-rounding): exact on every window and pileup. The running
// sum is used where it is exact (RunningSlopeSumIsExact), so the output there
// is the same, and otherwise a sum that keeps what each addition rounds away
// (ExactSum).
// A slope of 0 gives the signs + 0 - and two maxima at neighbouring
// positions, as in MACS: MACS2's rules keep the first as the summit and 3.1.0's
// peak-shape filter drops both. MACS computes the slope in floating point.
// Where it is exactly 0 its result is a rounding error, which rounds to 0 at
// most such positions and otherwise depends on the linear algebra library and
// the processor (docs/methodology.md, section 8.1).
// legacy_weights (--macs3-legacy-summits and --macs2-legacy-summits only): the
// slope in floating point with the weights and the order of additions of MACS
// on OpenBLAS's Haswell kernels (LegacySlopeWeights; the caller has checked
// that the window has weights). Through v1.2.6 and in the first builds of v1.3.0 the option used
// the weights k/sum(k^2) and one running sum, which is the arithmetic of no
// MACS installation.
std::vector<int32_t> Macs3SignalMaxima(const std::vector<float>& signal,
                                       int32_t window_size, bool legacy_weights,
                                       bool exact_sum) {
  std::vector<int32_t> maxima;
  if (signal.empty() || window_size < 1) return maxima;
  window_size = (window_size / 2) * 2 + 1;
  const int32_t half = (window_size - 1) / 2;
  const size_t n = signal.size();
  std::vector<float> padded;
  padded.reserve(n + static_cast<size_t>(half) * 2);
  // NumPy slicing truncates naturally when half exceeds signal length.
  const size_t available = n > 0 ? std::min<size_t>(half, n - 1) : 0;
  for (size_t j = available; j > 0; --j) {
    const float delta = std::fabs(signal[j] - signal[0]);
    padded.push_back(static_cast<float>(signal[0] - delta));
  }
  padded.insert(padded.end(), signal.begin(), signal.end());
  for (size_t j = 1; j <= available; ++j) {
    const size_t source = n - 1 - j;
    const float delta = std::fabs(signal[source] - signal.back());
    padded.push_back(static_cast<float>(signal.back() + delta));
  }
  const size_t width = static_cast<size_t>(window_size);
  if (padded.size() < width) return maxima;
  const size_t output_n = padded.size() - width + 1;
  // For a symmetric order-2 Savitzky-Golay first derivative, the coefficient
  // at k is k/sum(k^2). Evaluate each dot product independently: the rounded
  // derivative sign is deliberately sensitive near flat plateaus, and a
  // sliding accumulator introduces drift that NumPy's convolution does not.
  double denom = 0.0;
  for (int32_t k = -half; k <= half; ++k) {
    denom += static_cast<double>(k) * static_cast<double>(k);
  }
  if (denom == 0.0) return maxima;
  std::vector<int8_t> signs(output_n, 0);
  const double* weights = legacy_weights ? LegacySlopeWeights(window_size) : nullptr;
  if (weights != nullptr) {
    const std::vector<double> values(padded.begin(), padded.end());
    std::vector<double> slopes(output_n);
    LegacySlopes(values.data(), output_n, weights, window_size, slopes.data());
    for (size_t i = 0; i < output_n; ++i)
      signs[i] = static_cast<int8_t>(SmoothedDerivativeSign(slopes[i]));
  } else if (!exact_sum || RunningSlopeSumIsExact(padded, half)) {
    for (size_t i = 0; i < output_n; ++i) {
      double derivative = 0.0;
      for (int32_t k = -half; k <= half; ++k) {
        derivative += static_cast<double>(k) *
                      static_cast<double>(padded[i + static_cast<size_t>(k + half)]);
      }
      derivative /= denom;
      signs[i] = static_cast<int8_t>(SmoothedDerivativeSign(derivative));
    }
  } else {
    // k times a float is exact in a double (k stays below 2^29: a wider window
    // takes a peak of more than 350 million bases).
    ExactSum sum;
    for (size_t i = 0; i < output_n; ++i) {
      sum.Clear();
      for (int32_t k = -half; k <= half; ++k) {
        sum.Add(static_cast<double>(k) *
                static_cast<double>(padded[i + static_cast<size_t>(k + half)]));
      }
      signs[i] = static_cast<int8_t>(SmoothedDerivativeSign(sum.Rounded() / denom));
    }
  }
  for (size_t i = 0; i + 1 < signs.size(); ++i) {
    if (static_cast<int>(signs[i + 1]) - static_cast<int>(signs[i]) > -1) continue;
    maxima.push_back(static_cast<int32_t>(i));
  }
  return maxima;
}

bool Macs3SignalPeakIsValid(const std::vector<float>& signal,
                            int32_t maximum, bool macs2) {
  // maximum == len(signal) occurs for adjacent maxima in the first subregion;
  // the region then lies to its left only.
  if (maximum < 0 || static_cast<size_t>(maximum) > signal.size()) {
    return false;
  }
  // SignalProcessing.hard_clip (3.1.0): the contiguous nonnegative region
  // around the maximum. MACS2 and MACS3 through 3.0.4 do not clip to its left,
  // and test the maximum itself.
  size_t left = static_cast<size_t>(maximum), right = left + 1;
  if (macs2) {
    left = 0;
    right = static_cast<size_t>(maximum);
  }
  while (!macs2 && left > 0 && signal[left - 1] >= 0.f) --left;
  while (right < signal.size() && signal[right] >= 0.f) ++right;
  right = std::min(right, signal.size());
  if (right - left < 50) return false;
  std::vector<float> unique(signal.begin() + left, signal.begin() + right);
  std::sort(unique.begin(), unique.end());
  unique.erase(std::unique(unique.begin(), unique.end()), unique.end());
  return unique.size() >= 6;
}

std::vector<int32_t> Macs3EnforcePeakyness(
    const std::vector<float>& signal, const std::vector<int32_t>& maxima, bool macs2) {
  if (maxima.size() <= 1) return maxima;
  std::vector<int32_t> minima;
  minima.reserve(maxima.size() - 1);
  for (size_t i = 0; i + 1 < maxima.size(); ++i) {
    const int32_t begin = maxima[i];
    const int32_t end = maxima[i + 1];
    int32_t best = begin;
    for (int32_t p = begin + 1; p < end; ++p) {
      if (signal[static_cast<size_t>(p)] <
          signal[static_cast<size_t>(best)]) {
        best = p;
      }
    }
    minima.push_back(best);
  }
  if (minima.empty()) return maxima;
  std::vector<int32_t> kept;
  kept.reserve(maxima.size());
  auto subtract_and_validate = [&](size_t begin, size_t end, float threshold,
                                   int32_t maximum) {
    std::vector<float> adjusted;
    adjusted.reserve(end - begin);
    for (size_t i = begin; i < end; ++i) {
      adjusted.push_back(static_cast<float>(signal[i] - threshold));
    }
    return Macs3SignalPeakIsValid(adjusted, maximum, macs2);
  };

  float threshold = signal[static_cast<size_t>(minima.front())];
  threshold = static_cast<float>(threshold + std::sqrt(threshold));
  // 3.1.0 subtracts the threshold once here too; MACS2 and MACS3 through 3.0.4
  // add the square root a second time.
  const float first_threshold =
      macs2 ? static_cast<float>(threshold + std::sqrt(threshold)) : threshold;
  if (subtract_and_validate(0, static_cast<size_t>(minima.front()),
                            first_threshold, maxima.front())) {
    kept.push_back(maxima.front());
  }
  for (size_t i = 0; i + 1 < minima.size(); ++i) {
    threshold = std::max(signal[static_cast<size_t>(minima[i])],
                         signal[static_cast<size_t>(minima[i + 1])]);
    threshold = static_cast<float>(threshold + std::sqrt(threshold));
    const int32_t new_maximum = maxima[i + 1] - minima[i];
    if (subtract_and_validate(static_cast<size_t>(minima[i]),
                              static_cast<size_t>(minima[i + 1]), threshold,
                              new_maximum)) {
      kept.push_back(maxima[i + 1]);
    }
  }
  threshold = signal[static_cast<size_t>(minima.back())];
  threshold = static_cast<float>(threshold + std::sqrt(threshold));
  const int32_t last_maximum = maxima.back() - minima.back();
  if (subtract_and_validate(static_cast<size_t>(minima.back()), signal.size(),
                            threshold, last_maximum)) {
    kept.push_back(maxima.back());
  }
  return kept;
}

std::string Macs3SubpeakLetters(size_t i) {
  const char suffix = static_cast<char>('a' + (i % 26));
  if (i < 26) return std::string(1, suffix);
  return Macs3SubpeakLetters(i / 26) + suffix;
}

std::vector<std::string> Macs3PeakNames(
    const std::vector<Macs3FragNarrowPeakRow>& rows,
    const std::string& name_prefix) {
  std::vector<std::string> names(rows.size());
  size_t peak_number = 0;
  size_t begin = 0;
  while (begin < rows.size()) {
    size_t end = begin + 1;
    while (end < rows.size() && rows[end].chrom == rows[begin].chrom &&
           rows[end].end == rows[begin].end) {
      ++end;
    }
    ++peak_number;
    const std::string base =
        (name_prefix.empty() ? "peak_" : name_prefix + "_peak_") +
        std::to_string(peak_number);
    if (end - begin == 1) {
      names[begin] = base;
    } else {
      for (size_t i = begin; i < end; ++i) {
        names[i] = base + Macs3SubpeakLetters(i - begin);
      }
    }
    begin = end;
  }
  return names;
}

}  // namespace

bool Macs3LegacySlopeWindowSupported(int32_t min_length) {
  // MACS makes the window odd. A window of 1 has no slope and no maxima.
  const int32_t window = (min_length / 2) * 2 + 1;
  return min_length >= 1 && (window == 1 || LegacySlopeWeights(window) != nullptr);
}

std::string Macs3LegacySlopeWindowMessage(int32_t min_length, bool macs2) {
  return std::string(macs2 ? "--macs2-legacy-summits" : "--macs3-legacy-summits") +
         ": no weights for a smoothing window of " + std::to_string((min_length / 2) * 2 + 1) +
         " bp. The option carries those of " + (macs2 ? "MACS2" : "MACS3") + " for windows of 3 to " +
         std::to_string(kSavgolMaxWindow) + " bp (the minimum peak length: --min-length, or the fragment length). " +
         (macs2 ? "Without the option the slope is computed exactly for any window."
                : "--macs3 computes the slope exactly for any window.");
}

static bool CollectMacs3FragNarrowPeakRowsImpl(
    const std::string& chrom_name, const Macs3BdgTrack& threshold_score,
    const Macs3BdgTrack& ppois,
    const Macs3BdgTrack& treat, const Macs3BdgTrack& lambda, float cutoff,
    int32_t min_length, int32_t max_gap, double pseudocount,
    std::vector<Macs3FragNarrowPeakRow>* rows,
    const std::vector<int32_t>* pos_array_positions,
    bool macs3_float_peak_scores,
    const std::map<double, double>* region_p_to_q,
    int subpeaks,
    const Macs3PackedPositions* packed_positions, bool saved_summit_scores = false) {
  if (rows == nullptr || min_length < 1 || max_gap < 0 ||
      threshold_score.p.size() != threshold_score.v.size() ||
      ppois.p.size() != ppois.v.size() || treat.p.size() != treat.v.size() ||
      lambda.p.size() != lambda.v.size()) {
    return false;
  }
  if (SubpeakRuleLegacySlope(subpeaks) && !Macs3LegacySlopeWindowSupported(min_length)) {
    static std::once_flag said;
    std::call_once(said, [&] {
      std::fprintf(stderr, "%s\n",
                   Macs3LegacySlopeWindowMessage(min_length, SubpeakRuleIsMacs2(subpeaks)).c_str());
    });
    return false;
  }
  if (threshold_score.p.empty() || ppois.p.empty() || treat.p.empty() ||
      lambda.p.empty()) {
    return true;
  }
  std::vector<PpoisMergedRegion> regs;
  CallPpoisTrackMergedRegions(threshold_score, cutoff, min_length, max_gap, &regs,
                              region_p_to_q, macs3_float_peak_scores);
  // When pos_array_positions is provided, each tied plateau is split at
  // its interior positions before the median tie-pick, recovering the
  // same per-event chunking MACS3 callpeak's peak_content sees and
  // producing byte-identical summit positions vs the MACS3 binary.
  Macs3PackedPositions::Cursor packed_cursor;
  size_t pap_hint = 0;
  BdgCursor score_cursor(ppois);
  BdgCursor treat_cursor(treat);
  BdgCursor lambda_cursor(lambda);
  const bool have_packed =
      packed_positions != nullptr && !packed_positions->empty();
  const bool have_pap =
      have_packed ||
      (pos_array_positions != nullptr && !pos_array_positions->empty());
  for (const PpoisMergedRegion& r : regs) {
    if (r.pieces.empty()) {
      continue;
    }
    std::vector<Macs3SummitChunk> chunks;
    auto add_chunk = [&](int32_t s, int32_t e) {
      if (e <= s) return;
      Macs3SummitChunk chunk;
      chunk.start = s;
      chunk.end = e;
      chunk.treat = treat_cursor.ValueAtOrZero(s);
      chunk.control = lambda_cursor.ValueAtOrZero(s);
      chunks.push_back(chunk);
    };
    for (size_t i = 0; i < r.pieces.size(); ++i) {
      const PpoisMergePiece& pc = r.pieces[i];
      // BED-derived score tracks can contain repeated endpoints when two
      // tag events share a coordinate. Such zero-width pieces carry no
      // genomic signal; skipping them also keeps upper_bound(start) from
      // advancing past lower_bound(end) in the split-point walk below.
      if (pc.end <= pc.start) {
        continue;
      }
      if (!have_pap) {
        add_chunk(pc.start, pc.end);
        continue;
      }
      // A p/q-score run can span several pos_array chunks whose treatment
      // pileups differ (different treatment/control pairs can have the same
      // score). MACS3 evaluates the summit pileup for every such chunk, so
      // re-evaluate treatment after each split instead of inheriting the
      // value at the beginning of the score run.
      int32_t cur = pc.start;
      if (have_packed) {
        packed_positions->ForEachBetween(pc.start, pc.end, [&](int32_t p) {
          add_chunk(cur, p);
          cur = p;
        }, &packed_cursor);
      } else {
        // Pieces ascend, so each search starts from where the last one ended
        // (galloping), instead of bisecting the whole genome-scale array.
        const std::vector<int32_t>& pa = *pos_array_positions;
        const size_t lo_i = GallopUpperBound(pa, pap_hint, pc.start);
        const size_t hi_i = GallopLowerBound(pa, lo_i, pc.end);
        pap_hint = hi_i;
        auto lo = pa.begin() + lo_i;
        auto hi = pa.begin() + hi_i;
        for (auto it = lo; it != hi; ++it) {
          const int32_t p = *it;
          add_chunk(cur, p);
          cur = p;
        }
      }
      add_chunk(cur, pc.end);
    }
    if (chunks.empty()) {
      continue;
    }
    auto append_row = [&](int32_t summit_pos, const Macs3SummitChunk& chunk) {
      Macs3FragNarrowPeakRow row;
      row.chrom = chrom_name;
      row.start = r.start;
      row.end = r.end;
      row.summit = summit_pos;
      row.peak_off = static_cast<int32_t>(row.summit - row.start);
      // MACS3 narrowPeak col 7 (signalValue) uses pseudocount=1 hardcoded;
      // pscore (col 8) keeps the configured score pseudocount.
      const double raw_fc = (static_cast<double>(chunk.treat) + 1.0) /
                            (static_cast<double>(chunk.control) + 1.0);
      row.fc = macs3_float_peak_scores ? static_cast<float>(raw_fc) : raw_fc;
      if (saved_summit_scores) {
        row.p_mlog = score_cursor.ValueAtOrZero(chunk.start);
      } else {
        row.p_mlog = Macs3BdgcmpPpoisNegLog10P(chunk.treat, chunk.control, pseudocount);
        if (macs3_float_peak_scores) row.p_mlog = static_cast<float>(row.p_mlog);
      }
      row.q_mlog = 0.0;
      rows->push_back(std::move(row));
    };
    auto append_single_summit = [&]() {
      float best = 0.f;
      bool have_best = false;
      std::vector<size_t> best_indices;
      for (size_t i = 0; i < chunks.size(); ++i) {
        if (!have_best || chunks[i].treat > best) {
          best = chunks[i].treat;
          have_best = true;
          best_indices.clear();
          best_indices.push_back(i);
        } else if (chunks[i].treat == best) {
          best_indices.push_back(i);
        }
      }
      if (best_indices.empty()) return;
      const size_t selected =
          best_indices[(best_indices.size() + 1) / 2 - 1];
      const Macs3SummitChunk& chunk = chunks[selected];
      append_row((chunk.start + chunk.end) / 2, chunk);
    };

    if (!subpeaks) {
      append_single_summit();
      continue;
    }

    // CallPeakUnit.__close_peak_with_subpeaks (3.1.0): render the treatment
    // pileup base by base with 10 bp of padding on each side, find smoothed
    // derivative maxima, then apply MACS3's width/flatness peak-shape filter.
    // MACS2 and MACS3 through 3.0.4 put 20 bp on the left and none on the
    // right, take the first position after the peak for a part of it, and give
    // a maximum in a gap below the cutoff to the first piece.
    const int64_t padded_end64 = static_cast<int64_t>(r.end) + 10;
    const int64_t padded_start64 = std::max<int64_t>(static_cast<int64_t>(r.start) - 10, 0);
    const int32_t start_boundary = static_cast<int32_t>(r.start - padded_start64);
    const int64_t signal_size64 = padded_end64 - padded_start64;
    if (signal_size64 <= 0 ||
        static_cast<uint64_t>(signal_size64) >
            static_cast<uint64_t>(std::numeric_limits<size_t>::max())) {
      append_single_summit();
      continue;
    }
    std::vector<float> peakdata(static_cast<size_t>(signal_size64), 0.f);
    const bool macs2 = SubpeakRuleIsMacs2(subpeaks);
    const int32_t shift = macs2 ? start_boundary : 0;
    std::vector<int32_t> peakindices(static_cast<size_t>(signal_size64), macs2 ? 0 : -1);
    for (size_t i = 0; i < chunks.size(); ++i) {
      const int64_t m64 = static_cast<int64_t>(chunks[i].start) - padded_start64 + shift;
      const int64_t n64 = static_cast<int64_t>(chunks[i].end) - padded_start64 + shift;
      const size_t m = static_cast<size_t>(std::max<int64_t>(0, m64));
      const size_t n = static_cast<size_t>(
          std::min<int64_t>(signal_size64, std::max<int64_t>(m64, n64)));
      for (size_t p = m; p < n; ++p) {
        peakdata[p] = chunks[i].treat;
        peakindices[p] = static_cast<int32_t>(i);
      }
    }
    std::vector<int32_t> summit_offsets =
        Macs3SignalMaxima(peakdata, min_length, SubpeakRuleLegacySlope(subpeaks),
                          SubpeakRuleExactSum(subpeaks));
    if (!summit_offsets.empty()) {
      const int32_t peak_length = r.end - r.start;
      const auto lo = std::lower_bound(summit_offsets.begin(),
                                       summit_offsets.end(), start_boundary);
      const auto hi = std::lower_bound(
          summit_offsets.begin(), summit_offsets.end(),
          static_cast<int32_t>(peak_length + start_boundary + (macs2 ? 1 : 0)));
      summit_offsets = std::vector<int32_t>(lo, hi);
      summit_offsets = Macs3EnforcePeakyness(peakdata, summit_offsets, macs2);
    }
    // Smoothing can put a maximum into a gap below the cutoff. It has no piece.
    summit_offsets.erase(
        std::remove_if(summit_offsets.begin(), summit_offsets.end(), [&](int32_t offset) {
          return offset < 0 || static_cast<size_t>(offset) >= peakindices.size() ||
                 peakindices[static_cast<size_t>(offset)] < 0;
        }),
        summit_offsets.end());
    if (summit_offsets.empty()) {
      append_single_summit();
      continue;
    }
    for (int32_t offset : summit_offsets) {
      const size_t chunk_index =
          static_cast<size_t>(peakindices[static_cast<size_t>(offset)]);
      const int64_t summit64 = padded_start64 + offset - shift;
      if (summit64 < std::numeric_limits<int32_t>::min() ||
          summit64 > std::numeric_limits<int32_t>::max()) {
        continue;
      }
      append_row(static_cast<int32_t>(summit64), chunks[chunk_index]);
    }
  }
  return true;
}

bool CollectMacs3FragNarrowPeakRowsFromTracks(
    const std::string& chrom_name, const Macs3BdgTrack& ppois,
    const Macs3BdgTrack& treat, const Macs3BdgTrack& lambda, float cutoff,
    int32_t min_length, int32_t max_gap, double pseudocount,
    std::vector<Macs3FragNarrowPeakRow>* rows,
    const std::vector<int32_t>* pos_array_positions,
    bool macs3_float_peak_scores,
    const std::map<double, double>* region_p_to_q,
    int subpeaks,
    const Macs3PackedPositions* packed_positions) {
  return CollectMacs3FragNarrowPeakRowsImpl(
      chrom_name, ppois, ppois, treat, lambda, cutoff, min_length, max_gap,
      pseudocount, rows, pos_array_positions, macs3_float_peak_scores,
      region_p_to_q, subpeaks, packed_positions);
}

bool CollectMacs3FragNarrowPeakRowsFromSavedScores(
    const std::string& chrom_name, const Macs3BdgTrack& ppois,
    const Macs3BdgTrack& treat, const Macs3BdgTrack& lambda, float cutoff,
    int32_t min_length, int32_t max_gap, std::vector<Macs3FragNarrowPeakRow>* rows,
    const std::vector<int32_t>* pos_array_positions, int subpeaks) {
  return CollectMacs3FragNarrowPeakRowsImpl(
      chrom_name, ppois, ppois, treat, lambda, cutoff, min_length, max_gap, 0.,
      rows, pos_array_positions, true, nullptr, subpeaks, nullptr, true);
}

bool CollectMacs3FragNarrowPeakRowsFromThresholdTrack(
    const std::string& chrom_name, const Macs3BdgTrack& threshold_score,
    const Macs3BdgTrack& ppois, const Macs3BdgTrack& treat,
    const Macs3BdgTrack& lambda, float cutoff, int32_t min_length,
    int32_t max_gap, double pseudocount,
    std::vector<Macs3FragNarrowPeakRow>* rows,
    const std::vector<int32_t>* pos_array_positions,
    bool macs3_float_peak_scores,
    int subpeaks) {
  return CollectMacs3FragNarrowPeakRowsImpl(
      chrom_name, threshold_score, ppois, treat, lambda, cutoff, min_length,
      max_gap, pseudocount, rows, pos_array_positions,
      macs3_float_peak_scores, /*region_p_to_q=*/nullptr, subpeaks,
      /*packed_positions=*/nullptr);
}

// Build a MACS3-style pqtable: for each unique pscore (-log10 p) value v
// observed across the genome-wide ppois track, q_mlog = v + log10(rank) -
// log10(N) with monotonic non-increasing adjustment as v decreases. rank
// starts at 1 for the highest pscore and increments by the bp coverage of
// each unique pscore. N is the total bp coverage across all chromosomes.
// Matches MACS3.Signal.CallPeakUnit.__cal_pvalue_qvalue_table().
//
// The bp count per segment is (end - start) signed, including any pre-zero
// virtual offsets MACS3 emits for chromosomes shorter than its lambda
// half-window (matches MACS3 behavior, even though it is mildly weird).
namespace {

// Sorts (float32 bits, count) pairs by decreasing float value with an LSD
// radix sort; keys are unique, so the order is fully determined.
void RadixSortByFloatDescending(
    std::vector<std::pair<uint32_t, int64_t>>* items) {
  const size_t n = items->size();
  if (n < 2) return;
  auto ordered = [](uint32_t b) {  // monotone map from float bits to uint32
    return (b & 0x80000000u) ? ~b : (b ^ 0x80000000u);
  };
  std::vector<std::pair<uint32_t, int64_t>> tmp(n);
  std::vector<std::pair<uint32_t, int64_t>>* src = items;
  std::vector<std::pair<uint32_t, int64_t>>* dst = &tmp;
  for (int shift = 0; shift < 33; shift += 11) {
    std::vector<size_t> count(2049, 0);
    for (size_t i = 0; i < n; ++i) {
      ++count[((ordered((*src)[i].first) >> shift) & 2047u) + 1];
    }
    for (size_t b = 0; b < 2048; ++b) count[b + 1] += count[b];
    for (size_t i = 0; i < n; ++i) {
      (*dst)[count[(ordered((*src)[i].first) >> shift) & 2047u]++] = (*src)[i];
    }
    std::swap(src, dst);
  }
  if (src != items) items->swap(*src);
  std::reverse(items->begin(), items->end());
}

inline uint32_t PscoreKeyBits(float v) {
  if (v == 0.0f) return 0u;  // fold -0.0 into +0.0 (equal as double keys)
  uint32_t b; std::memcpy(&b, &v, sizeof(b)); return b;
}

}  // namespace

static void RankMacs3Pscores(const std::vector<std::pair<double, int64_t>>& unique_v, int64_t N,
                             bool float_math, std::map<double, double>* p_to_q) {
  if (N <= 0) return;
  Macs3QRank rank(N, float_math);
  auto hint = p_to_q->begin();
  for (const auto& stat : unique_v)
    hint = p_to_q->emplace_hint(hint, stat.first, rank.Add(stat.first, stat.second));
}

void BuildMacs3PqTable(
    const std::vector<Macs3BdgTrack>& ppois_tracks,
    std::map<double, double>* p_to_q,
    bool macs3_float_math, int threads) {
  if (p_to_q == nullptr) return;
  p_to_q->clear();
  size_t segment_count = 0;
  for (const Macs3BdgTrack& tr : ppois_tracks) {
    segment_count += std::min(tr.p.size(), tr.v.size());
  }
  std::unordered_map<double, int64_t> pscore_stat;
  std::vector<std::pair<double, int64_t>> fast_unique;
  bool used_fast = false;
  if (macs3_float_math && segment_count > 0) {
    // Float32 keys: accumulate with a flat table per worker, then merge.
    used_fast = true;
    const int nt = std::max(1, std::min<int>(threads, static_cast<int>(ppois_tracks.size())));
    std::vector<FloatBpTable> tables;
    tables.reserve(nt);
    for (int t = 0; t < nt; ++t) tables.emplace_back(1 << 18);
#pragma omp parallel num_threads(nt) if(nt > 1)
    {
      FloatBpTable& tab = tables[omp_get_thread_num()];
#pragma omp for schedule(dynamic, 1)
      for (int64_t ti = 0; ti < static_cast<int64_t>(ppois_tracks.size()); ++ti) {
        const Macs3BdgTrack& tr = ppois_tracks[ti];
        int32_t prev = 0;
        const size_t n = std::min(tr.p.size(), tr.v.size());
        for (size_t i = 0; i < n; ++i) {
          tab.Add(PscoreKeyBits(tr.v[i]),
                  static_cast<int64_t>(tr.p[i]) - static_cast<int64_t>(prev));
          prev = tr.p[i];
        }
      }
    }
    for (int t = 1; t < nt; ++t) {
      tables[t].ForEach([&](uint32_t k, int64_t c) { tables[0].Add(k, c); });
    }
    std::vector<std::pair<uint32_t, int64_t>> bits_unique;
    bits_unique.reserve(tables[0].size());
    tables[0].ForEach([&](uint32_t k, int64_t c) {
      bits_unique.push_back(std::make_pair(k, c));
    });
    RadixSortByFloatDescending(&bits_unique);
    fast_unique.reserve(bits_unique.size());
    for (const auto& kv : bits_unique) {
      float f;
      std::memcpy(&f, &kv.first, sizeof(f));
      fast_unique.push_back(std::make_pair(static_cast<double>(f), kv.second));
    }
  } else {
    // Segment count can be tens of millions while unique score count is only a
    // few million. Reserving for every segment inflated the bucket array by
    // hundreds of MB on full ATAC data; cap the eager reservation and let the
    // table grow only when the unique-key count actually requires it.
    const size_t reserve_cap = static_cast<size_t>(1) << 22;
    pscore_stat.reserve(std::min(segment_count, reserve_cap));
    for (const Macs3BdgTrack& tr : ppois_tracks) {
      int32_t prev = 0;
      for (size_t i = 0; i < tr.p.size() && i < tr.v.size(); ++i) {
        const int64_t bp = static_cast<int64_t>(tr.p[i]) - static_cast<int64_t>(prev);
        // CallPeakUnit stores get_pscore() in a C float and uses that float
        // directly as the pscore_stat key.  Keep the historical round-5 keys
        // for explicit legacy mode, but use the exact promoted float key for
        // callpeak-compatible FRAG, BAMPE, and BEDPE paths.
        const double key = macs3_float_math
                               ? static_cast<double>(static_cast<float>(tr.v[i]))
                               : std::round(static_cast<double>(tr.v[i]) * 1e5) / 1e5;
        pscore_stat[key] += bp;
        prev = tr.p[i];
      }
    }
  }
  if (!used_fast && pscore_stat.empty()) {
    return;
  }
  if (used_fast && fast_unique.empty()) {
    return;
  }
  int64_t N = 0;
  if (used_fast) {
    for (const auto& kv : fast_unique) N += kv.second;
  } else {
    for (const auto& kv : pscore_stat) N += kv.second;
  }
  if (N <= 0) {
    return;
  }
  std::vector<std::pair<double, int64_t>> unique_v;
  if (used_fast) {
    unique_v.swap(fast_unique);
  } else {
    unique_v.reserve(pscore_stat.size());
    for (const auto& kv : pscore_stat) unique_v.push_back(kv);
  }
  // The accumulator and ordered output contain the same 2M+ keys on large
  // ATAC datasets. Release the hash nodes/buckets before allocating the tree
  // table so their peak lifetimes do not overlap.
  std::unordered_map<double, int64_t>().swap(pscore_stat);
  if (!used_fast) {  // the float-keyed path arrives already sorted
    std::sort(unique_v.begin(), unique_v.end(),
              [](const std::pair<double, int64_t>& a,
                 const std::pair<double, int64_t>& b) {
                return a.first > b.first;
              });
  }

  RankMacs3Pscores(unique_v, N, macs3_float_math, p_to_q);
}

// Look up qscore for a peak's p_mlog. Round to 5 digits to match the table
// keys; if exact key missing, fall back to nearest lower pscore (which is
// safe given the monotonic non-increasing q-table).
static double LookupQFromPqTable(const std::map<double, double>& p_to_q,
                                 double p_mlog) {
  if (p_to_q.empty()) return 0.0;
  // MACS3-compatible paths use exact float32 pscore keys, as MACS3's
  // Float32to32Map does. The round-5 retry retains compatibility with an
  // explicit legacy table built by this library.
  const double float_key = static_cast<double>(static_cast<float>(p_mlog));
  auto it = p_to_q.find(float_key);
  if (it != p_to_q.end()) return it->second;
  const double rounded_key = std::round(p_mlog * 1e5) / 1e5;
  it = p_to_q.find(rounded_key);
  if (it != p_to_q.end()) return it->second;
  const double key = float_key;
  auto upper = p_to_q.upper_bound(key);
  if (upper == p_to_q.begin()) return 0.0;
  --upper;
  return upper->second;
}

void BuildMacs3QscoreTracks(
    const std::vector<Macs3BdgTrack>& ppois_tracks,
    const std::map<double, double>& p_to_q,
    std::vector<Macs3BdgTrack>* qscore_tracks) {
  if (qscore_tracks == nullptr) return;
  qscore_tracks->clear();
  qscore_tracks->resize(ppois_tracks.size());
  for (size_t i = 0; i < ppois_tracks.size(); ++i) {
    qscore_tracks->at(i).p = ppois_tracks[i].p;
    qscore_tracks->at(i).v.resize(ppois_tracks[i].v.size());
    for (size_t j = 0; j < ppois_tracks[i].v.size(); ++j) {
      qscore_tracks->at(i).v[j] = static_cast<float>(
          LookupQFromPqTable(p_to_q, ppois_tracks[i].v[j]));
    }
  }
}

bool BuildMacs3QScoreTrackFromPpois(const Macs3BdgTrack& ppois,
                                    const std::map<double, double>& p_to_q,
                                    Macs3BdgTrack* qscore,
                                    bool macs3_float_qtable) {
  if (qscore == nullptr || ppois.p.size() != ppois.v.size()) {
    return false;
  }
  qscore->p.clear();
  qscore->v.clear();
  if (ppois.p.empty()) {
    return true;
  }
  if (p_to_q.empty()) {
    return false;
  }
  // LookupQFromPqTable accepts both exact float32 and legacy round-5 keys.
  // The flag remains part of the compatibility API and documents which
  // table representation the caller constructed.
  (void)macs3_float_qtable;
  qscore->p = ppois.p;
  qscore->v.reserve(ppois.v.size());
  for (float pscore : ppois.v) {
    qscore->v.push_back(
        static_cast<float>(LookupQFromPqTable(p_to_q, pscore)));
  }
  return true;
}

bool WriteMacs3FragNarrowPeakRowsWithScoreCap(
    std::vector<Macs3FragNarrowPeakRow>* rows,
    const std::string& path_narrowpeak, const std::string& path_summits_bed,
    const std::map<double, double>* p_to_q,
    const std::string& name_prefix,
    bool narrowpeak_score_uses_qvalue,
    bool cap_narrowpeak_score,
    bool macs3_float_output,
    bool summit_score_uses_qvalue) {
  if (rows == nullptr || (path_narrowpeak.empty() && path_summits_bed.empty())) {
    return false;
  }
  if (p_to_q == nullptr || p_to_q->empty()) {
    std::vector<double> p_lin;
    p_lin.reserve(rows->size());
    for (const Macs3FragNarrowPeakRow& e : *rows) {
      p_lin.push_back(
          std::min(1.0, std::max(0.0, std::pow(10.0, -e.p_mlog))));
    }
    std::vector<double> qv;
    BenjaminiHochbergFdr(p_lin, &qv);
    for (size_t i = 0; i < rows->size(); ++i) {
      const double q = std::min(1.0, std::max(0.0, qv[i]));
      double q_mlog = -std::log10(std::max(q, 1e-300));
      if (macs3_float_output) {
        q_mlog = static_cast<float>(q_mlog);
      }
      rows->at(i).q_mlog = q_mlog;
    }
  } else {
    for (Macs3FragNarrowPeakRow& row : *rows) {
      double q_mlog = LookupQFromPqTable(*p_to_q, row.p_mlog);
      if (macs3_float_output) {
        q_mlog = static_cast<float>(q_mlog);
      }
      row.q_mlog = q_mlog;
    }
  }
  std::sort(rows->begin(), rows->end(),
            [](const Macs3FragNarrowPeakRow& a, const Macs3FragNarrowPeakRow& b) {
              if (a.chrom != b.chrom) return a.chrom < b.chrom;
              if (a.start != b.start) return a.start < b.start;
              if (a.end != b.end) return a.end < b.end;
              return a.peak_off < b.peak_off;
            });
  const std::vector<std::string> names =
      Macs3PeakNames(*rows, name_prefix);
  if (!path_narrowpeak.empty()) {
    FILE* fpn = std::fopen(path_narrowpeak.c_str(), "w");
    if (fpn == nullptr) return false;
    for (size_t i = 0; i < rows->size(); ++i) {
      const Macs3FragNarrowPeakRow& p = rows->at(i);
      const double fc = macs3_float_output ? static_cast<float>(p.fc) : p.fc;
      const double p_mlog =
          macs3_float_output ? static_cast<float>(p.p_mlog) : p.p_mlog;
      const double q_mlog =
          macs3_float_output ? static_cast<float>(p.q_mlog) : p.q_mlog;
      const std::string& name = names[i];
      int score = NarrowPeakIntScoreQ(
          narrowpeak_score_uses_qvalue ? q_mlog : p_mlog);
      if (cap_narrowpeak_score && score > 1000) score = 1000;
      if (std::fprintf(fpn, "%s\t%d\t%d\t%s\t%d\t.\t%.6g\t%.6g\t%.6g\t%d\n",
                       p.chrom.c_str(), static_cast<int>(p.start),
                       static_cast<int>(p.end), name.c_str(), score, fc,
                       p_mlog, q_mlog, static_cast<int>(p.peak_off)) < 0) {
        std::fclose(fpn);
        return false;
      }
    }
    if (std::fclose(fpn) != 0) return false;
  }
  if (!path_summits_bed.empty()) {
    FILE* fps = std::fopen(path_summits_bed.c_str(), "w");
    if (fps == nullptr) return false;
    for (size_t i = 0; i < rows->size(); ++i) {
      const Macs3FragNarrowPeakRow& p = rows->at(i);
      const double raw_score = summit_score_uses_qvalue ? p.q_mlog : p.p_mlog;
      const double summit_score =
          macs3_float_output ? static_cast<float>(raw_score) : raw_score;
      const std::string& name = names[i];
      if (std::fprintf(fps, "%s\t%d\t%d\t%s\t%.6g\n", p.chrom.c_str(),
                       static_cast<int>(p.summit),
                       static_cast<int>(p.summit + 1), name.c_str(), summit_score) < 0) {
        std::fclose(fps);
        return false;
      }
    }
    if (std::fclose(fps) != 0) return false;
  }
  return true;
}

bool WriteMacs3FragNarrowPeakRows(
    std::vector<Macs3FragNarrowPeakRow>* rows,
    const std::string& path_narrowpeak, const std::string& path_summits_bed,
    const std::map<double, double>* p_to_q,
    const std::string& name_prefix,
    bool narrowpeak_score_is_qvalue) {
  if (rows == nullptr || (path_narrowpeak.empty() && path_summits_bed.empty())) {
    return false;
  }
  if (p_to_q == nullptr || p_to_q->empty()) {
    // Fallback when no genome-wide ppois track was supplied: BH over the
    // emitted peak rows (legacy behavior; does NOT match MACS3 callpeak).
    std::vector<double> p_lin;
    p_lin.reserve(rows->size());
    for (const Macs3FragNarrowPeakRow& e : *rows) {
      const double p = std::min(1.0, std::max(0.0, std::pow(10.0, -e.p_mlog)));
      p_lin.push_back(p);
    }
    std::vector<double> qv;
    BenjaminiHochbergFdr(p_lin, &qv);
    for (size_t i = 0; i < rows->size(); ++i) {
      const double q = std::min(1.0, std::max(0.0, qv[i]));
      rows->at(i).q_mlog = -std::log10(std::max(q, 1e-300));
    }
  } else {
    for (size_t i = 0; i < rows->size(); ++i) {
      rows->at(i).q_mlog = LookupQFromPqTable(*p_to_q, rows->at(i).p_mlog);
    }
  }
  std::sort(rows->begin(), rows->end(),
            [](const Macs3FragNarrowPeakRow& a, const Macs3FragNarrowPeakRow& b) {
              if (a.chrom != b.chrom) {
                return a.chrom < b.chrom;
              }
              if (a.start != b.start) {
                return a.start < b.start;
              }
              if (a.end != b.end) {
                return a.end < b.end;
              }
              return a.peak_off < b.peak_off;
            });
  const std::vector<std::string> names =
      Macs3PeakNames(*rows, name_prefix);
  if (!path_narrowpeak.empty()) {
    FILE* fpn = std::fopen(path_narrowpeak.c_str(), "w");
    if (fpn == nullptr) {
      return false;
    }
    for (size_t i = 0; i < rows->size(); ++i) {
      const Macs3FragNarrowPeakRow& p = rows->at(i);
      const std::string& name = names[i];
      const int sc = NarrowPeakIntScoreQ(
          narrowpeak_score_is_qvalue ? p.q_mlog : p.p_mlog);
      if (std::fprintf(fpn, "%s\t%d\t%d\t%s\t%d\t.\t%.6g\t%.6g\t%.6g\t%d\n",
                       p.chrom.c_str(), static_cast<int>(p.start),
                       static_cast<int>(p.end), name.c_str(), sc, p.fc,
                       p.p_mlog, p.q_mlog, static_cast<int>(p.peak_off)) < 0) {
        std::fclose(fpn);
        return false;
      }
    }
    if (std::fclose(fpn) != 0) {
      return false;
    }
  }
  if (!path_summits_bed.empty()) {
    FILE* fps = std::fopen(path_summits_bed.c_str(), "w");
    if (fps == nullptr) {
      return false;
    }
    for (size_t i = 0; i < rows->size(); ++i) {
      const Macs3FragNarrowPeakRow& p = rows->at(i);
      const std::string& name = names[i];
      const double summit_score =
          narrowpeak_score_is_qvalue ? p.q_mlog : p.p_mlog;
      if (std::fprintf(fps, "%s\t%d\t%d\t%s\t%.6g\n", p.chrom.c_str(),
                       static_cast<int>(p.summit),
                       static_cast<int>(p.summit + 1), name.c_str(),
                       summit_score) < 0) {
        std::fclose(fps);
        return false;
      }
    }
    if (std::fclose(fps) != 0) {
      return false;
    }
  }
  return true;
}

void FilterMacs3FragNarrowPeakRowsByFoldEnrichment(
    std::vector<Macs3FragNarrowPeakRow>* rows, double cutoff) {
  if (rows == nullptr || !(cutoff > 0.0)) {
    return;
  }
  rows->erase(
      std::remove_if(rows->begin(), rows->end(),
                     [cutoff](const Macs3FragNarrowPeakRow& row) {
                       return row.fc < cutoff;
                     }),
      rows->end());
}

}  // namespace peaks
}  // namespace chromap
