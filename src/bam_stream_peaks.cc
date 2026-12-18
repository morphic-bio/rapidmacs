#include "rapidmacs/bampe_stream.h"
#include "rapidmacs/stage_profile.h"
#include "rapidmacs/peak_io.h"
#include "bam_depth_runs.h"
#include "bam_pair_runs.h"
#include "chrom_order.h"
#include "macs3_control_scales.h"
#include "macs3_q_rank.h"
#include "path_identity.h"
#include "staged_files.h"
#include <array>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <numeric>
#include <omp.h>
namespace chromap {
namespace peaks {
namespace {
using bam_pairs::AsFloat;
using bam_pairs::FloatBits;

struct BamScoring {
  float scale[4] = {1.f, 0.f, 0.f, 0.f};
  float floor = 0.f;
  float pseudocount = 0.f;
  unsigned fields = 0;
  // FRAG with a control: join runs of a window whose scaled value, held at the
  // genome background or above, is the same, before the windows meet.
  bool join_equal_windows = false;
};

// MACS3 3.0.3 PeakDetect.__call_peaks_w_control and __call_peaks_wo_control,
// single-end branches (MACS3/Signal/PeakDetect.py, read 2026-11-30). Totals
// are tag counts after duplicate filtering; every scale is computed in double
// and stored as float, as MACS3 passes it to the float pileup arguments.
bool ConfigureSingleEndScoring(const BamStreamTracks& treatment, const BamStreamTracks* control,
                               const Macs3FragPeakPipelineParams& pr, BamScoring* scoring) {
  const double d = pr.single_end_extsize;
  const double genome = double(pr.effective_genome_size);
  const int64_t t1 = treatment.stats.fragments_retained;
  scoring->pseudocount = pr.score_pseudocount;
  scoring->scale[0] = 1.f;
  if (!control) {
    scoring->floor = float(d * double(t1) / genome);
    scoring->fields = pr.no_lambda ? 1 : 2;
    scoring->scale[1] = float(d / pr.llocal_bp);
    return true;
  }
  const int64_t c1 = control->stats.fragments_retained;
  if (t1 <= 0 || c1 <= 0) return false;
  const double treat_sum = double(t1 * int64_t(pr.single_end_extsize));
  const double control_sum = double(c1 * int64_t(pr.single_end_extsize));
  const double ratio = treat_sum / control_sum;
  // callpeak_cmd: with --scale-to small the larger library is scaled down.
  const bool to_control = pr.scale_to_large ? !(t1 > c1) : t1 > c1;
  scoring->floor = float((to_control ? control_sum : treat_sum) / genome);
  scoring->scale[0] = to_control ? float(1.0 / ratio) : 1.f;
  scoring->fields = 1;
  if (pr.no_lambda) return true;
  unsigned k = 1;
  scoring->scale[k++] = float(to_control ? 1.0 : ratio);
  if (pr.slocal_bp)
    scoring->scale[k++] = float(to_control ? d / pr.slocal_bp : d / pr.slocal_bp * ratio);
  if (pr.llocal_bp > pr.slocal_bp)
    scoring->scale[k++] = float(to_control ? d / pr.llocal_bp : d / pr.llocal_bp * ratio);
  scoring->fields = k;
  return true;
}

bool ConfigureScoring(const BamStreamTracks& treatment, const BamStreamTracks* control,
                      const Macs3FragPeakPipelineParams& pr, BamScoring* scoring) {
  if (pr.single_end_extsize > 0)
    return ConfigureSingleEndScoring(treatment, control, pr, scoring);
  const auto count = treatment.stats.fragments_retained;

  scoring->fields = pr.no_lambda ? 1 : 2;
  scoring->pseudocount = pr.score_pseudocount;
  scoring->floor = float(double(treatment.retained_bp) / pr.effective_genome_size);
  if (control) {
    Macs3FragPeakWorkspace ws;
    ws.params.effective_genome_size = pr.effective_genome_size;
    ws.params.llocal_bp = pr.llocal_bp;
    ws.total_fragment_count = count;
    ws.total_fragment_bp = treatment.retained_bp;
    Macs3FragControlParams cp;
    cp.treatment_fragment_length_bp = pr.treatment_fragment_length_bp;
    cp.slocal_bp = pr.slocal_bp;
    cp.keep_duplicates_all = pr.keep_duplicates_all;
    cp.scale_to_large = pr.scale_to_large;
    ControlScales scales;
    if (!GetControlScales(ws, control->stats.fragments_retained, cp, &scales)) {
      return false;
    }
    scoring->floor = scales.floor;
    scoring->scale[0] = scales.treatment;
    scoring->join_equal_windows = pr.fragment_windows;
    if (!pr.no_lambda) {
      unsigned k = 1;
      scoring->scale[k++] = scales.control;
      if (pr.slocal_bp)
        scoring->scale[k++] = float(double(scales.mean) / pr.slocal_bp * scales.control);
      if (pr.llocal_bp > pr.slocal_bp)
        scoring->scale[k++] = float(double(scales.mean) / pr.llocal_bp * scales.control);
      scoring->fields = k;
    }
  } else
    scoring->scale[1] = float(double(treatment.retained_bp) / (double(pr.llocal_bp) * count * 2.));
  return true;
}

// Refill a contiguous block from one curve so its decoder can advance
// independently of the other curve and of pair-dictionary lookups.
class BufferedDepthRuns {
 public:
  BufferedDepthRuns(const BamChromRuns& chrom, unsigned field, int64_t through)
      : input_(chrom, field, through) {}
  bool Advance() {
    if (i_ == used_) {
      used_ = 0;
      while (used_ < kBlock && input_.NextRaw(&ends_[used_], &values_[used_])) ++used_;
      i_ = 0;
      if (!used_) return false;
    }
    ++i_;
    return true;
  }
  int32_t end() const { return ends_[i_ - 1]; }
  int64_t depth() const { return values_[i_ - 1]; }

 private:
  static constexpr unsigned kBlock = 128;
  BamDepthRuns input_;
  int32_t ends_[kBlock];
  int64_t values_[kBlock];
  unsigned i_ = 0, used_ = 0;
};

// Compaction can split a chromosome into pieces. A piece starts after `from`,
// a treatment run end where the previous piece's last row ends, and stops
// after the first treatment run end at or past `until`. Every curve changes
// value only at its run ends, so the row boundaries of the whole chromosome
// include every treatment run end, and the pieces together write exactly the
// rows of one pass: the same coordinates, pairs and summit flags.
struct JoinRange {
  int64_t from = BamDepthRuns::kFromStart, until = INT64_MAX;
};

// The number of normalized curves is fixed for the whole chromosome.
template <unsigned Fields>
void JoinScaledCurves(const BamChromRuns& tr, const BamChromRuns* cr, const BamScoring& scoring,
                      bool parity, bam_pairs::Chromosome* joined, bam_pairs::PairIndex& index,
                      const JoinRange& range) {
  std::array<std::unique_ptr<BufferedDepthRuns>, Fields> input;
  input[0].reset(new BufferedDepthRuns(tr, 0, range.from));
  for (unsigned i = 1; i < Fields; ++i)
    input[i].reset(new BufferedDepthRuns(cr ? *cr : tr, cr ? i - 1 : i, range.from));
  std::array<float, Fields> normalized, ahead;
  std::array<int32_t, Fields> end, ahead_end;
  std::array<bool, Fields> have_ahead{};
  auto read = [&](unsigned i, int32_t* p, float* v) {
    if (!input[i]->Advance()) return false;
    *p = input[i]->end();
    *v = float(input[i]->depth()) * scoring.scale[i];
    return true;
  };
  auto advance = [&](unsigned i) {
    if (!i || !scoring.join_equal_windows) return read(i, &end[i], &normalized[i]);
    if (have_ahead[i]) {
      end[i] = ahead_end[i];
      normalized[i] = ahead[i];
    } else if (read(i, &end[i], &normalized[i])) {
      normalized[i] = std::max(normalized[i], scoring.floor);
    } else {
      return false;
    }
    while ((have_ahead[i] = read(i, &ahead_end[i], &ahead[i]))) {
      ahead[i] = std::max(ahead[i], scoring.floor);
      if (ahead[i] != normalized[i]) break;
      end[i] = ahead_end[i];
    }
    return true;
  };
  for (unsigned i = 0; i < Fields; ++i)
    if (!advance(i)) return;

  int32_t previous = joined->previous;
  for (;;) {
    const int32_t p = *std::min_element(end.begin(), end.end());
    if (p > previous) {
      float b = scoring.floor;
      for (unsigned i = 1; i < Fields; ++i) b = std::max(b, normalized[i]);
      joined->Add(p, bam_pairs::Key(normalized[0], b), parity, index);
      previous = p;
    }
    if (p == end[0] && p >= range.until) return;
    for (unsigned i = 0; i < Fields; ++i)
      if (p == end[i] && !advance(i)) return;
  }
}

// Four small arrays of scaled runs allow the merge to advance cursors without
// checking for refills at every coordinate. A chunk ends at the earliest tail.
struct ScaledRun { int32_t end; float level; };

class ScaledRunBlock {
 public:
  ScaledRunBlock(const BamChromRuns& runs, unsigned field, int64_t through, float scale,
                 bool join_equal = false, float floor = 0.f)
      : input_(runs, field, through), scale_(scale), floor_(floor), join_equal_(join_equal) {}
  bool Ready() {
    if (cursor != limit) return true;
    if (join_equal_) return ReadyJoined();
    int32_t ends[kRuns];
    int64_t depths[kRuns];
    const unsigned count = input_.ReadBlock(ends, depths, kRuns);
    for (unsigned i = 0; i < count; ++i)
      data_[i] = {ends[i], float(depths[i]) * scale_};
    cursor = data_;
    limit = data_ + count;
    return count != 0;
  }
  ScaledRun *cursor = nullptr, *limit = nullptr;
 private:
  static constexpr unsigned kRuns = 128;
  // MACS3 3.1.0 pileup_from_LRC_centers_as_list (_pileup_sorted_weighted_as_list)
  // joins neighbouring points of one window whose scaled value, raised to the
  // genome background, is equal. The last run stays held until the next value
  // is known.
  bool ReadyJoined() {
    int32_t ends[kRuns];
    int64_t depths[kRuns];
    unsigned out = 0;
    while (!out) {
      const unsigned count = input_.ReadBlock(ends, depths, kRuns);
      if (!count && !have_held_) return false;
      for (unsigned i = 0; i < count; ++i) {
        const float level = std::max(float(depths[i]) * scale_, floor_);
        if (have_held_ && held_.level == level) {
          held_.end = ends[i];
        } else {
          if (have_held_) data_[out++] = held_;
          held_ = {ends[i], level};
          have_held_ = true;
        }
      }
      if (!count) {
        data_[out++] = held_;
        have_held_ = false;
      }
    }
    cursor = data_;
    limit = data_ + out;
    return true;
  }
  ScaledRun data_[kRuns];
  ScaledRun held_{0, 0.f};
  BamDepthRuns input_;
  float scale_, floor_;
  bool join_equal_, have_held_ = false;
};

void JoinFourBlocks(const BamChromRuns& tr, const BamChromRuns& cr, const BamScoring& scoring,
                    bool parity, bam_pairs::Chromosome* joined, bam_pairs::PairIndex& index,
                    const JoinRange& range) {
  const auto window = [&](unsigned field) {
    return ScaledRunBlock(cr, field, range.from, scoring.scale[field + 1],
                          scoring.join_equal_windows, scoring.floor);
  };
  ScaledRunBlock treatment(tr, 0, range.from, scoring.scale[0]), local(window(0)),
      small(window(1)), large(window(2));
  int32_t previous = joined->previous;
  while (treatment.Ready() && local.Ready() && small.Ready() && large.Ready()) {
    const int32_t stop = std::min(std::min(treatment.limit[-1].end, local.limit[-1].end),
                                  std::min(small.limit[-1].end, large.limit[-1].end));
    auto t = treatment.cursor, d = local.cursor, s = small.cursor, l = large.cursor;
    int32_t p;
    do {
      p = std::min(std::min(t->end, d->end), std::min(s->end, l->end));
      if (p > previous) {
        const float b = std::max(std::max(std::max(scoring.floor, d->level), s->level), l->level);
        joined->Add(p, bam_pairs::Key(t->level, b), parity, index);
        previous = p;
      }
      if (t->end == p && p >= range.until) return;
      t += t->end == p;
      d += d->end == p;
      s += s->end == p;
      l += l->end == p;
    } while (p < stop);
    treatment.cursor = t;
    local.cursor = d;
    small.cursor = s;
    large.cursor = l;
  }
}

// The first treatment run end at or after `target`.
bool TreatmentEndFrom(const BamChromRuns& tr, int64_t target, int32_t* end) {
  BamDepthRuns probe(tr, 0, target - 1);
  int64_t depth;
  return probe.NextRaw(end, &depth);
}

// `from` and `until` of a piece are target coordinates; the piece starts and
// stops at the first treatment run end at or after each.
void JoinBamCurves(const BamChromRuns& tr, const BamChromRuns* cr, const BamScoring& scoring,
                   bool parity, bam_pairs::Chromosome* joined, bam_pairs::PairIndex& index,
                   JoinRange range) {
  index.Clear();
  if (range.from != BamDepthRuns::kFromStart) {
    int32_t start;
    // No treatment run ends from here on, or the next piece starts at the
    // same run end: the previous piece wrote every row up to it.
    if (!TreatmentEndFrom(tr, range.from, &start) || start >= range.until) return;
    range.from = start;
    joined->start = joined->previous = start;
  }
  const unsigned n = scoring.fields;
  if (n == 2 && !scoring.join_equal_windows) {
    // Each normalized value stays valid until its own raw run ends.
    BufferedDepthRuns treat(tr, 0, range.from), back(cr ? *cr : tr, cr ? 0 : 1, range.from);
    if (!treat.Advance() || !back.Advance()) return;
    float t = float(treat.depth()) * scoring.scale[0];
    float b = std::max(scoring.floor, float(back.depth()) * scoring.scale[1]);
    int32_t previous = joined->previous;
    for (;;) {
      const int32_t p = std::min(treat.end(), back.end());
      if (p > previous) {
        // A 64 by 64 cache indexes neighboring depths. PairIndex verifies
        // the exact normalized key on every hit.
        const int slot = int((uint32_t(b == scoring.floor ? 0 : back.depth()) & 63) << 6 |
                             (uint32_t(treat.depth()) & 63));
        joined->Add(p, bam_pairs::Key(t, b), parity, index, slot);
        previous = p;
      }
      if (treat.end() == p) {
        if (p >= range.until || !treat.Advance()) return;
        t = float(treat.depth()) * scoring.scale[0];
      }
      if (back.end() == p) {
        if (!back.Advance()) return;
        b = std::max(scoring.floor, float(back.depth()) * scoring.scale[1]);
      }
    }
  }
  if (n == 4 && cr) JoinFourBlocks(tr, *cr, scoring, parity, joined, index, range);
  else if (n == 4) JoinScaledCurves<4>(tr, cr, scoring, parity, joined, index, range);
  else if (n == 3) JoinScaledCurves<3>(tr, cr, scoring, parity, joined, index, range);
  else if (n == 2) JoinScaledCurves<2>(tr, cr, scoring, parity, joined, index, range);
  else JoinScaledCurves<1>(tr, cr, scoring, parity, joined, index, range);
}

// Fold identical keys from different chromosomes into their first dictionary
// entry. A partition has one writer and owns every occurrence of its keys.
constexpr unsigned kPartitionBits = 7;
constexpr unsigned kPartitions = 1u << kPartitionBits;
using PairBins = std::array<std::vector<uint32_t>, kPartitions>;
using PairSizes = std::array<size_t, kPartitions>;

void CombinePairCounts(std::vector<bam_pairs::Chromosome>& chroms, int threads,
                       std::vector<PairBins>& bins, PairSizes& sizes) {
  std::string failure;
#pragma omp parallel for num_threads(threads) schedule(dynamic, 1)
  for (size_t c = 0; c < chroms.size(); ++c) {
    try {
      auto& chrom = chroms[c];
      chrom.scores.resize(chrom.keys.size());
      for (size_t i = 0; i < chrom.keys.size(); ++i)
        bins[c][bam_pairs::Hash(chrom.keys[i]) >> (64 - kPartitionBits)].push_back(uint32_t(i));
    } catch (const std::exception& e) {
#pragma omp critical(bam_failure)
      failure = e.what();
    }
  }
  if (!failure.empty()) throw std::runtime_error(failure);
  std::vector<bam_pairs::PairIndex> worker_indexes(threads);
#pragma omp parallel for num_threads(threads) schedule(dynamic, 1)
  for (unsigned b = 0; b < kPartitions; ++b) {
    try {
      auto& index = worker_indexes[omp_get_thread_num()];
      index.Clear();
      std::vector<uint64_t> keys;
      std::vector<bam_pairs::PairLocation> owners;
      for (size_t c = 0; c < chroms.size(); ++c) {
        auto& chrom = chroms[c];
        for (uint32_t i : bins[c][b]) {
          const uint32_t id = index.Intern(chrom.keys[i], &keys);
          if (id == owners.size()) {
            owners.push_back({uint32_t(c), i});
          } else {
            const auto owner = owners[id];
            chroms[owner.chrom].bp[owner.id] += chrom.bp[i];
            chrom.bp[i] = owner.Reference();
          }
        }
      }
      sizes[b] = keys.size();
    } catch (const std::exception& e) {
#pragma omp critical(bam_failure)
      failure = e.what();
    }
  }
  if (!failure.empty()) throw std::runtime_error(failure);
}

// Only retain the passing pieces of the currently open peak. A below-cutoff
// gap contributes no summit chunks; it only determines whether a region ends.
class PassingBamRegion {
 public:
  PassingBamRegion(const std::string& chrom, const Macs3FragPeakPipelineParams& pr,
                   std::vector<Macs3FragNarrowPeakRow>* rows)
      : chrom_(chrom), pr_(pr), rows_(rows) {}
  void Add(int32_t lo, int32_t hi, float score, float treatment, float background, bool summit) {
    if (!scores_.p.empty() && int64_t(lo) - scores_.p.back() > pr_.max_gap) Flush();
    if (scores_.p.empty() || lo != scores_.p.back()) {
      if (lo) {
        Append(scores_, lo, -1.f);
        Append(treat_, lo, 0.f);
        Append(lambda_, lo, 0.f);
      }
    }
    // A run boundary is kept wherever the treatment or the background value
    // changes, also when the scores of the two sides round to the same five
    // decimals. MACS3 divides a peak at every such change, and from 3.0.5 on
    // it takes the summit from the middle one of the pieces that tie for the
    // highest pileup (CallPeakUnit.__close_peak_wo_subpeaks), so a merged
    // boundary can move the summit.
    if (!scores_.p.empty() && lo == scores_.p.back() &&
        (treat_.v.back() != treatment || lambda_.v.back() != background)) {
      scores_.p.push_back(hi);
      scores_.v.push_back(score);
    } else {
      Append(scores_, hi, score);
    }
    Append(treat_, hi, treatment);
    Append(lambda_, hi, background);
    if (summit) summits_.push_back(hi);
  }
  void Flush() {
    if (scores_.p.empty()) return;
    // All included scores passed the caller's cutoff; the -1 gaps are below
    // it. Zero can pass only through an explicitly negative cutoff.
    CollectMacs3FragNarrowPeakRowsFromSavedScores(
        chrom_, scores_, treat_, lambda_, -0.5f, pr_.min_length, pr_.max_gap, rows_,
        pr_.byte_parity_summits ? &summits_ : nullptr,
        SubpeakRule(pr_.call_summits, pr_.macs2_subpeaks, pr_.legacy_slope, pr_.exact_rounding));
    scores_.p.clear();
    scores_.v.clear();
    treat_.p.clear();
    treat_.v.clear();
    lambda_.p.clear();
    lambda_.v.clear();
    summits_.clear();
  }

 private:
  static void Append(Macs3BdgTrack& tr, int32_t p, float v) {
    if (!tr.v.empty() && tr.v.back() == v)
      tr.p.back() = p;
    else {
      tr.p.push_back(p);
      tr.v.push_back(v);
    }
  }
  const std::string& chrom_;
  const Macs3FragPeakPipelineParams& pr_;
  std::vector<Macs3FragNarrowPeakRow>* rows_;
  Macs3BdgTrack scores_, treat_, lambda_;
  std::vector<int32_t> summits_;
};

struct ScoringTask {
  size_t chrom;
  uint32_t begin, end;
};

std::vector<ScoringTask> CheckpointTasks(const std::vector<size_t>& order,
                                         const std::vector<bam_pairs::Chromosome>& chroms) {
  std::vector<ScoringTask> tasks;
  for (size_t c : order) {
    const auto& chrom = chroms[c];
    uint32_t begin = 0;
    for (uint32_t end : chrom.task_ends) {
      tasks.push_back({c, begin, end});
      begin = end;
    }
    if (begin < chrom.keys.size())
      tasks.push_back({c, begin, uint32_t(chrom.keys.size())});
  }
  return tasks;
}

float ScorePair(bam_pairs::Chromosome& chrom, uint32_t i, float pseudocount,
                bam_pairs::WorkerHistogram& histogram) {
  const uint64_t key = chrom.keys[i];
  const float score = float(Macs3BdgcmpPpoisNegLog10P(
      AsFloat(key >> 32), AsFloat(uint32_t(key)), pseudocount));
  chrom.scores[i] = score;
  histogram.Add(FloatBits(score), chrom.bp[i]);
  return score;
}

// Sort chunks on separate threads, then merge neighbouring chunks in rounds.
template <class T, class Less>
void ParallelSort(std::vector<T>& v, int threads, Less less) {
  const size_t n = v.size(), parts = size_t(std::max(1, threads));
  if (parts == 1 || n < (size_t(1) << 16)) {
    std::sort(v.begin(), v.end(), less);
    return;
  }
  std::vector<size_t> bounds(parts + 1);
  for (size_t i = 0; i <= parts; ++i) bounds[i] = n / parts * i + std::min(i, n % parts);
#pragma omp parallel for num_threads(threads) schedule(static, 1)
  for (size_t i = 0; i < parts; ++i)
    std::sort(v.begin() + bounds[i], v.begin() + bounds[i + 1], less);
  std::vector<T> merged(n);
  for (size_t width = 1; width < parts; width *= 2) {
#pragma omp parallel for num_threads(threads) schedule(dynamic, 1)
    for (size_t i = 0; i < parts; i += 2 * width) {
      const size_t lo = bounds[i], mid = bounds[std::min(i + width, parts)],
                   hi = bounds[std::min(i + 2 * width, parts)];
      std::merge(v.begin() + lo, v.begin() + mid, v.begin() + mid, v.begin() + hi,
                 merged.begin() + lo, less);
    }
    v.swap(merged);
  }
}

struct RankedScore {
  int64_t bp;
  float p, q;
};

// Every distinct score, highest first, with its base pairs summed over the
// workers. Scores are told apart by their bits, so +0 and -0 stay separate.
void SortScoreCounts(std::vector<bam_pairs::WorkerHistogram>& locals, int threads,
                     std::vector<RankedScore>* out) {
  std::vector<size_t> offsets(locals.size() + 1, 0);
  for (size_t w = 0; w < locals.size(); ++w) offsets[w + 1] = offsets[w] + locals[w].size();
  std::vector<RankedScore> all(offsets.back());
#pragma omp parallel for num_threads(threads) schedule(dynamic, 1)
  for (size_t w = 0; w < locals.size(); ++w) {
    size_t i = offsets[w];
    locals[w].ForEach([&](uint32_t bits, int64_t bp) { all[i++] = {bp, AsFloat(bits), 0.f}; });
  }
  locals.clear();
  ParallelSort(all, threads, [](const RankedScore& a, const RankedScore& b) {
    return a.p > b.p || (a.p == b.p && FloatBits(a.p) < FloatBits(b.p));
  });
  size_t kept = 0;
  for (size_t i = 0; i < all.size(); ++i) {
    if (kept && FloatBits(all[kept - 1].p) == FloatBits(all[i].p))
      all[kept - 1].bp += all[i].bp;
    else
      all[kept++] = all[i];
  }
  all.resize(kept);
  out->swap(all);
}

// One piece of one chromosome for compaction; see JoinRange.
struct ChromPiece {
  size_t chrom;
  JoinRange range;
};

bool BuildPairScores(const std::vector<ChromPiece>& pieces, const std::vector<size_t>& order,
                     int threads, const BamScoring& scoring,
                     const Macs3FragPeakPipelineParams& pr,
                     const std::vector<BamChromRuns*>& treatment_runs,
                     const std::vector<BamChromRuns*>& control_runs,
                     std::vector<bam_pairs::Chromosome>& chroms,
                     std::vector<RankedScore>* descending,
                     StageProfileCollector* profile, std::string* error) {
  const size_t n = order.size();
  auto tick = StageProfileCollector::Now();
  std::string failure;
  // A chromosome's runs are released when its last piece has been joined.
  std::vector<std::atomic<size_t>> unjoined(treatment_runs.size());
  for (auto& count : unjoined) count = 0;
  for (const auto& piece : pieces) ++unjoined[piece.chrom];
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
  for (size_t j = 0; j < n; ++j) {
    const auto& piece = pieces[order[j]];
    const size_t i = piece.chrom;
    try {
      bam_pairs::PairIndex index;
      JoinBamCurves(*treatment_runs[i], control_runs[i], scoring, pr.byte_parity_summits,
                    &chroms[order[j]], index, piece.range);
    } catch (const std::exception& e) {
#pragma omp critical(bam_failure)
      failure = e.what();
    }
    if (--unjoined[i] == 0) {
      *treatment_runs[i] = BamChromRuns();
      if (control_runs[i]) *control_runs[i] = BamChromRuns();
    }
  }
  if (!failure.empty()) {
    *error = failure;
    return false;
  }
  uint64_t bytes = 0, boundaries = 0, changes = 0, indexes = 0, pairs = 0, max_pairs = 0;
  for (const auto& c : chroms) {
    boundaries += c.rows;
    changes += c.changes;
    indexes += c.index_bytes;
    pairs += c.keys.size();
    max_pairs = std::max<uint64_t>(max_pairs, c.keys.size());
    bytes += c.data.size() + c.keys.size() * (sizeof(uint64_t) + sizeof(float));
    bytes += c.region_blocks.size() * sizeof(bam_pairs::Chromosome::RegionBlock);
    bytes += c.task_ends.size() * sizeof(uint32_t);
  }
  fprintf(stderr, "[RapidMACS] retained boundaries=%llu bytes=%llu spilled_bytes=%llu\n",
          (unsigned long long)boundaries, (unsigned long long)bytes,
          (unsigned long long)BamRunBytes::SpillTotal());
  auto now = StageProfileCollector::Now();
  if (profile)
    profile->Record("compact_boundaries", tick, now, boundaries, changes, bytes, "pair_ids_and_coordinates");
  tick = now;
  std::vector<PairBins> bins(n);
  PairSizes sizes{};
  try {
    CombinePairCounts(chroms, threads, bins, sizes);
  } catch (const std::exception& e) {
    *error = e.what();
    return false;
  }
  auto grouped = StageProfileCollector::Now();
  const size_t distinct = std::accumulate(sizes.begin(), sizes.end(), size_t(0));
  const int requested = std::max(1, pr.peak_caller_threads);
  const auto nonempty = std::count_if(sizes.begin(), sizes.end(), [](size_t n) { return n != 0; });
  const int partition_workers = std::max(1, std::min(requested, int(nonempty)));
  const size_t budget = bam_pairs::kMemoEntries / partition_workers;
  const size_t largest_bin = *std::max_element(sizes.begin(), sizes.end());
  const bool capped = pr.stream_score_mode == StreamPeakScoreMode::capped_memo ||
      (pr.stream_score_mode == StreamPeakScoreMode::automatic &&
       distinct <= bam_pairs::kMemoEntries && largest_bin <= budget);
  const char* requested_mode = pr.stream_score_mode == StreamPeakScoreMode::automatic ? "auto" :
      pr.stream_score_mode == StreamPeakScoreMode::pairs ? "pairs" : "capped-memo";
  fprintf(stderr, "[RapidMACS] score_mode_requested=%s score_mode_selected=%s distinct_pairs=%zu "
                  "memo_key_budget=%zu largest_partition=%zu per_worker_key_budget=%zu\n",
          requested_mode, capped ? "capped-memo" : "pairs", distinct, bam_pairs::kMemoEntries,
          largest_bin, budget);
  const auto tasks = capped ? std::vector<ScoringTask>() : CheckpointTasks(order, chroms);
  const int score_workers = capped ? partition_workers : int(std::max<size_t>(1, std::min<size_t>(
      std::max(1, pr.peak_caller_threads), tasks.size())));
  std::vector<bam_pairs::WorkerHistogram> locals(score_workers);
  for (auto& local : locals) local.Reserve((distinct + score_workers - 1) / score_workers);
  uint64_t evaluations = 0;
  uint64_t uncached_owner_lookups = 0;
  if (capped) {
    std::vector<bam_pairs::WorkerScoreMemo> memos(score_workers);
#pragma omp parallel for num_threads(score_workers) schedule(dynamic, 1) reduction(+:evaluations,uncached_owner_lookups)
    for (unsigned b = 0; b < kPartitions; ++b) {
      try {
        const int tid = omp_get_thread_num();
        auto& memo = memos[tid];
        memo.Reset(sizes[b], budget);
        for (size_t c = 0; c < n; ++c) {
          auto& chrom = chroms[c];
          for (uint32_t i : bins[c][b]) {
            const uint64_t key = chrom.keys[i];
            float score;
            if (chrom.bp[i] > 0) {
              score = ScorePair(chrom, i, scoring.pseudocount, locals[tid]);
              memo.Save(key, score);
              ++evaluations;
            } else if (!memo.Find(key, &score)) {
              // Forced capped mode can exhaust its budget on a large input.
              // Its representative precedes this entry in the same partition.
              const auto owner = bam_pairs::PairLocation::FromReference(chrom.bp[i]);
              score = chroms[owner.chrom].scores[owner.id];
              ++uncached_owner_lookups;
            }
            chrom.scores[i] = score;
          }
        }
      } catch (const std::exception& e) {
#pragma omp critical(bam_failure)
        failure = e.what();
      }
    }
  } else {
    bins.clear();
#pragma omp parallel for num_threads(score_workers) schedule(dynamic, 1) reduction(+:evaluations)
    for (size_t j = 0; j < tasks.size(); ++j) {
      const auto& task = tasks[j];
      auto& chrom = chroms[task.chrom];
      auto& local = locals[omp_get_thread_num()];
      try {
        for (uint32_t i = task.begin; i < task.end; ++i) {
          if (chrom.bp[i] < 0) continue;
          ScorePair(chrom, i, scoring.pseudocount, local);
          ++evaluations;
        }
      } catch (const std::exception& e) {
#pragma omp critical(bam_failure)
        failure = e.what();
      }
    }
  }
  bins.clear();
  if (!failure.empty()) {
    *error = failure;
    return false;
  }
  auto evaluated = StageProfileCollector::Now();
  if (profile)
    fprintf(stderr, "[RapidMACS] scoring_tasks=%zu scoring_workers=%d histogram_merges=%d\n",
            capped ? size_t(kPartitions) : tasks.size(), score_workers, score_workers);
  if (profile && capped)
    fprintf(stderr, "[RapidMACS] capped_owner_lookups=%llu\n",
            (unsigned long long)uncached_owner_lookups);
  // Duplicate entries point directly to an immutable scored owner.
  // Owners are never rewritten, so chromosome workers can copy concurrently.
#pragma omp parallel for num_threads(threads) schedule(dynamic, 1)
  for (size_t c = 0; c < n; ++c) {
    auto& chrom = chroms[c];
    if (!capped) {
      for (size_t i = 0; i < chrom.keys.size(); ++i) {
        if (chrom.bp[i] > 0) continue;
        const auto owner = bam_pairs::PairLocation::FromReference(chrom.bp[i]);
        chrom.scores[i] = chroms[owner.chrom].scores[owner.id];
      }
    }
    std::vector<int64_t>().swap(chrom.bp);
  }
  // Merge the workers' counts after releasing the per-chromosome counts.
  SortScoreCounts(locals, threads, descending);
  now = StageProfileCollector::Now();
  if (profile) {
    profile->Record("pair_group_counts", tick, grouped, pairs, evaluations, 0, "exact_genome_pairs");
    profile->Record("pair_evaluate", grouped, evaluated, evaluations, evaluations, 0, "poisson_once_per_pair");
    profile->Record("pair_merge_histograms", evaluated, now, evaluations, descending->size(), 0,
                    "sorted_base_pair_counts");
    profile->Record("score_histogram", tick, now, changes, evaluations, bytes, "inclusive_after_compaction");
    fprintf(stderr, "[RapidMACS] changed_runs=%llu index_bytes=%llu chromosome_pairs=%llu "
                    "max_chromosome_pairs=%llu distinct_genome_pairs=%llu\n",
            (unsigned long long)changes, (unsigned long long)indexes, (unsigned long long)pairs,
            (unsigned long long)max_pairs, (unsigned long long)evaluations);
  }
  return true;
}

// The largest coordinate any curve of the chromosome reaches.
int64_t CurveSpan(const BamChromRuns& c) {
  int64_t last = c.reference_length;
  for (size_t i = 0; i < 4; ++i)
    for (const auto* curve : {&c.curves[i], &c.corrections[i]})
      if (curve->touched) last = std::max<int64_t>(last, curve->last);
  for (const auto& piece : c.pieces) last = std::max(last, CurveSpan(*piece));
  return last;
}

// Compaction joins a chromosome's curves in one pass. A chromosome holding more
// than one thread's share of the work would set the stage's wall time, so it is
// cut into pieces of at most about one share at evenly spaced target
// coordinates. Each piece keeps its own pair dictionary, so pieces cost memory:
// pieces of half a share added 8% to the working memory of a call with 759
// million fragments.
// Chromosome i becomes pieces first_piece[i] up to first_piece[i + 1].
std::vector<ChromPiece> PlanCompactionPieces(const std::vector<BamChromRuns*>& treatment_runs,
                                             const std::vector<size_t>& work, int threads,
                                             std::vector<size_t>* first_piece) {
  constexpr int64_t kMinPieceBp = 1000000;
  constexpr size_t kMaxPieces = 64;
  // For tests: cut every chromosome into pieces of about this many bases.
  int64_t fixed = 0;
  if (const char* env = std::getenv("RAPIDMACS_COMPACT_PIECE_BP"))
    fixed = std::max<long long>(0, std::atoll(env));
  const double total = std::accumulate(work.begin(), work.end(), 0.0);
  std::vector<ChromPiece> pieces;
  first_piece->assign(1, 0);
  for (size_t i = 0; i < work.size(); ++i) {
    const int64_t span = CurveSpan(*treatment_runs[i]);
    size_t k = 1;
    if (fixed > 0) {
      k = size_t(std::min<int64_t>(4096, std::max<int64_t>(1, span / fixed)));
    } else if (threads > 1 && double(work[i]) * threads > total) {
      k = size_t(std::ceil(double(work[i]) * threads / total));
      k = std::min(std::min(k, kMaxPieces), size_t(std::max<int64_t>(1, span / kMinPieceBp)));
    }
    for (size_t j = 0; j < k; ++j) {
      ChromPiece piece{i, JoinRange()};
      if (j) piece.range.from = std::max<int64_t>(1, span * int64_t(j) / int64_t(k));
      if (j + 1 < k) piece.range.until = std::max<int64_t>(1, span * int64_t(j + 1) / int64_t(k));
      pieces.push_back(piece);
    }
    first_piece->push_back(pieces.size());
  }
  return pieces;
}

// Macs3QRank::Add over the scores in order. Each worker computes the raw q of
// a block from the rank before the block; the running minimum follows in order.
// Rounding to float is monotone, so the minimum of the rounded values is the
// rounded minimum that Add returns.
void AssignQValues(const Macs3QRank& rank, int threads, std::vector<RankedScore>* scores) {
  auto& d = *scores;
  const size_t n = d.size();
  const size_t parts = threads > 1 && n >= (size_t(1) << 16) ? size_t(threads) : 1;
  std::vector<size_t> bounds(parts + 1);
  for (size_t i = 0; i <= parts; ++i) bounds[i] = n / parts * i + std::min(i, n % parts);
  std::vector<int64_t> before(parts + 1, 0);
  before[0] = 1;
#pragma omp parallel for num_threads(int(parts)) schedule(static, 1)
  for (size_t c = 0; c < parts; ++c) {
    int64_t sum = 0;
    for (size_t i = bounds[c]; i < bounds[c + 1]; ++i) sum += d[i].bp;
    before[c + 1] = sum;
  }
  for (size_t c = 0; c < parts; ++c) before[c + 1] += before[c];
#pragma omp parallel for num_threads(int(parts)) schedule(static, 1)
  for (size_t c = 0; c < parts; ++c) {
    int64_t r = before[c];
    for (size_t i = bounds[c]; i < bounds[c + 1]; ++i) {
      d[i].q = float(rank.Raw(d[i].p, r));
      r += d[i].bp;
    }
  }
  float previous = std::numeric_limits<float>::infinity();
  for (auto& entry : d) {
    previous = std::max(0.f, std::min(entry.q, previous));
    entry.q = previous;
  }
}
// MACS3 3.1.0 CallPeakUnit.__write_bedGraph_for_a_chromosome (read 2026-12-01).
// Each track compares against its own last emitted level before rounding.
// The compact pair track already ends at the last shared scoring coordinate.
struct BedGraphRun {
  int32_t start = 0;
  float value = 0.f;
  int64_t rows = 0;

  bool Append(FILE* file, const char* name, int32_t lo, float level) {
    if (lo && std::abs(value - level) <= 1e-5) return true;
    if (lo && !Finish(file, name, lo)) return false;
    start = lo;
    value = level;
    return true;
  }

  bool Finish(FILE* file, const char* name, int32_t end) {
    ++rows;
    return std::fprintf(file, "%s\t%d\t%d\t%.5f\n", name, start, end, value) >= 0;
  }
};

bool IsFile(const std::string& path, const BamInputFile& in) {
  struct stat st;
  return !path.empty() && stat(path.c_str(), &st) == 0 && S_ISREG(st.st_mode) &&
         uint64_t(st.st_dev) == in.device && uint64_t(st.st_ino) == in.inode;
}

// Chromosome i is pieces[first_piece[i]] up to pieces[first_piece[i + 1]], in order.
// Each level is scaled by `denominator` as a float before it is compared with
// the line being written, as MACS does for --SPMR; 1 leaves the level as it is.
// MACS3 divides. MACS2 2.2.9.1 is compiled with -ffast-math, and its build
// divides a chromosome's first level and multiplies every later one by the
// reciprocal (found by comparing its tracks, 2026-12-10); `as_macs2` does that.
// The two results of one level can differ by more than the 1e-5 that joins
// lines, so MACS2 can end a chromosome's first line at its second row although
// neither level changes there. The pair track has that row: it holds a row for
// every run end of every curve, as MACS's position array does.
bool WritePairBedGraphs(const std::vector<std::string>& names,
                        const std::vector<bam_pairs::Chromosome>& pieces,
                        const std::vector<size_t>& first_piece,
                        const std::string& prefix, float denominator, bool as_macs2,
                        StagedFiles* staged, int64_t* rows, int64_t* bytes, std::string* error) {
  error->clear();
  const std::array<std::string, 2> paths = {
      prefix + "_treat_pileup.bdg", prefix + "_control_lambda.bdg"};
  FILE* const treat = staged->Open(paths[0]);
  FILE* const control = treat ? staged->Open(paths[1]) : nullptr;
  if (!control) {
    *error = "Cannot open bedGraph: " + paths[treat ? 1 : 0];
    return false;
  }
  const float reciprocal = 1.f / denominator;
  const auto scaled = [&](uint32_t bits, int32_t lo) {
    return as_macs2 && lo ? AsFloat(bits) * reciprocal : AsFloat(bits) / denominator;
  };
  for (size_t i = 0; i < names.size(); ++i) {
    const char* name = names[i].c_str();
    BedGraphRun t, c;
    int32_t end = 0;
    size_t row = 0;
    // A piece's first row is a change even when its pair continues the
    // previous piece's; the level comparison then extends the current line.
    for (size_t k = first_piece[i]; k < first_piece[i + 1]; ++k) {
      const auto& chrom = pieces[k];
      chrom.ForEach([&](int32_t lo, int32_t hi, uint32_t id, bool changed, bool) {
        end = hi;
        const bool second = as_macs2 && row++ == 1;
        if ((!changed && !second) || !error->empty()) return;
        const uint64_t pair = chrom.keys[id];
        if (!t.Append(treat, name, lo, scaled(pair >> 32, lo))) *error = "Cannot write " + paths[0];
        if (!c.Append(control, name, lo, scaled(uint32_t(pair), lo))) *error = "Cannot write " + paths[1];
      });
      if (!error->empty()) return false;
    }
    if (end && !t.Finish(treat, name, end)) *error = "Cannot write " + paths[0];
    if (end && !c.Finish(control, name, end)) *error = "Cannot write " + paths[1];
    if (!error->empty()) return false;
    *rows += t.rows + c.rows;
  }
  return staged->Close(bytes, error);
}
}  // namespace

BamInputRecorder::BamInputRecorder(const std::vector<std::string>& paths, BamStreamTracks* tracks)
    : tracks_(tracks) {
  if (!tracks_) return;
  for (const auto& path : paths) {
    struct stat st;
    if (path.empty() || !InputStat(path, &st) || !S_ISREG(st.st_mode)) continue;
    BamInputFile in;
    in.path = path;
    in.device = st.st_dev;
    in.inode = st.st_ino;
    inputs_.push_back(in);
  }
}

bool CallBamStreamPeaks(BamStreamTracks* treatment, BamStreamTracks* control,
                        const Macs3FragPeakPipelineParams& pr, const std::string& narrowpeak,
                        const std::string& summits, StageProfileCollector* profile,
                        std::string* error) {
  float cutoff;
  bool qmode;
  if (!ResolvePeakThreshold(pr, &cutoff, &qmode) || pr.min_length < 1 || pr.max_gap < 0 ||
      pr.effective_genome_size < 1 || pr.llocal_bp < 1 ||
      treatment->stats.fragments_retained <= 0) {
    *error = "invalid parameters for BAM peak calling";
    return false;
  }
  const int subpeak_rule = SubpeakRule(pr.call_summits, pr.macs2_subpeaks, pr.legacy_slope, pr.exact_rounding);
  if (SubpeakRuleLegacySlope(subpeak_rule) && !Macs3LegacySlopeWindowSupported(pr.min_length)) {
    *error = Macs3LegacySlopeWindowMessage(pr.min_length, SubpeakRuleIsMacs2(subpeak_rule));
    return false;
  }
  if (!pr.bedgraph_prefix.empty()) {
    const std::string treat = pr.bedgraph_prefix + "_treat_pileup.bdg";
    const std::string lambda = pr.bedgraph_prefix + "_control_lambda.bdg";
    for (const auto& output : {narrowpeak, summits, treat, lambda})
      for (const auto* tracks : {static_cast<const BamStreamTracks*>(treatment),
                                 static_cast<const BamStreamTracks*>(control)})
        for (const auto& in : tracks ? tracks->inputs : std::vector<BamInputFile>())
          if (IsFile(output, in)) {
            *error = "the output " + output + " is also the input " + in.path + "; nothing was written";
            return false;
          }
    if (SameFile(narrowpeak, summits)) {
      *error = "the narrowPeak and summits would be written to the same file: " + narrowpeak;
      return false;
    }
    for (const auto& peaks : {narrowpeak, summits})
      if (SameFile(peaks, treat) || SameFile(peaks, lambda)) {
        *error = "a peak file and a bedGraph would be written to the same file: " + peaks;
        return false;
      }
    if (SameFile(treat, lambda)) {
      *error = "both bedGraphs would be written to the same file: " + treat;
      return false;
    }
  }
  const auto count = treatment->stats.fragments_retained;
  BamScoring scoring;
  if (!ConfigureScoring(*treatment, control, pr, &scoring)) {
    *error = "invalid treatment or control depth or window scale";
    return false;
  }
  std::vector<std::string> names;
  std::vector<BamChromRuns*> treatment_runs, control_runs;
  for (auto& entry : treatment->chroms) {
    BamChromRuns* cr = nullptr;
    if (control) {
      auto it = control->chroms.find(entry.first);
      if (it == control->chroms.end()) continue;
      cr = &it->second;
    }
    names.push_back(entry.first);
    treatment_runs.push_back(&entry.second);
    control_runs.push_back(cr);
  }
  // With --nolambda too: a control that shares no chromosome with the treatment
  // leaves nothing to score, and MACS refuses the call.
  if (names.empty()) {
    *error = "no shared scoreable chromosomes";
    return false;
  }
  const size_t n = names.size();
  const int threads = std::max(1, std::min<int>(pr.peak_caller_threads, n));
  std::vector<size_t> work(n);
  for (size_t i = 0; i < n; ++i)
    work[i] = TotalDepthChanges(*treatment_runs[i]) +
              (control ? TotalDepthChanges(*control_runs[i]) : 0);
  const auto order = LargestFirstOrder(n, [&](size_t i) { return work[i]; });
  std::vector<size_t> first_piece;
  const auto pieces = PlanCompactionPieces(treatment_runs, work, pr.peak_caller_threads,
                                           &first_piece);
  if (pieces.size() > UINT32_MAX) {
    *error = "too many chromosomes for the pair dictionary";
    return false;
  }
  const auto piece_order = LargestFirstOrder(pieces.size(), [&](size_t k) {
    const size_t c = pieces[k].chrom;
    return work[c] / (first_piece[c + 1] - first_piece[c]);
  });
  const int piece_threads = std::max(1, std::min<int>(pr.peak_caller_threads, pieces.size()));
  if (profile && pieces.size() > n)
    fprintf(stderr, "[RapidMACS] compaction_pieces=%zu chromosomes=%zu\n", pieces.size(), n);
  std::vector<bam_pairs::Chromosome> chroms(pieces.size());
  std::vector<RankedScore> descending;
  if (!BuildPairScores(pieces, piece_order, piece_threads, scoring, pr, treatment_runs,
                       control_runs, chroms, &descending, profile, error)) return false;
  // Replaces earlier tracks only after the peaks are written.
  StagedFiles staged;
  if (!pr.bedgraph_prefix.empty()) {
    auto start = StageProfileCollector::Now();
    int64_t rows = 0, bytes = 0;
    // MACS 2.2.9.1 to 3.1.0, CallPeakUnit.__write_bedGraph_for_a_chromosome (read
    // 2026-12-10): with --SPMR the denominator is the total of the library both
    // tracks were scaled to, in millions, held as a float. That is the control
    // when the treatment's scale is not 1.
    float denominator = 1.f;
    if (pr.bedgraph_spmr)
      denominator = float(double(control && scoring.scale[0] != 1.f
                                     ? control->stats.fragments_retained : count) / 1e6);
    if (!WritePairBedGraphs(names, chroms, first_piece, pr.bedgraph_prefix, denominator,
                            pr.bedgraph_spmr && pr.bedgraph_spmr_macs2, &staged, &rows,
                            &bytes, error)) return false;
    if (profile)
      profile->Record("write_bedgraphs", start, StageProfileCollector::Now(), n, rows, bytes,
                      "compact_treatment_and_lambda");
  }
  auto tick = StageProfileCollector::Now();
  std::string failure;
  int64_t total = 0;
  for (const auto& entry : descending) total += entry.bp;
  const Macs3QRank rank(total, true);
  AssignQValues(rank, piece_threads, &descending);
  double threshold = std::numeric_limits<double>::infinity();
  for (const auto& entry : descending)
    if (entry.q > cutoff) threshold = entry.p;
  auto now = StageProfileCollector::Now();
  if (profile)
    profile->Record("score_build_pqtable", tick, now, count, descending.size(), 0,
                    "base_pair_ranks");
  tick = now;
  std::vector<std::vector<Macs3FragNarrowPeakRow>> by_chrom(n);
  // Each chromosome can collect its peaks as soon as the genome-wide threshold
  // is available. Continue the open region across chunk boundaries.
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
  for (size_t k = 0; k < order.size(); ++k) {
    const size_t i = order[k];
    try {
      // One open region continues through the chromosome's pieces in order.
      PassingBamRegion region(names[i], pr, &by_chrom[i]);
      const auto pass = [&](float score) { return qmode ? score >= threshold : score > cutoff; };
      for (size_t piece = first_piece[i]; piece < first_piece[i + 1]; ++piece) {
        auto& chrom = chroms[piece];
        chrom.ForEachPassing(scoring.scale[0], pass,
                             [&](int32_t lo, int32_t hi, uint32_t id, bool summit) {
          const uint64_t key = chrom.keys[id];
          region.Add(lo, hi, chrom.scores[id], AsFloat(key >> 32), AsFloat(uint32_t(key)), summit);
        });
        chrom = bam_pairs::Chromosome();
      }
      region.Flush();
    } catch (const std::exception& e) {
#pragma omp critical(bam_failure)
      failure = e.what();
    }
  }
  if (!failure.empty()) {
    *error = failure;
    return false;
  }
  std::vector<Macs3FragNarrowPeakRow> rows;
  for (auto& ch : by_chrom)
    rows.insert(rows.end(), std::make_move_iterator(ch.begin()), std::make_move_iterator(ch.end()));
  FilterMacs3FragNarrowPeakRowsByFoldEnrichment(&rows, pr.fold_enrichment_cutoff);
  if (profile)
    profile->Record("score_collect_regions", tick, StageProfileCollector::Now(), count, rows.size(),
                    0, "using_retained_scores");
  // Only summit pscores need formatted q-values; the full exact rank table
  // remains a flat array instead of allocating a tree node for every key.
  std::map<double, double> pq;
  for (const auto& row : rows) {
    const float p = float(row.p_mlog);
    if (pq.count(p)) continue;
    auto it = std::lower_bound(descending.begin(), descending.end(), p,
                               [](const RankedScore& entry, float key) { return entry.p > key; });
    pq.emplace(p, it == descending.end() ? 0.f : it->q);
  }
  if (!WriteMacs3FragNarrowPeakRows(&rows, narrowpeak, summits, &pq, pr.name_prefix, qmode)) {
    *error = "failed to write narrowPeak or summits";
    return false;
  }
  if (!pr.bedgraph_prefix.empty() && pr.before_bedgraphs) {
    error->clear();
    if (!pr.before_bedgraphs(error)) {
      if (error->empty()) *error = "the bedGraphs were not replaced";
      return false;
    }
  }
  return staged.Commit(error);
}

}  // namespace peaks
}  // namespace chromap
