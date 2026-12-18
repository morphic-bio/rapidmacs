#ifndef RAPIDMACS_MACS3_BED_CALLPEAK_H_
#define RAPIDMACS_MACS3_BED_CALLPEAK_H_

#include <functional>
#include <cstdint>
#include <string>

#include "rapidmacs/bdgpeakcall.h"
#include "rapidmacs/stage_profile.h"

namespace chromap {
namespace peaks {

struct Macs3BedCallPeakStats;

struct Macs3BedCallPeakParams {
  Macs3FragThresholdMode threshold_mode = Macs3FragThresholdMode::kQValue;
  double qvalue_cutoff = 0.05;
  double pvalue_cutoff = 0.0;
  int64_t effective_genome_size = 2913022398LL;
  bool nomodel = true;
  int32_t extsize = 200;
  int32_t shift = 0;
  int32_t llocal_bp = 10000;
  int32_t min_length = 0;  // 0 = MACS default: fragment length d.
  int32_t max_gap = 0;     // 0 = MACS default: detected tag size.
  // MACS's -s/--tsize: the tag size in place of the detected one (0 = detect).
  // Without a model it is only the default of max_gap.
  int32_t tag_size = 0;
  // MACS's --fe-cutoff: peaks and subpeaks whose fold enrichment is below it
  // are dropped before the rows are named (PeakIO.filter_fc).
  double fold_enrichment_cutoff = 1.0;
  std::string keep_dup = "1";
  bool broad = false;
  double broad_cutoff = 0.1;
  // Single-end input format for the streaming path: BED or BAM.
  std::string input_format = "BED";
  // Control windows (streaming path only): MACS3 --slocal; --llocal above.
  int32_t slocal_bp = 1000;
  // MACS3 --scale-to large (streaming path with a control).
  bool scale_to_large = false;
  // Use only the genome-wide background lambda, matching MACS3 --nolambda.
  bool no_lambda = false;
  bool call_summits = false;
  // With call_summits: the subpeaks of MACS2 2.2.9.1 (and MACS3 through 3.0.4).
  bool macs2_subpeaks = false;
  // With call_summits: the smoothed slope in floating point (see Macs3FragPeakPipelineParams).
  bool legacy_slope = false;
  // With call_summits: the smoothed slope as an exact sum on every window and pileup
  // (see Macs3FragPeakPipelineParams).
  bool exact_rounding = false;
  std::string name_prefix;
  std::string treat_bdg;
  std::string lambda_bdg;
  std::string ppois_bdg;
  // Optional path prefix for the shared scorer's treatment and control bedGraphs.
  std::string bedgraph_prefix;
  // As Macs3FragPeakPipelineParams::bedgraph_spmr and bedgraph_spmr_macs2.
  bool bedgraph_spmr = false;
  bool bedgraph_spmr_macs2 = false;
  // As Macs3FragPeakPipelineParams::before_bedgraphs, with the statistics complete.
  std::function<bool(const Macs3BedCallPeakStats& stats, std::string* error)> before_bedgraphs;
};

struct Macs3BedCallPeakStats {
  int64_t total_tags = 0;
  // MACS3's background total; duplicate filtering retains singleton
  // strands in the pileup but excludes them from this count.
  int64_t tags_after_filtering = 0;
  int32_t detected_tag_size = 0;
  int32_t resolved_min_length = 0;
  int32_t resolved_max_gap = 0;
  int32_t keep_dup_max = -1;  // -1 means all.
  int64_t peak_count = 0;
};

struct Macs3BedCallPeakProfile {
  std::string name;
  std::string input_format = "BED";
  Macs3BedCallPeakParams params;
};

// Named BED callpeak profiles are opt-in compatibility presets for reproducing
// external workflows. They do not change the default MACS3 FRAG pipeline
// settings used by Signac.
const char* SupportedMacs3BedCallPeakProfiles();

bool ResolveMacs3BedCallPeakProfile(const std::string& profile_name,
                                    Macs3BedCallPeakProfile* profile,
                                    std::string* error_message);

bool RunMacs3BedCallPeak(const std::string& bed_input,
                         const Macs3BedCallPeakParams& params,
                         const std::string& narrowpeak_out,
                         const std::string& summits_out,
                         Macs3BedCallPeakStats* stats,
                         std::string* error_message,
                         StageProfileCollector* stage_profile = nullptr);

enum class Macs3BedStreamStatus { ok, unsorted, error };

// Single-end BED through the v1.1 streaming engine: no sort of sorted input
// and no per-read array (SPEC_SINGLE_END.md, S1 and S2). `control` may be
// empty. Returns `unsorted` before writing anything when an input is not
// coordinate-sorted; the caller decides on the announced fallback.
Macs3BedStreamStatus RunMacs3BedStreamCallPeak(const std::string& treatment,
                                               const std::string& control,
                                               const Macs3BedCallPeakParams& params,
                                               int threads,
                                               const std::string& narrowpeak_out,
                                               const std::string& summits_out,
                                               Macs3BedCallPeakStats* stats,
                                               std::string* error_message,
                                               StageProfileCollector* stage_profile = nullptr);

}  // namespace peaks
}  // namespace chromap

#endif  // RAPIDMACS_MACS3_BED_CALLPEAK_H_
