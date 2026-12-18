#ifndef CHROMAP_PEAK_CALLER_MACS3_FRAG_PEAK_PIPELINE_H_
#define CHROMAP_PEAK_CALLER_MACS3_FRAG_PEAK_PIPELINE_H_

#include <functional>
#include <cstdint>
#include <string>
#include <vector>

#include "rapidmacs/bdgpeakcall.h"
#include "rapidmacs/fragment_input.h"
#include "rapidmacs/fragments.h"  // macs3::FragmentIterator

namespace chromap {
namespace peaks {

class StageProfileCollector;
struct Macs3FragPeakWorkspace;

enum class StreamPeakScoreMode { automatic, pairs, capped_memo };

// Parameters for the validated MACS3-compatible FRAG pileup → lambda → ppois
// → bdgpeakcall → narrowPeak/summits path (see parity harnesses).

struct Macs3FragPeakPipelineParams {
  // New public API: threshold_mode/qvalue_cutoff. The older
  // cutoff_is_qvalue field below remains supported for existing consumers.
  Macs3FragThresholdMode threshold_mode = Macs3FragThresholdMode::kPValue;
  double qvalue_cutoff = 0.0;
  // -log10(p) by default, or -log10(q) when cutoff_is_qvalue is true.
  float bdgpeakcall_cutoff = 5.f;
  bool cutoff_is_qvalue = false;
  // MACS3 CallPeakUnit stores p/q histogram keys and arithmetic results in
  // float32 for FRAG, BAMPE, and BEDPE.  False retains the historical
  // RapidMACS round-5/double mode for callers that explicitly request it.
  bool macs3_float_score_math = true;
  int32_t min_length = 200;
  int32_t max_gap = 30;
  // FRAG input read by the iterator, piece and text entry points: keep only the
  // fragments whose barcode (column 4) is in this set; null keeps all. The set
  // must outlive the call. The reader applies it (the iterator the caller
  // passes must have been opened with the same set); the entry points use it
  // to refuse a selection that leaves no fragment, and to report it.
  const macs3::BarcodeSet* barcodes = nullptr;
  // MACS3 takes the fragment length d of a fragment file from every row of
  // the file, also with a selection by barcode (as the file is before the
  // selection), and uses it for the default minimum peak length and maximum
  // gap, while the pileup and the background come from the selected fragments
  // only. These two flags ask for that default: the entry points that read
  // the file replace min_length or max_gap by that length (int32 of the
  // float32 mean, at least 1) after reading it. Leave them false where the
  // value was given.
  bool min_length_from_rows = false;
  bool max_gap_from_rows = false;
  // MACS3 --max-count: applies to all count uses, including summit
  // endpoint multiplicities; 0 disables the cap.
  int32_t frag_pileup_max_count = 0;
  bool macs3_uint8_counts = true;
  int64_t effective_genome_size = 2913022398LL;
  int32_t slocal_bp = 1000;
  int32_t llocal_bp = 10000;
  double treatment_fragment_length_bp = 0.0;
  // Select MACS3's parser-time float division for PE `--keep-dup all`
  // control-depth scaling. Numeric caps use the retained-fragment mean.
  bool keep_duplicates_all = false;
  bool scale_to_large = false;
  // Skip treatment/control local-window construction and use only MACS3's
  // genome-wide background lambda.
  bool no_lambda = false;
  // Resolve multiple summits within a peak using the smoothed-signal subpeak
  // algorithm of MACS3 3.1.0, with the smoothed slope computed exactly (see
  // SubpeakRule). False preserves the established single-summit output.
  bool call_summits = false;
  // With call_summits: the subpeaks of MACS2 2.2.9.1 (and MACS3 through 3.0.4).
  bool macs2_subpeaks = false;
  // With call_summits: the smoothed slope in floating point, as MACS computes
  // it on OpenBLAS's Haswell kernels (SubpeakRule): the subpeaks of MACS3 3.1.0,
  // or with macs2_subpeaks those of MACS2 2.2.9.1 and MACS3 3.0.3.
  bool legacy_slope = false;
  // With call_summits and without legacy_slope: the smoothed slope as an exact
  // sum on every smoothing window and pileup (--exact-rounding). Without it the
  // sum is one running sum in a double, which is exact on a pileup of whole
  // numbers and on a scaled pileup with an ordinary window, and not with a
  // window of thousands of bases over a scaled pileup.
  bool exact_rounding = false;
  double score_pseudocount = 0.0;
  // MACS3 callpeak applies PeakIO.filter_fc after region/summit calling.
  // Its default is 1.0, which removes statistically significant depletion
  // regions (treatment < local lambda) from the final peak files.
  double fold_enrichment_cutoff = 1.0;
  int peak_caller_threads = 1;
  // If non-empty, peaks are named "<name_prefix>_peak_<N>" (matches MACS3
  // callpeak's `-n NAME` convention). Otherwise "peak_<N>".
  std::string name_prefix;
  // Where a peak is divided before the summit is taken from the middle one of
  // the pieces that tie for the highest pileup. True: wherever the depth of
  // the treatment or of any one window changes (MACS3 3.0.3, and 3.1.0 for
  // BAMPE and BEDPE). False: the rule of MACS3 3.0.5+ for fragment files
  // without a control, where the scaled value of the treatment or of the
  // window changes. Ignored with a control: see fragment_windows. Set it to
  // false together with call_summits for a fragment file without a control:
  // the subpeaks follow MACS3 3.1.0.
  bool byte_parity_summits = true;
  // Automatic selection uses exact distinct float pairs from compaction.
  StreamPeakScoreMode stream_score_mode = StreamPeakScoreMode::automatic;
  // The fragments come from a fragment file (FRAG), not BAMPE or BEDPE: a
  // background window is exactly as wide as asked instead of twice half the
  // width, and with a control a peak is divided as MACS3 3.1.0 does (see
  // Macs3FragControlParams::exact_windows). The iterator entry points read
  // fragment files and always use these windows.
  bool fragment_windows = false;
  // Single-end tags: MACS3's d (--extsize). Zero for paired-end input. When
  // set, the stream caller scales windows and the background as MACS3's
  // single-end PeakDetect does, from tag totals rather than fragment bases.
  int32_t single_end_extsize = 0;
  // Optional path prefix for the shared scorer's treatment and control bedGraphs.
  std::string bedgraph_prefix;
  // MACS's --SPMR: both bedGraphs give signal per million reads. Each level is
  // divided by the depth the two tracks were scaled to, in millions of
  // fragments or tags. Peaks and summits do not change.
  bool bedgraph_spmr = false;
  // With bedgraph_spmr: the values of MACS2 2.2.9.1, which is compiled with
  // -ffast-math. It divides the first value of a chromosome and multiplies the
  // later ones by the single-precision reciprocal of the depth, where MACS3
  // divides them all. The two differ in the last digit of some values.
  bool bedgraph_spmr_macs2 = false;
  // Called after the peak files are written and before the bedGraphs replace
  // earlier ones; false (with a message) fails the call and leaves them alone.
  std::function<bool(std::string* error)> before_bedgraphs;
};

// Optional explicit intermediate bedGraph paths (empty = files under work_dir).
struct Macs3FragPeakPipelinePaths {
  std::string treat_bdg;
  std::string lambda_bdg;
  std::string ppois_bdg;
};

// -log10(p) cutoff for bdgpeakcall on the ppois score track (MACS3 -p 1e-5 → 5).
float BdgPeakCallCutoffFromPValue(double p_value);

// The mean fragment length MACS3 takes from a fragment file: the float32 total
// of the lengths of the rows, whatever their counts, divided by the number of
// rows in float32. Zero when there are no rows.
double MeanFragmentLengthOfRows(int64_t rows, int64_t row_bp);

// A copy of `params` whose min_length and max_gap are the mean length above
// (truncated, at least 1) where min_length_from_rows or max_gap_from_rows asks
// for it. Returns false when `rows` is zero and a flag asks.
bool ResolveRowGeometry(const Macs3FragPeakPipelineParams& params, int64_t rows,
                        int64_t row_bp, Macs3FragPeakPipelineParams* resolved);

// The error for a selection by barcode that kept no fragment of `role`
// ("treatment" or "control").
std::string NoSelectedFragmentsMessage(const macs3::BarcodeSet& barcodes, const char* role,
                                       int64_t rows);

// Fragment-span pileup, control_lambda, ppois score, then narrowPeak + summits.
// keep_intermediates_dir: if non-empty, writes treat/lambda/ppois bedGraphs there
// (directory is created) and does not delete it. If empty, uses a unique
// directory under work_dir_parent (or /tmp) and removes it after success.
bool RunMacs3FragPeakPipelineFromFragments(
    std::vector<ChromFragments>* by_chrom,
    const Macs3FragPeakPipelineParams& params,
    const Macs3FragPeakPipelinePaths& user_paths,
    const std::string& narrowpeak_out, const std::string& summits_out,
    const std::string& keep_intermediates_dir,
    const std::string& work_dir_parent, std::string* work_dir_used,
    std::string* error_message,
    StageProfileCollector* stage_profile = nullptr,
    bool release_fragments_after_workspace = true,
    const std::vector<ChromFragments>* control_by_chrom = nullptr,
    // When non-null it must be the same vector as control_by_chrom, and the
    // pipeline may release its fragments as soon as they are consumed (lower
    // peak memory). The caller must not read them afterwards.
    std::vector<ChromFragments>* consumable_control = nullptr);

// Streaming entry point: drains a RapidMACS FragmentIterator directly into
// the workspace without materializing the per-chrom fragment list first.
// Same outputs as RunMacs3FragPeakPipelineFromFragments (and same
// downstream pipeline code), but callers (libchromap, file-source) don't
// need to allocate std::vector<ChromFragments> up front.
//
// The iterator is consumed; its ChromNames() at end-of-stream is used as
// the workspace chrom name table.
//
// Memory: this entry point uses the events-buffer workspace
// (~48 B/fragment). For sorted input (typical Chromap/ARC fragments TSV)
// prefer RunMacs3FragPeakPipelineFromSortedIterator below — same outputs,
// dramatically less memory (~tens of KB total instead of GB).
bool RunMacs3FragPeakPipelineFromIterator(
    macs3::FragmentIterator& iter,
    const Macs3FragPeakPipelineParams& params,
    const Macs3FragPeakPipelinePaths& user_paths,
    const std::string& narrowpeak_out, const std::string& summits_out,
    const std::string& keep_intermediates_dir,
    const std::string& work_dir_parent, std::string* work_dir_used,
    std::string* error_message,
    StageProfileCollector* stage_profile = nullptr);

// Consumes chromosome-grouped fragments in nondecreasing start order and
// reports a descriptive error if either ordering condition fails. The input
// ring feeds integer pileup and local-window changes. Peak-only MACS3 mode
// joins these into compact runs, scores them once and retains the scores for peak calling.
// Requested diagnostic tracks and historical score arithmetic use the
// materialized normalized workspace.
bool RunMacs3FragPeakPipelineFromSortedIterator(
    macs3::FragmentIterator& iter,
    const Macs3FragPeakPipelineParams& params,
    const Macs3FragPeakPipelinePaths& user_paths,
    const std::string& narrowpeak_out, const std::string& summits_out,
    const std::string& keep_intermediates_dir,
    const std::string& work_dir_parent, std::string* work_dir_used,
    std::string* error_message,
    StageProfileCollector* stage_profile = nullptr);

// Peak-only call on a coordinate-sorted BGZF fragments file read as several pieces, one
// producer and ring per piece (no index needed). Returns false when that reader does not apply:
// one thread, a file that is not BGZF or cannot be cut, unsorted input, or a rejected line. The
// caller then uses RunMacs3FragPeakPipelineFromSortedIterator, which reports those conditions.
// On true, *ok says whether the peak files were written.
bool RunMacs3FragPeakPipelineFromFragmentPieces(
    const std::string& path, int threads, const Macs3FragPeakPipelineParams& params,
    const std::string& narrowpeak_out, const std::string& summits_out, bool* ok,
    std::string* error_message, StageProfileCollector* stage_profile = nullptr);

bool RunMacs3FragPeakPipelineFromWorkspace(
    Macs3FragPeakWorkspace* workspace,
    const Macs3FragPeakPipelineParams& params,
    const Macs3FragPeakPipelinePaths& user_paths,
    const std::string& narrowpeak_out, const std::string& summits_out,
    const std::string& keep_intermediates_dir,
    const std::string& work_dir_parent, std::string* work_dir_used,
    std::string* error_message,
    StageProfileCollector* stage_profile = nullptr);

// Accept tracks whose normalization and summit positions are already final.
bool RunMacs3FragPeakPipelineFromWorkspace(
    Macs3FragPeakWorkspace* workspace,
    const Macs3FragPeakPipelineParams& params,
    const Macs3FragPeakPipelinePaths& user_paths,
    const std::string& narrowpeak_out, const std::string& summits_out,
    const std::string& keep_intermediates_dir,
    const std::string& work_dir_parent, std::string* work_dir_used,
    std::string* error_message,
    StageProfileCollector* stage_profile, bool finalized_tracks);

bool ResolvePeakThreshold(const Macs3FragPeakPipelineParams& params, float* cutoff,
                          bool* qvalue_mode);

}  // namespace peaks
}  // namespace chromap

#endif  // CHROMAP_PEAK_CALLER_MACS3_FRAG_PEAK_PIPELINE_H_
