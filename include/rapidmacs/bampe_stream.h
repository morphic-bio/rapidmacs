#ifndef RAPIDMACS_BAMPE_STREAM_H_
#define RAPIDMACS_BAMPE_STREAM_H_

#include <cstdio>
#include <htslib/thread_pool.h>
#include "rapidmacs/bam_run_bytes.h"
#include <map>
#include <memory>
#include "rapidmacs/macs3_frag_peak_pipeline.h"
#include "rapidmacs/macs3_frag_workspace.h"

namespace chromap {
namespace peaks {

// One row per distinct coordinate. Control windows only need the sum.
struct EndpointCounts {
  int32_t pos, starts, ends;
};
struct WeightedEndpoint {
  int32_t pos, weight;
  WeightedEndpoint(int32_t p = 0, int32_t w = 0) : pos(p), weight(w) {}
};

// One byte holds a four-bit coordinate gap and a signed magnitude of one
// through seven when the gap is below 15. Larger gaps and magnitudes have
// separate varint extensions. The first coordinate can be negative.
struct BamDepthCurve {
  BamRunBytes bytes;
  size_t changes = 0;
  int32_t first = 0, last = 0, encoded_pos = 0;
  bool touched = false;
  void Append(int32_t pos, int64_t change);
  // Decoder state after a prefix of the changes: the byte offset and count of
  // the changes left, the coordinate of the last change read (or `first`), and
  // the sum of the changes read.
  struct Position {
    size_t offset = 0, left = 0;
    int64_t pos = 0, sum = 0;
  };
  Position Start() const {
    Position at;
    at.left = changes;
    at.pos = first;
    return at;
  }
  // The state after every change at or before `through`.
  Position Skip(int64_t through) const;
  template <class Put>
  static void EncodeChange(uint64_t gap, int64_t change, Put put) {
    auto varint = [&](uint64_t value) {
      while (value >= 128) {
        put(uint8_t(value) | 128);
        value >>= 7;
      }
      put(uint8_t(value));
    };
    const uint64_t magnitude_minus_one = change < 0 ? uint64_t(-(change + 1)) : uint64_t(change - 1);
    const uint8_t tag = uint8_t((std::min<uint64_t>(gap, 15) << 4) |
                                (std::min<uint64_t>(magnitude_minus_one, 7) << 1) |
                                unsigned(change < 0));
    put(tag);
    if (gap >= 15) varint(gap - 15);
    if (magnitude_minus_one >= 7) varint(magnitude_minus_one - 7);
  }
  struct Cursor {
    explicit Cursor(const BamDepthCurve& curve);
    Cursor(const BamDepthCurve& curve, const Position& at);
    bool Next(int32_t* pos, int64_t* change) {
      if (!left_) return false;
      --left_;
      const unsigned tag = reader_.Get();
      uint64_t gap = tag >> 4;
      if (gap == 15) gap += reader_.Varint();
      int64_t magnitude_minus_one = (tag >> 1) & 7;
      if (magnitude_minus_one == 7) magnitude_minus_one += int64_t(reader_.Varint());
      pos_ += int64_t(gap);
      *pos = int32_t(pos_);
      *change = tag & 1 ? -1 - magnitude_minus_one : 1 + magnitude_minus_one;
      return true;
    }

   private:
    BamRunBytes::Reader reader_;
    size_t left_;
    int64_t pos_;
  };
};

// Both files use the same pool. Resize only between files when switching
// between an indexed reader and a serial parser with a window consumer.
class BamReaderPool {
 public:
  hts_tpool* Workers(int n) {
    if (!native_ || hts_tpool_size(native_.get()) != n) {
      native_.reset();
      native_.reset(hts_tpool_init(n));
      if (!native_) throw std::runtime_error("cannot allocate BAM reader pool");
    }
    return native_.get();
  }
 private:
  std::unique_ptr<hts_tpool, decltype(&hts_tpool_destroy)> native_{nullptr, hts_tpool_destroy};
};
struct BamWindowParams {
  BamReaderPool* pool = nullptr;
  std::string reader_command;
  int32_t piece_lo = INT32_MIN, piece_hi = INT32_MAX;
  bool control = false, treatment_local = false;
  bool fragment_windows = false;  // Macs3FragPeakPipelineParams::fragment_windows
  int32_t d = 0, slocal = 1000, llocal = 10000, bin_width = 0, extension = 0;
};

struct BamChromRuns {
  // Treatment uses span and local background. Control uses d, slocal and
  // llocal in parameter order.
  BamDepthCurve curves[4], corrections[4];
  std::vector<std::unique_ptr<BamChromRuns>> pieces;
  size_t fields = 0;
  int32_t reference_length = 0;
};
struct BamFragmentTotals {
  int64_t count = 0, bases = 0;
};
// The files a track was read from, by device and inode, so that no output
// replaces one of them.
struct BamInputFile {
  std::string path;
  uint64_t device = 0, inode = 0;
};
struct BamStreamTracks {
  std::map<std::string, BamChromRuns> chroms;
  std::vector<BamInputFile> inputs;
  FragmentInputStats stats;
  uint64_t released_coordinates = 0, queued_bytes = 0;
  uint64_t producer_wait_ns = 0, consumer_idle_ns = 0;
  int64_t retained_bp = 0, long_pairs = 0, late_pairs = 0, joint_pairs = 0, shared_edge_pairs = 0;
};

// Declared at the start of a reader, it records the reader's regular input
// files in `tracks` when the reader returns.
class BamInputRecorder {
 public:
  BamInputRecorder(const std::vector<std::string>& paths, BamStreamTracks* tracks);
  ~BamInputRecorder() {
    if (tracks_) tracks_->inputs = std::move(inputs_);
  }

 private:
  BamStreamTracks* tracks_;
  std::vector<BamInputFile> inputs_;
};

enum class BamStreamResult { ok, unsorted, error };
BamStreamResult StreamBamTracks(const std::string& path, int threads, int duplicate_cap,
                                const BamWindowParams& params, BamStreamTracks* output,
                                std::string* error);
// Pool files of one role in coordinate order before applying the duplicate cap.
bool StreamPooledBamTracks(const std::vector<std::string>& paths, int threads, int duplicate_cap,
                           const BamWindowParams& params, BamStreamTracks* output,
                           std::vector<BamFragmentTotals>* totals, std::string* error);
bool StreamSortedFragmentTracks(macs3::FragmentIterator& iter,
                                const Macs3FragPeakPipelineParams& params, BamStreamTracks* out,
                                std::string* error);
// Several producers on a coordinate-sorted BGZF fragments file, cut at block starts with no
// index. Returns false, leaving `output` untouched, when the file cannot be cut or is not
// sorted or a line is rejected; the caller then uses the single ordered stream, which reports
// the condition.
bool StreamSortedFragmentFilePieces(const std::string& path, int threads,
                                    const Macs3FragPeakPipelineParams& params,
                                    BamStreamTracks* output, std::string* error);
// Text fragments: BEDPE (three columns, or six and more with both mates on one
// chromosome, as LoadFragmentsFromBedpe accepts them) and FRAG with a count
// column. A regular uncompressed or BGZF file is cut and read by several
// readers; gzip and standard input are read by one. Several files of a role
// are pooled with one duplicate cap across all of them, chromosome by
// chromosome, which needs uncompressed or BGZF files.
struct TextFragmentOptions {
  bool frag = false;                // FRAG columns, otherwise BEDPE
  int32_t frag_max_count = 0;       // FRAG: cap on the count column; 0 = none
  // FRAG: keep only the rows whose barcode (column 4) is listed; null keeps all.
  // The set must outlive the call. A row without that column is an error. Every
  // row is still counted in TextFragmentStats::rows and row_bases.
  const macs3::BarcodeSet* barcodes = nullptr;
  bool macs3_uint8_counts = true;   // FRAG: counts as MACS3's uint8
  int cap = 1;                      // BEDPE duplicate cap; -1 keeps all
  int threads = 1;
  BamWindowParams windows;
};
struct TextFragmentStats {
  int64_t malformed = 0;             // skipped BEDPE lines
  std::vector<std::string> examples; // the first few of them
  size_t pieces = 0;
  int readers = 0;
  int64_t rows = 0, row_bases = 0;  // FRAG: rows, without their counts
};
BamStreamResult StreamTextFragments(const std::vector<std::string>& paths,
                                    const TextFragmentOptions& options, BamStreamTracks* out,
                                    std::vector<BamFragmentTotals>* totals,
                                    TextFragmentStats* text, std::string* error);

bool CountUnsortedBam(const std::string& path, int threads, int duplicate_cap,
                      const BamWindowParams& params, BamStreamTracks* output, std::string* error);

bool WriteBamBinnedPileup(const BamStreamTracks& input, const std::string& path, int32_t bin);
bool WriteBamFoldEnrichment(const BamStreamTracks& input, const std::string& path,
                            int64_t genome_size, int32_t width, double pseudocount);
bool CallBamStreamPeaks(BamStreamTracks* treatment, BamStreamTracks* control,
                        const Macs3FragPeakPipelineParams& params, const std::string& narrowpeak,
                        const std::string& summits, StageProfileCollector* profile,
                        std::string* error);
bool BuildBamStreamTracks(const BamStreamTracks& treatment, const BamStreamTracks* control,
                          const Macs3FragPeakPipelineParams& params,
                          Macs3FragPeakWorkspace* workspace);
}  // namespace peaks
}  // namespace chromap
#endif
