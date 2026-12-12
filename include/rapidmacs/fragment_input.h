#ifndef CHROMAP_PEAK_CALLER_FRAGMENT_INPUT_H_
#define CHROMAP_PEAK_CALLER_FRAGMENT_INPUT_H_

#include <cstdint>
#include <memory>
#include <string>
#include <vector>

#include "rapidmacs/fragments.h"

namespace chromap {
namespace peaks {

// Cell Ranger/Chromap barcoded style: chrom, start, end, barcode,
// duplicate_count; Chromap bulk style: chrom, start, end, N, mapq, strand,
// duplicate_count (0-based, [start, end) BED style).
struct Fragment {
  int32_t start = 0;
  int32_t end = 0;
  int32_t count = 1;
};

struct ChromFragments {
  std::string name;
  std::vector<Fragment> frags;
  int32_t max_end = 0;
  // Reference length from an alignment header when known (BAMPE). Zero for
  // text inputs that do not carry a sequence dictionary.
  int32_t reference_length = 0;
};

// Reader accounting used by the CLI to reproduce MACS3's paired-end default
// geometry. MACS3 estimates the mean fragment length before applying its
// coordinate duplicate filter, so both pre- and post-filter totals matter.
struct FragmentInputStats {
  int64_t records_read = 0;
  int64_t fragments_parsed = 0;
  int64_t fragment_bp_parsed = 0;
  int64_t fragments_retained = 0;
  int64_t duplicates_removed = 0;
  int64_t records_skipped = 0;
  // Fragment files: rows and the sum of their lengths, without the counts.
  int64_t rows_parsed = 0;
  int64_t row_bp_parsed = 0;
};

// Reads a 5-column barcoded or 7-column Chromap bulk tab-separated fragments
// file (plain or .gz). Lines starting with '#', empty, or malformed are
// skipped. Returns true on full success (file opened, no read errors; empty
// input is an error for callers to decide).
// Fragments are grouped by `chrom` in strict lexicographic order and sorted
// by (start, end) within each group.
bool LoadFragmentsFromTsv(
    const std::string& path, std::vector<ChromFragments>* by_chrom);

// As above, keeping only the rows whose barcode (column 4) is in `barcodes`
// (null keeps all). With a selection, *all_rows (if given) receives the rows
// of the file and the sum of their lengths before it, which MACS3 takes its
// fragment length from, and *error says why a read failed: a row of the
// seven-column Chromap bulk schema, which has no barcode, or no row selected.
bool LoadFragmentsFromTsv(
    const std::string& path, std::vector<ChromFragments>* by_chrom,
    const macs3::BarcodeSet* barcodes, macs3::FragmentRowTotals* all_rows,
    std::string* error);

// MACS3 `-f BAMPE` reader. Keeps one record for each properly paired primary
// template (read 1), including alignments marked duplicate, then applies a
// MACS3-style coordinate duplicate cap. `max_duplicates` is -1 for all or a
// positive maximum per identical (start, end) coordinate (default 1). MACS3
// does not impose a MAPQ threshold in this parser. QC-fail, unmapped,
// secondary, and supplementary records are skipped. Output ordering matches
// the TSV reader.
bool LoadFragmentsFromBampe(
    const std::string& path, std::vector<ChromFragments>* by_chrom,
    FragmentInputStats* stats = nullptr, int num_threads = 1,
    int max_duplicates = 1);

// Options for LoadFragmentsFromBampeFiles. All fields are optional; the
// defaults are what the CLI uses.
struct BampeReadOptions {
  // Reference window size, in bp, for the index-driven reader. 0 selects the
  // default (4 Mbp) or the RAPIDMACS_BAM_REGION_BP environment variable.
  int64_t region_bp = 0;
  // false forces the sequential reader (also RAPIDMACS_BAM_SEQUENTIAL=1).
  bool allow_indexed = true;
  // If non-null, resized to the number of files and set to 1 for each file
  // that was read through its index.
  std::vector<char>* used_index_out = nullptr;
};

// Loads several BAMPE files at once with the same per-file semantics and
// results as LoadFragmentsFromBampe. With num_threads > 1, coordinate-sorted
// files that have a .bai/.csi index are decoded by region on num_threads
// independent readers (one shared work queue across all such files); other
// files are read sequentially, concurrently, with the thread budget split by
// file size. Results (fragments, per-chromosome order, statistics) are
// identical to the sequential reader's. On failure returns false and sets
// *failed_index (if non-null) to the first file that could not be read.
// Does not print the per-file statistics line.
bool LoadFragmentsFromBampeFiles(
    const std::vector<std::string>& paths,
    std::vector<std::vector<ChromFragments>>* by_chrom,
    std::vector<FragmentInputStats>* stats, int num_threads,
    int max_duplicates = 1, const BampeReadOptions* options = nullptr,
    int* failed_index = nullptr);

// MACS3 BEDPE is a three-column fragment file (chrom, start, end). For
// interoperability this reader also accepts standard six-column BEDPE mate
// intervals when both mates are on the same chromosome. Applies the same
// MACS3-style coordinate duplicate cap as BAMPE.
bool LoadFragmentsFromBedpe(
    const std::string& path, std::vector<ChromFragments>* by_chrom,
    FragmentInputStats* stats = nullptr, int max_duplicates = 1);

// Pull-style reader for a coordinate-sorted BAMPE file: yields the accepted
// fragments in (start, end) order, chromosome by chromosome (chrom_id is the
// BAM reference id), with the coordinate duplicate cap already applied, while
// holding only the fragments that are still waiting to be ordered (a window
// of about 4 kb behind the read pointer). No comparison sort, no whole-file
// buffer. Works on any stream htslib can open sequentially.
//
// It cannot order every input: a fragment longer than the window, an input
// whose records are not coordinate-sorted, or a reference that reappears makes
// Next() return false with OrderViolation() true (and Error() set); callers
// then fall back to collect-and-sort. `max_duplicates` is -1 (keep all) or
// >= 1; 0 is rejected. FragmentRecord::count is always 1. With threads > 1
// BGZF blocks are inflated on threads - 1 helper threads.
class BampeOrderedIterator : public macs3::FragmentIterator {
 public:
  virtual const FragmentInputStats& Stats() const = 0;
  // Reference lengths by chrom_id (0 when the header's length does not fit).
  virtual const std::vector<int32_t>& ChromLengths() const = 0;
  virtual bool OrderViolation() const = 0;
  // Largest number of fragments waiting to be ordered at one time.
  virtual size_t MaxWaiting() const = 0;
};

// Returns null if the file cannot be opened or its header read.
std::unique_ptr<BampeOrderedIterator> OpenBampeOrderedIterator(
    const std::string& path, int max_duplicates, int threads = 1);

}  // namespace peaks
}  // namespace chromap

#endif  // CHROMAP_PEAK_CALLER_FRAGMENT_INPUT_H_
