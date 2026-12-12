#ifndef RAPIDMACS_FRAGMENTS_H_
#define RAPIDMACS_FRAGMENTS_H_

#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

#include "rapidmacs/barcode_set.h"

namespace macs3 {

struct FragmentRecord {
  int32_t chrom_id = -1;
  int32_t start = 0;
  int32_t end = 0;
  uint32_t count = 1;
};

// The rows a fragments file holds, counted before any selection by barcode:
// every well-formed row, and the sum of their lengths (end - start), without
// their counts. MACS3 takes its fragment length from these.
struct FragmentRowTotals {
  int64_t rows = 0;
  int64_t row_bp = 0;
};

class FragmentIterator {
 public:
  virtual ~FragmentIterator() = default;

  // Fill *out with the next fragment. Returns true on success, false at EOF
  // or on unrecoverable error (use Error() to distinguish).
  virtual bool Next(FragmentRecord* out) = 0;

  // Batched form of Next(): on true, *records points at *count (> 0)
  // consecutive records that stay valid until the next call on this iterator.
  // The sequence is exactly the one Next() would return. Returns false at EOF
  // or on error, as Next(). Do not mix Next() and NextBatch() on one iterator.
  // The default implementation gathers records from Next().
  virtual bool NextBatch(const FragmentRecord** records, size_t* count);

  // Stable id -> name map. Indices match FragmentRecord::chrom_id.
  // Names are interned in first-seen order; the vector grows monotonically.
  virtual const std::vector<std::string>& ChromNames() const = 0;

  // Empty when no error. Populated only after Next() returns false due to
  // a parse or I/O failure (vs end-of-stream).
  virtual const std::string& Error() const = 0;

  // The file this iterator reads, or empty when it reads none.
  virtual std::string InputPath() const { return std::string(); }

  // Rows read so far, whether or not a selection by barcode kept them (see
  // FragmentRowTotals). Complete once Next()/NextBatch() has returned false.
  // False when this iterator does not count them: only an iterator opened with
  // a barcode selection does, to leave an ordinary read as it was.
  virtual bool RowTotals(FragmentRowTotals* totals) const {
    (void)totals;
    return false;
  }

 private:
  std::vector<FragmentRecord> default_batch_;
};

// Reads a Cell Ranger/Chromap fragments TSV (plain or gzipped):
//   chrom \t start \t end [\t barcode [\t count]]
// and Chromap's 7-column bulk fragment BED:
//   chrom \t start \t end \t N \t mapq \t strand \t count
// Barcode, name, MAPQ, and strand are ignored after schema validation. Count
// is optional for 3-/4-column inputs (absent => 1); it is column 5 for the
// barcoded schema and column 7 for the bulk schema.
//
// Strict validation. Next() returns false and sets Error() with a
// path:line:reason message on any of:
//   - missing required field (chrom / start / end)
//   - non-numeric or non-fully-consumed start / end / count
//   - negative start
//   - end <= start
//   - count < 1
//   - line longer than 65535 bytes (no fragment line should ever be this)
// Lines starting with '#' and empty lines are skipped (header comments).
std::unique_ptr<FragmentIterator> OpenFileFragmentIterator(
    const std::string& path);

// As above, with `threads` worker threads for the read. When threads > 1 and
// the file is BGZF (a gzip file whose blocks carry the BC extra subfield, as
// written by bgzip and by Cell Ranger/Chromap fragment files), blocks are
// inflated on several threads and lines are parsed in parallel batches. The
// records, the chromosome ids, and the error messages (including line numbers)
// are identical to the serial iterator. Any other file (plain text, or a
// single-stream gzip, which cannot be split) is read serially, whatever
// `threads` is. The iterator owns its threads and joins them on destruction.
std::unique_ptr<FragmentIterator> OpenFileFragmentIterator(
    const std::string& path, int threads);

// As above, keeping only the rows whose barcode (column 4) is in `barcodes`,
// which must outlive the iterator and may be shared by several iterators. The
// test is made on the parsed line, before a record is built: a row that is not
// selected is never published, batched or counted, except in RowTotals(),
// which counts every well-formed row, selected or not. A row with no barcode
// column (three columns, or the seven-column Chromap bulk schema) is an error
// when a selection is given, since it cannot be selected. A null `barcodes` is
// the plain read.
std::unique_ptr<FragmentIterator> OpenFileFragmentIterator(
    const std::string& path, int threads, const BarcodeSet* barcodes);

// Iterator over an in-memory vector of FragmentRecords. Useful as an adapter
// for callers (e.g. libchromap concurrent path) that buffer fragments
// during mapping rather than streaming them. The records are returned in the
// order given and are never sorted or copied. A caller that passes the
// iterator to RunMacs3FragPeakPipelineFromSortedIterator must therefore supply
// them grouped by chromosome and in nondecreasing start order, as an aligner
// emits them; that entry point reports a violation as an error. (Up to v1.0.2
// construction sorted the vector by chrom_id, start and end.)
//
// `chrom_names` is the id->name table used by ChromNames(); it must cover
// every chrom_id present in `fragments` (chrom_names.size() > max chrom_id).
// The iterator takes ownership of the vector via std::move.
std::unique_ptr<FragmentIterator> WrapVectorFragmentIterator(
    std::vector<FragmentRecord> fragments,
    std::vector<std::string> chrom_names);

}  // namespace macs3

#endif  // RAPIDMACS_FRAGMENTS_H_
