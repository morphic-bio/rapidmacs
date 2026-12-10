#ifndef RAPIDMACS_SE_STREAM_H_
#define RAPIDMACS_SE_STREAM_H_

#include <cstdint>
#include <string>

#include "rapidmacs/bampe_stream.h"

namespace chromap {
namespace peaks {

// Single-end tags as MACS3 builds them with --nomodel: the 5' end of each
// read (the BED start on the plus strand, the BED end on the minus strand).
// The stream keeps one count per strand and 5' position until the input has
// passed that position, applies the duplicate cap there, and turns each kept
// tag into window events that are released in coordinate order. Nothing is
// sorted and no array holds one entry per read.
struct SingleEndStreamParams {
  int32_t extsize = 200;  // MACS3 d
  int32_t shift = 0;      // MACS3 --shift (treatment span only)
  int32_t slocal = 1000;  // control windows only
  int32_t llocal = 10000;
  // Control: windows of d, slocal and llocal centred on each 5' end.
  // Treatment: the extended span, then (local_lambda) the llocal window.
  bool control = false;
  bool local_lambda = true;
  // False counts tags only (a control under --nolambda needs just its total).
  bool windows = true;
  int cap = 1;  // largest number of tags kept per strand and 5' end; -1 keeps all
  int threads = 1;
};

struct SingleEndStream {
  // Curves per chromosome. stats.fragments_retained holds MACS3's total after
  // duplicate filtering (FWTrack.filter_dup); retained_bp is extsize times it.
  BamStreamTracks tracks;
  int64_t lines = 0;  // data lines read
  int64_t tags = 0;   // tags with a 5' end at or after 0 (MACS3 t0)
  int64_t kept = 0;   // tags in the pileup after the cap
  int64_t total = 0;  // MACS3 t1 (a strand with at most one tag is not counted)
  int32_t tag_size = 0;  // mean length of the first ten tags
  size_t pieces = 0;     // whole-chromosome pieces read
  int readers = 0;
  uint64_t far_tags = 0;      // tags whose 5' end lay beyond the tag ring
  int64_t edge_tags = 0;      // tags near a reader cut, added from side tables
  uint64_t peak_ring_events = 0;
};

enum class SingleEndStreamStatus { ok, unsorted, error };

// Reads one coordinate-sorted BED file (plain, gzip or BGZF). A regular
// uncompressed file is cut at line starts, three pieces per reader, and read
// by up to params.threads readers; tags near a cut are added from side
// tables at the end. Other inputs are read by one reader. Returns
// `unsorted` (with `out` cleared) when a chromosome is not contiguous or the
// starts within a chromosome decrease.
SingleEndStreamStatus StreamSingleEndBed(const std::string& path,
                                         const SingleEndStreamParams& params,
                                         SingleEndStream* out, std::string* error);

// Reads one single-end BAM through htslib. A regular file is cut into pieces
// for up to params.threads readers: at index chunk starts when it has an
// index, otherwise at record starts found in BGZF blocks and checked when the
// pieces meet. Standard input is parsed by one reader. Records are filtered
// as MACS3's BAM parser filters them. A regular file found out of coordinate
// order is read again, announced on stderr, with its tags held in memory and
// sorted by chromosome; `unsorted` is returned only for standard input.
SingleEndStreamStatus StreamSingleEndBam(const std::string& path,
                                         const SingleEndStreamParams& params,
                                         SingleEndStream* out, std::string* error);

}  // namespace peaks
}  // namespace chromap

#endif  // RAPIDMACS_SE_STREAM_H_
