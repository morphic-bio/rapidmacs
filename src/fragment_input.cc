#include "rapidmacs/fragment_input.h"

#include "chrom_order.h"
#include "bam_fixed_reader.h"

#include <algorithm>
#include <atomic>
#include <memory>
#include <mutex>
#include <thread>
#include <cctype>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <limits>
#include <map>
#include <sstream>
#include <unordered_map>
#include <utility>
#include <vector>

#include <sys/stat.h>

#include <htslib/sam.h>
#include <zlib.h>

namespace chromap {
namespace peaks {

namespace {

void TrimInPlace(std::string* s) {
  while (!s->empty() && (s->back() == '\r' || s->back() == '\n')) {
    s->pop_back();
  }
  size_t a = 0;
  while (a < s->size() && std::isspace(static_cast<unsigned char>((*s)[a]))) {
    ++a;
  }
  if (a > 0) {
    s->erase(0, a);
  }
  while (!s->empty() && std::isspace(static_cast<unsigned char>(s->back()))) {
    s->pop_back();
  }
}

bool ParseInt32(const char* p, int32_t* out) {
  char* endp = nullptr;
  long v = std::strtol(p, &endp, 10);
  if (endp == p || (endp && *endp != '\0')) {
    return false;
  }
  if (v < std::numeric_limits<int32_t>::min() ||
      v > std::numeric_limits<int32_t>::max()) {
    return false;
  }
  *out = static_cast<int32_t>(v);
  return true;
}

int64_t FilterCoordinateDuplicates(std::vector<Fragment>* fragments,
                                   int max_duplicates) {
  if (fragments == nullptr || max_duplicates < 0 || fragments->size() <= 1) {
    return 0;
  }
  const size_t before = fragments->size();
  size_t read = 0;
  size_t write = 0;
  while (read < before) {
    size_t run_end = read + 1;
    while (run_end < before &&
           (*fragments)[run_end].start == (*fragments)[read].start &&
           (*fragments)[run_end].end == (*fragments)[read].end) {
      ++run_end;
    }
    const size_t keep = std::min(
        run_end - read, static_cast<size_t>(max_duplicates));
    for (size_t i = 0; i < keep; ++i) {
      if (write != read + i) {
        (*fragments)[write] = (*fragments)[read + i];
      }
      ++write;
    }
    read = run_end;
  }
  fragments->resize(write);
  return static_cast<int64_t>(before - write);
}

void FinalizeFragmentMap(
    std::map<std::string, ChromFragments>* grouped, int max_duplicates,
    std::vector<ChromFragments>* by_chrom, FragmentInputStats* stats) {
  by_chrom->clear();
  by_chrom->reserve(grouped->size());
  for (auto& kv : *grouped) {
    ChromFragments& ch = kv.second;
    std::sort(ch.frags.begin(), ch.frags.end(),
              [](const Fragment& a, const Fragment& b) {
                if (a.start != b.start) return a.start < b.start;
                return a.end < b.end;
              });
    if (stats) {
      stats->duplicates_removed +=
          FilterCoordinateDuplicates(&ch.frags, max_duplicates);
    } else {
      FilterCoordinateDuplicates(&ch.frags, max_duplicates);
    }
    ch.max_end = 0;
    for (const Fragment& f : ch.frags) {
      ch.max_end = std::max(ch.max_end, f.end);
    }
    if (!ch.frags.empty()) by_chrom->push_back(std::move(ch));
  }
  if (stats) {
    stats->fragments_retained = 0;
    for (const ChromFragments& ch : *by_chrom) {
      stats->fragments_retained += static_cast<int64_t>(ch.frags.size());
    }
  }
}

void FinalizeBamFragmentVector(
    std::vector<ChromFragments>* grouped, int max_duplicates,
    std::vector<ChromFragments>* by_chrom, FragmentInputStats* stats,
    int num_threads) {
  const size_t n = grouped->size();
  std::vector<int64_t> duplicate_counts(n, 0);
  const int threads = std::max(
      1, std::min(num_threads, static_cast<int>(std::max<size_t>(1, n))));
  const std::vector<size_t> order = LargestFirstOrder(
      n, [&](size_t c) { return grouped->at(c).frags.size(); });
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads) if(threads > 1)
  for (int64_t ii = 0; ii < static_cast<int64_t>(n); ++ii) {
    const size_t ci = order[static_cast<size_t>(ii)];
    ChromFragments& ch = grouped->at(ci);
    std::sort(ch.frags.begin(), ch.frags.end(),
              [](const Fragment& a, const Fragment& b) {
                if (a.start != b.start) return a.start < b.start;
                return a.end < b.end;
              });
    duplicate_counts[ci] =
        FilterCoordinateDuplicates(&ch.frags, max_duplicates);
    ch.max_end = 0;
    for (const Fragment& f : ch.frags) {
      ch.max_end = std::max(ch.max_end, f.end);
    }
  }

  by_chrom->clear();
  by_chrom->reserve(n);
  for (size_t i = 0; i < n; ++i) {
    if (!grouped->at(i).frags.empty()) {
      by_chrom->push_back(std::move(grouped->at(i)));
    }
  }
  std::sort(by_chrom->begin(), by_chrom->end(),
            [](const ChromFragments& a, const ChromFragments& b) {
              return a.name < b.name;
            });
  if (stats) {
    stats->duplicates_removed = 0;
    stats->fragments_retained = 0;
    for (int64_t d : duplicate_counts) stats->duplicates_removed += d;
    for (const ChromFragments& ch : *by_chrom) {
      stats->fragments_retained += static_cast<int64_t>(ch.frags.size());
    }
  }
}

void AddFragment(std::map<std::string, ChromFragments>* grouped,
                 const std::string& chrom, int32_t start, int32_t end,
                 int32_t reference_length = 0) {
  ChromFragments& ch = (*grouped)[chrom];
  if (ch.name.empty()) ch.name = chrom;
  if (reference_length > 0) ch.reference_length = reference_length;
  Fragment f;
  f.start = start;
  f.end = end;
  f.count = 1;
  ch.frags.push_back(f);
}

template <typename ProcessLine>
bool ReadTextLines(const std::string& path, ProcessLine process_line) {
  const bool use_gz =
      path.size() >= 3 && path.compare(path.size() - 3, 3, ".gz") == 0;
  if (use_gz) {
    gzFile gz = gzopen(path.c_str(), "rb");
    if (gz == nullptr) return false;
    char buf[1 << 16];
    std::string pending;
    for (;;) {
      char* got = gzgets(gz, buf, sizeof(buf));
      if (got == nullptr) break;
      pending.append(got);
      if (!pending.empty() && pending.back() == '\n') {
        process_line(pending);
        pending.clear();
      }
    }
    if (!pending.empty()) process_line(pending);
    const int errnum = gzclose(gz);
    return errnum == Z_OK;
  }
  std::ifstream in(path.c_str());
  if (!in) return false;
  std::string line;
  while (std::getline(in, line)) process_line(line);
  return !in.bad();
}

}  // namespace

bool LoadFragmentsFromTsv(const std::string& path,
                          std::vector<ChromFragments>* by_chrom) {
  return LoadFragmentsFromTsv(path, by_chrom, nullptr, nullptr, nullptr);
}

bool LoadFragmentsFromTsv(const std::string& path,
                          std::vector<ChromFragments>* by_chrom,
                          const macs3::BarcodeSet* barcodes,
                          macs3::FragmentRowTotals* all_rows,
                          std::string* error) {
  by_chrom->clear();
  if (all_rows) *all_rows = macs3::FragmentRowTotals();
  bool no_barcode_column = false;
  std::unordered_map<std::string, size_t> index_of;
  // Compressed input is recognised by its first two bytes, not by the file name.
  bool use_gz = path.size() >= 3 && path.compare(path.size() - 3, 3, ".gz") == 0;
  if (!use_gz) {
    std::ifstream magic(path.c_str(), std::ios::binary);
    unsigned char m[2] = {0, 0};
    if (magic.read(reinterpret_cast<char*>(m), 2) && m[0] == 0x1f && m[1] == 0x8b) use_gz = true;
  }
  gzFile gz = nullptr;
  std::ifstream fin;
  if (use_gz) {
    gz = gzopen(path.c_str(), "rb");
    if (gz == nullptr) {
      return false;
    }
  } else {
    fin.open(path);
    if (!fin) {
      return false;
    }
  }
  auto process_line = [&](const std::string& raw) {
    std::string s = raw;
    TrimInPlace(&s);
    if (s.empty() || s[0] == '#') {
      return;
    }
    std::vector<std::string> fields;
    std::istringstream is(s);
    std::string col;
    while (std::getline(is, col, '\t')) {
      fields.push_back(std::move(col));
    }
    if (fields.size() < 5) {
      return;
    }
    int32_t start = 0, end = 0, dups = 1;
    size_t count_column = 4;
    if (fields.size() == 7) {
      if (barcodes != nullptr) {
        no_barcode_column = true;  // column 4 is a name in this schema
        return;
      }
      int32_t mapq = 0;
      if (fields[3] != "N" ||
          !ParseInt32(fields[4].c_str(), &mapq) || mapq < 0 || mapq > 60 ||
          (fields[5] != "+" && fields[5] != "-")) {
        return;
      }
      count_column = 6;
    }
    if (!ParseInt32(fields[1].c_str(), &start) ||
        !ParseInt32(fields[2].c_str(), &end) ||
        !ParseInt32(fields[count_column].c_str(), &dups)) {
      return;
    }
    if (end <= start || dups < 0) {
      return;
    }
    if (dups == 0) {
      return;
    }
    if (barcodes != nullptr) {
      // Counted for MACS3's fragment length whether or not it is selected.
      if (all_rows) {
        ++all_rows->rows;
        all_rows->row_bp += static_cast<int64_t>(end) - start;
      }
      if (!barcodes->Contains(fields[3].data(), fields[3].size())) return;
    }
    const std::string& chrom = fields[0];
    size_t c = 0;
    auto it = index_of.find(chrom);
    if (it == index_of.end()) {
      c = by_chrom->size();
      index_of.emplace(chrom, c);
      ChromFragments block;
      block.name = chrom;
      by_chrom->push_back(std::move(block));
    } else {
      c = it->second;
    }
    Fragment f;
    f.start = start;
    f.end = end;
    f.count = dups;
    ChromFragments& ch = (*by_chrom)[c];
    ch.frags.push_back(f);
    if (end > ch.max_end) {
      ch.max_end = end;
    }
  };
  if (use_gz) {
    char buf[1 << 16];
    for (;;) {
      if (gzgets(gz, buf, sizeof(buf)) == nullptr) {
        break;
      }
      process_line(std::string(buf));
    }
    if (gzclose(gz) != Z_OK) {
      return false;
    }
  } else {
    std::string line;
    while (std::getline(fin, line)) {
      process_line(line);
    }
  }
  if (no_barcode_column) {
    if (error)
      *error = path + ": a row has no barcode column (column 4); selecting by barcode needs a "
                      "barcoded fragment file (chrom, start, end, barcode, count)";
    by_chrom->clear();
    return false;
  }
  if (by_chrom->empty()) {
    if (error && barcodes != nullptr)
      *error = "no fragment of " + path + " belongs to the " + std::to_string(barcodes->size()) +
               " barcodes of " + barcodes->path() + " (" +
               std::to_string(all_rows ? all_rows->rows : 0) + " fragment rows read)";
    return false;
  }
  for (auto& ch : *by_chrom) {
    std::sort(
        ch.frags.begin(), ch.frags.end(),
        [](const Fragment& a, const Fragment& b) {
          if (a.start != b.start) {
            return a.start < b.start;
          }
          return a.end < b.end;
        });
  }
  std::sort(by_chrom->begin(), by_chrom->end(),
            [](const ChromFragments& a, const ChromFragments& b) {
              return a.name < b.name;
            });
  return true;
}

namespace {

// The one place that decides whether a BAM record yields a fragment. Mirrors
// MACS3 3.0.3 bampe_pe_binary_parse: unmapped, secondary, QC-fail,
// supplementary, mate-unmapped, read 2 and non-proper pairs are rejected. The
// duplicate flag and MAPQ are intentionally kept. Shared by the sequential
// and the index-driven readers so that both accept exactly the same records.
inline bool BampeFragmentFromRecord(const bam1_t* rec, const bam_hdr_t* hdr,
                                    Fragment* f, int64_t* tlen_out) {
  const auto& c = rec->core;
  return BampeFragmentFromFields(c.flag, c.tid, c.pos, c.mpos, c.isize, hdr, f, tlen_out);
}

void InitBamGrouped(const bam_hdr_t* hdr, std::vector<ChromFragments>* grouped) {
  grouped->assign(static_cast<size_t>(hdr->n_targets), ChromFragments());
  for (int32_t tid = 0; tid < hdr->n_targets; ++tid) {
    ChromFragments& ch = (*grouped)[static_cast<size_t>(tid)];
    if (hdr->target_name[tid] != nullptr) ch.name = hdr->target_name[tid];
    if (hdr->target_len[tid] <=
        static_cast<uint32_t>(std::numeric_limits<int32_t>::max())) {
      ch.reference_length = static_cast<int32_t>(hdr->target_len[tid]);
    }
  }
}

inline bool FragmentLess(const Fragment& a, const Fragment& b) {
  if (a.start != b.start) return a.start < b.start;
  return a.end < b.end;
}

// Sort, coordinate-deduplicate and measure one chromosome; returns the number
// of duplicates removed.
int64_t FinalizeBamChromosome(ChromFragments* ch, int max_duplicates) {
  std::sort(ch->frags.begin(), ch->frags.end(), FragmentLess);
  const int64_t removed = FilterCoordinateDuplicates(&ch->frags, max_duplicates);
  ch->max_end = 0;
  for (const Fragment& f : ch->frags) ch->max_end = std::max(ch->max_end, f.end);
  return removed;
}

// Orders the fragments of a coordinate-sorted BAM without a comparison sort
// and without holding them. In a coordinate-sorted BAM the accepted fragments
// arrive almost in start order: a fragment whose record has pos <= mpos starts
// at pos, in order; one with pos > mpos starts behind the file pointer by less
// than a fragment length. Each fragment waits in a position-indexed ring at its
// start until the pointer (the record's pos) is more than kWait past it, and is
// then released in ascending order; equal starts are put in end order and the
// coordinate duplicate cap is applied to each (start, end) group, which is
// complete at release because its members share a start. The working set is the
// fragments still waiting (about 1,700 on the benchmark BAMs).
class StartRing {
 public:
  static constexpr int32_t kWait = 4096;
  static constexpr int32_t kRing = 8192;
  static constexpr int32_t kMask = kRing - 1;

  StartRing() : head_(kRing, -1) { std::memset(bits_, 0, sizeof(bits_)); }

  void Begin(int32_t chrom_id, std::vector<macs3::FragmentRecord>* out,
             int max_duplicates) {
    chrom_id_ = chrom_id;
    out_ = out;
    cap_ = max_duplicates;
    frontier_ = 0;
    pending_ = 0;
  }

  // Returns false (and changes nothing) for a fragment the window cannot
  // order: longer than the wait, behind what was already released, or starting
  // after its own record.
  bool Add(int32_t pos, const Fragment& f) {
    ReleaseTo(static_cast<int64_t>(pos) - kWait);
    if (f.end - f.start > kWait || f.start < frontier_ || f.start > pos) {
      return false;
    }
    int32_t node;
    if (!free_.empty()) {
      node = free_.back();
      free_.pop_back();
    } else {
      node = static_cast<int32_t>(end_.size());
      end_.push_back(0);
      next_.push_back(-1);
    }
    const int32_t b = f.start & kMask;
    end_[node] = f.end;
    next_[node] = head_[b];
    head_[b] = node;
    bits_[b >> 6] |= 1ULL << (b & 63);
    ++pending_;
    return true;
  }

  void Finish() { ReleaseTo(std::numeric_limits<int32_t>::max()); }

  int64_t removed() const { return removed_; }
  size_t max_pending() const { return max_pending_; }

 private:
  void Emit(int32_t start, int32_t end) {
    macs3::FragmentRecord r;
    r.chrom_id = chrom_id_;
    r.start = start;
    r.end = end;
    r.count = 1;
    out_->push_back(r);
  }

  void ReleaseTo(int64_t target) {
    if (pending_ > max_pending_) max_pending_ = pending_;
    if (target <= frontier_) return;
    if (pending_ > 0) {
      const int64_t hi = std::min<int64_t>(target, frontier_ + kRing);
      for (int64_t x = frontier_; x < hi;) {
        const int32_t b = static_cast<int32_t>(x & kMask);
        const uint64_t v = bits_[b >> 6] >> (b & 63);
        if (v == 0) {
          x += 64 - (b & 63);
          continue;
        }
        x += __builtin_ctzll(v);
        if (x >= hi) break;
        const int32_t c = static_cast<int32_t>(x & kMask);
        bits_[c >> 6] &= ~(1ULL << (c & 63));
        int32_t h = head_[c];
        head_[c] = -1;
        if (next_[h] < 0) {
          Emit(static_cast<int32_t>(x), end_[h]);
          free_.push_back(h);
          --pending_;
        } else {
          group_.clear();
          for (; h >= 0; h = next_[h]) {
            group_.push_back(end_[h]);
            free_.push_back(h);
          }
          pending_ -= group_.size();
          std::sort(group_.begin(), group_.end());
          size_t run = 0;
          for (size_t i = 0; i < group_.size(); ++i) {
            run = (i > 0 && group_[i] == group_[i - 1]) ? run + 1 : 1;
            if (cap_ < 0 || run <= static_cast<size_t>(cap_)) {
              Emit(static_cast<int32_t>(x), group_[i]);
            } else {
              ++removed_;
            }
          }
        }
        ++x;
      }
    }
    frontier_ = target;
  }

  std::vector<int32_t> head_;
  std::vector<int32_t> end_, next_, free_, group_;
  uint64_t bits_[kRing / 64];
  std::vector<macs3::FragmentRecord>* out_ = nullptr;
  int32_t chrom_id_ = 0;
  int cap_ = -1;
  int64_t frontier_ = 0;
  size_t pending_ = 0;
  size_t max_pending_ = 0;
  int64_t removed_ = 0;
};

class BampeOrderedIteratorImpl : public BampeOrderedIterator {
 public:
  ~BampeOrderedIteratorImpl() override {
    if (rec_) bam_destroy1(rec_);
    if (hdr_) bam_hdr_destroy(hdr_);
    if (fp_) sam_close(fp_);
  }

  bool Open(const std::string& path, int max_duplicates, int threads) {
    path_ = path;
    max_dup_ = max_duplicates;
    fp_ = sam_open(path.c_str(), "r");
    if (fp_ == nullptr) return false;
    if (threads > 1 && hts_set_threads(fp_, threads - 1) < 0) return false;
    hdr_ = sam_hdr_read(fp_);
    if (hdr_ == nullptr) return false;
    rec_ = bam_init1();
    if (rec_ == nullptr) return false;
    for (int32_t t = 0; t < hdr_->n_targets; ++t) {
      names_.push_back(hdr_->target_name[t] ? hdr_->target_name[t] : "");
      lengths_.push_back(
          hdr_->target_len[t] <=
                  static_cast<uint32_t>(std::numeric_limits<int32_t>::max())
              ? static_cast<int32_t>(hdr_->target_len[t])
              : 0);
    }
    done_.assign(names_.size(), 0);
    if (max_duplicates == 0) {
      error_ = "max_duplicates 0 is not supported by the ordered reader";
      violation_ = true;
    }
    return true;
  }

  bool Next(macs3::FragmentRecord* out) override {
    if (consumed_batch_) {
      q_.clear();
      qi_ = 0;
      consumed_batch_ = false;
    }
    while (qi_ >= q_.size()) {
      q_.clear();
      qi_ = 0;
      if (!Pump()) return false;
    }
    *out = q_[qi_++];
    return true;
  }

  bool NextBatch(const macs3::FragmentRecord** records,
                 size_t* count) override {
    if (consumed_batch_ || qi_ > 0) {
      q_.clear();
      qi_ = 0;
      consumed_batch_ = false;
    }
    while (q_.empty()) {
      if (!Pump()) return false;
    }
    *records = q_.data();
    *count = q_.size();
    consumed_batch_ = true;
    return true;
  }

  const std::vector<std::string>& ChromNames() const override { return names_; }
  const std::string& Error() const override { return error_; }
  const FragmentInputStats& Stats() const override { return stats_; }
  const std::vector<int32_t>& ChromLengths() const override { return lengths_; }
  bool OrderViolation() const override { return violation_; }
  std::string InputPath() const override { return path_; }
  size_t MaxWaiting() const override { return ring_.max_pending(); }

 private:
  std::string path_;
  static constexpr size_t kBatch = 4096;

  void Close() {
    if (cur_tid_ >= 0) {
      ring_.Finish();
      done_[static_cast<size_t>(cur_tid_)] = 1;
      cur_tid_ = -1;
    }
  }

  // Reads records until q_ holds a batch or the input ends. False at the end
  // of input (with q_ empty) or on error.
  bool Pump() {
    if (!error_.empty()) return false;
    if (eof_) return false;
    int status = 0;
    while (q_.size() < kBatch) {
      status = sam_read1(fp_, hdr_, rec_);
      if (status < 0) break;
      ++stats_.records_read;
      Fragment f;
      int64_t tlen = 0;
      if (!BampeFragmentFromRecord(rec_, hdr_, &f, &tlen)) {
        ++stats_.records_skipped;
        continue;
      }
      const int32_t tid = rec_->core.tid;
      const int32_t pos = static_cast<int32_t>(rec_->core.pos);
      if (tid != cur_tid_) {
        if (done_[static_cast<size_t>(tid)]) return Violation("reference reappears");
        Close();
        cur_tid_ = tid;
        last_pos_ = -1;
        ring_.Begin(tid, &q_, max_dup_);
      } else if (pos < last_pos_) {
        return Violation("records are not coordinate-sorted");
      }
      last_pos_ = pos;
      if (!ring_.Add(pos, f)) return Violation("fragment outside the ordering window");
      ++stats_.fragments_parsed;
      stats_.fragment_bp_parsed += tlen;
    }
    if (status < -1) {
      error_ = "BAM read error";
      return false;
    }
    if (status < 0) {
      Close();
      eof_ = true;
      stats_.duplicates_removed = ring_.removed();
      stats_.fragments_retained =
          stats_.fragments_parsed - stats_.duplicates_removed;
    }
    return !q_.empty();
  }

  bool Violation(const char* why) {
    violation_ = true;
    error_ = std::string("ordered BAM reader: ") + why;
    return false;
  }

  samFile* fp_ = nullptr;
  bam_hdr_t* hdr_ = nullptr;
  bam1_t* rec_ = nullptr;
  int max_dup_ = -1;
  std::vector<std::string> names_;
  std::vector<int32_t> lengths_;
  std::vector<char> done_;
  StartRing ring_;
  std::vector<macs3::FragmentRecord> q_;
  size_t qi_ = 0;
  bool consumed_batch_ = false;
  bool eof_ = false;
  bool violation_ = false;
  int32_t cur_tid_ = -1;
  int32_t last_pos_ = -1;
  std::string error_;
  FragmentInputStats stats_;
};

// LoadBampeSequential for one thread and coordinate-sorted input: drains the
// ordered stream into per-chromosome vectors. Sets *unsorted (and returns
// false) when the stream cannot order the input, so the caller can fall back
// to collect-then-sort.
bool LoadBampeSequentialOrdered(const std::string& path,
                                std::vector<ChromFragments>* by_chrom,
                                FragmentInputStats* st, int max_duplicates,
                                int threads, bool* unsorted) {
  *unsorted = false;
  by_chrom->clear();
  *st = FragmentInputStats();
  std::unique_ptr<BampeOrderedIterator> it =
      OpenBampeOrderedIterator(path, max_duplicates, threads);
  if (!it) return false;
  const std::vector<std::string>& names = it->ChromNames();
  const std::vector<int32_t>& lens = it->ChromLengths();
  std::vector<ChromFragments> grouped(names.size());
  for (size_t i = 0; i < names.size(); ++i) {
    grouped[i].name = names[i];
    grouped[i].reference_length = lens[i];
  }
  const macs3::FragmentRecord* batch = nullptr;
  size_t n = 0;
  while (it->NextBatch(&batch, &n)) {
    for (size_t i = 0; i < n; ++i) {
      Fragment f;
      f.start = batch[i].start;
      f.end = batch[i].end;
      f.count = 1;
      ChromFragments& ch = grouped[static_cast<size_t>(batch[i].chrom_id)];
      ch.frags.push_back(f);
      if (f.end > ch.max_end) ch.max_end = f.end;
    }
  }
  if (!it->Error().empty()) {
    *unsorted = it->OrderViolation();
    return false;
  }
  *st = it->Stats();
  for (size_t i = 0; i < grouped.size(); ++i) {
    if (!grouped[i].frags.empty()) by_chrom->push_back(std::move(grouped[i]));
  }
  std::sort(by_chrom->begin(), by_chrom->end(),
            [](const ChromFragments& a, const ChromFragments& b) {
              return a.name < b.name;
            });
  return !by_chrom->empty();
}

// Reads one BAM start to finish with htslib (the only path for unsorted,
// unindexed or text input). Does not print.
bool LoadBampeSequential(const std::string& path,
                         std::vector<ChromFragments>* by_chrom,
                         FragmentInputStats* st, int num_threads,
                         int max_duplicates) {
  if (std::getenv("RAPIDMACS_SORT_FRAGMENTS") == nullptr) {
    bool unsorted = false;
    if (LoadBampeSequentialOrdered(path, by_chrom, st, max_duplicates,
                                   num_threads, &unsorted)) {
      return true;
    }
    if (!unsorted) return false;
    // Not coordinate-sorted: collect everything and sort, as before.
  }
  by_chrom->clear();
  *st = FragmentInputStats();
  samFile* fp = sam_open(path.c_str(), "r");
  if (fp == nullptr) return false;
  if (num_threads > 1 && hts_set_threads(fp, num_threads - 1) < 0) {
    sam_close(fp);
    return false;
  }
  bam_hdr_t* hdr = sam_hdr_read(fp);
  if (hdr == nullptr) {
    sam_close(fp);
    return false;
  }
  bam1_t* rec = bam_init1();
  if (rec == nullptr) {
    bam_hdr_destroy(hdr);
    sam_close(fp);
    return false;
  }
  std::vector<ChromFragments> grouped;
  InitBamGrouped(hdr, &grouped);
  int read_status = 0;
  while ((read_status = sam_read1(fp, hdr, rec)) >= 0) {
    ++st->records_read;
    Fragment f;
    int64_t tlen64 = 0;
    if (!BampeFragmentFromRecord(rec, hdr, &f, &tlen64)) {
      ++st->records_skipped;
      continue;
    }
    grouped[static_cast<size_t>(rec->core.tid)].frags.push_back(f);
    ++st->fragments_parsed;
    st->fragment_bp_parsed += tlen64;
  }
  bam_destroy1(rec);
  bam_hdr_destroy(hdr);
  const int close_status = sam_close(fp);
  if (read_status < -1 || close_status != 0) {
    by_chrom->clear();
    return false;
  }
  FinalizeBamFragmentVector(&grouped, max_duplicates, by_chrom, st,
                            num_threads);
  return !by_chrom->empty();
}

// ---------------------------------------------------------------------------
// Index-driven reader. A coordinate-sorted BAM with a .bai/.csi index is cut
// into fixed-size reference windows; each worker thread owns its own file
// handle and decodes whole windows serially, so decompression scales with the
// number of workers instead of being limited by one consumer thread. A record
// belongs to the window that contains its own `pos`, which makes the windows a
// partition of the file's placed records: a record that overlaps a boundary is
// returned by the iterators of both windows but accepted by one. Mates never
// need to meet because every fragment is derived from its read-1 record alone.
// Fragments inside a chromosome are unordered until the final sort, and the
// fragment type has no identity beyond (start, end, count), so the result is
// the same multiset the sequential reader builds. Unplaced records (tid < 0)
// are read by a single task from the index's no-coordinate offset. Per
// chromosome, the number of records visited is checked against the index's own
// mapped+unmapped counters; any disagreement (stale or foreign index, unsorted
// file, read error) discards the indexed result and the file is re-read
// sequentially.
// ---------------------------------------------------------------------------

const int64_t kDefaultRegionBp = 4000000;

struct IndexedBam {
  std::string path;
  hts_idx_t* idx = nullptr;
  int32_t n_targets = 0;
  std::vector<ChromFragments> grouped;
  std::vector<uint64_t> expected;
  std::unique_ptr<std::mutex[]> mu;
  std::unique_ptr<std::atomic<int>[]> remaining;
  std::unique_ptr<std::atomic<int64_t>[]> visited;
  std::vector<int64_t> dup_counts;
  std::vector<int64_t> target_len;
  ~IndexedBam() {
    if (idx != nullptr) hts_idx_destroy(idx);
  }
};

struct BamTask {
  int file;
  int32_t tid;  // -1: unplaced records
  int64_t beg;
  int64_t end;  // exclusive; INT64_MAX for the last window of a reference
  uint64_t cost;
};

// Opens the index and builds the task list for one file. Returns false when the
// file is not eligible (no usable index, not BAM, no mapped/unmapped counters).
bool PrepareIndexedBam(const std::string& path, int file_id,
                       int64_t region_bp, IndexedBam* ib,
                       std::vector<BamTask>* tasks) {
  samFile* fp = sam_open(path.c_str(), "r");
  if (fp == nullptr) return false;
  if (fp->format.format != bam) {
    sam_close(fp);
    return false;
  }
  bam_hdr_t* hdr = sam_hdr_read(fp);
  if (hdr == nullptr) {
    sam_close(fp);
    return false;
  }
  hts_idx_t* idx = sam_index_load(fp, path.c_str());
  sam_close(fp);
  if (idx == nullptr) {
    bam_hdr_destroy(hdr);
    return false;
  }
  ib->path = path;
  ib->idx = idx;
  ib->n_targets = hdr->n_targets;
  InitBamGrouped(hdr, &ib->grouped);
  const size_t n = static_cast<size_t>(hdr->n_targets);
  ib->expected.assign(n, 0);
  ib->target_len.assign(n, 0);
  ib->dup_counts.assign(n, 0);
  ib->mu.reset(new std::mutex[std::max<size_t>(n, 1)]);
  ib->remaining.reset(new std::atomic<int>[std::max<size_t>(n, 1)]);
  ib->visited.reset(new std::atomic<int64_t>[std::max<size_t>(n, 1)]);
  bool ok = true;
  for (size_t t = 0; t < n; ++t) {
    ib->remaining[t].store(0);
    ib->visited[t].store(0);
    ib->target_len[t] = static_cast<int64_t>(hdr->target_len[t]);
    uint64_t mapped = 0, unmapped = 0;
    if (hts_idx_get_stat(idx, static_cast<int>(t), &mapped, &unmapped) != 0) {
      // No counters for this reference: acceptable only if the index holds no
      // chunks for it at all (a reference without reads); otherwise the
      // index cannot be verified and the file is read sequentially.
      hts_itr_t* probe = sam_itr_queryi(idx, static_cast<int>(t), 0,
                                        static_cast<int64_t>(1) << 40);
      const bool empty = probe != nullptr && probe->n_off == 0;
      if (probe != nullptr) hts_itr_destroy(probe);
      if (!empty) {
        ok = false;
        break;
      }
      mapped = unmapped = 0;
    }
    ib->expected[t] = mapped + unmapped;
  }
  bam_hdr_destroy(hdr);
  if (!ok) return false;
  // The unplaced-record task goes first: its size is unknown to the index
  // reader and it is a single sequential scan.
  BamTask nc;
  nc.file = file_id;
  nc.tid = -1;
  nc.beg = 0;
  nc.end = 0;
  nc.cost = std::numeric_limits<uint64_t>::max();
  tasks->push_back(nc);
  for (size_t t = 0; t < n; ++t) {
    if (ib->expected[t] == 0) continue;
    const int64_t len = std::max<int64_t>(ib->target_len[t], 1);
    const int64_t nwin = (len + region_bp - 1) / region_bp;
    ib->remaining[t].store(static_cast<int>(nwin));
    for (int64_t w = 0; w < nwin; ++w) {
      BamTask bt;
      bt.file = file_id;
      bt.tid = static_cast<int32_t>(t);
      bt.beg = w * region_bp;
      bt.end = (w + 1 == nwin) ? std::numeric_limits<int64_t>::max()
                               : (w + 1) * region_bp;
      bt.cost = ib->expected[t];
      tasks->push_back(bt);
    }
  }
  return true;
}

struct BamWorkerState {
  std::vector<samFile*> fps;
  std::vector<bam_hdr_t*> hdrs;
  std::vector<FragmentInputStats> stats;
  bam1_t* rec = nullptr;
  std::vector<Fragment> local;
};

bool RunBamTask(const BamTask& task, std::vector<std::unique_ptr<IndexedBam>>& files,
                BamWorkerState* ws, int max_duplicates) {
  IndexedBam& ib = *files[static_cast<size_t>(task.file)];
  const size_t fi = static_cast<size_t>(task.file);
  if (ws->fps[fi] == nullptr) {
    ws->fps[fi] = sam_open(ib.path.c_str(), "r");
    if (ws->fps[fi] == nullptr) return false;
    ws->hdrs[fi] = sam_hdr_read(ws->fps[fi]);
    if (ws->hdrs[fi] == nullptr) return false;
  }
  samFile* fp = ws->fps[fi];
  const bam_hdr_t* hdr = ws->hdrs[fi];
  hts_itr_t* itr =
      task.tid < 0
          ? sam_itr_queryi(ib.idx, HTS_IDX_NOCOOR, 0, 0)
          : sam_itr_queryi(ib.idx, task.tid, task.beg,
                           task.end == std::numeric_limits<int64_t>::max()
                               ? (static_cast<int64_t>(1) << 40)
                               : task.end);
  if (itr == nullptr) return false;
  FragmentInputStats& st = ws->stats[fi];
  std::vector<Fragment>& local = ws->local;
  local.clear();
  int64_t visited = 0;
  int status = 0;
  BamFixedReader fixed(fp->fp.bgzf);
  bool owned_region = false;
  for (;;) {
    Fragment f;
    int64_t tlen64 = 0;
    bool accept;
    if (owned_region) {
      int32_t tid, pos;
      status = fixed.Next(hdr, &tid, &pos, &f);
      if (status < 0 || tid != task.tid || pos >= task.end) break;
      accept = status != 0;
      if (accept) tlen64 = int64_t(f.end) - f.start;
    } else {
      status = sam_itr_next(fp, itr, ws->rec);
      if (status < 0) break;
      const auto& core = ws->rec->core;
      if (task.tid < 0 ? core.tid >= 0
                       : core.tid != task.tid || core.pos < task.beg || core.pos >= task.end)
        continue;
      accept = BampeFragmentFromRecord(ws->rec, hdr, &f, &tlen64);
      owned_region = task.tid >= 0;
    }
    ++visited;
    ++st.records_read;
    if (!accept) {
      ++st.records_skipped;
      continue;
    }
    local.push_back(f);
    ++st.fragments_parsed;
    st.fragment_bp_parsed += tlen64;
  }
  hts_itr_destroy(itr);
  if (status < -1) return false;
  if (task.tid < 0) return true;
  const size_t t = static_cast<size_t>(task.tid);
  ib.visited[t].fetch_add(visited);
  if (!local.empty()) {
    std::lock_guard<std::mutex> lock(ib.mu[t]);
    std::vector<Fragment>& dst = ib.grouped[t].frags;
    if (dst.capacity() == 0) {
      dst.reserve(static_cast<size_t>(ib.expected[t] / 2 + ib.expected[t] / 16 +
                                      local.size() + 1024));
    }
    dst.insert(dst.end(), local.begin(), local.end());
  }
  if (ib.remaining[t].fetch_sub(1) == 1) {
    // Last window of this reference: finish it here so that sorting overlaps
    // with the decoding of other references.
    ChromFragments& ch = ib.grouped[t];
    ib.dup_counts[t] = FinalizeBamChromosome(&ch, max_duplicates);
    if (ch.frags.capacity() > ch.frags.size() + ch.frags.size() / 4 + 1024) {
      std::vector<Fragment>(ch.frags).swap(ch.frags);
    }
  }
  return true;
}

// Reads the given files through the shared window pool. On return
// `ok[i]` says whether file i was loaded and verified; files that are not ok
// must be re-read sequentially by the caller.
void RunIndexedPool(std::vector<std::unique_ptr<IndexedBam>>& files,
                    std::vector<BamTask>* tasks, int threads,
                    int max_duplicates, std::vector<char>* ok,
                    std::vector<FragmentInputStats>* file_totals) {
  std::stable_sort(tasks->begin(), tasks->end(),
                   [](const BamTask& a, const BamTask& b) {
                     if (a.cost != b.cost) return a.cost > b.cost;
                     if (a.file != b.file) return a.file < b.file;
                     if (a.tid != b.tid) return a.tid < b.tid;
                     return a.beg < b.beg;
                   });
  const size_t nfiles = files.size();
  const int nworkers = std::max(
      1, std::min<int>(threads, static_cast<int>(tasks->size())));
  std::atomic<size_t> next(0);
  std::vector<std::atomic<int>> file_failed(nfiles);
  for (size_t i = 0; i < nfiles; ++i) file_failed[i].store(0);
  std::vector<BamWorkerState> states(static_cast<size_t>(nworkers));
  auto worker = [&](int w) {
    BamWorkerState& ws = states[static_cast<size_t>(w)];
    ws.fps.assign(nfiles, nullptr);
    ws.hdrs.assign(nfiles, nullptr);
    ws.stats.assign(nfiles, FragmentInputStats());
    ws.rec = bam_init1();
    for (;;) {
      const size_t i = next.fetch_add(1);
      if (i >= tasks->size()) break;
      const BamTask& task = (*tasks)[i];
      if (file_failed[static_cast<size_t>(task.file)].load() != 0) continue;
      if (ws.rec == nullptr ||
          !RunBamTask(task, files, &ws, max_duplicates)) {
        file_failed[static_cast<size_t>(task.file)].store(1);
      }
    }
    for (size_t f = 0; f < nfiles; ++f) {
      if (ws.hdrs[f] != nullptr) bam_hdr_destroy(ws.hdrs[f]);
      if (ws.fps[f] != nullptr) sam_close(ws.fps[f]);
    }
    if (ws.rec != nullptr) bam_destroy1(ws.rec);
  };
  std::vector<std::thread> pool;
  for (int w = 1; w < nworkers; ++w) pool.emplace_back(worker, w);
  worker(0);
  for (std::thread& th : pool) th.join();
  ok->assign(nfiles, 1);
  file_totals->assign(nfiles, FragmentInputStats());
  for (const BamWorkerState& ws : states) {
    for (size_t f = 0; f < nfiles && f < ws.stats.size(); ++f) {
      FragmentInputStats& t = (*file_totals)[f];
      const FragmentInputStats& s = ws.stats[f];
      t.records_read += s.records_read;
      t.fragments_parsed += s.fragments_parsed;
      t.fragment_bp_parsed += s.fragment_bp_parsed;
      t.records_skipped += s.records_skipped;
    }
  }
  for (size_t f = 0; f < nfiles; ++f) {
    IndexedBam& ib = *files[f];
    bool good = file_failed[f].load() == 0;
    for (size_t t = 0; good && t < static_cast<size_t>(ib.n_targets); ++t) {
      if (static_cast<uint64_t>(ib.visited[t].load()) != ib.expected[t]) {
        good = false;
      }
    }
    (*ok)[f] = good ? 1 : 0;
  }
}

int64_t FileSizeBytes(const std::string& path) {
  struct stat sb;
  if (::stat(path.c_str(), &sb) != 0) return 1;
  return std::max<int64_t>(1, static_cast<int64_t>(sb.st_size));
}

int64_t BampeRegionBp(const BampeReadOptions* options) {
  int64_t r = options != nullptr ? options->region_bp : 0;
  if (r <= 0) {
    const char* env = std::getenv("RAPIDMACS_BAM_REGION_BP");
    if (env != nullptr && *env != '\0') r = std::atoll(env);
  }
  return r > 0 ? r : kDefaultRegionBp;
}

bool BampeIndexedAllowed(const BampeReadOptions* options) {
  if (options != nullptr && !options->allow_indexed) return false;
  const char* env = std::getenv("RAPIDMACS_BAM_SEQUENTIAL");
  return !(env != nullptr && env[0] == '1');
}

void PrintBampeStats(const FragmentInputStats& st) {
  std::fprintf(stderr,
               "[RapidMACS] BAMPE: %lld fragments parsed, %lld retained, "
               "%lld coordinate duplicates removed, %lld records skipped\n",
               static_cast<long long>(st.fragments_parsed),
               static_cast<long long>(st.fragments_retained),
               static_cast<long long>(st.duplicates_removed),
               static_cast<long long>(st.records_skipped));
}

}  // namespace

std::unique_ptr<BampeOrderedIterator> OpenBampeOrderedIterator(
    const std::string& path, int max_duplicates, int threads) {
  std::unique_ptr<BampeOrderedIteratorImpl> it(new BampeOrderedIteratorImpl());
  if (!it->Open(path, max_duplicates, threads)) return nullptr;
  return std::unique_ptr<BampeOrderedIterator>(it.release());
}

bool LoadFragmentsFromBampeFiles(
    const std::vector<std::string>& paths,
    std::vector<std::vector<ChromFragments>>* by_chrom,
    std::vector<FragmentInputStats>* stats, int num_threads,
    int max_duplicates, const BampeReadOptions* options, int* failed_index) {
  if (by_chrom == nullptr || max_duplicates == 0 || max_duplicates < -1) {
    return false;
  }
  const size_t n = paths.size();
  by_chrom->assign(n, std::vector<ChromFragments>());
  std::vector<FragmentInputStats> local_stats;
  std::vector<FragmentInputStats>* st = stats != nullptr ? stats : &local_stats;
  st->assign(n, FragmentInputStats());
  if (options != nullptr && options->used_index_out != nullptr) {
    options->used_index_out->assign(n, 0);
  }
  if (failed_index != nullptr) *failed_index = -1;
  const int threads = std::max(1, num_threads);

  // Classify: indexed files go to the shared window pool, others are read
  // sequentially, concurrently with each other and with the pool.
  std::vector<std::unique_ptr<IndexedBam>> indexed(n);
  std::vector<BamTask> tasks;
  std::vector<int> pool_ids;  // file id within the pool -> original file index
  std::vector<std::unique_ptr<IndexedBam>> pool_files;
  std::vector<char> is_seq(n, 1);
  if (threads > 1 && BampeIndexedAllowed(options)) {
    const int64_t region_bp = BampeRegionBp(options);
    for (size_t i = 0; i < n; ++i) {
      std::unique_ptr<IndexedBam> ib(new IndexedBam());
      std::vector<BamTask> t;
      if (PrepareIndexedBam(paths[i], static_cast<int>(pool_files.size()),
                            region_bp, ib.get(), &t)) {
        tasks.insert(tasks.end(), t.begin(), t.end());
        pool_files.push_back(std::move(ib));
        pool_ids.push_back(static_cast<int>(i));
        is_seq[i] = 0;
      }
    }
  }
  std::vector<size_t> seq_ids;
  int64_t seq_bytes = 0, pool_bytes = 0;
  for (size_t i = 0; i < n; ++i) {
    if (is_seq[i]) {
      seq_ids.push_back(i);
      seq_bytes += FileSizeBytes(paths[i]);
    } else {
      pool_bytes += FileSizeBytes(paths[i]);
    }
  }
  // Split the thread budget by compressed size between the sequential jobs
  // (as a group) and the pool.
  int seq_budget = threads, pool_budget = threads;
  if (!seq_ids.empty() && !pool_files.empty()) {
    const double frac = static_cast<double>(seq_bytes) /
                        static_cast<double>(seq_bytes + pool_bytes);
    seq_budget = std::max(1, std::min(threads - 1,
                                      static_cast<int>(frac * threads + 0.5)));
    pool_budget = threads - seq_budget;
  }
  std::vector<int> seq_threads(seq_ids.size(), 1);
  if (seq_ids.size() == 1) {
    seq_threads[0] = seq_budget;
  } else if (seq_ids.size() > 1) {
    int used = 0;
    for (size_t k = 0; k < seq_ids.size(); ++k) {
      const double frac = static_cast<double>(FileSizeBytes(paths[seq_ids[k]])) /
                          static_cast<double>(seq_bytes);
      seq_threads[k] = std::max(1, static_cast<int>(frac * seq_budget + 0.5));
      used += seq_threads[k];
    }
    // Keep the group within the budget unless that would starve a job.
    while (used > std::max(seq_budget, static_cast<int>(seq_ids.size()))) {
      size_t big = 0;
      for (size_t k = 1; k < seq_ids.size(); ++k) {
        if (seq_threads[k] > seq_threads[big]) big = k;
      }
      if (seq_threads[big] <= 1) break;
      --seq_threads[big];
      --used;
    }
  }

  std::vector<char> seq_ok(seq_ids.size(), 0);
  std::vector<std::thread> seq_jobs;
  for (size_t k = 0; k < seq_ids.size(); ++k) {
    const size_t i = seq_ids[k];
    auto job = [&, k, i]() {
      seq_ok[k] = LoadBampeSequential(paths[i], &(*by_chrom)[i], &(*st)[i],
                                      seq_threads[k], max_duplicates)
                      ? 1
                      : 0;
    };
    if (threads > 1 && seq_ids.size() + (pool_files.empty() ? 0 : 1) > 1) {
      seq_jobs.emplace_back(job);
    } else {
      job();
    }
  }
  std::vector<char> pool_ok;
  std::vector<FragmentInputStats> pool_totals;
  if (!pool_files.empty()) {
    RunIndexedPool(pool_files, &tasks, pool_budget, max_duplicates, &pool_ok,
                   &pool_totals);
  }
  for (std::thread& th : seq_jobs) th.join();

  bool all_ok = true;
  for (size_t k = 0; k < seq_ids.size(); ++k) {
    if (!seq_ok[k]) {
      all_ok = false;
      if (failed_index != nullptr && *failed_index < 0) {
        *failed_index = static_cast<int>(seq_ids[k]);
      }
    }
  }
  for (size_t p = 0; p < pool_files.size(); ++p) {
    const size_t i = static_cast<size_t>(pool_ids[p]);
    if (!pool_ok[p]) {
      // Index disagrees with the file or a read failed: use the plain reader,
      // which also reports real I/O errors.
      pool_files[p].reset();
      if (!LoadBampeSequential(paths[i], &(*by_chrom)[i], &(*st)[i], threads,
                               max_duplicates)) {
        all_ok = false;
        if (failed_index != nullptr && *failed_index < 0) {
          *failed_index = static_cast<int>(i);
        }
      }
      continue;
    }
    IndexedBam& ib = *pool_files[p];
    std::vector<ChromFragments>& out = (*by_chrom)[i];
    FragmentInputStats& s = (*st)[i];
    s = pool_totals[p];
    for (size_t t = 0; t < ib.grouped.size(); ++t) {
      s.duplicates_removed += ib.dup_counts[t];
      if (!ib.grouped[t].frags.empty()) out.push_back(std::move(ib.grouped[t]));
    }
    std::sort(out.begin(), out.end(),
              [](const ChromFragments& a, const ChromFragments& b) {
                return a.name < b.name;
              });
    for (const ChromFragments& ch : out) {
      s.fragments_retained += static_cast<int64_t>(ch.frags.size());
    }
    if (out.empty()) {
      all_ok = false;
      if (failed_index != nullptr && *failed_index < 0) {
        *failed_index = static_cast<int>(i);
      }
    }
    if (options != nullptr && options->used_index_out != nullptr) {
      (*options->used_index_out)[i] = 1;
    }
  }
  return all_ok;
}

bool LoadFragmentsFromBampe(const std::string& path,
                            std::vector<ChromFragments>* by_chrom,
                            FragmentInputStats* stats, int num_threads,
                            int max_duplicates) {
  if (by_chrom == nullptr || max_duplicates == 0 || max_duplicates < -1) {
    return false;
  }
  std::vector<std::vector<ChromFragments>> all;
  std::vector<FragmentInputStats> all_stats;
  if (!LoadFragmentsFromBampeFiles({path}, &all, &all_stats, num_threads,
                                   max_duplicates)) {
    by_chrom->clear();
    if (stats != nullptr) *stats = all_stats.empty() ? FragmentInputStats()
                                                     : all_stats[0];
    return false;
  }
  *by_chrom = std::move(all[0]);
  if (stats != nullptr) *stats = all_stats[0];
  PrintBampeStats(all_stats[0]);
  return true;
}

bool LoadFragmentsFromBedpe(const std::string& path,
                            std::vector<ChromFragments>* by_chrom,
                            FragmentInputStats* stats, int max_duplicates) {
  if (by_chrom == nullptr || max_duplicates == 0 || max_duplicates < -1) {
    return false;
  }
  by_chrom->clear();
  FragmentInputStats local_stats;
  FragmentInputStats* st = stats ? stats : &local_stats;
  *st = FragmentInputStats();
  std::map<std::string, ChromFragments> grouped;
  const bool ok = ReadTextLines(path, [&](const std::string& raw) {
    ++st->records_read;
    std::string s = raw;
    TrimInPlace(&s);
    if (s.empty() || s[0] == '#' || s.compare(0, 5, "track") == 0 ||
        s.compare(0, 7, "browser") == 0) {
      return;
    }
    std::vector<std::string> fields;
    std::istringstream is(s);
    std::string col;
    while (std::getline(is, col, '\t')) fields.push_back(col);
    std::string chrom;
    int32_t start = 0;
    int32_t end = 0;
    bool parsed = false;
    if (fields.size() >= 6) {
      int32_t s1 = 0, e1 = 0, s2 = 0, e2 = 0;
      if (fields[0] == fields[3] &&
          ParseInt32(fields[1].c_str(), &s1) &&
          ParseInt32(fields[2].c_str(), &e1) &&
          ParseInt32(fields[4].c_str(), &s2) &&
          ParseInt32(fields[5].c_str(), &e2)) {
        chrom = fields[0];
        start = std::min(s1, s2);
        end = std::max(e1, e2);
        parsed = true;
      }
    } else if (fields.size() >= 3 &&
               ParseInt32(fields[1].c_str(), &start) &&
               ParseInt32(fields[2].c_str(), &end)) {
      chrom = fields[0];
      parsed = true;
    }
    if (!parsed || chrom.empty() || start < 0 || end <= start) {
      ++st->records_skipped;
      return;
    }
    AddFragment(&grouped, chrom, start, end);
    ++st->fragments_parsed;
    st->fragment_bp_parsed += static_cast<int64_t>(end) - start;
  });
  if (!ok) return false;
  FinalizeFragmentMap(&grouped, max_duplicates, by_chrom, st);
  std::fprintf(stderr,
               "[RapidMACS] BEDPE: %lld fragments parsed, %lld retained, "
               "%lld coordinate duplicates removed, %lld records skipped\n",
               static_cast<long long>(st->fragments_parsed),
               static_cast<long long>(st->fragments_retained),
               static_cast<long long>(st->duplicates_removed),
               static_cast<long long>(st->records_skipped));
  return !by_chrom->empty();
}

}  // namespace peaks
}  // namespace chromap
