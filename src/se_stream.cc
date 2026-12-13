#include "rapidmacs/se_stream.h"
#include "text_lines.h"

#include <fcntl.h>
#include <htslib/bgzf.h>
#include <htslib/hts_endian.h>
#include <htslib/sam.h>
#include <sys/stat.h>
#include <unistd.h>

#include <algorithm>
#include <array>
#include <atomic>
#include <cerrno>
#include <condition_variable>
#include <deque>
#include <mutex>
#include <climits>
#include <cstring>
#include <map>
#include <memory>
#include <set>
#include <stdexcept>
#include <thread>
#include <unordered_map>
#include <vector>

namespace chromap {
namespace peaks {
namespace {
using namespace textio;

// ---------------------------------------------------------------------------
// Window events. Each kept tag at 5' end p adds +w at p + open and -w at
// p + close on every curve, with offsets that depend on the strand. Tags
// arrive in increasing p, so every later event lies at or after p + min_off:
// positions before that are final and are appended to the curve in order.
// The ring spans max_off - min_off coordinates; nothing per read is kept.
// ---------------------------------------------------------------------------
struct WindowSpec {
  int64_t open[2], close[2];  // [strand]: 0 plus, 1 minus
};

// MACS3 FWTrack.pileup_a_chromosome(_c) and se_all_in_one_pileup (3.0.3,
// MACS3/Signal/FixWidthTrack.py and Pileup.py, read 2026-11-30): a plus tag
// covers [p - five, p + three), a minus tag [p - three, p + five).
WindowSpec ShiftedWindow(int64_t five, int64_t three) {
  WindowSpec w;
  w.open[0] = -five;
  w.close[0] = three;
  w.open[1] = -three;
  w.close[1] = five;
  return w;
}
// Treatment: directional, extended to the 3' side and moved by --shift.
WindowSpec TreatmentSpan(int32_t d, int32_t shift) {
  return ShiftedWindow(-int64_t(shift), int64_t(shift) + d);
}
// Control windows, and the treatment's own llocal window: both sides of p.
WindowSpec CentredWindow(int32_t width) {
  return ShiftedWindow(width / 2, int64_t(width) - width / 2);
}

class EventRing {
 public:
  EventRing(const std::vector<WindowSpec>& specs, BamChromRuns* chrom, int64_t length)
      : specs_(specs), chrom_(chrom), high_(length) {
    int64_t lo = 0, hi = 0;
    bool first = true;
    for (const auto& s : specs_)
      for (int strand = 0; strand < 2; ++strand)
        for (int64_t off : {s.open[strand], s.close[strand]}) {
          lo = first ? off : std::min(lo, off);
          hi = first ? off : std::max(hi, off);
          first = false;
        }
    min_off_ = lo;
    size_t span = 64;
    while (span < size_t(hi - lo + 2)) span <<= 1;
    mask_ = span - 1;
    n_ = specs_.size();
    delta_.assign(span * n_, 0);
    occupied_.assign(span / 64, 0);
  }
  void AddTag(int32_t p, int64_t plus, int64_t minus) {
    Drain(Clip(int64_t(p) + min_off_));
    for (size_t k = 0; k < n_; ++k) {
      const auto& s = specs_[k];
      if (plus) {
        Put(k, Clip(int64_t(p) + s.open[0]), plus);
        Put(k, Clip(int64_t(p) + s.close[0]), -plus);
      }
      if (minus) {
        Put(k, Clip(int64_t(p) + s.open[1]), minus);
        Put(k, Clip(int64_t(p) + s.close[1]), -minus);
      }
    }
  }
  void Finish() { Drain(high_ + 1); }
  size_t Span() const { return mask_ + 1; }

 private:
  // fix_coordinates: negative positions become 0, positions past the
  // reference end become its length.
  int64_t Clip(int64_t x) const { return std::max<int64_t>(0, std::min(high_, x)); }
  void Put(size_t k, int64_t x, int64_t w) {
    const size_t slot = size_t(x) & mask_;
    delta_[slot * n_ + k] += w;
    occupied_[slot / 64] |= uint64_t(1) << (slot & 63);
  }
  void Drain(int64_t target) {
    if (target <= frontier_) return;
    const int64_t hi = std::min<int64_t>(target, frontier_ + int64_t(mask_) + 1);
    for (int64_t p = frontier_; p < hi;) {
      const size_t slot = size_t(p) & mask_;
      const uint64_t bits = occupied_[slot / 64] >> (slot & 63);
      if (!bits) {
        p += 64 - int64_t(slot & 63);
        continue;
      }
      p += __builtin_ctzll(bits);
      if (p >= hi) break;
      const size_t s = size_t(p) & mask_;
      for (size_t k = 0; k < n_; ++k) {
        int64_t& d = delta_[s * n_ + k];
        if (d) chrom_->curves[k].Append(int32_t(p), d);
        d = 0;
      }
      occupied_[s / 64] &= ~(uint64_t(1) << (s & 63));
      ++p;
    }
    frontier_ = target;
  }
  std::vector<WindowSpec> specs_;
  BamChromRuns* chrom_;
  int64_t high_, min_off_ = 0, frontier_ = 0;
  size_t mask_ = 0, n_ = 0;
  std::vector<int64_t> delta_;
  std::vector<uint64_t> occupied_;
};

// ---------------------------------------------------------------------------
// Tags by strand and 5' end. A plus tag's 5' end is the read start and a
// minus tag's is the read end, so every tag at p has arrived once the input
// start has passed p. The cap is applied then (MACS3 FWTrack.filter_dup keeps
// at most `cap` tags per strand and position).
// ---------------------------------------------------------------------------
struct StrandCounts {
  int64_t raw[2] = {0, 0}, kept[2] = {0, 0};
};

class TagRing {
 public:
  TagRing(int cap, EventRing* events, StrandCounts* counts)
      : cap_(cap), events_(events), counts_(counts) {
    slots_.assign(kSlots, {{0, 0}});
    occupied_.assign(kSlots / 64, 0);
  }
  void Add(int32_t start, int32_t p, int strand) {
    if (start > frontier_) Release(start);
    if (int64_t(p) - frontier_ < kSlots) {
      auto& n = slots_[size_t(p) & kMask][strand];
      if (n == INT32_MAX) throw std::runtime_error("more than 2^31 tags at one position");
      if (!n) occupied_[(size_t(p) & kMask) / 64] |= uint64_t(1) << (p & 63);
      ++n;
      ++live_;
    } else {
      ++far_[p][strand];
      ++far_tags;
    }
  }
  void Finish() { Release(int64_t(INT32_MAX) + 1); }
  uint64_t far_tags = 0;

 private:
  static constexpr int64_t kSlots = 1 << 13, kMask = kSlots - 1;
  void Release(int64_t target) {
    while (frontier_ < target) {
      if (!live_) {
        // Nothing waits in the ring: jump to the target or the next far tag.
        int64_t next = target;
        if (!far_.empty()) next = std::min<int64_t>(next, far_.begin()->first);
        if (next > frontier_) frontier_ = next;
        Migrate();
        if (!live_) {
          if (frontier_ >= target) return;
          continue;
        }
      }
      const int64_t hi = std::min(target, frontier_ + kSlots);
      for (int64_t p = frontier_; p < hi && live_;) {
        const size_t slot = size_t(p) & kMask;
        const uint64_t bits = occupied_[slot / 64] >> (slot & 63);
        if (!bits) {
          p += 64 - int64_t(slot & 63);
          continue;
        }
        p += __builtin_ctzll(bits);
        if (p >= hi) break;
        const size_t s = size_t(p) & kMask;
        Emit(int32_t(p), slots_[s][0], slots_[s][1]);
        live_ -= uint64_t(slots_[s][0]) + uint64_t(slots_[s][1]);
        slots_[s] = {{0, 0}};
        occupied_[s / 64] &= ~(uint64_t(1) << (s & 63));
        ++p;
      }
      frontier_ = hi;
      Migrate();
    }
  }
  // Far tags whose position has come inside the ring move into it.
  void Migrate() {
    while (!far_.empty() && far_.begin()->first < frontier_ + kSlots) {
      const auto& e = *far_.begin();
      const int64_t p = e.first;
      for (int strand = 0; strand < 2; ++strand) {
        const int64_t n = e.second[strand];
        if (!n) continue;
        auto& slot = slots_[size_t(p) & kMask][strand];
        if (int64_t(slot) + n > INT32_MAX) throw std::runtime_error("more than 2^31 tags at one position");
        slot += int32_t(n);
        live_ += uint64_t(n);
        occupied_[(size_t(p) & kMask) / 64] |= uint64_t(1) << (p & 63);
      }
      far_.erase(far_.begin());
    }
  }
  void Emit(int32_t p, int64_t plus, int64_t minus) {
    counts_->raw[0] += plus;
    counts_->raw[1] += minus;
    if (cap_ >= 0) {
      plus = std::min<int64_t>(plus, cap_);
      minus = std::min<int64_t>(minus, cap_);
    }
    counts_->kept[0] += plus;
    counts_->kept[1] += minus;
    events_->AddTag(p, plus, minus);
  }
  int cap_;
  EventRing* events_;
  StrandCounts* counts_;
  std::vector<std::array<int32_t, 2>> slots_;
  std::vector<uint64_t> occupied_;
  std::map<int32_t, std::array<int64_t, 2>> far_;
  int64_t frontier_ = 0;
  uint64_t live_ = 0;
};

// ---------------------------------------------------------------------------
// BED lines. The rules are those of the load-and-sort path
// (macs3_bed_callpeak.cc, LoadBedTags): at least three tab-separated columns,
// integer start and end with end > start, strand "+" or "-" in column six
// when present (plus otherwise). Comment, track and browser lines are skipped.
// ---------------------------------------------------------------------------
enum class LineKind { skip, tag, error };
struct BedTag {
  const char* chrom;
  size_t chrom_len;
  int32_t start, end;
  int strand;
};

bool ParseField32(const char* b, const char* e, int32_t* out) {
  while (b < e && (*b == ' ' || *b == '\n' || *b == '\v' || *b == '\f' || *b == '\r')) ++b;
  bool neg = false;
  if (b < e && (*b == '+' || *b == '-')) neg = *b++ == '-';
  if (b == e) return false;
  int64_t v = 0;
  for (; b < e; ++b) {
    if (*b < '0' || *b > '9') return false;
    v = v * 10 + (*b - '0');
    if (v > int64_t(INT32_MAX) + 1) return false;
  }
  v = neg ? -v : v;
  if (v < INT32_MIN || v > INT32_MAX) return false;
  *out = int32_t(v);
  return true;
}

LineKind ParseBedLine(const char* b, size_t n, BedTag* tag, const char** why) {
  if (n && b[n - 1] == '\r') --n;
  if (!n || b[0] == '#' || (n >= 5 && !std::memcmp(b, "track", 5)) ||
      (n >= 7 && !std::memcmp(b, "browser", 7)))
    return LineKind::skip;
  const char* e = b + n;
  const char* f[7];
  int nf = 0;
  f[nf++] = b;
  for (const char* p = b; nf < 7;) {
    const char* t = static_cast<const char*>(std::memchr(p, '\t', size_t(e - p)));
    if (!t) break;
    f[nf++] = t + 1;
    p = t + 1;
  }
  // f[i] starts field i; field i ends before f[i + 1] - 1 or at the line end.
  auto end_of = [&](int i) { return i + 1 < nf ? f[i + 1] - 1 : e; };
  if (nf < 3) {
    *why = "BED input requires at least 3 columns";
    return LineKind::error;
  }
  if (!ParseField32(f[1], end_of(1), &tag->start) || !ParseField32(f[2], end_of(2), &tag->end)) {
    *why = "invalid BED start/end";
    return LineKind::error;
  }
  if (tag->end <= tag->start) {
    *why = "BED end <= start";
    return LineKind::error;
  }
  tag->strand = 0;
  if (nf >= 6) {
    const char* s = f[5];
    const char* se = end_of(5);
    if (se - s == 1 && (*s == '+' || *s == '-'))
      tag->strand = *s == '-';
    else {
      *why = "BED strand column must be + or - when present";
      return LineKind::error;
    }
  }
  tag->chrom = b;
  tag->chrom_len = size_t(end_of(0) - b);
  return LineKind::tag;
}

// ---------------------------------------------------------------------------
// Pieces. A reader reads the records from one cut to the next, and a cut may
// fall inside a chromosome (a joint). A tag whose read or windows come within
// kGuard of a joint is an edge tag: instead of entering the ring it is counted
// by strand and 5' end in a side table. The side tables of all pieces are added
// together, capped, and turned into correction curves at the end. Every other
// tag lies inside its piece, so the pieces' curves add up to the whole. Duplicate
// tags at one strand and 5' end are all edge tags or all interior tags as long
// as no read is longer than kGuard; longer reads make the call read the input
// again by whole chromosomes.
// ---------------------------------------------------------------------------
constexpr int64_t kGuard = 4096;

struct PieceRange {
  std::string chrom;
  int32_t first, last;  // read starts
};
using EdgeTable = std::map<std::pair<int32_t, int>, int64_t>;  // (5' end, strand) -> tags
using Joints = std::map<std::string, std::vector<int32_t>>;

struct PieceResult {
  BamStreamTracks tracks;
  std::vector<PieceRange> order;  // chromosomes in input order
  std::map<std::string, StrandCounts> counts;
  std::map<std::string, int64_t> lengths;
  std::map<std::string, EdgeTable> edges;
  std::vector<int32_t> first_lengths;  // lengths of the first ten tags
  int64_t lines = 0, tags = 0, edge_tags = 0, longest = 0;
  uint64_t far_tags = 0, ring_span = 0;
  SingleEndStreamStatus status = SingleEndStreamStatus::ok;
  std::string error;
  bool joint_failure = false;  // a record ran past the next cut
};

std::vector<WindowSpec> Specs(const SingleEndStreamParams& p) {
  std::vector<WindowSpec> specs;
  if (!p.windows) return specs;
  if (p.control) {
    specs.push_back(CentredWindow(p.extsize));
    if (p.slocal) specs.push_back(CentredWindow(p.slocal));
    if (p.llocal > p.slocal) specs.push_back(CentredWindow(p.llocal));
  } else {
    specs.push_back(TreatmentSpan(p.extsize, p.shift));
    if (p.local_lambda) specs.push_back(CentredWindow(p.llocal));
  }
  return specs;
}

// The rings of the chromosome a reader is on. A chromosome's curves are
// created with its first interior tag whose 5' end is at or after 0.
class TagSink {
 public:
  TagSink(const SingleEndStreamParams& params, PieceResult* out, const Joints* joints = nullptr)
      : params_(params), specs_(Specs(params)), out_(out), joints_(joints) {
    for (const auto& w : specs_)
      for (int st = 0; st < 2; ++st)
        for (int64_t off : {w.open[st], w.close[st]}) {
          min_off_ = std::min(min_off_, off);
          max_off_ = std::max(max_off_, off);
        }
  }
  ~TagSink() { Close(); }
  // False when the chromosome was seen before by this reader.
  bool Begin(const std::string& chrom, int64_t length, int32_t first_start) {
    Close();
    chrom_ = chrom;
    length_ = length;
    if (!seen_.insert(chrom).second) return false;
    out_->order.push_back({chrom, first_start, first_start});
    out_->lengths[chrom] = length;
    js_ = nullptr;
    if (joints_) {
      auto it = joints_->find(chrom);
      if (it != joints_->end() && !it->second.empty()) js_ = &it->second;
    }
    return true;
  }
  void Add(int32_t start, int32_t five, int strand, int32_t length) {
    out_->order.back().last = start;
    if (five < 0) return;  // MACS3 build_fwtrack skips a negative 5' end
    ++out_->tags;
    if (out_->first_lengths.size() < 10) out_->first_lengths.push_back(length);
    if (js_) {
      const int64_t lo = std::min<int64_t>(start, int64_t(five) + min_off_) - kGuard;
      const int64_t hi = std::max<int64_t>(five, int64_t(five) + max_off_) + kGuard;
      auto it = std::lower_bound(js_->begin(), js_->end(), lo,
                                 [](int32_t j, int64_t v) { return int64_t(j) < v; });
      if (it != js_->end() && int64_t(*it) <= hi) {
        // Only a read across a joint can have duplicates on both sides of it;
        // such a read is an edge tag. Its duplicates are edge tags as well
        // while it is no longer than kGuard.
        out_->longest = std::max<int64_t>(out_->longest, int64_t(five) - start);
        ++out_->edges[chrom_][{five, strand}];
        ++out_->edge_tags;
        return;
      }
    }
    if (!tags_) {
      BamChromRuns* runs = &out_->tracks.chroms[chrom_];
      runs->fields = specs_.size();
      if (length_ < INT32_MAX) runs->reference_length = int32_t(length_);
      events_.reset(new EventRing(specs_, runs, length_));
      out_->ring_span = std::max<uint64_t>(out_->ring_span, events_->Span());
      tags_.reset(new TagRing(params_.cap, events_.get(), &out_->counts[chrom_]));
    }
    tags_->Add(start, five, strand);
  }
  void Close() {
    if (tags_) {
      tags_->Finish();
      events_->Finish();
      out_->far_tags += tags_->far_tags;
    }
    tags_.reset();
    events_.reset();
  }

 private:
  const SingleEndStreamParams& params_;
  std::vector<WindowSpec> specs_;
  PieceResult* out_;
  const Joints* joints_;
  const std::vector<int32_t>* js_ = nullptr;
  int64_t min_off_ = 0, max_off_ = 0;
  std::string chrom_;
  int64_t length_ = INT32_MAX;
  std::set<std::string> seen_;
  std::unique_ptr<EventRing> events_;
  std::unique_ptr<TagRing> tags_;
};

void ReadPiece(LineSource& source, const std::string& path, const SingleEndStreamParams& params,
               PieceResult* out, const Joints* joints = nullptr) {
  TagSink sink(params, out, joints);
  std::string chrom;
  bool have_chrom = false;
  int32_t previous = INT32_MIN;
  const char* line;
  size_t n;
  int64_t line_no = 0;
  while (source.Next(&line, &n)) {
    ++line_no;
    BedTag tag;
    const char* why = nullptr;
    const LineKind kind = ParseBedLine(line, n, &tag, &why);
    if (kind == LineKind::skip) continue;
    if (kind == LineKind::error)
      throw std::runtime_error(path + ": " + why + " (line " + std::to_string(line_no) +
                               " of this reader's piece)");
    ++out->lines;
    if (!have_chrom || chrom.size() != tag.chrom_len ||
        std::memcmp(chrom.data(), tag.chrom, tag.chrom_len)) {
      chrom.assign(tag.chrom, tag.chrom_len);
      have_chrom = true;
      // BED carries no reference lengths: MACS3 uses INT_MAX.
      if (!sink.Begin(chrom, INT32_MAX, tag.start)) {
        out->status = SingleEndStreamStatus::unsorted;
        return;
      }
      previous = INT32_MIN;
    } else if (tag.start < previous) {
      out->status = SingleEndStreamStatus::unsorted;
      return;
    }
    previous = tag.start;
    sink.Add(tag.start, tag.strand ? tag.end : tag.start, tag.strand, tag.end - tag.start);
  }
  sink.Close();
}

// ---------------------------------------------------------------------------
// Cuts of a regular uncompressed BED file at line starts.
// ---------------------------------------------------------------------------
struct LineAt {
  int64_t offset;     // start of the first data line at or after the probe
  std::string chrom;  // empty at the end of the file
  int32_t pos;        // that line's start
};

class CutFinder {
 public:
  CutFinder(int fd, int64_t size) : fd_(fd), size_(size) {}
  LineAt At(int64_t probe) {
    int64_t at = probe;
    if (at > 0) {
      // The line containing byte probe - 1 ends at or after it.
      at = NextLineStart(probe - 1);
    }
    while (at < size_) {
      std::string text;
      const int64_t next = ReadLine(at, &text);
      BedTag tag;
      const char* why = nullptr;
      const LineKind kind = ParseBedLine(text.data(), text.size(), &tag, &why);
      if (kind == LineKind::tag) return {at, std::string(tag.chrom, tag.chrom_len), tag.start};
      if (kind == LineKind::error) return {at, std::string(), 0};
      at = next;
    }
    return {size_, std::string(), 0};
  }

 private:
  int64_t NextLineStart(int64_t from) {
    char buf[4096];
    for (int64_t at = from; at < size_;) {
      const ssize_t got = pread(fd_, buf, sizeof buf, at);
      if (got <= 0) return size_;
      const void* nl = std::memchr(buf, '\n', size_t(got));
      if (nl) return at + (static_cast<const char*>(nl) - buf) + 1;
      at += got;
    }
    return size_;
  }
  int64_t ReadLine(int64_t at, std::string* text) {
    char buf[4096];
    text->clear();
    for (int64_t p = at; p < size_;) {
      const ssize_t got = pread(fd_, buf, sizeof buf, p);
      if (got <= 0) return size_;
      const void* nl = std::memchr(buf, '\n', size_t(got));
      if (nl) {
        const size_t k = size_t(static_cast<const char*>(nl) - buf);
        text->append(buf, k);
        return p + int64_t(k) + 1;
      }
      text->append(buf, size_t(got));
      p += got;
    }
    return size_;
  }
  int fd_;
  int64_t size_;
};

// Evenly spaced cuts (three per reader) at line starts, the first at the
// first data line. With `inside` false, only chromosome boundaries are cut:
// probes at even spacing, then bisection between probes that disagree.
bool FindBedCuts(int fd, int64_t size, int threads, bool inside, std::vector<LineAt>* cuts) {
  CutFinder finder(fd, size);
  cuts->clear();
  if (inside) {
    const int64_t k_max = 3 * int64_t(std::max(1, threads));
    for (int64_t k = 0; k < k_max; ++k) {
      LineAt at = finder.At(size / k_max * k);
      if (at.chrom.empty()) {
        if (k == 0) return false;
        break;
      }
      if (cuts->empty() || at.offset > cuts->back().offset) cuts->push_back(at);
    }
    return !cuts->empty();
  }
  const int64_t probes = std::max<int64_t>(64, 16 * int64_t(threads));
  std::vector<LineAt> samples;
  for (int64_t k = 0; k < probes; ++k) {
    LineAt at = finder.At(size / probes * k);
    if (at.chrom.empty()) break;
    if (samples.empty() || at.offset > samples.back().offset) samples.push_back(at);
  }
  if (samples.empty()) return false;
  cuts->assign(1, samples[0]);
  auto bisect = [&](int64_t lo, int64_t hi, LineAt found) {
    while (hi - lo > 1) {
      const int64_t mid = lo + (hi - lo) / 2;
      LineAt at = finder.At(mid);
      if (at.chrom != cuts->back().chrom) {
        hi = mid;
        found = at;
      } else {
        lo = mid;
      }
    }
    return found;
  };
  for (size_t i = 1; i < samples.size(); ++i) {
    while (cuts->back().chrom != samples[i].chrom) {
      LineAt found = bisect(cuts->back().offset, samples[i].offset, samples[i]);
      if (found.chrom.empty() || found.offset <= cuts->back().offset) return false;
      cuts->push_back(found);
    }
  }
  // Chromosomes after the last probe: bisect against the end of the file.
  for (;;) {
    LineAt found = bisect(cuts->back().offset, size, LineAt{size, std::string(), 0});
    if (found.chrom.empty() || found.offset <= cuts->back().offset) break;
    cuts->push_back(found);
  }
  return true;
}

// Joints: every cut after the first, by chromosome. False when the cuts of a
// chromosome are out of order (an unsorted file).
template <typename Cut>
bool JointsOf(const std::vector<Cut>& cuts, const std::vector<std::string>& names, Joints* joints) {
  joints->clear();
  for (size_t i = 1; i < cuts.size(); ++i) (*joints)[names[i]].push_back(cuts[i].pos);
  for (const auto& j : *joints)
    if (!std::is_sorted(j.second.begin(), j.second.end())) return false;
  return true;
}

// ---------------------------------------------------------------------------
// Joins the readers' pieces, which are in file order. A chromosome may run on
// from one piece into the next; a chromosome that comes back after another one
// means the input was not grouped by chromosome. Edge tags become correction
// curves.
// ---------------------------------------------------------------------------
SingleEndStreamStatus Collect(std::vector<PieceResult>& pieces, const SingleEndStreamParams& params,
                              SingleEndStream* out, std::string* error) {
  for (auto& piece : pieces) {
    if (piece.status == SingleEndStreamStatus::error) {
      *error = piece.error;
      *out = SingleEndStream();
      return piece.status;
    }
  }
  std::set<std::string> seen;
  std::string active;
  bool have = false;
  int64_t previous = INT64_MIN;
  std::vector<int32_t> lengths;
  for (auto& piece : pieces) {
    if (piece.status == SingleEndStreamStatus::unsorted) {
      *out = SingleEndStream();
      return piece.status;
    }
    for (const auto& r : piece.order) {
      if (!have || r.chrom != active) {
        if (!seen.insert(r.chrom).second) {
          *out = SingleEndStream();
          return SingleEndStreamStatus::unsorted;
        }
        active = r.chrom;
        have = true;
        previous = INT64_MIN;
      }
      if (r.first < previous) {
        *out = SingleEndStream();
        return SingleEndStreamStatus::unsorted;
      }
      previous = r.last;
    }
    for (int32_t len : piece.first_lengths)
      if (lengths.size() < 10) lengths.push_back(len);
  }
  std::map<std::string, StrandCounts> counts;
  std::map<std::string, int64_t> chrom_lengths;
  std::map<std::string, EdgeTable> edges;
  for (auto& piece : pieces) {
    out->lines += piece.lines;
    out->tags += piece.tags;
    out->edge_tags += piece.edge_tags;
    out->far_tags += piece.far_tags;
    out->peak_ring_events = std::max<uint64_t>(out->peak_ring_events, piece.ring_span);
    for (const auto& c : piece.counts)
      for (int st = 0; st < 2; ++st) {
        counts[c.first].raw[st] += c.second.raw[st];
        counts[c.first].kept[st] += c.second.kept[st];
      }
    for (const auto& c : piece.lengths) chrom_lengths[c.first] = c.second;
    for (auto& c : piece.edges)
      for (const auto& e : c.second) edges[c.first][e.first] += e.second;
    for (auto& c : piece.tracks.chroms) {
      auto it = out->tracks.chroms.find(c.first);
      if (it == out->tracks.chroms.end())
        out->tracks.chroms.emplace(c.first, std::move(c.second));
      else
        it->second.pieces.emplace_back(new BamChromRuns(std::move(c.second)));
    }
    piece = PieceResult();
  }
  const auto specs = Specs(params);
  for (auto& e : edges) {
    const int64_t length = chrom_lengths.count(e.first) ? chrom_lengths[e.first] : INT32_MAX;
    auto& runs = out->tracks.chroms[e.first];
    runs.fields = specs.size();
    if (length < INT32_MAX) runs.reference_length = int32_t(length);
    std::unique_ptr<BamChromRuns> correction(new BamChromRuns());
    correction->fields = specs.size();
    correction->reference_length = runs.reference_length;
    EventRing ring(specs, correction.get(), length);
    auto& k = counts[e.first];
    for (auto it = e.second.begin(); it != e.second.end();) {
      const int32_t p = it->first.first;
      int64_t n[2] = {0, 0};
      for (; it != e.second.end() && it->first.first == p; ++it) n[it->first.second] += it->second;
      int64_t w[2];
      for (int st = 0; st < 2; ++st) {
        w[st] = params.cap < 0 ? n[st] : std::min<int64_t>(n[st], params.cap);
        k.raw[st] += n[st];
        k.kept[st] += w[st];
      }
      ring.AddTag(p, w[0], w[1]);
    }
    ring.Finish();
    runs.pieces.emplace_back(std::move(correction));
  }
  for (const auto& c : counts) {
    const auto& k = c.second;
    out->kept += k.kept[0] + k.kept[1];
    for (int st = 0; st < 2; ++st)
      // MACS3 FWTrack.filter_dup leaves a strand with at most one tag as it
      // is and does not add it to the recomputed total.
      out->total += params.cap < 0 ? k.kept[st] : (k.raw[st] <= 1 ? 0 : k.kept[st]);
  }
  if (!lengths.empty()) {
    int64_t sum = 0;
    for (int32_t len : lengths) sum += len;
    out->tag_size = int32_t(sum / int64_t(lengths.size()));
  }
  out->pieces = pieces.size();
  auto& stats = out->tracks.stats;
  stats.records_read = out->lines;
  stats.fragments_parsed = out->tags;
  stats.fragments_retained = out->total;
  stats.duplicates_removed = out->tags - out->kept;
  out->tracks.retained_bp = int64_t(params.extsize) * out->total;
  return SingleEndStreamStatus::ok;
}

// True when an edge read longer than kGuard was seen with a finite cap, so
// duplicates of its 5' end might sit on both sides of a joint.
bool CapNeedsWholeChromosomes(const std::vector<PieceResult>& pieces,
                              const SingleEndStreamParams& params) {
  if (params.cap < 0) return false;
  for (const auto& piece : pieces)
    if (piece.longest > kGuard) return true;
  return false;
}

// Runs `read(i)` for every piece, largest first, on up to `threads` readers.
template <typename Read>
int ReadPieces(size_t n, int threads, const std::vector<int64_t>& sizes,
               std::vector<PieceResult>* pieces, Read read) {
  pieces->clear();
  pieces->resize(n);
  std::vector<size_t> order(n);
  for (size_t i = 0; i < n; ++i) order[i] = i;
  std::stable_sort(order.begin(), order.end(),
                   [&](size_t a, size_t b) { return sizes[a] > sizes[b]; });
  const int readers = int(std::max<size_t>(1, std::min<size_t>(std::max(1, threads), n)));
  std::atomic<size_t> next(0);
  std::vector<std::thread> pool;
  for (int r = 0; r < readers; ++r)
    pool.emplace_back([&] {
      for (size_t j; (j = next.fetch_add(1)) < order.size();) {
        auto& piece = (*pieces)[order[j]];
        try {
          read(order[j], &piece);
        } catch (const std::exception& e) {
          piece.status = SingleEndStreamStatus::error;
          piece.error = e.what();
        }
        if (piece.status != SingleEndStreamStatus::ok) next.store(order.size());
      }
    });
  for (auto& t : pool) t.join();
  return readers;
}

// ---------------------------------------------------------------------------
// BAM.
// ---------------------------------------------------------------------------
using SamFile = std::unique_ptr<htsFile, int (*)(htsFile*)>;
using SamHeader = std::unique_ptr<sam_hdr_t, void (*)(sam_hdr_t*)>;
using SamRecord = std::unique_ptr<bam1_t, void (*)(bam1_t*)>;
using SamIndex = std::unique_ptr<hts_idx_t, void (*)(hts_idx_t*)>;
using SamIterator = std::unique_ptr<hts_itr_t, void (*)(hts_itr_t*)>;
using BgzfFile = std::unique_ptr<BGZF, int (*)(BGZF*)>;

SamFile OpenBam(const std::string& path, SamHeader* header) {
  SamFile fp(sam_open(path.c_str(), "r"), hts_close);
  if (!fp) throw std::runtime_error("failed to open BAM input: " + path);
  if (hts_get_format(fp.get())->format != bam)
    throw std::runtime_error(path + ": expected BAM input for -f BAM");
  header->reset(sam_hdr_read(fp.get()));
  if (!*header) throw std::runtime_error(path + ": cannot read BAM header");
  return fp;
}

// The fields MACS3 3.0.3 bam_fw_binary_parse reads (MACS3/IO/Parser.py, read
// 2026-11-30), taken straight from the decompressed stream without copying the
// record: unmapped, secondary, QC-failed and supplementary records are
// dropped, and of a pair only a properly paired first mate is used. A minus
// tag's 5' end is the position plus the reference length of its M, D, N, =
// and X operations; the CIGAR is read only for those tags.
struct SeBamRecord {
  int32_t tid, pos, l_qseq, five;
  int strand;
  bool accept;
};

class SeBamReader {
 public:
  // With a limit (a virtual offset), reading stops exactly there; a record
  // that runs past it is an error.
  explicit SeBamReader(BGZF* fp, int64_t limit = -1) : fp_(fp), limit_(limit) {}
  // 1 for a record, 0 at the end of the input or piece, -2 for a truncated or
  // invalid record.
  int Next(SeBamRecord* r) {
    uint8_t prefix[36];
    size_t got = 0;
    if (!Read(prefix, sizeof prefix, &got)) return got || failed_ ? -2 : 0;
    const int32_t length = le_to_i32(prefix);
    if (length < 32) return -2;
    r->tid = le_to_i32(prefix + 4);
    r->pos = le_to_i32(prefix + 8);
    const unsigned name_length = prefix[12];
    const unsigned n_cigar = le_to_u16(prefix + 16);
    const unsigned flag = le_to_u16(prefix + 18);
    r->l_qseq = le_to_i32(prefix + 20);
    size_t remaining = size_t(length) - 32;
    r->accept = !(flag & 2820) && !((flag & 1) && ((flag & 136) || !(flag & 2))) && r->tid >= 0;
    r->strand = (flag & 16) ? 1 : 0;
    int64_t five = r->pos;
    if (r->accept && r->strand) {
      if (size_t(name_length) + 4 * size_t(n_cigar) > remaining || !Skip(name_length)) return -2;
      remaining -= name_length + 4 * size_t(n_cigar);
      for (unsigned i = 0; i < n_cigar; ++i) {
        uint8_t op[4];
        if (!Read(op, 4, &got)) return -2;
        const uint32_t c = le_to_u32(op);
        switch (c & 15) {
          case 0: case 2: case 3: case 7: case 8:
            five += c >> 4;
            break;
          default:
            break;
        }
      }
    }
    if (!Skip(remaining)) return -2;
    if (five > INT32_MAX) r->accept = false;
    r->five = int32_t(five);
    return 1;
  }

 private:
  bool Refill() {
    size_t wanted = bytes_.size();
    if (limit_ >= 0) {
      // Never read past the limit; read block by block up to it.
      if (bgzf_tell(fp_) >= limit_) {
        failed_ = bgzf_tell(fp_) > limit_;
        return false;
      }
      if (bgzf_peek(fp_) < 0) {
        failed_ = true;
        return false;
      }
      const int64_t current = bgzf_tell(fp_);
      if (current >= limit_) {
        failed_ = current > limit_;
        return false;
      }
      wanted = size_t(fp_->block_length - fp_->block_offset);
      if ((current >> 16) == (limit_ >> 16)) wanted = std::min<size_t>(wanted, size_t(limit_ - current));
    }
    const ssize_t n = bgzf_read(fp_, bytes_.data(), wanted);
    // With inflate workers htslib may end a truncated stream as an ordinary
    // end of file and record the failure only in errcode.
    failed_ = n < 0 || (n == 0 && fp_->errcode != 0);
    available_ = n > 0 ? size_t(n) : 0;
    cursor_ = bytes_.data();
    return n > 0;
  }
  bool Read(uint8_t* dst, size_t n, size_t* got) {
    *got = 0;
    while (*got < n) {
      if (!available_ && !Refill()) return false;
      const size_t k = std::min(available_, n - *got);
      std::memcpy(dst + *got, cursor_, k);
      cursor_ += k;
      available_ -= k;
      *got += k;
    }
    return true;
  }
  bool Skip(size_t n) {
    while (n > available_) {
      n -= available_;
      available_ = 0;
      if (!Refill()) return false;
    }
    cursor_ += n;
    available_ -= n;
    return true;
  }
  BGZF* fp_;
  int64_t limit_;
  std::array<uint8_t, 1 << 16> bytes_;
  const uint8_t* cursor_ = nullptr;
  size_t available_ = 0;
  bool failed_ = false;
};

struct BamCut {
  int64_t offset;  // virtual offset of the piece's first record
  int32_t tid, pos;
};

// The records from one cut to the next.
void ReadBamPiece(const std::string& path, const sam_hdr_t* header, const BamCut& cut,
                  int64_t limit, const SingleEndStreamParams& params, const Joints* joints,
                  PieceResult* out) {
  BgzfFile bgzf(bgzf_open(path.c_str(), "r"), bgzf_close);
  if (!bgzf || bgzf_seek(bgzf.get(), cut.offset, SEEK_SET) < 0)
    throw std::runtime_error(path + ": cannot open or seek BAM piece");
  SeBamReader reader(bgzf.get(), limit);
  TagSink sink(params, out, joints);
  int32_t active = -1;
  int64_t previous = -1;
  SeBamRecord r;
  int status;
  while ((status = reader.Next(&r)) == 1) {
    ++out->lines;
    if (r.tid < 0) continue;  // unplaced reads come last in a sorted file
    if (r.tid >= header->n_targets) throw std::runtime_error(path + ": invalid BAM reference ID");
    if (r.tid != active) {
      if (!sink.Begin(header->target_name[r.tid],
                      std::min<int64_t>(header->target_len[r.tid], INT32_MAX), r.pos)) {
        out->status = SingleEndStreamStatus::unsorted;
        return;
      }
      active = r.tid;
      previous = -1;
    } else if (r.pos < previous) {
      out->status = SingleEndStreamStatus::unsorted;
      return;
    }
    previous = r.pos;
    if (r.accept) sink.Add(r.pos, r.five, r.strand, 0);
  }
  if (status < 0) {
    out->status = SingleEndStreamStatus::error;
    out->error = path + ": a BAM record runs past a reader cut or is truncated";
    out->joint_failure = limit >= 0;
    return;
  }
  sink.Close();
}

// Cuts from the index, as the paired-end reader takes them (FindCuts in
// bampe_stream.cc): chunk starts of index queries at evenly spaced positions,
// kept when far enough apart in the file. Each is the start of a record.
bool FindBamCutsIndexed(const std::string& path, const sam_hdr_t* header, const hts_idx_t* index,
                        int64_t first, int64_t file_size, int threads, std::vector<BamCut>* cuts) {
  const int64_t chunk = std::max<int64_t>(1, file_size / (3 * int64_t(threads)));
  std::vector<int64_t> candidates;
  for (int tid = 0; tid < header->n_targets; ++tid) {
    uint64_t mapped = 0, unmapped = 0;
    if (hts_idx_get_stat(index, tid, &mapped, &unmapped) == 0 && !(mapped + unmapped)) continue;
    const int64_t len = header->target_len[tid];
    const int64_t stride = std::max<int64_t>(16384, std::min<int64_t>(4 << 20, len / (3 * threads)));
    for (int64_t p = 0; p < len; p += stride) {
      SamIterator it(sam_itr_queryi(index, tid, p, p + 1), hts_itr_destroy);
      if (it && it->n_off && int64_t(it->off[0].u) > first) candidates.push_back(int64_t(it->off[0].u));
    }
  }
  std::sort(candidates.begin(), candidates.end());
  BgzfFile bgzf(bgzf_open(path.c_str(), "r"), bgzf_close);
  if (!bgzf) return false;
  cuts->assign(1, BamCut{first, -1, -1});
  for (int64_t offset : candidates) {
    if ((offset >> 16) - (cuts->back().offset >> 16) < chunk) continue;
    if (bgzf_seek(bgzf.get(), offset, SEEK_SET) < 0) return false;
    SeBamReader reader(bgzf.get());
    SeBamRecord r;
    if (reader.Next(&r) != 1 || r.tid < 0) continue;
    cuts->push_back({offset, r.tid, r.pos});
  }
  return cuts->size() > 1;
}

// A BGZF block header as htslib and bgzip write it: the BC subfield is the
// only extra field and holds the compressed block size minus one.
bool IsBgzfHeader(const unsigned char* p) {
  return p[0] == 0x1f && p[1] == 0x8b && p[2] == 8 && p[3] == 4 && p[10] == 6 && p[11] == 0 &&
         p[12] == 'B' && p[13] == 'C' && p[14] == 2 && p[15] == 0;
}
// File offset of the first block at or after `from` whose stated size leads to
// another block header or to the end of the file (as NextBgzfBlock in
// bampe_stream.cc).
int64_t NextBgzfBlockAt(FILE* f, int64_t from, int64_t size) {
  std::vector<unsigned char> buf(size_t(126976));
  if (fseeko(f, from, SEEK_SET)) return -1;
  const size_t n = fread(buf.data(), 1, buf.size(), f);
  for (size_t i = 0; i + 18 <= n; ++i) {
    if (!IsBgzfHeader(&buf[i])) continue;
    const size_t next = i + (size_t(buf[i + 16]) | size_t(buf[i + 17]) << 8) + 1;
    if (from + int64_t(next) == size) return from + int64_t(i);
    if (next + 18 <= n) {
      if (IsBgzfHeader(&buf[next])) return from + int64_t(i);
      continue;
    }
    unsigned char head[18];
    if (!fseeko(f, from + int64_t(next), SEEK_SET) && fread(head, 1, sizeof head, f) == sizeof head &&
        IsBgzfHeader(head))
      return from + int64_t(i);
  }
  return -1;
}

// Whether a BAM record starts at `p`, by every field the format constrains:
// lengths that fit together, reference IDs and positions inside the header,
// a printable NUL-terminated read name and, for a mapped read, the bin its
// position and CIGAR give. Sets the record's length, reference and position.
bool PlausibleRecord(const uint8_t* p, size_t avail, const sam_hdr_t* header, size_t* size,
                     int32_t* tid, int32_t* pos) {
  if (avail < 36) return false;
  const int32_t length = le_to_i32(p);
  if (length < 33 || length > (1 << 24) || size_t(length) + 4 > avail) return false;
  *tid = le_to_i32(p + 4);
  *pos = le_to_i32(p + 8);
  const unsigned name_length = p[12];
  const unsigned bin = le_to_u16(p + 14);
  const unsigned n_cigar = le_to_u16(p + 16);
  const unsigned flag = le_to_u16(p + 18);
  const int32_t l_seq = le_to_i32(p + 20);
  const int32_t next_tid = le_to_i32(p + 24);
  const int32_t next_pos = le_to_i32(p + 28);
  if (*tid < -1 || *tid >= header->n_targets || next_tid < -1 || next_tid >= header->n_targets)
    return false;
  if (*pos < -1 || next_pos < -1 || name_length < 1 || l_seq < 0 || flag > 0xfff) return false;
  if (*tid >= 0 && int64_t(*pos) > int64_t(header->target_len[*tid])) return false;
  if (*tid < 0 && *pos != -1) return false;
  const int64_t fixed = 32 + int64_t(name_length) + 4 * int64_t(n_cigar) + (int64_t(l_seq) + 1) / 2 +
                        int64_t(l_seq);
  if (fixed > length) return false;
  const uint8_t* name = p + 36;
  if (name[name_length - 1] != 0) return false;
  for (unsigned i = 0; i + 1 < name_length; ++i)
    if (name[i] < '!' || name[i] > '~' || name[i] == '@') return false;
  if (*tid >= 0 && !(flag & 4)) {
    int64_t end = *pos;
    const uint8_t* cigar = name + name_length;
    for (unsigned i = 0; i < n_cigar; ++i) {
      const uint32_t c = le_to_u32(cigar + 4 * i);
      if ((c & 15) > 8) return false;
      switch (c & 15) {
        case 0: case 2: case 3: case 7: case 8:
          end += c >> 4;
          break;
        default:
          break;
      }
    }
    if (end == *pos) ++end;
    if (unsigned(hts_reg2bin(*pos, end, 14, 5)) != bin) return false;
  }
  *size = size_t(length) + 4;
  return true;
}

// Cuts of an unindexed BAM: a block start near each of three offsets per
// reader, and in that block the first offset where four records in a row pass
// PlausibleRecord in coordinate order. Each piece then stops exactly at the
// next cut; if a record ran past it, the cut was not a record start and the
// file is read by one parser instead.
bool FindBamCutsScan(const std::string& path, const sam_hdr_t* header, int64_t first,
                     int64_t file_size, int threads, std::vector<BamCut>* cuts) {
  std::unique_ptr<FILE, int (*)(FILE*)> raw(fopen(path.c_str(), "rb"), fclose);
  BgzfFile bgzf(bgzf_open(path.c_str(), "r"), bgzf_close);
  if (!raw || !bgzf || bgzf_compression(bgzf.get()) != 2) return false;
  cuts->assign(1, BamCut{first, -1, -1});
  const int64_t k_max = 3 * int64_t(std::max(1, threads));
  std::vector<uint8_t> buf(size_t(1) << 20);
  for (int64_t k = 1; k < k_max; ++k) {
    const int64_t block = NextBgzfBlockAt(raw.get(), file_size / k_max * k, file_size);
    if (block < 0 || (block << 16) <= cuts->back().offset) continue;
    if (bgzf_seek(bgzf.get(), block << 16, SEEK_SET) < 0 || bgzf_peek(bgzf.get()) < 0) continue;
    const size_t in_block = size_t(bgzf.get()->block_length);
    const ssize_t n = bgzf_read(bgzf.get(), buf.data(), buf.size());
    if (n <= 0) continue;
    for (size_t o = 0; o < in_block && o < size_t(n); ++o) {
      size_t at = o, size = 0;
      int32_t tid = 0, pos = 0, first_tid = 0, first_pos = 0, last_tid = -2, last_pos = -1;
      int good = 0;
      for (; good < 4; ++good) {
        if (!PlausibleRecord(buf.data() + at, size_t(n) - at, header, &size, &tid, &pos)) break;
        const int32_t rank = tid < 0 ? INT32_MAX : tid;
        if (good && (rank < last_tid || (rank == last_tid && pos < last_pos))) break;
        if (!good) {
          first_tid = tid;
          first_pos = pos;
        }
        last_tid = rank;
        last_pos = pos;
        at += size;
      }
      if (good < 4) continue;
      if (first_tid >= 0) cuts->push_back({(block << 16) | int64_t(o), first_tid, first_pos});
      break;
    }
  }
  return cuts->size() > 1;
}

// A stream that cannot be cut: one reader parses the records and hands each
// chromosome to its own consumer, so consecutive chromosomes are processed in
// parallel while their order within each chromosome is kept. Queued tags are
// bounded; nothing holds a whole chromosome.
struct SeTag {
  int32_t start, five;
  int32_t strand;
};
struct ChromJob {
  std::string name;
  int64_t length = INT32_MAX;
  std::deque<std::vector<SeTag>> blocks;
  bool closed = false;
  PieceResult result;
};

class ChromPipeline {
 public:
  ChromPipeline(const SingleEndStreamParams& params, int workers) : params_(params) {
    for (int w = 0; w < workers; ++w) pool_.emplace_back([this] { Work(); });
  }
  // On an exception in the reader: release the consumers without throwing.
  ~ChromPipeline() {
    {
      std::unique_lock<std::mutex> lock(mutex_);
      for (auto& job : jobs_) job->closed = true;
      stop_ = true;
      if (failure_.empty()) failure_ = "single-end BAM reader stopped";
      ready_.notify_all();
      space_.notify_all();
    }
    for (auto& t : pool_) t.join();
  }
  // Closes the previous chromosome and opens the next.
  void Begin(const std::string& name, int64_t length) {
    Flush();
    std::unique_lock<std::mutex> lock(mutex_);
    if (current_) current_->closed = true;
    jobs_.emplace_back(new ChromJob());
    jobs_.back()->name = name;
    jobs_.back()->length = length;
    current_ = jobs_.back().get();
    ready_.notify_all();
  }
  void Add(int32_t start, int32_t five, int strand) {
    block_.push_back({start, five, strand});
    if (block_.size() == kBlock) Flush();
  }
  void Close() {
    Flush();
    std::unique_lock<std::mutex> lock(mutex_);
    if (current_) current_->closed = true;
    current_ = nullptr;
    ready_.notify_all();
  }
  // Waits for every consumer and returns the per-chromosome results.
  std::vector<PieceResult> Finish() {
    Close();
    {
      std::unique_lock<std::mutex> lock(mutex_);
      stop_ = true;
      ready_.notify_all();
    }
    for (auto& t : pool_) t.join();
    pool_.clear();
    std::vector<PieceResult> out;
    for (auto& job : jobs_) out.push_back(std::move(job->result));
    jobs_.clear();
    if (!failure_.empty()) throw std::runtime_error(failure_);
    return out;
  }

 private:
  static constexpr size_t kBlock = 1 << 15, kMaxQueued = 64;
  void Flush() {
    if (block_.empty()) return;
    std::unique_lock<std::mutex> lock(mutex_);
    space_.wait(lock, [&] { return queued_ < kMaxQueued || !failure_.empty(); });
    if (!failure_.empty()) throw std::runtime_error(failure_);
    current_->blocks.push_back(std::move(block_));
    ++queued_;
    block_ = std::vector<SeTag>();
    block_.reserve(kBlock);
    ready_.notify_all();
  }
  void Work() {
    for (;;) {
      ChromJob* job = nullptr;
      {
        std::unique_lock<std::mutex> lock(mutex_);
        ready_.wait(lock, [&] { return next_ < jobs_.size() || stop_; });
        if (next_ >= jobs_.size()) return;
        job = jobs_[next_++].get();
      }
      try {
        TagSink sink(params_, &job->result);
        sink.Begin(job->name, job->length, 0);
        for (;;) {
          std::vector<SeTag> block;
          {
            std::unique_lock<std::mutex> lock(mutex_);
            ready_.wait(lock, [&] { return !job->blocks.empty() || job->closed || !failure_.empty(); });
            if (!failure_.empty()) return;
            if (job->blocks.empty()) break;
            block = std::move(job->blocks.front());
            job->blocks.pop_front();
            --queued_;
            space_.notify_one();
          }
          for (const auto& t : block) sink.Add(t.start, t.five, t.strand, 0);
        }
        sink.Close();
      } catch (const std::exception& e) {
        std::unique_lock<std::mutex> lock(mutex_);
        failure_ = e.what();
        ready_.notify_all();
        space_.notify_all();
        return;
      }
    }
  }
  const SingleEndStreamParams& params_;
  std::vector<std::thread> pool_;
  std::mutex mutex_;
  std::condition_variable ready_, space_;
  std::vector<std::unique_ptr<ChromJob>> jobs_;
  ChromJob* current_ = nullptr;
  size_t next_ = 0, queued_ = 0;
  bool stop_ = false;
  std::string failure_;
  std::vector<SeTag> block_;
};

// The unindexed stream that cannot be cut (stdin, or cuts that failed).
// Inflation runs in the htslib pool.
void ReadBamStream(htsFile* fp, const sam_hdr_t* header, const std::string& path,
                   const SingleEndStreamParams& params, std::vector<PieceResult>* pieces,
                   std::vector<int32_t>* first_qlen) {
  SeBamReader reader(fp->fp.bgzf);
  PieceResult head;
  const int workers = params.threads > 1 ? params.threads - 1 : 0;
  std::unique_ptr<ChromPipeline> pipeline(workers ? new ChromPipeline(params, workers) : nullptr);
  std::unique_ptr<TagSink> sink(workers ? nullptr : new TagSink(params, &head));
  std::set<int32_t> seen;
  int32_t active = -1;
  int64_t previous = -1;
  SeBamRecord r;
  int status;
  while ((status = reader.Next(&r)) == 1) {
    ++head.lines;
    if (first_qlen->size() < 10) first_qlen->push_back(r.l_qseq);
    if (r.tid < 0) continue;  // unplaced reads come last in a sorted file
    if (r.tid >= header->n_targets) throw std::runtime_error(path + ": invalid BAM reference ID");
    if (r.tid != active) {
      if (!seen.insert(r.tid).second) {
        head.status = SingleEndStreamStatus::unsorted;
        break;
      }
      const std::string name = header->target_name[r.tid];
      const int64_t len = std::min<int64_t>(header->target_len[r.tid], INT32_MAX);
      if (pipeline)
        pipeline->Begin(name, len);
      else
        sink->Begin(name, len, r.pos);
      active = r.tid;
      previous = -1;
    } else if (r.pos < previous) {
      head.status = SingleEndStreamStatus::unsorted;
      break;
    }
    previous = r.pos;
    if (!r.accept) continue;
    if (pipeline)
      pipeline->Add(r.pos, r.five, r.strand);
    else
      sink->Add(r.pos, r.five, r.strand, 0);
  }
  if (status < 0) throw std::runtime_error(path + ": truncated or invalid BAM record");
  if (sink) sink->Close();
  sink.reset();
  if (pipeline) {
    for (auto& piece : pipeline->Finish()) pieces->push_back(std::move(piece));
  }
  pieces->push_back(std::move(head));
}

// The fallback for a BAM file that is not coordinate-sorted: every accepted
// tag is held in memory, the tags of each chromosome are sorted by position,
// and they then go through the same rings as the tags of a sorted file, so
// the files written are those of the sorted input. MACS3 also loads every tag
// and sorts it. This holds the whole input (12 bytes a tag); a sorted file
// needs none of it. Standard input cannot be read again and stays refused.
void ReadBamSorted(const std::string& path, const SingleEndStreamParams& params,
                   std::vector<PieceResult>* pieces, std::vector<int32_t>* first_qlen) {
  SamHeader header(nullptr, sam_hdr_destroy);
  SamFile fp = OpenBam(path, &header);
  if (params.threads > 1) hts_set_threads(fp.get(), params.threads);
  SeBamReader reader(fp->fp.bgzf);
  const int n = header->n_targets;
  std::vector<std::vector<SeTag>> tags(n);
  // A chromosome with records is opened, as in a sorted file, even when none
  // of its records is accepted; first holds its first position.
  std::vector<int32_t> first(n, INT32_MAX);
  PieceResult head;
  SeBamRecord r;
  int status;
  while ((status = reader.Next(&r)) == 1) {
    ++head.lines;
    // MACS3 BAMParser.tsize: l_seq of the first ten records of the file as it is.
    if (first_qlen->size() < 10) first_qlen->push_back(r.l_qseq);
    if (r.tid < 0) continue;
    if (r.tid >= n) throw std::runtime_error(path + ": invalid BAM reference ID");
    first[r.tid] = std::min(first[r.tid], r.pos);
    if (r.accept) tags[r.tid].push_back({r.pos, r.five, r.strand});
  }
  if (status < 0) throw std::runtime_error(path + ": truncated or invalid BAM record");
  fp.reset();
  {
    // Chromosomes are sorted in parallel. The order of equal positions does
    // not change the result; the full key keeps the run reproducible.
    std::atomic<int> next(0);
    auto work = [&] {
      for (int t; (t = next++) < n;)
        std::sort(tags[t].begin(), tags[t].end(), [](const SeTag& a, const SeTag& b) {
          return a.start != b.start ? a.start < b.start
                                    : a.five != b.five ? a.five < b.five : a.strand < b.strand;
        });
    };
    std::vector<std::thread> pool;
    for (int w = 1; w < std::min(params.threads, n); ++w) pool.emplace_back(work);
    work();
    for (auto& t : pool) t.join();
  }
  const int workers = params.threads > 1 ? params.threads - 1 : 0;
  std::unique_ptr<ChromPipeline> pipeline(workers ? new ChromPipeline(params, workers) : nullptr);
  std::unique_ptr<TagSink> sink(workers ? nullptr : new TagSink(params, &head));
  for (int t = 0; t < n; ++t) {
    if (first[t] == INT32_MAX) continue;
    const std::string name = header->target_name[t];
    const int64_t len = std::min<int64_t>(header->target_len[t], INT32_MAX);
    if (pipeline)
      pipeline->Begin(name, len);
    else
      sink->Begin(name, len, first[t]);
    for (const SeTag& g : tags[t]) {
      if (pipeline)
        pipeline->Add(g.start, g.five, g.strand);
      else
        sink->Add(g.start, g.five, g.strand, 0);
    }
    std::vector<SeTag>().swap(tags[t]);
  }
  if (sink) sink->Close();
  sink.reset();
  if (pipeline) {
    for (auto& piece : pipeline->Finish()) pieces->push_back(std::move(piece));
  }
  pieces->push_back(std::move(head));
}

// A BED file out of coordinate order (the tagAlign files of the ENCODE
// pipelines are in read-name order): the tags are read in one pass and sorted
// per chromosome, and they then go through the same rings as the tags of a
// sorted file, so the files written are those of the sorted input. MACS also
// loads every tag and sorts it. This holds the whole input (12 bytes a tag); a
// sorted file needs none of it. Standard input cannot be read again and stays
// refused. first_lengths: the lengths of the first ten tags of the file as it
// is, from which MACS takes the tag size.
void ReadBedSorted(const std::string& path, const SingleEndStreamParams& params,
                   std::vector<PieceResult>* pieces, std::vector<int32_t>* first_lengths) {
  std::vector<std::string> names;  // in order of first appearance
  std::unordered_map<std::string, int> index;
  std::vector<std::vector<SeTag>> tags;
  // A chromosome with lines is opened, as in a sorted file, even when none of
  // its tags is counted; first holds its smallest start.
  std::vector<int32_t> first;
  PieceResult head;
  {
    BgzfSource source(path, params.threads);
    std::string chrom;
    int at = -1;
    const char* line;
    size_t n;
    int64_t line_no = 0;
    while (source.Next(&line, &n)) {
      ++line_no;
      BedTag tag;
      const char* why = nullptr;
      const LineKind kind = ParseBedLine(line, n, &tag, &why);
      if (kind == LineKind::skip) continue;
      if (kind == LineKind::error)
        throw std::runtime_error(path + ": " + why + " (line " + std::to_string(line_no) + ")");
      ++head.lines;
      if (at < 0 || chrom.size() != tag.chrom_len ||
          std::memcmp(chrom.data(), tag.chrom, tag.chrom_len)) {
        chrom.assign(tag.chrom, tag.chrom_len);
        auto it = index.find(chrom);
        if (it == index.end()) {
          it = index.emplace(chrom, int(names.size())).first;
          names.push_back(chrom);
          tags.emplace_back();
          first.push_back(INT32_MAX);
        }
        at = it->second;
      }
      const int32_t five = tag.strand ? tag.end : tag.start;
      first[at] = std::min(first[at], tag.start);
      if (five >= 0 && first_lengths->size() < 10) first_lengths->push_back(tag.end - tag.start);
      tags[at].push_back({tag.start, five, tag.strand});
    }
  }
  const int n = int(names.size());
  {
    // Chromosomes are sorted in parallel. The order of equal positions does
    // not change the result; the full key keeps the run reproducible.
    std::atomic<int> next(0);
    auto work = [&] {
      for (int t; (t = next++) < n;)
        std::sort(tags[t].begin(), tags[t].end(), [](const SeTag& a, const SeTag& b) {
          return a.start != b.start ? a.start < b.start
                                    : a.five != b.five ? a.five < b.five : a.strand < b.strand;
        });
    };
    std::vector<std::thread> pool;
    for (int w = 1; w < std::min(params.threads, n); ++w) pool.emplace_back(work);
    work();
    for (auto& t : pool) t.join();
  }
  const int workers = params.threads > 1 ? params.threads - 1 : 0;
  std::unique_ptr<ChromPipeline> pipeline(workers ? new ChromPipeline(params, workers) : nullptr);
  std::unique_ptr<TagSink> sink(workers ? nullptr : new TagSink(params, &head));
  for (int t = 0; t < n; ++t) {
    // BED carries no reference lengths: MACS3 uses INT_MAX.
    if (pipeline)
      pipeline->Begin(names[t], INT32_MAX);
    else
      sink->Begin(names[t], INT32_MAX, first[t]);
    for (const SeTag& g : tags[t]) {
      if (pipeline)
        pipeline->Add(g.start, g.five, g.strand);
      else
        sink->Add(g.start, g.five, g.strand, 0);
    }
    std::vector<SeTag>().swap(tags[t]);
  }
  if (sink) sink->Close();
  sink.reset();
  if (pipeline) {
    for (auto& piece : pipeline->Finish()) pieces->push_back(std::move(piece));
  }
  pieces->push_back(std::move(head));
}

bool ValidParams(const SingleEndStreamParams& params, std::string* error) {
  if (params.extsize < 1 || params.llocal < 1 || params.slocal < 0 || params.cap == 0 ||
      params.cap < -1) {
    *error = "invalid single-end stream parameters";
    return false;
  }
  return true;
}

SingleEndStreamStatus StreamBed(const std::string& path, const SingleEndStreamParams& params,
                                bool inside, SingleEndStream* out, std::string* error,
                                bool* again) {
  *out = SingleEndStream();
  *again = false;
  std::vector<PieceResult> pieces;
  try {
    struct stat st;
    bool cut = false;
    std::vector<LineAt> cuts;
    int fd = -1;
    if (params.threads > 1 && path != "-" && stat(path.c_str(), &st) == 0 && S_ISREG(st.st_mode)) {
      // Only an uncompressed file can be cut by byte offset.
      BGZF* probe = bgzf_open(path.c_str(), "r");
      const bool plain = probe && bgzf_compression(probe) == 0;
      if (probe) bgzf_close(probe);
      if (plain) {
        fd = open(path.c_str(), O_RDONLY);
        if (fd < 0) throw std::runtime_error("failed to open BED input: " + path);
        cut = FindBedCuts(fd, st.st_size, params.threads, inside, &cuts);
      }
    }
    std::unique_ptr<int, void (*)(int*)> fd_guard(fd >= 0 ? &fd : nullptr,
                                                   [](int* f) { close(*f); });
    if (cut) {
      Joints joints;
      if (inside) {
        std::vector<std::string> names;
        for (const auto& c : cuts) names.push_back(c.chrom);
        if (!JointsOf(cuts, names, &joints)) return SingleEndStreamStatus::unsorted;
      }
      std::vector<int64_t> sizes;
      for (size_t i = 0; i < cuts.size(); ++i)
        sizes.push_back((i + 1 < cuts.size() ? cuts[i + 1].offset : st.st_size) - cuts[i].offset);
      out->readers = ReadPieces(cuts.size(), params.threads, sizes, &pieces,
                                [&](size_t i, PieceResult* piece) {
        // The first piece starts at byte 0 so that it sees any header lines.
        RangeSource source(fd, i ? cuts[i].offset : 0,
                           i + 1 < cuts.size() ? cuts[i + 1].offset : st.st_size);
        ReadPiece(source, path, params, piece, inside ? &joints : nullptr);
      });
      if (inside && CapNeedsWholeChromosomes(pieces, params)) {
        *again = true;
        return SingleEndStreamStatus::error;
      }
    } else {
      pieces.resize(1);
      BgzfSource source(path, params.threads);
      ReadPiece(source, path, params, &pieces[0]);
      out->readers = 1;
    }
  } catch (const std::exception& e) {
    *error = e.what();
    return SingleEndStreamStatus::error;
  }
  return Collect(pieces, params, out, error);
}

}  // namespace

SingleEndStreamStatus StreamSingleEndBed(const std::string& path,
                                         const SingleEndStreamParams& params,
                                         SingleEndStream* out, std::string* error) {
  const BamInputRecorder record({path}, out ? &out->tracks : nullptr);
  *out = SingleEndStream();
  if (!ValidParams(params, error)) return SingleEndStreamStatus::error;
  bool again = false;
  SingleEndStreamStatus status = StreamBed(path, params, true, out, error, &again);
  if (again) {
    fprintf(stderr, "[RapidMACS] %s: reads longer than %lld bp next to a reader cut; reading "
                    "again by whole chromosomes so that the duplicate cap stays exact\n",
            path.c_str(), (long long)kGuard);
    status = StreamBed(path, params, false, out, error, &again);
  }
  struct stat st;
  const bool regular = path != "-" && stat(path.c_str(), &st) == 0 && S_ISREG(st.st_mode);
  if (status == SingleEndStreamStatus::unsorted && regular) {
    fprintf(stderr, "[RapidMACS] %s: single-end BED records out of coordinate order; reading "
                    "again and sorting the tags in memory\n", path.c_str());
    *out = SingleEndStream();
    std::vector<PieceResult> pieces;
    std::vector<int32_t> first_lengths;
    try {
      ReadBedSorted(path, params, &pieces, &first_lengths);
    } catch (const std::exception& e) {
      *error = e.what();
      return SingleEndStreamStatus::error;
    }
    status = Collect(pieces, params, out, error);
    out->readers = 1;
    if (status == SingleEndStreamStatus::ok && !first_lengths.empty()) {
      int64_t sum = 0;
      for (int32_t len : first_lengths) sum += len;
      out->tag_size = int32_t(sum / int64_t(first_lengths.size()));
    }
  }
  return status;
}

SingleEndStreamStatus StreamSingleEndBam(const std::string& path,
                                         const SingleEndStreamParams& params,
                                         SingleEndStream* out, std::string* error) {
  const BamInputRecorder record({path}, out ? &out->tracks : nullptr);
  *out = SingleEndStream();
  if (!ValidParams(params, error)) return SingleEndStreamStatus::error;
  std::vector<PieceResult> pieces;
  std::vector<int32_t> first_qlen;
  struct stat st;
  const bool regular = path != "-" && stat(path.c_str(), &st) == 0 && S_ISREG(st.st_mode);
  bool out_of_order = false;  // found before any piece was read
  try {
    SamHeader header(nullptr, sam_hdr_destroy);
    SamFile fp = OpenBam(path, &header);
    const int64_t first = bgzf_tell(fp->fp.bgzf);
    std::vector<BamCut> cuts;
    bool cut = false, indexed = false;
    if (params.threads > 1 && regular) {
      SamIndex index(sam_index_load3(fp.get(), path.c_str(), nullptr, HTS_IDX_SILENT_FAIL),
                     hts_idx_destroy);
      indexed = bool(index);
      cut = indexed ? FindBamCutsIndexed(path, header.get(), index.get(), first, st.st_size,
                                         params.threads, &cuts)
                    : FindBamCutsScan(path, header.get(), first, st.st_size, params.threads, &cuts);
    }
    if (cut) {
      // MACS3 BAMParser.tsize: l_seq of the first ten records of the file.
      {
        BgzfFile bgzf(bgzf_open(path.c_str(), "r"), bgzf_close);
        if (!bgzf || bgzf_seek(bgzf.get(), first, SEEK_SET) < 0)
          throw std::runtime_error(path + ": cannot read the first BAM records");
        SeBamReader reader(bgzf.get());
        SeBamRecord r;
        while (first_qlen.size() < 10 && reader.Next(&r) == 1) first_qlen.push_back(r.l_qseq);
      }
      std::vector<std::string> names;
      // A cut before any placed record names no chromosome and is no joint.
      std::vector<BamCut> placed;
      for (const auto& c : cuts)
        if (c.tid >= 0) {
          placed.push_back(c);
          names.push_back(header->target_name[c.tid]);
        }
      Joints joints;
      if (!placed.empty()) {
        placed.insert(placed.begin(), BamCut{-1, -1, -1});
        names.insert(names.begin(), std::string());
        out_of_order = !JointsOf(placed, names, &joints);
      }
      std::vector<int64_t> sizes;
      for (size_t i = 0; i < cuts.size(); ++i)
        sizes.push_back(((i + 1 < cuts.size() ? cuts[i + 1].offset : st.st_size << 16) -
                         cuts[i].offset) >> 16);
      if (!out_of_order) out->readers = ReadPieces(cuts.size(), params.threads, sizes, &pieces,
                                [&](size_t i, PieceResult* piece) {
        ReadBamPiece(path, header.get(), cuts[i], i + 1 < cuts.size() ? cuts[i + 1].offset : -1,
                     params, &joints, piece);
      });
      bool joint_failure = false;
      for (const auto& piece : pieces) joint_failure |= piece.joint_failure;
      const bool long_reads = CapNeedsWholeChromosomes(pieces, params);
      if (!out_of_order && (joint_failure || long_reads)) {
        fprintf(stderr, "[RapidMACS] %s: %s; reading again with one parser\n", path.c_str(),
                joint_failure ? "a reader cut was not at a record start"
                              : "reads longer than 4096 bp next to a reader cut");
        cut = false;
        pieces.clear();
        first_qlen.clear();
      }
    }
    if (!cut && !out_of_order) {
      // One parser; inflation in the htslib pool, chromosomes to consumers.
      if (params.threads > 1) hts_set_threads(fp.get(), params.threads);
      ReadBamStream(fp.get(), header.get(), path, params, &pieces, &first_qlen);
      out->readers = 1;
    } else if (cut && !out_of_order) {
      fprintf(stderr, "[RapidMACS] %s: %zu %s pieces, %d readers\n", path.c_str(), cuts.size(),
              indexed ? "indexed" : "unindexed", out->readers);
    }
  } catch (const std::exception& e) {
    *error = e.what();
    return SingleEndStreamStatus::error;
  }
  int readers = out->readers;
  SingleEndStreamStatus status =
      out_of_order ? SingleEndStreamStatus::unsorted : Collect(pieces, params, out, error);
  if (status == SingleEndStreamStatus::unsorted && regular) {
    fprintf(stderr, "[RapidMACS] %s: single-end BAM records out of coordinate order; reading "
                    "again and sorting the tags in memory\n", path.c_str());
    *out = SingleEndStream();
    pieces.clear();
    first_qlen.clear();
    try {
      ReadBamSorted(path, params, &pieces, &first_qlen);
    } catch (const std::exception& e) {
      *error = e.what();
      return SingleEndStreamStatus::error;
    }
    readers = 1;
    status = Collect(pieces, params, out, error);
  }
  out->readers = readers;
  if (status == SingleEndStreamStatus::ok && !first_qlen.empty()) {
    double sum = 0;
    for (int32_t q : first_qlen) sum += q;
    out->tag_size = int32_t(sum / double(first_qlen.size()));
  }
  return status;
}

}  // namespace peaks
}  // namespace chromap
