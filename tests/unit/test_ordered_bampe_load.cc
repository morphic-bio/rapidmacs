// The ring-ordered single-thread BAMPE reader must return exactly what the
// collect-then-sort reader returns (RAPIDMACS_SORT_FRAGMENTS=1): fragments,
// order, max_end and statistics, for any record order and any duplicate cap.
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <memory>
#include <string>
#include <vector>

#include <unistd.h>

#include <htslib/kstring.h>
#include <htslib/sam.h>

#include "rapidmacs/fragment_input.h"
#include "rapidmacs/bampe_stream.h"

using namespace chromap::peaks;

static uint64_t g = 0xdeadbeefcafef00dULL;
static uint32_t Rnd() {
  g = g * 6364136223846793005ULL + 1442695040888963407ULL;
  return static_cast<uint32_t>(g >> 33);
}
static int Between(int lo, int hi) { return lo + static_cast<int>(Rnd() % (hi - lo + 1)); }

struct R { int tid, pos, mpos, isize, flag; };

static bool Write(const std::string& path, const std::vector<R>& rs) {
  sam_hdr_t* h = sam_hdr_parse(0, "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chrB\tLN:60000\n@SQ\tSN:chrA\tLN:40000\n@SQ\tSN:chrOne\tLN:900\n");
  samFile* fp = sam_open(path.c_str(), "wb");
  bool ok = sam_hdr_write(fp, h) == 0;
  int n = 0;
  for (const R& r : rs) {
    bam1_t* b = bam_init1();
    kstring_t ks = {0, 0, nullptr};
    ksprintf(&ks, "r%d\t%d\t%s\t%d\t60\t40M\t=\t%d\t%d\t*\t*", n++, r.flag,
             h->target_name[r.tid], r.pos + 1, r.mpos + 1, r.isize);
    if (sam_parse1(&ks, h, b) < 0 || sam_write1(fp, h, b) < 0) ok = false;
    free(ks.s);
    bam_destroy1(b);
  }
  sam_close(fp);
  sam_hdr_destroy(h);
  return ok;
}

static bool Same(const std::vector<ChromFragments>& a, const std::vector<ChromFragments>& b) {
  if (a.size() != b.size()) return false;
  for (size_t i = 0; i < a.size(); ++i) {
    if (a[i].name != b[i].name || a[i].max_end != b[i].max_end ||
        a[i].reference_length != b[i].reference_length || a[i].frags.size() != b[i].frags.size())
      return false;
    for (size_t j = 0; j < a[i].frags.size(); ++j) {
      const Fragment &x = a[i].frags[j], &y = b[i].frags[j];
      if (x.start != y.start || x.end != y.end || x.count != y.count) return false;
    }
  }
  return true;
}

// Compare the live depth changes and sparse corrections, including a long pair in both
// orientations and a short pair with a far-behind mate/inconsistent TLEN.
static bool CheckStreamCounts(const std::string& path) {
  const int f1 = 1 | 2 | 64;
  std::vector<R> rows{{0,0,6000,12000,f1}, {0,0,30,100,f1}, {0,0,30,100,f1},
                      {0,30,0,-100,f1}, {0,100,4095,4096,f1},
                      {0,6000,0,-12000,f1}, {0,7000,0,-100,f1},
                      {0,9000,9400,500,f1}, {1,0,30,55,f1}};
  for (int cap : {-1, 1, 2, 3}) {
    if (!Write(path, rows)) return false;
    std::vector<ChromFragments> expected;
    FragmentInputStats ref;
    setenv("RAPIDMACS_SORT_FRAGMENTS", "1", 1);
    const bool loaded = LoadFragmentsFromBampe(path, &expected, &ref, 1, cap);
    unsetenv("RAPIDMACS_SORT_FRAGMENTS");
    if (!loaded) return false;
    for (bool control : {false,true}) {
      BamStreamTracks data;
      std::string error;
      BamWindowParams windows;
      windows.control = control;
      windows.d = 55;
      if (StreamBamTracks(path, 1, cap, windows, &data, &error) != BamStreamResult::ok ||
          data.stats.fragments_retained != ref.fragments_retained ||
          data.stats.fragment_bp_parsed != ref.fragment_bp_parsed)
        return false;
      int64_t total_bp = 0;
      for (const auto& ch : expected) {
        if (ch.frags.empty()) continue;
        std::map<int32_t,std::pair<int,int>> counts;
        for (const auto& f : ch.frags) {
          ++counts[f.start].first;
          ++counts[f.end].second;
          total_bp += f.end - f.start;
        }
        const auto& chrom = data.chroms.at(ch.name);
        std::map<int32_t, int64_t> actual, target;
        const auto& c = chrom.curves[0];
        const auto& side = chrom.corrections[0];
        for (const auto* curve : {&c, &side}) {
          BamDepthCurve::Cursor cursor(*curve);
          int32_t pos;
          int64_t delta;
          while (cursor.Next(&pos, &delta)) actual[pos] += delta;
        }
        for (const auto& kv : counts) {
          if (control) {
            const auto weight = kv.second.first + kv.second.second;
            target[std::max(0, kv.first - windows.d / 2)] += weight;
            target[std::min(ch.reference_length, kv.first + windows.d / 2)] -= weight;
          } else
            target[kv.first] += kv.second.first - kv.second.second;
        }
        for (const auto& kv : target)
          if (actual[kv.first] != kv.second) return false;
        for (const auto& kv : actual)
          if (target[kv.first] != kv.second) return false;
      }
      if (data.retained_bp != total_bp) return false;
    }
  }
  rows.push_back(rows.front());
  BamStreamTracks data;
  std::string error;
  BamWindowParams windows;
  if (!Write(path, rows) ||
      StreamBamTracks(path, 1, 1, windows, &data, &error) != BamStreamResult::unsorted)
    return false;
  // The middle record reuses the exact pair-history slot for start 100.
  rows = {{0, 100, 130, 40, f1}, {0, 8292, 8322, 40, f1}, {0, 10000, 100, -40, f1}};
  if (!Write(path, rows)) return false;
  for (int threads : {1, 8}) {
    if (StreamBamTracks(path, threads, 1, windows, &data, &error) != BamStreamResult::error ||
        error.find(path) == std::string::npos || error.find("chr") == std::string::npos ||
        error.find("fragment [100,140)") == std::string::npos ||
        error.find("duplicate cap 1") == std::string::npos)
      return false;
    if (StreamBamTracks(path, threads, -1, windows, &data, &error) != BamStreamResult::ok ||
        data.stats.fragments_retained != 3)
      return false;
  }
  return true;
}

// The index splits reads from one chromosome into disjoint physical ranges.
static bool CheckIndexedJoints(const std::string& path) {
  const int f1 = 1 | 2 | 64;
  std::vector<R> rows;
  for (int p = 0; p < 59000; p += 2) {
    const int start = (p / 35) * 35;
    rows.push_back({0, p, start, 128, f1});
    if (p % 970 == 0) rows.push_back({0, p, start, 5000, f1});
  }
  if (!Write(path, rows) || sam_index_build(path.c_str(), 0)) return false;
  for (int cap : {-1, 1, 3}) {
    for (bool control : {false, true}) {
      BamWindowParams params;
      params.control = control;
      params.d = 128;
      params.treatment_local = !control;
      BamStreamTracks serial, parallel;
      std::string err;
      if (StreamBamTracks(path, 1, cap, params, &serial, &err) != BamStreamResult::ok ||
          StreamBamTracks(path, 8, cap, params, &parallel, &err) != BamStreamResult::ok ||
          !parallel.joint_pairs || !parallel.shared_edge_pairs ||
          parallel.retained_bp != serial.retained_bp ||
          parallel.stats.fragments_retained != serial.stats.fragments_retained ||
          parallel.stats.records_read != int64_t(rows.size()))
        return false;
      auto changes = [](const BamChromRuns& c, size_t field) {
        std::map<int32_t, int64_t> events;
        auto add = [&](const BamDepthCurve& curve) {
          BamDepthCurve::Cursor it(curve);
          int32_t p;
          int64_t d;
          while (it.Next(&p, &d)) events[p] += d;
        };
        add(c.curves[field]);
        add(c.corrections[field]);
        for (const auto& piece : c.pieces) {
          add(piece->curves[field]);
          add(piece->corrections[field]);
        }
        for (auto it = events.begin(); it != events.end();) {
          if (!it->second)
            it = events.erase(it);
          else
            ++it;
        }
        return events;
      };
      const auto &a = serial.chroms.at("chrB"), &b = parallel.chroms.at("chrB");
      for (size_t k = 0; k < a.fields; ++k)
        if (changes(a, k) != changes(b, k)) return false;
    }
  }
  unlink((path + ".bai").c_str());
  return true;
}

int main() {
  {
    BamDepthCurve curve;
    const int32_t pos[] = {INT32_MIN, -63, -49, -34, -18, 0, 32, 33, INT32_MAX};
    const int64_t delta[] = {1, -1, 7, -8, 8, -2, INT64_MAX, INT64_MIN, -31};
    const size_t n = sizeof(delta) / sizeof(delta[0]);
    for (size_t i = 0; i < n; ++i) curve.Append(pos[i], delta[i]);
    BamDepthCurve::Cursor cursor(curve);
    int32_t p;
    int64_t d;
    for (size_t i = 0; i < n; ++i) {
      if (!cursor.Next(&p, &d) || p != pos[i] || d != delta[i]) return 1;
    }
    if (cursor.Next(&p, &d)) return 1;
  }
  char tmpl[] = "/tmp/orderedXXXXXX";
  if (!mkdtemp(tmpl)) return 2;
  const std::string path = std::string(tmpl) + "/t.bam";
  if (!CheckStreamCounts(path)) { std::cerr << "stream endpoint mismatch\n"; return 1; }
  if (!CheckIndexedJoints(path)) {
    std::cerr << "indexed joint mismatch\n";
    return 1;
  }
  int bad = 0, cases = 0, streamed = 0;
  const int F1 = 1 | 2 | 64, F2 = 1 | 2 | 128;
  for (int iter = 0; iter < 120; ++iter) {
    std::vector<R> rs;
    const int mode = iter % 6;  // 0,1,2 sorted; 3 shuffled; 4 chromosome reappears; 5 tiny
    const int distinct = (iter % 2) ? 40 : 4000;      // few distinct starts => many duplicates
    const int maxlen = (iter % 3 == 0) ? 7000 : 400;  // beyond the 4096 wait sometimes
    for (int tid = 0; tid < 3; ++tid) {
      const int n = (mode == 5 || tid == 2) ? 1 : Between(50, 700);
      for (int i = 0; i < n; ++i) {
        const int start = Between(0, distinct) * (tid == 0 ? 11 : 5);
        const int len = 1 + (Rnd() % 4 == 0 ? Between(0, 3) : Between(0, maxlen));
        const bool left = Rnd() % 2;
        const int rev = left ? 0 : 16;
        const int other = start + len > 40 ? start + len - 40 : start;  // right mate's pos
        const int pos1 = left ? start : other;
        // read1 on the right: its pos is the right mate's, mpos is the start.
        rs.push_back({tid, pos1, left ? other : start, left ? len : -len, F1 | rev});
        rs.push_back({tid, left ? other : start, pos1, left ? -len : len, F2});
      }
    }
    if (mode == 3) {
      for (size_t i = rs.size(); i > 1; --i) std::swap(rs[i - 1], rs[Rnd() % i]);
    } else if (mode == 4) {
      std::stable_sort(rs.begin(), rs.end(), [](const R& a, const R& b) { return a.pos < b.pos; });
      std::stable_sort(rs.begin(), rs.end(), [](const R& a, const R& b) { return (a.tid == 1) < (b.tid == 1); });
      // chromosome 1 first then the others, then a stray record for chromosome 1 again
      rs.push_back(rs.front());
    } else {
      std::stable_sort(rs.begin(), rs.end(), [](const R& a, const R& b) {
        return a.tid != b.tid ? a.tid < b.tid : a.pos < b.pos; });
    }
    for (R& r : rs) { if (r.pos < 0) r.pos = 0; if (r.mpos < 0) r.mpos = 0; }
    if (!Write(path, rs)) { std::cerr << "write failed\n"; return 2; }
    for (int cap : {-1, 1, 3}) {
      std::vector<ChromFragments> a, b;
      FragmentInputStats sa, sb;
      setenv("RAPIDMACS_SORT_FRAGMENTS", "1", 1);
      const bool oka = LoadFragmentsFromBampe(path, &a, &sa, 1, cap);
      unsetenv("RAPIDMACS_SORT_FRAGMENTS");
      const bool okb = LoadFragmentsFromBampe(path, &b, &sb, 1, cap);
      ++cases;
      const bool same_stats = sa.records_read == sb.records_read && sa.fragments_parsed == sb.fragments_parsed &&
          sa.fragment_bp_parsed == sb.fragment_bp_parsed && sa.fragments_retained == sb.fragments_retained &&
          sa.duplicates_removed == sb.duplicates_removed && sa.records_skipped == sb.records_skipped;
      // The pull stream itself: same fragments as the sort reader whenever it
      // does not report an ordering violation.
      {
        std::unique_ptr<BampeOrderedIterator> it = OpenBampeOrderedIterator(path, cap);
        std::vector<ChromFragments> c(it->ChromNames().size());
        for (size_t k = 0; k < c.size(); ++k) c[k].name = it->ChromNames()[k];
        macs3::FragmentRecord r;
        int32_t last_chrom = -1, last_start = -1, last_end = -1;
        bool order_ok = true;
        while (it->Next(&r)) {
          if (r.chrom_id < last_chrom || (r.chrom_id == last_chrom && (r.start < last_start ||
              (r.start == last_start && r.end < last_end)))) order_ok = false;
          last_chrom = r.chrom_id; last_start = r.start; last_end = r.end;
          Fragment f; f.start = r.start; f.end = r.end; f.count = 1;
          c[r.chrom_id].frags.push_back(f);
        }
        if (!order_ok) { ++bad; std::cerr << "stream out of order iter " << iter << "\n"; }
        if (it->Error().empty()) {
          std::vector<ChromFragments> nz;
          for (auto& x : c) if (!x.frags.empty()) nz.push_back(x);
          std::sort(nz.begin(), nz.end(), [](const ChromFragments& x, const ChromFragments& y) { return x.name < y.name; });
          bool eq = nz.size() == a.size();
          for (size_t k = 0; eq && k < nz.size(); ++k) {
            eq = nz[k].frags.size() == a[k].frags.size();
            for (size_t j = 0; eq && j < nz[k].frags.size(); ++j)
              eq = nz[k].frags[j].start == a[k].frags[j].start && nz[k].frags[j].end == a[k].frags[j].end;
          }
          if (!eq || it->Stats().duplicates_removed != sa.duplicates_removed) {
            ++bad; std::cerr << "stream differs iter " << iter << " cap " << cap << "\n";
          }
          ++streamed;
        } else if (!it->OrderViolation()) {
          ++bad; std::cerr << "unexpected stream error: " << it->Error() << "\n";
        }
      }
      if (oka != okb || (oka && (!Same(a, b) || !same_stats))) {
        ++bad;
        std::cerr << "FAIL iter " << iter << " mode " << mode << " cap " << cap << "\n";
      }
    }
  }
  unlink(path.c_str());
  rmdir(tmpl);
  if (bad) { std::cerr << "FAIL: " << bad << " of " << cases << "\n"; return 1; }
  if (streamed < cases / 4) { std::cerr << "FAIL: stream accepted too few cases: " << streamed << "\n"; return 1; }
  std::cout << "PASS test_ordered_bampe_load (" << cases << " cases, " << streamed << " streamed without fallback)\n";
  return 0;
}
