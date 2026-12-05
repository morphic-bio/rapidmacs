// Compare pre-cap file totals and cross-file duplicate capping with and without indexes.
#include "rapidmacs/bampe_stream.h"
#include "../../src/bam_depth_runs.h"
#include <htslib/sam.h>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <map>
#include <random>
#include <unistd.h>

using namespace chromap::peaks;

static void Write(const std::string& path, const std::string& refs,
                  const std::vector<std::string>& records) {
  const std::string text = "@HD\tVN:1.6\tSO:coordinate\n" + refs;
  sam_hdr_t* header = sam_hdr_parse(text.size(), text.c_str());
  samFile* file = sam_open(path.c_str(), "wb");
  assert(header && file && sam_hdr_write(file, header) == 0);
  bam1_t* record = bam_init1();
  for (const auto& row : records) {
    kstring_t line = {0, 0, nullptr};
    assert(kputs(row.c_str(), &line) >= 0 && sam_parse1(&line, header, record) >= 0);
    assert(sam_write1(file, header, record) >= 0);
    free(line.s);
  }
  bam_destroy1(record);
  sam_hdr_destroy(header);
  assert(sam_close(file) == 0);
}

static std::string Pair(const std::string& chr, int pos, int length) {
  return "q\t99\t" + chr + "\t" + std::to_string(pos) + "\t60\t1M\t=\t" +
         std::to_string(pos+length-1) + "\t" + std::to_string(length) + "\tA\tI";
}

// Compare the complete encoded control curves across repeated block reuse
// and a partial last block, including configurations with fewer local windows.
static void CheckControlWindows(const std::vector<std::string>& paths, bool odd = false) {
  BamWindowParams params;
  params.control = true;
  params.d = 60 + odd;
  params.fragment_windows = odd;
  for (int windows = 1; windows <= 3; ++windows) {
    params.slocal = windows >= 2 ? 1000 + odd : 0;
    params.llocal = windows == 3 ? 10000 + odd : 0;
    std::vector<BamFragmentTotals> totals;
    std::string error;
    BamStreamTracks serial;
    assert(StreamPooledBamTracks(paths, 1, 1, params, &serial, &totals, &error));
    for (int threads : {8, 24}) {
      BamStreamTracks parallel;
      assert(StreamPooledBamTracks(paths, threads, 1, params, &parallel, &totals, &error));
      const auto& expected = serial.chroms.at("chrS");
      const auto& actual = parallel.chroms.at("chrS");
      assert(actual.fields == size_t(windows) && actual.fields == expected.fields);
      assert(parallel.released_coordinates == serial.released_coordinates);
      assert(parallel.released_coordinates > 4 * 1024);
      for (size_t i = 0; i < actual.fields; ++i) {
        const auto& a = actual.curves[i];
        const auto& e = expected.curves[i];
        assert(a.encoded_pos == e.encoded_pos && a.touched == e.touched);
        assert(a.first == e.first && a.last == e.last && a.changes == e.changes);
        assert(a.bytes.size() == e.bytes.size() && e.bytes.size() > 0);
        BamRunBytes::Reader ar(a.bytes), er(e.bytes);
        for (size_t j = 0; j < e.bytes.size(); ++j) assert(ar.Get() == er.Get());
      }
    }
  }
}

static void CheckSparseCuts(const std::vector<std::string>& paths) {
  // Each island fits inside one index bin. All planner grid points fall in
  // gaps, so the planner needs the suffix lookup to reach the later islands.
  for (const auto& path : paths) {
    std::vector<std::string> rows;
    for (int start : {262145, 524289, 786433, 983041})
      for (int i = 0; i < 4096; ++i)
        rows.push_back(Pair("chrS", start + i, 60 + i % 7));
    Write(path, "@SQ\tSN:chrS\tLN:1048576\n", rows);
  }
  CheckControlWindows(paths);
  BamWindowParams params;
  BamStreamTracks plain;
  std::vector<BamFragmentTotals> totals;
  std::string error;
  assert(StreamPooledBamTracks(paths, 8, 1, params, &plain, &totals, &error));
  assert(plain.stats.fragments_retained == 4 * 4096);
  for (int min_shift : {0, 14}) {  // BAI, then CSI
    for (const auto& path : paths) assert(sam_index_build(path.c_str(), min_shift) == 0);
    BamStreamTracks indexed;
    std::vector<BamFragmentTotals> indexed_totals;
    assert(StreamPooledBamTracks(paths, 8, 1, params, &indexed, &indexed_totals, &error));
    assert(indexed.stats.fragments_retained == plain.stats.fragments_retained);
    assert(indexed.retained_bp == plain.retained_bp);
    for (size_t i = 0; i < paths.size(); ++i) {
      assert(indexed_totals.at(i).count == totals.at(i).count);
      assert(indexed_totals.at(i).bases == totals.at(i).bases);
    }
    const auto& chrom = indexed.chroms.at("chrS");
    assert(!chrom.pieces.empty());
    BamDepthRuns expected(plain.chroms.at("chrS"), 0), observed(chrom, 0);
    int32_t pos, indexed_pos;
    int64_t depth, indexed_depth;
    while (expected.NextRaw(&pos, &depth)) {
      assert(observed.NextRaw(&indexed_pos, &indexed_depth));
      assert(pos == indexed_pos && depth == indexed_depth);
    }
    assert(!observed.NextRaw(&indexed_pos, &indexed_depth));
    for (const auto& path : paths) unlink((path + (min_shift ? ".csi" : ".bai")).c_str());
  }
  for (const auto& path : paths) unlink(path.c_str());
}

static void CheckReadAheadFailure(const std::string& a, const std::string& b) {
  const std::string refs = "@SQ\tSN:chrA\tLN:100000\n";
  std::vector<std::string> rows;
  for (int p = 1; p <= 20000; ++p) rows.push_back(Pair("chrA", p, 50));
  Write(b, refs, rows);
  rows.resize(4500);
  rows.push_back(Pair("chrA", 100, 50));
  Write(a, refs, rows);
  BamWindowParams params;
  BamStreamTracks out;
  std::vector<BamFragmentTotals> totals;
  for (int threads : {1, 8, 24}) {
    std::string error;
    assert(!StreamPooledBamTracks({a,b}, threads, 1, params, &out, &totals, &error));
    assert(error == a + ": BAM records out of coordinate order while pooling");
  }
  // The parser can already see the bad fourth row in a. The merge encounters
  // b's expired duplicate before it consumes a's third row.
  Write(a, refs, {Pair("chrA", 100, 100), Pair("chrA", 8292, 100),
                  Pair("chrA", 9000, 100), Pair("chrA", 8000, 100)});
  Write(b, refs, {"late\t99\tchrA\t8292\t60\t1M\t=\t100\t100\tA\tI"});
  for (int threads : {1, 8, 24}) {
    std::string error;
    assert(!StreamPooledBamTracks({a,b}, threads, 1, params, &out, &totals, &error));
    assert(error == b + " (chrA): cannot apply duplicate cap 1 exactly: read POS 8292, "
                        "fragment [99,199) is behind retained pair history");
  }
  unlink(a.c_str());
  unlink(b.c_str());
}

int main() {
  char tmp[] = "/tmp/rapidmacs-pooled-test-XXXXXX";
  assert(mkdtemp(tmp));
  const std::string a = std::string(tmp)+"/a.bam", b = std::string(tmp)+"/b.bam";
  const std::string chr_a = "@SQ\tSN:chrA\tLN:10000\n", chr_b = "@SQ\tSN:chrB\tLN:10000\n";
  const auto shared = Pair("chrB", 100, 100);
  Write(a, chr_b, {shared, shared, shared, Pair("chrB", 900, 300)});
  Write(b, chr_a+chr_b, {Pair("chrA", 200, 500), shared, "u\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*"});
  BamWindowParams params;
  BamStreamTracks out;
  std::vector<BamFragmentTotals> totals;
  std::string error;
  for (bool indexed : {false, true}) {
    if (indexed) {
      assert(sam_index_build(a.c_str(), 0) == 0);
      assert(sam_index_build(b.c_str(), 0) == 0);
    }
    for (int t : {1, 4}) for (int cap : {1, 3, -1}) for (bool reverse : {false, true}) {
      std::vector<std::string> paths = reverse ? std::vector<std::string>{b,a} :
                                                std::vector<std::string>{a,b};
      assert(StreamPooledBamTracks(paths, t, cap, params, &out, &totals, &error));
      assert(totals.size() == 2 && totals[reverse].count == 4 && totals[!reverse].count == 2);
      assert(totals[0].bases == 600 && totals[1].bases == 600);
      assert(out.stats.records_read == 7 && out.stats.records_skipped == 1);
      assert(out.stats.fragments_parsed == 6 && out.stats.fragment_bp_parsed == 1200);
      const int copies = cap == -1 ? 4 : cap;
      assert(out.stats.fragments_retained == 2 + copies && out.retained_bp == 800 + 100*copies);
      assert(out.chroms.size() == 2);
    }
  }
  unlink((a+".bai").c_str());
  unlink((b+".bai").c_str());
  // A reference that starts with an unmapped mate placed at its partner: the
  // indexed start of chrB can follow it, so the piece before reads it.
  const std::string placed = "m\t165\tchrB\t50\t0\t*\t=\t50\t0\tA\tI";
  Write(a, chr_a+chr_b, {Pair("chrA", 300, 100), placed, Pair("chrB", 50, 200), shared});
  Write(b, chr_a+chr_b, {Pair("chrA", 300, 100), shared});
  BamStreamTracks plain;
  assert(StreamPooledBamTracks({a,b}, 4, 1, params, &plain, &totals, &error));
  assert(sam_index_build(a.c_str(), 0) == 0);
  assert(sam_index_build(b.c_str(), 0) == 0);
  for (int t : {1, 4}) {
    assert(StreamPooledBamTracks({a,b}, t, 1, params, &out, &totals, &error));
    assert(out.stats.fragments_parsed == plain.stats.fragments_parsed && out.stats.fragments_parsed == 5);
    assert(out.stats.fragments_retained == plain.stats.fragments_retained && out.stats.fragments_retained == 3);
  }
  unlink((a+".bai").c_str());
  unlink((b+".bai").c_str());
  Write(a, chr_b, {Pair("chrB", 900, 300), shared});
  assert(!StreamPooledBamTracks({a,b}, 2, 1, params, &out, &totals, &error));
  assert(error.find(a) != std::string::npos && error.find("out of coordinate order") != std::string::npos);
  // A late read has a short TLEN but a read position far beyond its mate.
  // Before a slot is reused, even a spilled pair still has its exact count.
  std::vector<std::string> pile;
  for (int len = 1; len <= 100; ++len) pile.push_back(Pair("chrB", 100, len));
  const std::string late = "late\t99\tchrB\t9000\t60\t1M\t=\t100\t100\tA\tI";
  const auto long_pair = Pair("chrB", 100, 6000);
  pile.push_back(long_pair);
  pile.push_back(late);
  Write(a, chr_b, pile);
  Write(b, chr_b, {long_pair});
  for (int threads : {1, 24}) {
    for (int cap : {1, 3, -1}) {
      assert(StreamPooledBamTracks({a,b}, threads, cap, params, &out, &totals, &error));
      // Rejected copies still count as long or late before capping.
      assert(out.late_pairs == 1 && out.long_pairs == 2);
      assert(out.stats.fragments_retained == (cap == 1 ? 101 : 103));
      assert(out.retained_bp == 5050 + (cap == 1 ? 6000 : 12100));
    }
  }
  // At one read POS the first file retires slot 99 before the second file's
  // late read arrives. Reversing the files reverses that order.
  const std::string c = std::string(tmp) + "/c.bam";
  Write(a, chr_b, {Pair("chrB", 100, 100), Pair("chrB", 8292, 100)});
  Write(b, chr_b, {"late\t99\tchrB\t8292\t60\t1M\t=\t100\t100\tA\tI"});
  Write(c, chr_b, {Pair("chrB", 8292, 200)});
  for (bool indexed : {false, true}) {
    if (indexed)
      for (const auto& file : {a,b,c}) assert(sam_index_build(file.c_str(), 0) == 0);
    for (int threads : {1, 8, 24}) {
      assert(!StreamPooledBamTracks({a,b,c}, threads, 1, params, &out, &totals, &error));
      assert(error == b + " (chrB): cannot apply duplicate cap 1 exactly: read POS 8292, "
                          "fragment [99,199) is behind retained pair history");
      assert(StreamPooledBamTracks({b,a,c}, threads, 1, params, &out, &totals, &error));
      assert(out.stats.fragments_retained == 3);
      assert(StreamPooledBamTracks({a,b,c}, threads, -1, params, &out, &totals, &error));
      assert(out.stats.fragments_retained == 4);
    }
  }
  for (const auto& file : {a,b,c}) unlink((file+".bai").c_str());
  // Interleave shared pairs across five BAMs. Check the actual emitted
  // treatment depth changes against an independent per-pair map.
  const std::vector<std::string> paths = {a, b, c, std::string(tmp)+"/d.bam",
                                          std::string(tmp)+"/e.bam"};
  std::mt19937 random(101);
  std::map<std::pair<int, int>, int> counts;
  for (const auto& path : paths) {
    std::vector<std::string> rows;
    for (int pos = 100; pos <= 120; ++pos) {
      for (int copy = 0; copy < 180; ++copy) {
        const int length = 1 + random() % 160;
        rows.push_back(Pair("chrB", pos, length));
        ++counts[{pos - 1, pos - 1 + length}];
      }
    }
    Write(path, chr_b, rows);
  }
  for (bool indexed : {false, true}) {
    if (indexed)
      for (const auto& path : paths) assert(sam_index_build(path.c_str(), 0) == 0);
    for (int threads : {1, 24}) {
      // The indexed parallel reader represents its interior with multiple pieces.
      if (indexed && threads > 1) continue;
      for (int cap : {1, 3, -1}) {
        assert(StreamPooledBamTracks(paths, threads, cap, params, &out, &totals, &error));
        int64_t retained = 0;
        std::map<int, int64_t> changes;
        for (const auto& pair : counts) {
          const int copies = cap > 0 ? std::min(cap, pair.second) : pair.second;
          changes[pair.first.first] += copies;
          changes[pair.first.second] -= copies;
          retained += copies;
        }
        assert(out.stats.fragments_retained == retained);
        const auto& chrom = out.chroms.at("chrB");
        assert(chrom.pieces.empty() && !chrom.corrections[0].changes);
        BamDepthCurve::Cursor curve(chrom.curves[0]);
        int32_t pos;
        int64_t delta;
        for (const auto& change : changes) {
          if (!change.second) continue;
          assert(curve.Next(&pos, &delta) && pos == change.first && delta == change.second);
        }
        assert(!curve.Next(&pos, &delta));
      }
    }
  }
  for (const auto& path : paths) {
    unlink((path+".bai").c_str());
    unlink(path.c_str());
  }
  // Compare clipped events, coincident opens and closes and an empty tile
  // between islands. Several islands sit astride a core or halo boundary.
  std::vector<std::string> edges;
  std::vector<int> centers = {1, 121072, 131072, 141072};
  for (int tile = 3; tile <= 16; ++tile) centers.push_back(tile * 131072);
  centers.push_back(2103000);
  centers.push_back(2200000);
  for (int center : centers)
    for (int i = 0; i < 1900; ++i)
      edges.push_back(Pair("chrS", center + i, 60 + i % 2));
  for (const auto& path : {a, b}) Write(path, "@SQ\tSN:chrS\tLN:2097152\n", edges);
  CheckControlWindows({a,b});
  CheckControlWindows({a,b}, true);
  CheckSparseCuts({a, b});
  CheckReadAheadFailure(a, b);
  rmdir(tmp);
  std::cout << "PASS pooled BAM file order, missing references, shared caps, counts, a placed unmapped mate first and unsorted error\n";
}
