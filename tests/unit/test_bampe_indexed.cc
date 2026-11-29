// Index-driven parallel BAMPE reading must reproduce the sequential reader
// exactly: same fragments, same per-chromosome order, same statistics.
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

#include <unistd.h>

#include <htslib/sam.h>

#include "rapidmacs/fragment_input.h"

using namespace chromap::peaks;

namespace {

bool g_ok = true;
void Check(bool c, const std::string& m) {
  if (!c) {
    std::cerr << "FAIL: " << m << "\n";
    g_ok = false;
  }
}

bool SameStats(const FragmentInputStats& a, const FragmentInputStats& b) {
  return a.records_read == b.records_read &&
         a.fragments_parsed == b.fragments_parsed &&
         a.fragment_bp_parsed == b.fragment_bp_parsed &&
         a.fragments_retained == b.fragments_retained &&
         a.duplicates_removed == b.duplicates_removed &&
         a.records_skipped == b.records_skipped;
}

bool SameChroms(const std::vector<ChromFragments>& a,
                const std::vector<ChromFragments>& b) {
  if (a.size() != b.size()) return false;
  for (size_t i = 0; i < a.size(); ++i) {
    if (a[i].name != b[i].name || a[i].max_end != b[i].max_end ||
        a[i].reference_length != b[i].reference_length ||
        a[i].frags.size() != b[i].frags.size()) {
      return false;
    }
    for (size_t j = 0; j < a[i].frags.size(); ++j) {
      const Fragment& x = a[i].frags[j];
      const Fragment& y = b[i].frags[j];
      if (x.start != y.start || x.end != y.end || x.count != y.count) {
        return false;
      }
    }
  }
  return true;
}

// Compare sequential and indexed results for one BAM at several region sizes
// and thread counts. `min_index` selects .bai (0) or .csi (14).
void Compare(const std::string& bam, int max_dup, const std::string& label,
             const std::vector<int64_t>& regions, const std::vector<int>& threads) {
  std::vector<std::vector<ChromFragments>> ref;
  std::vector<FragmentInputStats> ref_st;
  BampeReadOptions seq;
  seq.allow_indexed = false;
  Check(LoadFragmentsFromBampeFiles({bam}, &ref, &ref_st, 1, max_dup, &seq),
        label + ": sequential load");
  for (int64_t r : regions) {
    for (int t : threads) {
      std::vector<std::vector<ChromFragments>> got;
      std::vector<FragmentInputStats> got_st;
      std::vector<char> used;
      BampeReadOptions o;
      o.region_bp = r;
      o.used_index_out = &used;
      const std::string tag = label + " region=" + std::to_string(r) +
                              " threads=" + std::to_string(t);
      Check(LoadFragmentsFromBampeFiles({bam}, &got, &got_st, t, max_dup, &o),
            tag + ": indexed load");
      Check(!used.empty() && used[0] == 1, tag + ": index was used");
      Check(SameChroms(ref[0], got[0]), tag + ": fragments differ");
      Check(SameStats(ref_st[0], got_st[0]), tag + ": stats differ");
    }
  }
}

// Writes a small coordinate-sorted BAM that exercises boundaries, mates on
// other windows/chromosomes, unmapped placed and unplaced records, read 2,
// duplicates and flag rejections, then indexes it (bai or csi).
std::string MakeSynthetic(const std::string& dir, int csi) {
  const std::string path = dir + (csi ? "/syn_csi.bam" : "/syn_bai.bam");
  sam_hdr_t* h = sam_hdr_parse(
      0,
      "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chrB\tLN:5000\n@SQ\tSN:chrA\tLN:3000\n"
      "@SQ\tSN:chrEmpty\tLN:100\n@SQ\tSN:chrC\tLN:900\n");
  samFile* fp = sam_open(path.c_str(), "wb");
  if (sam_hdr_write(fp, h) != 0) g_ok = false;
  struct R {
    int tid, pos, mtid, mpos, isize, flag;
  };
  std::vector<R> rs;
  const int F1 = 1 | 2 | 64;      // paired, proper, read1
  const int F2 = 1 | 2 | 128;     // read2
  // chrB (tid 0): spans many small windows; mates both before/after.
  for (int i = 0; i < 400; ++i) {
    const int pos = 3 + i * 11;
    rs.push_back({0, pos, 0, pos + 40, 90 + (i % 7), F1});
    rs.push_back({0, pos + 40, 0, pos, -(90 + (i % 7)), F2});
  }
  // read1 downstream of its mate: fragment starts at the mate (earlier window)
  for (int i = 0; i < 50; ++i) rs.push_back({0, 2000 + i * 13, 0, 1900 + i, 150, F1 | 16});
  // exact duplicates (same start/end)
  for (int i = 0; i < 6; ++i) rs.push_back({0, 1000, 0, 1050, 120, F1 | 1024});
  // records at likely window edges
  for (int p : {0, 1, 99, 100, 101, 999, 1000, 1001, 4999})
    rs.push_back({0, p, 0, p, 60, F1});
  // rejected flags
  rs.push_back({0, 500, 0, 520, 80, F1 | 4});      // unmapped
  rs.push_back({0, 501, 0, 520, 80, F1 | 8});      // mate unmapped
  rs.push_back({0, 502, 0, 520, 80, F1 | 256});    // secondary
  rs.push_back({0, 503, 0, 520, 80, F1 | 512});    // qc fail
  rs.push_back({0, 504, 0, 520, 80, F1 | 2048});   // supplementary
  rs.push_back({0, 505, 0, 520, 80, 1 | 64});      // not proper
  rs.push_back({0, 506, 0, 520, 0, F1});           // zero tlen
  // mate on another chromosome
  rs.push_back({0, 600, 1, 10, 80, F1});
  // chrA (tid 1)
  for (int i = 0; i < 100; ++i) {
    rs.push_back({1, 5 + i * 20, 1, 5 + i * 20 + 30, 75, F1});
  }
  rs.push_back({1, 2990, 1, 2990, 10, F1});
  // chrC (tid 3): a single read
  rs.push_back({3, 400, 3, 450, 100, F1});
  // placed unmapped (mate's coordinates)
  rs.push_back({3, 400, 3, 400, 0, 4 | 1 | 64});
  // sort by (tid,pos)
  std::stable_sort(rs.begin(), rs.end(), [](const R& a, const R& b) {
    if (a.tid != b.tid) return a.tid < b.tid;
    return a.pos < b.pos;
  });
  int n = 0;
  for (const R& r : rs) {
    bam1_t* b = bam_init1();
    std::string name = "r" + std::to_string(n++);
    const char* cig = (r.flag & 4) ? "*" : "40M";
    kstring_t ks = {0, 0, nullptr};
    ksprintf(&ks, "%s\t%d\t%s\t%d\t60\t%s\t%s\t%d\t%d\t*\t*", name.c_str(),
             r.flag, h->target_name[r.tid], r.pos + 1, cig,
             r.mtid == r.tid ? "=" : h->target_name[r.mtid], r.mpos + 1,
             r.isize);
    if (sam_parse1(&ks, h, b) < 0 || sam_write1(fp, h, b) < 0) g_ok = false;
    free(ks.s);
    bam_destroy1(b);
  }
  // unplaced unmapped
  for (int i = 0; i < 5; ++i) {
    bam1_t* b = bam_init1();
    kstring_t ks = {0, 0, nullptr};
    ksprintf(&ks, "u%d\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*", i);
    if (sam_parse1(&ks, h, b) < 0 || sam_write1(fp, h, b) < 0) g_ok = false;
    free(ks.s);
    bam_destroy1(b);
  }
  sam_close(fp);
  sam_hdr_destroy(h);
  if (sam_index_build(path.c_str(), csi ? 14 : 0) != 0) {
    std::cerr << "index build failed\n";
    g_ok = false;
  }
  return path;
}

}  // namespace

int main() {
  const char* root_env = std::getenv("RAPIDMACS_TEST_ROOT");
  const std::string root = root_env ? root_env : ".";
  char tmpl[] = "/tmp/rapidmacs_bampe_idx_XXXXXX";
  const std::string dir = mkdtemp(tmpl);

  for (int csi = 0; csi < 2; ++csi) {
    const std::string syn = MakeSynthetic(dir, csi);
    Compare(syn, 1, std::string("synthetic ") + (csi ? "csi" : "bai") + " dup1",
            {1, 7, 100, 1000, 65536, 4000000}, {2, 3, 8});
    Compare(syn, -1, std::string("synthetic ") + (csi ? "csi" : "bai") + " dupall",
            {7, 1000}, {4});
  }

  const char* fixtures[] = {"chipseq_ENCFF181CXT", "chipseq_ENCFF686KKV",
                            "cutrun_SRR14255053", "cutrun_SRR14255054"};
  for (const char* f : fixtures) {
    const std::string src =
        root + "/tests/fixtures/" + f + ".chr21_20m_30m.bam";
    for (int csi = 0; csi < 2; ++csi) {
      const std::string link =
          dir + "/fixture_" + f + (csi ? "_csi.bam" : "_bai.bam");
      const std::string cmd = "cp '" + src + "' '" + link + "'";
      if (std::system(cmd.c_str()) != 0) {
        Check(false, "copy fixture " + src);
        continue;
      }
      if (sam_index_build(link.c_str(), csi ? 14 : 0) != 0) {
        Check(false, "index fixture " + src);
        continue;
      }
      // 2 kbp windows force thousands of boundaries inside the fixture.
      Compare(link, 1, std::string(f) + (csi ? " csi" : " bai"),
              {2000, 50000, 4000000}, {2, 8});
    }
  }

  // Two files through one call (shared pool), with and without one index.
  {
    std::vector<std::string> paths = {dir + "/fixture_cutrun_SRR14255054_bai.bam",
                                      dir + "/fixture_cutrun_SRR14255053_bai.bam"};
    std::vector<std::vector<ChromFragments>> a, b;
    std::vector<FragmentInputStats> sa, sb;
    BampeReadOptions seq;
    seq.allow_indexed = false;
    Check(LoadFragmentsFromBampeFiles(paths, &a, &sa, 1, 1, &seq), "pair seq");
    std::remove((paths[1] + ".bai").c_str());
    std::vector<char> used;
    BampeReadOptions o;
    o.region_bp = 5000;
    o.used_index_out = &used;
    Check(LoadFragmentsFromBampeFiles(paths, &b, &sb, 6, 1, &o), "pair mixed");
    Check(used.size() == 2 && used[0] == 1 && used[1] == 0,
          "mixed: first indexed, second sequential");
    for (int i = 0; i < 2; ++i) {
      Check(SameChroms(a[i], b[i]), "pair: fragments differ");
      Check(SameStats(sa[i], sb[i]), "pair: stats differ");
    }
  }

  const std::string rm = "rm -rf '" + dir + "'";
  if (std::system(rm.c_str()) != 0) {}
  if (!g_ok) return 1;
  std::cout << "PASS test_bampe_indexed\n";
  return 0;
}
