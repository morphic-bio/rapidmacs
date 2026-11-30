// Compare pre-cap file totals and cross-file duplicate capping with and without indexes.
#include "rapidmacs/bampe_stream.h"
#include <htslib/sam.h>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <iostream>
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
  Write(a, chr_b, {Pair("chrB", 900, 300), shared});
  assert(!StreamPooledBamTracks({a,b}, 2, 1, params, &out, &totals, &error));
  assert(error.find(a) != std::string::npos && error.find("out of coordinate order") != std::string::npos);
  unlink(a.c_str());
  unlink(b.c_str());
  rmdir(tmp);
  std::cout << "PASS pooled BAM file order, missing references, shared caps, counts and unsorted error\n";
}
