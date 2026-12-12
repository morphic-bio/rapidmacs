// Unit: BarcodeSet (list parsing, duplicates, errors) and the selection of
// fragments by barcode in the file iterators: every reader returns the same
// selected records as filtering the unselected read, counts every well-formed
// row (selected or not) in RowTotals, as an ordinary read does.
#include "rapidmacs/barcode_set.h"
#include "rapidmacs/fragments.h"

#include <htslib/bgzf.h>
#include <zlib.h>
#include <unistd.h>

#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

namespace {

int g_failed = 0;

void Require(bool ok, const char* what) {
  if (!ok) {
    std::fprintf(stderr, "FAIL: %s\n", what);
    ++g_failed;
  }
}

std::string TmpPath(const char* suffix) {
  char tmpl[] = "/tmp/rapidmacs_bc_XXXXXX";
  int fd = mkstemp(tmpl);
  if (fd >= 0) close(fd);
  return std::string(tmpl) + suffix;
}

void WritePlain(const std::string& path, const std::string& text) {
  FILE* f = std::fopen(path.c_str(), "w");
  std::fwrite(text.data(), 1, text.size(), f);
  std::fclose(f);
}

void WriteGzip(const std::string& path, const std::string& text) {
  gzFile gz = gzopen(path.c_str(), "wb");
  gzwrite(gz, text.data(), static_cast<unsigned>(text.size()));
  gzclose(gz);
}

void WriteBgzf(const std::string& path, const std::string& text) {
  BGZF* fp = bgzf_open(path.c_str(), "w");
  Require(bgzf_write(fp, text.data(), text.size()) == static_cast<ssize_t>(text.size()), "bgzf_write");
  bgzf_close(fp);
}

struct Drained {
  std::vector<macs3::FragmentRecord> recs;
  std::vector<std::string> names;
  std::string error;
  macs3::FragmentRowTotals totals;
  bool has_totals = false;
};

Drained Drain(const std::string& path, int threads, const macs3::BarcodeSet* set) {
  Drained d;
  auto it = macs3::OpenFileFragmentIterator(path, threads, set);
  if (!it) {
    d.error = "null iterator";
    return d;
  }
  const macs3::FragmentRecord* b = nullptr;
  size_t n = 0;
  while (it->NextBatch(&b, &n)) d.recs.insert(d.recs.end(), b, b + n);
  d.names = it->ChromNames();
  d.error = it->Error();
  d.has_totals = it->RowTotals(&d.totals);
  return d;
}

std::string BigText(size_t rows) {
  std::string s = "# header\n";
  char line[160];
  const char* chroms[] = {"chr1", "chr2", "chrX"};
  for (size_t i = 0; i < rows; ++i) {
    const char* c = chroms[(i * 3) / rows];
    const int start = static_cast<int>(1000 + (i % 100000) * 7);
    const int len = 50 + static_cast<int>(i % 300);
    std::snprintf(line, sizeof(line), "%s\t%d\t%d\tBC%zu-1\t%d\n", c, start, start + len,
                  i % 11, 1 + static_cast<int>(i % 3));
    s += line;
  }
  return s;
}

}  // namespace

int main() {
  // The list: trailing whitespace and CR stripped, blank lines skipped, duplicates merged.
  {
    const std::string list = TmpPath(".txt");
    WritePlain(list, "BC1-1\r\nBC3-1  \n\nBC1-1\nBC5-1");
    std::string err, warn;
    auto set = macs3::BarcodeSet::Load(list, &err, &warn);
    Require(set != nullptr, "list loads");
    if (set) {
      Require(set->size() == 3, "three distinct barcodes");
      Require(set->lines() == 4, "four non-empty lines");
      Require(set->Contains("BC1-1", 5) && set->Contains("BC3-1", 5) && set->Contains("BC5-1", 5),
              "members are found");
      Require(!set->Contains("BC1-", 4) && !set->Contains("BC1-11", 6) && !set->Contains("bc1-1", 5),
              "prefixes, extensions and other case are not members");
      Require(!set->Contains("", 0), "the empty string is not a member");
    }
    const std::string gz = TmpPath(".txt.gz");
    WriteGzip(gz, "BC1-1\nBC2-1\n");
    auto gset = macs3::BarcodeSet::Load(gz, &err, &warn);
    Require(gset != nullptr && gset->size() == 2, "a gzip list loads");
    const std::string empty = TmpPath(".txt");
    WritePlain(empty, "\n  \n");
    std::string e2;
    Require(macs3::BarcodeSet::Load(empty, &e2, &warn) == nullptr && !e2.empty(), "an empty list is an error");
    std::string e3;
    Require(macs3::BarcodeSet::Load("/nonexistent/barcodes.txt", &e3, &warn) == nullptr && !e3.empty(),
            "a missing list is an error");
    std::string w4;
    const std::string table = TmpPath(".txt");
    WritePlain(table, "BC1-1\tcluster1\n");
    std::string e4;
    auto tset = macs3::BarcodeSet::Load(table, &e4, &w4);
    Require(tset != nullptr && !w4.empty(), "a line with a tab loads with a warning");
    unlink(list.c_str()); unlink(gz.c_str()); unlink(empty.c_str()); unlink(table.c_str());
  }

  // The iterators.
  const std::string text = BigText(60000);
  const std::string plain = TmpPath(".tsv"), gzip = TmpPath(".tsv.gz"), bgzf = TmpPath(".tsv.bgz");
  WritePlain(plain, text);
  WriteGzip(gzip, text);
  WriteBgzf(bgzf, text);
  const std::string list = TmpPath(".txt");
  WritePlain(list, "BC1-1\nBC4-1\nBC10-1\nNOTHERE-1\n");
  std::string err, warn;
  auto set = macs3::BarcodeSet::Load(list, &err, &warn);
  Require(set != nullptr, "iterator list loads");
  if (set) {
    const Drained all = Drain(plain, 1, nullptr);
    Require(all.error.empty() && all.has_totals, "an ordinary read reports row totals");
    int64_t want_rows = 0, want_bp = 0;
    std::vector<macs3::FragmentRecord> want;
    {
      // Expected selection: rows whose barcode index is 1, 4 or 10.
      size_t row = 0;
      for (const macs3::FragmentRecord& r : all.recs) {
        const size_t k = row % 11;
        want_rows += 1;
        want_bp += static_cast<int64_t>(r.end) - r.start;
        if (k == 1 || k == 4 || k == 10) want.push_back(r);
        ++row;
      }
    }
    Require(all.totals.rows == want_rows && all.totals.row_bp == want_bp,
            "the row totals of an ordinary read are its rows");
    const std::string files[] = {plain, gzip, bgzf};
    const int threads[] = {1, 4};
    for (const std::string& f : files) {
      for (int t : threads) {
        const Drained plain_read = Drain(f, t, nullptr);
        Require(plain_read.error.empty() && plain_read.has_totals &&
                    plain_read.totals.rows == want_rows && plain_read.totals.row_bp == want_bp &&
                    plain_read.recs.size() == all.recs.size(),
                "an ordinary read counts every row, in every encoding and thread count");
        const Drained d = Drain(f, t, set.get());
        Require(d.error.empty(), "a selected read has no error");
        Require(d.has_totals, "a selected read reports row totals");
        Require(d.totals.rows == want_rows && d.totals.row_bp == want_bp,
                "row totals cover every row, selected or not");
        Require(d.recs.size() == want.size(), "the selected count");
        bool same = d.recs.size() == want.size();
        for (size_t i = 0; same && i < want.size(); ++i)
          same = d.recs[i].start == want[i].start && d.recs[i].end == want[i].end &&
                 d.recs[i].count == want[i].count && d.names[d.recs[i].chrom_id] == all.names[want[i].chrom_id];
        Require(same, "the selected records are the filtered unselected records, in order");
      }
    }
  }
  unlink(plain.c_str()); unlink(gzip.c_str()); unlink(bgzf.c_str()); unlink(list.c_str());

  // A selection needs the barcode column.
  {
    const std::string three = TmpPath(".tsv");
    WritePlain(three, "chr1\t100\t200\nchr1\t300\t400\n");
    const std::string l = TmpPath(".txt");
    WritePlain(l, "X\n");
    auto s = macs3::BarcodeSet::Load(l, &err, &warn);
    Drained d = Drain(three, 1, s.get());
    Require(!d.error.empty() || d.recs.empty(), "rows without a barcode column select nothing");
    unlink(three.c_str()); unlink(l.c_str());
  }

  if (g_failed) {
    std::fprintf(stderr, "%d check(s) failed\n", g_failed);
    return 1;
  }
  std::printf("test_fragment_iterator_barcodes: OK\n");
  return 0;
}
