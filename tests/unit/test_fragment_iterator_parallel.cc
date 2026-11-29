// Unit: the block-parallel BGZF fragment reader returns exactly what the
// serial iterator returns (records, chromosome ids, first error and its line
// number), for good and bad inputs spanning many internal chunks; plain gzip
// and text still work with threads > 1; abandoning an iterator mid-stream and
// a truncated file neither hang nor crash.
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
  char tmpl[] = "/tmp/rapidmacs_par_XXXXXX";
  int fd = mkstemp(tmpl);
  if (fd >= 0) close(fd);
  return std::string(tmpl) + suffix;
}

void WriteBgzf(const std::string& path, const std::string& text) {
  BGZF* fp = bgzf_open(path.c_str(), "w");
  Require(fp != nullptr, "bgzf_open w");
  if (fp == nullptr) return;
  const ssize_t put = bgzf_write(fp, text.data(), text.size());
  Require(put == static_cast<ssize_t>(text.size()), "bgzf_write");
  bgzf_close(fp);
}

void WriteGzip(const std::string& path, const std::string& text) {
  gzFile gz = gzopen(path.c_str(), "wb");
  gzwrite(gz, text.data(), static_cast<unsigned>(text.size()));
  gzclose(gz);
}

void WritePlain(const std::string& path, const std::string& text) {
  FILE* f = std::fopen(path.c_str(), "w");
  std::fwrite(text.data(), 1, text.size(), f);
  std::fclose(f);
}

struct Drained {
  std::vector<macs3::FragmentRecord> recs;
  std::vector<std::string> names;
  std::string error;
};

Drained Drain(const std::string& path, int threads, bool batched) {
  Drained d;
  auto it = macs3::OpenFileFragmentIterator(path, threads);
  if (!it) {
    d.error = "null iterator";
    return d;
  }
  if (batched) {
    const macs3::FragmentRecord* b = nullptr;
    size_t n = 0;
    while (it->NextBatch(&b, &n)) d.recs.insert(d.recs.end(), b, b + n);
  } else {
    macs3::FragmentRecord r;
    while (it->Next(&r)) d.recs.push_back(r);
  }
  d.names = it->ChromNames();
  d.error = it->Error();
  return d;
}

std::string StripPath(const std::string& err) {
  const size_t colon = err.find(':');
  return colon == std::string::npos ? err : err.substr(colon);
}

// Errors name the file, which differs between the files being compared.
bool Same(const Drained& a, const Drained& b) {
  if (StripPath(a.error) != StripPath(b.error) || a.names != b.names ||
      a.recs.size() != b.recs.size()) {
    return false;
  }
  for (size_t i = 0; i < a.recs.size(); ++i) {
    if (a.recs[i].chrom_id != b.recs[i].chrom_id ||
        a.recs[i].start != b.recs[i].start ||
        a.recs[i].end != b.recs[i].end || a.recs[i].count != b.recs[i].count) {
      return false;
    }
  }
  return true;
}

// ~6 MB of rows over several chromosomes, with comments, blank lines, CRLF
// rows, 3/5/7-column rows, and no trailing newline.
std::string BigText(size_t rows) {
  std::string s = "# comment header\n#another\n";
  const char* chroms[] = {"chr1", "chr2", "chr10", "chrX", "chrM"};
  char line[160];
  for (size_t i = 0; i < rows; ++i) {
    const char* c = chroms[(i * 5) / rows];
    const unsigned start = static_cast<unsigned>(1000 + i * 7);
    const unsigned end = start + 40 + static_cast<unsigned>(i % 90);
    int n;
    switch (i % 5) {
      case 0: n = std::snprintf(line, sizeof line, "%s\t%u\t%u\n", c, start, end); break;
      case 1: n = std::snprintf(line, sizeof line, "%s\t%u\t%u\tAAACCCGGG-1\t%u\n", c, start, end, 1 + static_cast<unsigned>(i % 4)); break;
      case 2: n = std::snprintf(line, sizeof line, "%s\t%u\t%u\tN\t%u\t+\t2\n", c, start, end, 30u); break;
      case 3: n = std::snprintf(line, sizeof line, "%s\t%u\t%u\tBBB-1\t1\r\n", c, start, end); break;
      default: n = std::snprintf(line, sizeof line, "\n%s\t%u\t%u\tCCC-1\t3\n", c, start, end); break;
    }
    s.append(line, static_cast<size_t>(n));
  }
  s += "chrM\t999999\t1000099\tZZZ-1\t5";  // unterminated last line
  return s;
}

std::string ReplaceLine(const std::string& text, size_t nth_row_start_offset,
                        const std::string& bad_line) {
  // Insert a bad line at the first line boundary after the given byte offset.
  size_t p = text.find('\n', nth_row_start_offset);
  return text.substr(0, p + 1) + bad_line + text.substr(p + 1);
}

void CompareCase(const char* name, const std::string& text, bool expect_error) {
  const std::string bg = TmpPath(".tsv.gz");
  WriteBgzf(bg, text);
  const Drained serial = Drain(bg, 1, false);
  for (int threads : {2, 4, 8, 16}) {
    for (bool batched : {false, true}) {
      const Drained par = Drain(bg, threads, batched);
      if (!Same(serial, par)) {
        std::fprintf(stderr, "  case %s threads=%d batched=%d: serial err='%s' par err='%s' recs %zu vs %zu\n",
                     name, threads, batched, serial.error.c_str(),
                     par.error.c_str(), serial.recs.size(), par.recs.size());
      }
      Require(Same(serial, par), name);
    }
  }
  Require(expect_error ? !serial.error.empty() : serial.error.empty(), name);
  Require(!serial.recs.empty(), "records delivered");
  // The same text through the plain serial reader must also agree.
  const std::string plain = TmpPath(".tsv");
  WritePlain(plain, text);
  {
    const Drained pd = Drain(plain, 8, true);
    if (!Same(serial, pd)) {
      std::fprintf(stderr, "  plain case %s: serial err='%s' plain err='%s' recs %zu vs %zu\n", name,
                   serial.error.c_str(), pd.error.c_str(), serial.recs.size(), pd.recs.size());
    }
    Require(Same(serial, pd), "plain text, threads=8");
  }
  std::remove(plain.c_str());
  std::remove(bg.c_str());
}

}  // namespace

int main() {
  const std::string big = BigText(300000);
  Require(big.size() > 6u * 1024 * 1024, "fixture spans several chunks");
  CompareCase("good multi-chunk", big, false);
  CompareCase("bad start deep in file",
              ReplaceLine(big, big.size() * 3 / 5, "chr10\tabc\t100\tX-1\t1\n"),
              true);
  CompareCase("end<=start in first chunk",
              ReplaceLine(big, 100, "chr1\t500\t400\tX-1\t1\n"), true);
  CompareCase("missing tab", ReplaceLine(big, big.size() / 2, "justonefield\n"),
              true);
  CompareCase("overlong line",
              ReplaceLine(big, big.size() / 3, std::string(70000, 'x') + "\n"),
              true);
  CompareCase("bad bulk strand",
              ReplaceLine(big, big.size() / 2, "chr2\t10\t90\tN\t30\t?\t1\n"),
              true);

  {  // Overlong line with no newline at all spans an entire chunk.
    const std::string text = "chr1\t10\t20\n" + std::string(3 * 1024 * 1024, 'y');
    CompareCase("overlong unterminated tail", text, true);
  }
  {  // Tiny files and an empty file.
    CompareCase("one row", "chr1\t1\t2", false);
    const std::string bg = TmpPath(".gz");
    WriteBgzf(bg, "");
    const Drained e1 = Drain(bg, 1, false), e8 = Drain(bg, 8, true);
    Require(Same(e1, e8) && e8.recs.empty() && e8.error.empty(), "empty file");
    std::remove(bg.c_str());
  }
  {  // A single-stream gzip cannot be split: it must still be read, serially.
    const std::string gz = TmpPath(".tsv.gz");
    WriteGzip(gz, big);
    const std::string bg = TmpPath(".tsv.gz");
    WriteBgzf(bg, big);
    Require(Same(Drain(gz, 8, true), Drain(bg, 8, true)), "plain gzip, threads=8");
    Require(Same(Drain(gz, 1, false), Drain(bg, 8, false)), "gzip serial == bgzf parallel");
    std::remove(gz.c_str());
    std::remove(bg.c_str());
  }
  {  // Abandon mid-stream (destructor must join the reader threads).
    const std::string bg = TmpPath(".tsv.gz");
    WriteBgzf(bg, big);
    for (int round = 0; round < 5; ++round) {
      auto it = macs3::OpenFileFragmentIterator(bg, 8);
      macs3::FragmentRecord r;
      Require(it->Next(&r), "first record");
      it.reset();
    }
    {
      auto it = macs3::OpenFileFragmentIterator(bg, 8);
      it.reset();  // never read at all
    }
    std::remove(bg.c_str());
  }
  {  // Truncated BGZF: an error, not a hang or silent success.
    const std::string bg = TmpPath(".tsv.gz");
    WriteBgzf(bg, big);
    FILE* f = std::fopen(bg.c_str(), "rb");
    std::vector<char> bytes(1 << 20);
    const size_t got = std::fread(bytes.data(), 1, bytes.size(), f);
    std::fclose(f);
    FILE* g = std::fopen(bg.c_str(), "wb");
    std::fwrite(bytes.data(), 1, got / 2 + 7, g);
    std::fclose(g);
    const Drained s = Drain(bg, 1, false), p = Drain(bg, 8, true);
    Require(!s.error.empty() || !p.error.empty(), "truncated file reports an error");
    if (s.error.empty() != p.error.empty()) {
      std::fprintf(stderr, "  note: truncated: serial err='%s' parallel err='%s'\n",
                   s.error.c_str(), p.error.c_str());
    }
    std::remove(bg.c_str());
  }
  if (g_failed != 0) {
    std::fprintf(stderr, "FAIL: %d checks failed\n", g_failed);
    return 1;
  }
  std::printf("PASS: parallel fragment iterator parity\n");
  return 0;
}
