// Differential test for several producers on one BGZF fragments file.
//
// A synthetic coordinate-sorted file is called twice: through the single ordered
// stream (RunMacs3FragPeakPipelineFromSortedIterator, one thread) and through
// the piece reader (RunMacs3FragPeakPipelineFromFragmentPieces) at several
// thread counts, which moves the joints. Both output files must be identical.
// The input has duplicate fragments, read counts above one, fragments longer
// than the ring's wait distance, dense and sparse regions, comment lines and
// three chromosomes, so joints fall inside runs of duplicates, next to long
// fragments and at chromosome changes.

#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iterator>
#include <string>
#include <vector>

#include <htslib/bgzf.h>
#include <unistd.h>

#include "rapidmacs/fragments.h"
#include "rapidmacs/macs3_frag_peak_pipeline.h"

namespace {

void Require(bool ok, const std::string& message) {
  if (!ok) {
    std::fprintf(stderr, "FAIL test_fragment_pieces: %s\n", message.c_str());
    std::exit(1);
  }
}

std::string Read(const std::string& path) {
  std::ifstream in(path.c_str(), std::ios::binary);
  Require(in.good(), "cannot read " + path);
  return std::string(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
}

struct Random {
  uint64_t state;
  uint32_t Next(uint32_t bound) {
    state = state * 6364136223846793005ULL + 1442695040888963407ULL;
    return uint32_t((state >> 33) % bound);
  }
};

// Returns the number of fragment lines written.
size_t WriteFragments(const std::string& path, bool sorted, bool bgzf) {
  std::string text = "# synthetic fragments\n#second comment\n";
  Random r{20261128};
  size_t lines = 0;
  const char* chroms[] = {"chrA", "chrB", "chrC"};
  for (int c = 0; c < 3; ++c) {
    int32_t start = 100 + c;
    const size_t n = c == 1 ? 60000 : 130000;
    for (size_t i = 0; i < n; ++i) {
      // Dense stretches of about 2 kb every 40 kb give peaks; elsewhere sparse.
      const bool dense = (start / 2000) % 20 == 3;
      start += int32_t(r.Next(dense ? 4 : 90));
      int32_t length = 40 + int32_t(r.Next(560));
      if (r.Next(4000) == 0) length = 4096 + int32_t(r.Next(6000));  // longer than the wait distance
      const uint32_t count = r.Next(25) == 0 ? 2 + r.Next(4) : 1;
      const int copies = r.Next(30) == 0 ? 2 + int(r.Next(5)) : 1;  // identical lines
      for (int k = 0; k < copies; ++k) {
        char line[128];
        const int len = std::snprintf(line, sizeof line, "%s\t%d\t%d\tBC%04u\t%u\n", chroms[c],
                                      start, start + length, r.Next(5000), count);
        text.append(line, size_t(len));
        ++lines;
      }
    }
  }
  if (!sorted) text += "chrA\t50\t90\tBC0001\t1\n";  // a chromosome that reappears
  if (bgzf) {
    BGZF* out = bgzf_open(path.c_str(), "w");
    Require(out != nullptr, "cannot write " + path);
    Require(bgzf_write(out, text.data(), text.size()) == ssize_t(text.size()), "short BGZF write");
    Require(bgzf_close(out) == 0, "BGZF close failed");
  } else {
    std::ofstream out(path.c_str(), std::ios::binary);
    out << text;
  }
  return lines;
}

}  // namespace

int main() {
  using namespace chromap::peaks;
  char temp[] = "/tmp/rapidmacs_fragment_pieces_XXXXXX";
  Require(mkdtemp(temp) != nullptr, "mkdtemp failed");
  const std::string work(temp);
  const std::string input = work + "/sorted.fragments.tsv.gz";
  const size_t lines = WriteFragments(input, true, true);
  Require(lines > 300000, "too few synthetic fragments");

  int compared = 0;
  for (int variant = 0; variant < 5; ++variant) {
    Macs3FragPeakPipelineParams params;
    params.name_prefix = "pieces";
    params.macs3_float_score_math = true;
    if (variant == 1) params.no_lambda = true;
    if (variant == 2) params.byte_parity_summits = false;
    if (variant == 3) params.frag_pileup_max_count = 2;
    if (variant == 4) params.macs3_uint8_counts = true;
    const std::string label = "variant " + std::to_string(variant);

    const std::string ref_np = work + "/ref.narrowPeak", ref_sm = work + "/ref.summits.bed";
    {
      params.peak_caller_threads = 1;
      auto iter = macs3::OpenFileFragmentIterator(input);
      Require(iter != nullptr, "open iterator");
      Macs3FragPeakPipelinePaths paths;
      std::string error;
      Require(RunMacs3FragPeakPipelineFromSortedIterator(*iter, params, paths, ref_np, ref_sm, "", "",
                                                         nullptr, &error),
              label + " single stream: " + error);
    }
    const std::string expected_np = Read(ref_np), expected_sm = Read(ref_sm);
    Require(expected_np.size() > 2000, label + ": the reference calls too few peaks to test joints");

    for (int threads : {2, 3, 5, 8, 24}) {
      params.peak_caller_threads = threads;
      const std::string np = work + "/pieces.narrowPeak", sm = work + "/pieces.summits.bed";
      bool ok = false;
      std::string error;
      const bool handled =
          RunMacs3FragPeakPipelineFromFragmentPieces(input, threads, params, np, sm, &ok, &error);
      const std::string at = label + ", " + std::to_string(threads) + " threads";
      Require(handled, at + ": the piece reader declined a sorted BGZF file: " + error);
      Require(ok, at + ": " + error);
      Require(Read(np) == expected_np, at + ": narrowPeak differs from the single stream");
      Require(Read(sm) == expected_sm, at + ": summits differ from the single stream");
      ++compared;
    }
  }

  // Inputs the piece reader must hand back to the single stream.
  Macs3FragPeakPipelineParams params;
  params.macs3_float_score_math = true;
  bool ok = true;
  std::string error;
  const std::string np = work + "/x.narrowPeak", sm = work + "/x.summits.bed";
  const std::string unsorted = work + "/unsorted.fragments.tsv.gz";
  WriteFragments(unsorted, false, true);
  Require(!RunMacs3FragPeakPipelineFromFragmentPieces(unsorted, 8, params, np, sm, &ok, &error),
          "a file whose chromosome reappears was accepted");
  const std::string plain = work + "/plain.fragments.tsv";
  WriteFragments(plain, true, false);
  Require(!RunMacs3FragPeakPipelineFromFragmentPieces(plain, 8, params, np, sm, &ok, &error),
          "an uncompressed file was accepted");
  Require(!RunMacs3FragPeakPipelineFromFragmentPieces(input, 1, params, np, sm, &ok, &error),
          "one thread must use the single stream");

  const std::string cleanup = "rm -rf '" + work + "'";
  if (std::system(cleanup.c_str()) != 0) return 1;
  std::printf("PASS test_fragment_pieces (%d piece runs identical to the single stream; %zu lines)\n",
              compared, lines);
  return 0;
}
