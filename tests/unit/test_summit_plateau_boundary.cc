// Unit: with the MACS3 3.0.5+ summit rule (byte_parity_summits = false), a
// peak is divided wherever the treatment or the background value changes, and
// the summit is the midpoint of the middle one of the pieces that tie for the
// highest pileup. The fixture is a made-up fragment file whose effective
// genome size (1,185,001) puts a background-window count of 60 a hair above
// the genome-wide value, so the background steps by about one part in two
// million inside several plateaus. Scores on the two sides of such a step
// agree to five decimals; joining them there moved seven summits. The golden
// files are the output of MACS3 3.1.0:
//   macs3 callpeak -f FRAG -t summit_plateau_boundary.fragments.tsv \
//     -g 1185001 -p 1e-5 --min-length 200 --max-gap 30 -n t
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iterator>
#include <string>
#include <vector>

#include <unistd.h>

#include "rapidmacs/fragments.h"
#include "rapidmacs/macs3_frag_peak_pipeline.h"

namespace {

void Require(bool ok, const std::string& message) {
  if (!ok) {
    std::fprintf(stderr, "FAIL test_summit_plateau_boundary: %s\n", message.c_str());
    std::exit(1);
  }
}

std::string Read(const std::string& path) {
  std::ifstream in(path.c_str(), std::ios::binary);
  Require(in.good(), "cannot read " + path);
  return std::string(std::istreambuf_iterator<char>(in),
                     std::istreambuf_iterator<char>());
}

}  // namespace

int main() {
  using namespace chromap::peaks;
  const char* test_root = std::getenv("RAPIDMACS_TEST_ROOT");
  const std::string root = test_root ? test_root : ".";
  const std::string input =
      root + "/tests/fixtures/summit_plateau_boundary.fragments.tsv";
  const std::string golden = root + "/tests/golden/summit_plateau_boundary/t_";
  const std::string expected_np = Read(golden + "peaks.narrowPeak");
  const std::string expected_sm = Read(golden + "summits.bed");
  Require(!expected_np.empty() && !expected_sm.empty(), "empty golden");

  char temp[] = "/tmp/rapidmacs_summit_boundary_XXXXXX";
  Require(mkdtemp(temp) != nullptr, "mkdtemp failed");
  const std::string work(temp);
  const std::string np = work + "/peaks.narrowPeak";
  const std::string sm = work + "/summits.bed";

  for (int threads : {1, 2}) {
    Macs3FragPeakPipelineParams params;
    params.threshold_mode = Macs3FragThresholdMode::kPValue;
    params.bdgpeakcall_cutoff = 5.f;  // -p 1e-5
    params.min_length = 200;
    params.max_gap = 30;
    params.effective_genome_size = 1185001;
    params.macs3_uint8_counts = false;
    params.byte_parity_summits = false;  // the 3.0.5+ summit rule
    params.peak_caller_threads = threads;
    params.name_prefix = "t";
    auto iter = macs3::OpenFileFragmentIterator(input, threads);
    Require(iter && iter->Error().empty(), "open fixture");
    std::string work_dir, error;
    Require(RunMacs3FragPeakPipelineFromSortedIterator(
                *iter, params, Macs3FragPeakPipelinePaths{}, np, sm, "", "",
                &work_dir, &error),
            "pipeline failed: " + error);
    Require(Read(np) == expected_np,
            "narrowPeak differs from MACS3 3.1.0 at " + std::to_string(threads) + " thread(s)");
    Require(Read(sm) == expected_sm,
            "summits differ from MACS3 3.1.0 at " + std::to_string(threads) + " thread(s)");
    // The entry points that keep tracks divide a peak the same way.
    for (int entry = 0; entry < 2; ++entry) {
      auto again = macs3::OpenFileFragmentIterator(input, threads);
      Require(again && again->Error().empty(), "open fixture");
      bool ok;
      if (entry == 0) {
        ok = RunMacs3FragPeakPipelineFromIterator(*again, params, Macs3FragPeakPipelinePaths{}, np,
                                                  sm, "", "", &work_dir, &error);
      } else {
        std::vector<ChromFragments> fragments;
        macs3::FragmentRecord rec;
        while (again->Next(&rec)) {
          while (fragments.size() <= size_t(rec.chrom_id)) fragments.push_back(ChromFragments());
          auto& chrom = fragments[rec.chrom_id];
          chrom.name = again->ChromNames()[rec.chrom_id];
          Fragment f;
          f.start = rec.start;
          f.end = rec.end;
          f.count = rec.count;
          chrom.frags.push_back(f);
          chrom.max_end = std::max(chrom.max_end, rec.end);
        }
        ok = RunMacs3FragPeakPipelineFromFragments(&fragments, params, Macs3FragPeakPipelinePaths{},
                                                   np, sm, "", "", &work_dir, &error);
      }
      Require(ok, "pipeline failed: " + error);
      Require(Read(np) == expected_np && Read(sm) == expected_sm,
              "entry point " + std::to_string(entry) + " differs from MACS3 3.1.0");
    }
  }
  std::remove(np.c_str());
  std::remove(sm.c_str());
  rmdir(work.c_str());
  std::printf("PASS test_summit_plateau_boundary (120 peaks equal to MACS3 3.1.0, 1 and 2 threads, three entry points)\n");
  return 0;
}
