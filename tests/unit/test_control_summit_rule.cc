// Unit: with a control, byte_parity_summits chooses nothing (MACS3 3.0.3 and
// 3.1.0 agree on BAMPE and BEDPE; fragment files follow 3.1.0), so library
// callers get the same files under both values. fragment_windows, the
// fragment-file rule, gives other summits on these fragments, whose windows
// lie partly under the genome background.
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iterator>
#include <string>
#include <vector>

#include <unistd.h>

#include "rapidmacs/fragment_input.h"
#include "rapidmacs/macs3_frag_peak_pipeline.h"

namespace {

void Require(bool ok, const std::string& message) {
  if (!ok) {
    std::fprintf(stderr, "FAIL test_control_summit_rule: %s\n", message.c_str());
    std::exit(1);
  }
}

std::string Read(const std::string& path) {
  std::ifstream in(path.c_str(), std::ios::binary);
  Require(in.good(), "cannot read " + path);
  return std::string(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
}

// Deterministic fragments: clusters in the treatment, an even spread in both.
std::vector<chromap::peaks::ChromFragments> Make(uint32_t seed, int n, bool clusters) {
  std::vector<chromap::peaks::ChromFragments> out(1);
  out[0].name = "chr1";
  auto next = [&seed]() { return (seed = seed * 1664525u + 1013904223u) >> 8; };
  std::vector<int32_t> starts;
  for (int i = 0; i < n; ++i) starts.push_back(1000 + int32_t(next() % 400000));
  for (int c = 0; clusters && c < 40; ++c)
    for (int i = 0; i < 12; ++i) starts.push_back(5000 + c * 9000 + int32_t(next() % 300));
  std::sort(starts.begin(), starts.end());
  for (int32_t s : starts) {
    chromap::peaks::Fragment f;
    f.start = s;
    f.end = s + 150 + int32_t(next() % 100);
    out[0].frags.push_back(f);
    out[0].max_end = std::max(out[0].max_end, f.end);
  }
  return out;
}

}  // namespace

int main() {
  using namespace chromap::peaks;
  char temp[] = "/tmp/rapidmacs_control_summit_XXXXXX";
  Require(mkdtemp(temp) != nullptr, "mkdtemp failed");
  const std::string work(temp), np = work + "/np", sm = work + "/sm";
  std::string result[2][2];
  for (int exact = 0; exact < 2; ++exact)
    for (int parity = 0; parity < 2; ++parity) {
      Macs3FragPeakPipelineParams params;
      params.bdgpeakcall_cutoff = 3.f;
      params.min_length = 200;
      params.max_gap = 30;
      params.effective_genome_size = 300000;
      params.byte_parity_summits = parity != 0;
      params.fragment_windows = exact != 0;
      auto treatment = Make(7, 1500, true), control = Make(11, 2500, false);
      std::string work_dir, error;
      Require(RunMacs3FragPeakPipelineFromFragments(
                  &treatment, params, Macs3FragPeakPipelinePaths{}, np, sm, "", "", &work_dir,
                  &error, nullptr, true, &control),
              "pipeline failed: " + error);
      result[exact][parity] = Read(np) + Read(sm);
      Require(result[exact][parity].size() > 2000, "too few peaks to mean anything");
    }
  Require(result[0][0] == result[0][1], "BEDPE summits depend on byte_parity_summits");
  Require(result[1][0] == result[1][1], "fragment summits depend on byte_parity_summits");
  Require(result[0][1] != result[1][1], "the two window rules are not separated");
  std::remove(np.c_str());
  std::remove(sm.c_str());
  rmdir(work.c_str());
  std::printf("PASS test_control_summit_rule (both window rules, both values of byte_parity_summits)\n");
  return 0;
}
