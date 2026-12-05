// A requested bedgraph_prefix is written, or the call fails before it writes anything.
#include "rapidmacs/fragments.h"
#include "rapidmacs/macs3_bed_callpeak.h"
#include "rapidmacs/macs3_frag_peak_pipeline.h"
#include "rapidmacs/macs3_frag_workspace.h"

#include <sys/stat.h>
#include <unistd.h>

#include <cstdio>
#include <cstdlib>
#include <memory>
#include <string>
#include <vector>

using namespace chromap::peaks;

namespace {

int failures = 0;
void Check(bool ok, const std::string& what) {
  if (!ok) {
    std::fprintf(stderr, "FAIL %s\n", what.c_str());
    ++failures;
  }
}

bool Exists(const std::string& path) {
  struct stat st;
  return stat(path.c_str(), &st) == 0;
}

std::unique_ptr<macs3::FragmentIterator> Input() {
  std::vector<macs3::FragmentRecord> in;
  for (int i = 0; i < 400; ++i) {
    macs3::FragmentRecord r;
    r.chrom_id = 0; r.start = 10000 + 7 * i; r.end = r.start + 200; r.count = 1;
    in.push_back(r);
  }
  return macs3::WrapVectorFragmentIterator(std::move(in), {"chr1"});
}

}  // namespace

int main() {
  char dir[] = "/tmp/rapidmacs_prefix_XXXXXX";
  if (!mkdtemp(dir)) return 1;
  const std::string d = dir;
  const std::string np = d + "/a.np", sm = d + "/a.sm", treat = d + "/x_treat_pileup.bdg",
                    lambda = d + "/x_control_lambda.bdg";
  Macs3FragPeakPipelineParams params;
  params.macs3_float_score_math = true;
  params.effective_genome_size = 1000000;
  params.bedgraph_prefix = d + "/x";
  std::string work, error;

  auto it = Input();
  Check(RunMacs3FragPeakPipelineFromSortedIterator(*it, params, {}, np, sm, "", "", &work, &error),
        "shared scorer: " + error);
  Check(Exists(treat) && Exists(lambda), "shared scorer writes both tracks");
  for (const auto& p : {np, sm, treat, lambda}) std::remove(p.c_str());

  const auto refused = [&](const std::string& what, bool ok) {
    Check(!ok && error.find("bedgraph_prefix") != std::string::npos, what + " refuses: " + error);
    for (const auto& p : {np, sm, treat, lambda}) Check(!Exists(p), what + " wrote " + p);
    error.clear();
  };
  it = Input();
  refused("sorted iterator, keep_intermediates_dir",
          RunMacs3FragPeakPipelineFromSortedIterator(*it, params, {}, np, sm, d + "/keep", "", &work, &error));
  it = Input();
  Macs3FragPeakPipelinePaths paths;
  paths.treat_bdg = d + "/explicit.bdg";
  refused("sorted iterator, explicit bedGraph",
          RunMacs3FragPeakPipelineFromSortedIterator(*it, params, paths, np, sm, "", "", &work, &error));
  it = Input();
  refused("iterator", RunMacs3FragPeakPipelineFromIterator(*it, params, {}, np, sm, "", "", &work, &error));
  std::vector<ChromFragments> chroms(1);
  chroms[0].name = "chr1";
  refused("fragments", RunMacs3FragPeakPipelineFromFragments(&chroms, params, {}, np, sm, "", "", &work, &error));
  Macs3FragPeakWorkspace workspace;
  refused("workspace",
          RunMacs3FragPeakPipelineFromWorkspace(&workspace, params, {}, np, sm, "", "", &work, &error));
  Macs3BedCallPeakParams bed;
  bed.nomodel = true;
  bed.bedgraph_prefix = params.bedgraph_prefix;
  Macs3BedCallPeakStats stats;
  refused("load-and-sort BED", RunMacs3BedCallPeak(d + "/missing.bed", bed, np, sm, &stats, &error));

  // A peak file and a track given the same name fail before either is written.
  it = Input();
  Check(!RunMacs3FragPeakPipelineFromSortedIterator(*it, params, {}, np, lambda, "", "", &work, &error) &&
            error.find("same file") != std::string::npos && !Exists(lambda) && !Exists(np),
        "summits named as the background track: " + error);

  rmdir((d + "/keep").c_str());
  rmdir(dir);
  if (!failures) std::puts("PASS bedgraph_prefix is written or refused");
  return failures != 0;
}
