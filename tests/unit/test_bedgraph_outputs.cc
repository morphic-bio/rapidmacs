// -B in the library: no output replaces an input, and outputs replace earlier
// files together or not at all.
#include "../../src/staged_files.h"
#include "rapidmacs/bampe_stream.h"
#include "rapidmacs/fragments.h"
#include "rapidmacs/macs3_bed_callpeak.h"
#include "rapidmacs/macs3_frag_peak_pipeline.h"

#include <dirent.h>
#include <sys/stat.h>
#include <unistd.h>

#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iterator>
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

std::string Read(const std::string& path) {
  std::ifstream in(path);
  return std::string(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
}

void Write(const std::string& path, const std::string& text) { std::ofstream(path) << text; }

int Entries(const std::string& dir) {
  int n = 0;
  if (DIR* d = opendir(dir.c_str())) {
    while (dirent* e = readdir(d)) n += e->d_name[0] != '.' || std::string(e->d_name).size() > 2;
    closedir(d);
  }
  return n;
}

std::string Lines(const std::string& tail) {
  std::string text;
  for (int i = 0; i < 400; ++i)
    text += "chr1\t" + std::to_string(10000 + 7 * i) + "\t" + std::to_string(10200 + 7 * i) + tail + "\n";
  return text;
}

}  // namespace

int main() {
  char dir[] = "/tmp/rapidmacs_outputs_XXXXXX";
  if (!mkdtemp(dir)) return 1;
  const std::string d = std::string(dir) + "/", treat = d + "x_treat_pileup.bdg",
                    lambda = d + "x_control_lambda.bdg", np = d + "a.np", sm = d + "a.sm";
  std::string error;
  int64_t bytes = 0;

  // StagedFiles: both or neither.
  Write(treat, "old t");
  {
    StagedFiles files;
    std::fputs("new t", files.Open(treat));
    std::fputs("new l", files.Open(lambda));
    Check(files.Close(&bytes, &error) && bytes == 10, "bytes " + std::to_string(bytes));
    Check(Read(treat) == "old t" && access(lambda.c_str(), F_OK) != 0, "nothing is replaced before Commit");
    Check(files.Commit(&error) && Read(treat) == "new t" && Read(lambda) == "new l", "commit " + error);
  }
  for (int second = 0; second < 2; ++second) {
    Write(treat, "old t");
    Write(lambda, "old l");
    const std::string lost = second ? lambda : treat, kept = second ? treat : lambda;
    {
      StagedFiles files;
      std::fputs("new t", files.Open(treat));
      std::fputs("new l", files.Open(lambda));
      Check(files.Close(&bytes, &error), error);
      std::remove(lost.c_str());
      mkdir(lost.c_str(), 0700);  // a destination that can no longer be replaced
      Check(!files.Commit(&error), "commit over a directory fails");
      Check(Read(kept) == (second ? "old t" : "old l"), "the other file is put back");
    }
    rmdir(lost.c_str());
    Check(Entries(d) == 1, "no leftovers: " + std::to_string(Entries(d)));
    std::remove(kept.c_str());
  }
  {
    StagedFiles files;
    Check(files.Open(d + "missing/x") == nullptr, "a missing directory is refused");
    mkdir((d + "isdir").c_str(), 0700);
    Check(files.Open(d + "isdir") == nullptr, "a directory is refused");
    rmdir((d + "isdir").c_str());
  }

  // Every way to give the library a named file refuses to replace it.
  const std::string bed = Lines("\t.\t0\t+"), frag = Lines("\tb\t1"), bedpe = Lines("");
  for (const std::string& track : {treat, lambda})
    for (bool control : {false, true}) {
      Write(track, bed);
      Write(d + "other", bed);
      Macs3BedCallPeakParams params;
      params.input_format = "BED";
      params.nomodel = true;
      params.extsize = 200;
      params.effective_genome_size = 1000000;
      params.bedgraph_prefix = d + "x";
      Macs3BedCallPeakStats stats;
      error.clear();
      const auto status = RunMacs3BedStreamCallPeak(control ? d + "other" : track, control ? track : "",
                                                    params, 1, np, sm, &stats, &error, nullptr);
      Check(status == Macs3BedStreamStatus::error && error.find("is also the input") != std::string::npos,
            "single-end library call: " + error);
      Check(Read(track) == bed && access(np.c_str(), F_OK) != 0, "single-end input unchanged");
      for (const auto& p : {track, d + "other"}) std::remove(p.c_str());
    }
  for (const std::string& track : {treat, lambda}) {
    Write(track, frag);
    auto it = macs3::OpenFileFragmentIterator(track);
    Macs3FragPeakPipelineParams params;
    params.macs3_float_score_math = true;
    params.effective_genome_size = 1000000;
    params.bedgraph_prefix = d + "x";
    std::string work;
    error.clear();
    Check(!RunMacs3FragPeakPipelineFromSortedIterator(*it, params, {}, np, sm, "", "", &work, &error) &&
              error.find("is also the input") != std::string::npos,
          "file iterator: " + error);
    Check(Read(track) == frag && access(np.c_str(), F_OK) != 0, "fragment input unchanged");
    std::remove(track.c_str());

    Write(track, bedpe);
    BamStreamTracks tracks;
    TextFragmentOptions options;
    options.windows.treatment_local = true;
    options.windows.llocal = 10000;
    TextFragmentStats text;
    std::vector<BamFragmentTotals> totals;
    error.clear();
    Check(StreamTextFragments({track}, options, &tracks, &totals, &text, &error) == BamStreamResult::ok &&
              tracks.inputs.size() == 1,
          "reader records its input: " + error);
    params.treatment_fragment_length_bp = 200;
    Check(!CallBamStreamPeaks(&tracks, nullptr, params, np, sm, nullptr, &error) &&
              error.find("is also the input") != std::string::npos,
          "direct call: " + error);
    Check(Read(track) == bedpe && access(np.c_str(), F_OK) != 0, "BEDPE input unchanged");
    std::remove(track.c_str());
  }
  // Peak files with one name: neither is lost.
  {
    Write(d + "t", bedpe);
    for (const std::string& same : {np, std::string(dir) + "/./a.np"}) {
      BamStreamTracks tracks;
      TextFragmentOptions options;
      options.windows.treatment_local = true;
      options.windows.llocal = 10000;
      TextFragmentStats text;
      std::vector<BamFragmentTotals> totals;
      error.clear();
      Check(StreamTextFragments({d + "t"}, options, &tracks, &totals, &text, &error) == BamStreamResult::ok, error);
      Macs3FragPeakPipelineParams params;
      params.macs3_float_score_math = true;
      params.effective_genome_size = 1000000;
      params.treatment_fragment_length_bp = 200;
      params.bedgraph_prefix = d + "x";
      Check(!CallBamStreamPeaks(&tracks, nullptr, params, np, same, nullptr, &error) &&
                error.find("same file") != std::string::npos && access(np.c_str(), F_OK) != 0,
            "peaks and summits share a name: " + error);
    }
    // A failing before_bedgraphs leaves earlier tracks.
    Write(treat, "old t");
    Write(lambda, "old l");
    BamStreamTracks tracks;
    TextFragmentOptions options;
    options.windows.treatment_local = true;
    options.windows.llocal = 10000;
    TextFragmentStats text;
    std::vector<BamFragmentTotals> totals;
    StreamTextFragments({d + "t"}, options, &tracks, &totals, &text, &error);
    Macs3FragPeakPipelineParams params;
    params.macs3_float_score_math = true;
    params.effective_genome_size = 1000000;
    params.treatment_fragment_length_bp = 200;
    params.bedgraph_prefix = d + "x";
    params.before_bedgraphs = [](std::string* message) { *message = "no"; return false; };
    error.clear();
    Check(!CallBamStreamPeaks(&tracks, nullptr, params, np, sm, nullptr, &error) && error == "no" &&
              Read(treat) == "old t" && Read(lambda) == "old l",
          "before_bedgraphs: " + error);
    for (const auto& p : {np, sm, treat, lambda, d + "t"}) std::remove(p.c_str());
  }
  // A null output is an error, not a crash (documented behaviour of the reader).
  error.clear();
  Check(StreamBamTracks(d + "missing.bam", 2, 1, BamWindowParams(), nullptr, &error) == BamStreamResult::error,
        "null output");
  Check(StreamBamTracks(d + "missing.bam", 1, 1, BamWindowParams(), nullptr, &error) == BamStreamResult::error,
        "null output, one thread");
  Check(Entries(d) == 0, "no leftovers at the end: " + std::to_string(Entries(d)));
  rmdir(dir);
  if (!failures) std::puts("PASS library outputs never replace an input and change together");
  return failures != 0;
}
