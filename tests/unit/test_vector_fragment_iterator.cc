// Unit: WrapVectorFragmentIterator yields the fragments in the order given
// and does not sort them. It is the adapter that turns an in-memory fragment
// buffer (e.g. from libchromap's mapping output) into a FragmentIterator for
// RunMacs3FragPeakPipelineFromSortedIterator, which requires the fragments
// grouped by chromosome and in nondecreasing start order and reports a
// violation as an error.
#include "rapidmacs/fragments.h"
#include "rapidmacs/macs3_frag_peak_pipeline.h"

#include <cassert>
#include <cstdio>
#include <string>
#include <vector>

namespace {

macs3::FragmentRecord Rec(int32_t cid, int32_t s, int32_t e, uint32_t c) {
  macs3::FragmentRecord r;
  r.chrom_id = cid; r.start = s; r.end = e; r.count = c;
  return r;
}

// Runs the sorted entry point on `in`; returns its result and error text.
bool RunSorted(std::vector<macs3::FragmentRecord> in, std::string* error) {
  std::vector<std::string> names = {"chr1", "chr2"};
  auto it = macs3::WrapVectorFragmentIterator(std::move(in), std::move(names));
  chromap::peaks::Macs3FragPeakPipelineParams params;
  std::string work_dir;
  const std::string np = "test_vector_fragment_iterator.narrowPeak";
  const std::string sm = "test_vector_fragment_iterator.summits.bed";
  const bool ok = chromap::peaks::RunMacs3FragPeakPipelineFromSortedIterator(
      *it, params, chromap::peaks::Macs3FragPeakPipelinePaths{}, np, sm, "", "",
      &work_dir, error);
  std::remove(np.c_str());
  std::remove(sm.c_str());
  return ok;
}

}  // namespace

int main() {
  // 1. Order is preserved, including an order no sort would produce.
  std::vector<macs3::FragmentRecord> in;
  in.push_back(Rec(1, 500, 600, 1));
  in.push_back(Rec(0, 1000, 1100, 2));
  in.push_back(Rec(1, 100, 200, 3));
  in.push_back(Rec(0, 50, 200, 2));
  in.push_back(Rec(0, 50, 150, 1));
  const std::vector<macs3::FragmentRecord> expected = in;

  std::vector<std::string> names = {"chr1", "chr2"};
  auto it = macs3::WrapVectorFragmentIterator(std::move(in), std::move(names));
  assert(it != nullptr);
  std::vector<macs3::FragmentRecord> out;
  macs3::FragmentRecord rec;
  while (it->Next(&rec)) out.push_back(rec);
  assert(it->Error().empty());
  assert(out.size() == expected.size());
  for (size_t i = 0; i < out.size(); ++i) {
    assert(out[i].chrom_id == expected[i].chrom_id);
    assert(out[i].start == expected[i].start);
    assert(out[i].end == expected[i].end);
    assert(out[i].count == expected[i].count);
  }
  assert(it->ChromNames().size() == 2);
  assert(it->ChromNames()[0] == "chr1");
  assert(it->ChromNames()[1] == "chr2");

  // 2. The sorted entry point accepts fragments in order. Fragments that
  //    share a start may come in any order of their ends.
  std::string error;
  std::vector<macs3::FragmentRecord> ordered;
  ordered.push_back(Rec(0, 50, 200, 1));
  ordered.push_back(Rec(0, 50, 150, 1));
  ordered.push_back(Rec(0, 1000, 1100, 1));
  ordered.push_back(Rec(1, 100, 200, 1));
  ordered.push_back(Rec(1, 500, 600, 1));
  if (!RunSorted(ordered, &error)) {
    std::fprintf(stderr, "ordered input rejected: %s\n", error.c_str());
    return 1;
  }

  // 3. It rejects a start that goes backwards within a chromosome ...
  std::vector<macs3::FragmentRecord> bad_start;
  bad_start.push_back(Rec(0, 1000, 1100, 1));
  bad_start.push_back(Rec(0, 50, 150, 1));
  error.clear();
  assert(!RunSorted(bad_start, &error));
  assert(error.find("not start-sorted") != std::string::npos);

  // ... and a chromosome that comes back after another.
  std::vector<macs3::FragmentRecord> bad_chrom;
  bad_chrom.push_back(Rec(1, 100, 200, 1));
  bad_chrom.push_back(Rec(0, 50, 150, 1));
  error.clear();
  assert(!RunSorted(bad_chrom, &error));
  assert(error.find("not chrom-grouped") != std::string::npos);

  std::printf("PASS test_vector_fragment_iterator (order preserved; sorted entry "
              "point accepts ordered input and rejects unordered input)\n");
  return 0;
}
