#pragma once
#include "bam_fixed_reader.h"
#include "bam_reader_command.h"
#include <htslib/hfile.h>
#include <map>
#include <memory>
#include <queue>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace chromap {
namespace peaks {

// One current accepted alignment per source. Indexed pieces own entire
// chromosomes, so a duplicate or a control window never crosses a piece.
class PooledBamInput {
 public:
  PooledBamInput(const std::string& path, const std::string& command) : path(path) {
    if (command.empty() && path != "-") {
      file.reset(sam_open(path.c_str(), "rb"));
    } else {
      const int fd = command.empty() ? dup(STDIN_FILENO) : child_.Start(command, path);
      if (fd < 0) Fail("cannot open input stream");
      hFILE* handle = hdopen(fd, "r");
      if (!handle) { close(fd); Fail("cannot open input descriptor"); }
      file.reset(hts_hopen(handle, path.c_str(), "rb"));
      if (!file) { hclose_abruptly(handle); Fail("cannot read input stream"); }
    }
    if (!file || hts_get_format(file.get())->format != bam) Fail("expected BAM input");
    header.reset(sam_hdr_read(file.get()));
    if (!header || !record_) Fail("cannot initialize BAM reader");
  }

  void UseStream(htsThreadPool* pool, bool borrow_blocks) {
    if (pool && hts_set_thread_pool(file.get(), pool) < 0) Fail("cannot attach inflate workers");
    stream_.reset(new BamFixedReader(file->fp.bgzf, -1, borrow_blocks));
  }

  bool Select(const hts_idx_t* index, const std::string* chromosome) {
    int tid = chromosome ? sam_hdr_name2tid(header.get(), chromosome->c_str()) : HTS_IDX_NOCOOR;
    if (chromosome && tid < 0) return false;
    iter_.reset(sam_itr_queryi(index, tid, 0, HTS_POS_MAX));
    if (!iter_) Fail("cannot query BAM index");
    last_tid_ = last_pos_ = -1;
    return true;
  }

  bool Advance(FragmentInputStats& stats) {
    for (;;) {
      int32_t tid, pos;
      int status;
      if (stream_) {
        status = stream_->Next(header.get(), &tid, &pos, &fragment);
      } else {
        status = sam_itr_next(file.get(), iter_.get(), record_.get());
        if (status >= 0) {
          const auto& c = record_->core;
          tid = c.tid;
          pos = c.pos;
          int64_t bp;
          status = BampeFragmentFromFields(c.flag, tid, c.pos, c.mpos, c.isize,
                                           header.get(), &fragment, &bp);
        }
      }
      if (status == -1) return false;
      if (status < -1) Fail("truncated or invalid BAM record");
      ++stats.records_read;
      if (tid >= 0 && pos >= 0) {
        if (tid >= header->n_targets) Fail("invalid BAM reference ID");
        if (tid < last_tid_ || (tid == last_tid_ && pos < last_pos_))
          Fail("BAM records out of coordinate order while pooling");
        last_tid_ = tid;
        last_pos_ = pos;
      }
      if (status) {
        rank = ranks[tid];
        position = pos;
        return true;
      }
      ++stats.records_skipped;
    }
  }

  void Finish() {
    file.reset();
    std::string error;
    if (!child_.Wait(&error)) Fail(error);
  }

 private:
  void Fail(const std::string& message) const { throw std::runtime_error(path + ": " + message); }
  // Close the read end before waiting for an external producer, including on exceptions.
  BamCommand child_;
 public:
  const std::string path;
  std::unique_ptr<htsFile, decltype(&hts_close)> file{nullptr, hts_close};
  std::unique_ptr<sam_hdr_t, decltype(&sam_hdr_destroy)> header{nullptr, sam_hdr_destroy};
  std::vector<int> ranks;
  int rank = -1;
  int32_t position = -1;
  Fragment fragment;
 private:
  std::unique_ptr<BamFixedReader> stream_;
  std::unique_ptr<bam1_t, decltype(&bam_destroy1)> record_{bam_init1(), bam_destroy1};
  std::unique_ptr<hts_itr_t, decltype(&hts_itr_destroy)> iter_{nullptr, hts_itr_destroy};
  int32_t last_tid_ = -1, last_pos_ = -1;
};

using PooledInputs = std::vector<std::unique_ptr<PooledBamInput>>;

struct PooledReferences {
  std::vector<std::string> names;
  std::vector<int32_t> lengths;
  std::map<std::string, int> rank;

  PooledReferences(const PooledInputs& inputs, bool indexed) {
    std::map<std::string, uint32_t> lengths_by_name;
    std::map<std::string, std::set<std::string>> follows;
    std::map<std::string, unsigned> predecessors;
    for (const auto& input : inputs) {
      const auto& hdr = *input->header;
      for (int t = 0; t < hdr.n_targets; ++t) {
        const std::string name = hdr.target_name[t];
        auto added = lengths_by_name.emplace(name, hdr.target_len[t]);
        if (added.first->second != hdr.target_len[t])
          throw std::runtime_error(input->path + ": conflicting reference length for " + name);
        predecessors.emplace(name, 0);
        if (!indexed && t && follows[hdr.target_name[t-1]].insert(name).second)
          ++predecessors[name];
      }
    }
    // A header may omit references present in another file. Preserve the
    // order constraints from every header for streams that cannot seek.
    std::queue<std::string> ready;
    for (const auto& p : predecessors) if (!p.second) ready.push(p.first);
    while (!ready.empty()) {
      std::string name = ready.front();
      ready.pop();
      rank[name] = int(names.size());
      names.push_back(name);
      const auto length = lengths_by_name.at(name);
      lengths.push_back(length <= INT32_MAX ? int32_t(length) : 0);
      for (const auto& next : follows[name]) if (!--predecessors[next]) ready.push(next);
    }
    if (names.size() != lengths_by_name.size())
      throw std::runtime_error("pooled BAM streams have incompatible reference orders; index the files to read by chromosome");
  }

  void SetRanks(PooledInputs& inputs) const {
    for (auto& input : inputs)
      for (int t = 0; t < input->header->n_targets; ++t)
        input->ranks.push_back(rank.at(input->header->target_name[t]));
  }
};
}  // namespace peaks
}  // namespace chromap
