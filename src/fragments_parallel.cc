// Block-parallel reader for BGZF fragments files.
//
// Data flow (all queues bounded):
//   htslib BGZF reader (its own inflate thread pool)
//     -> one producer thread cuts the inflated stream into chunks of whole lines
//     -> N parser threads turn chunks into batches of FragmentRecords
//     -> the caller of Next()/NextBatch() takes batches strictly in file order,
//        assigns global chromosome ids in first-seen order and delivers them.
// Because batches are consumed in order and each batch stops at its first bad
// line, the record sequence, the chromosome ids and the first error (with its
// line number) match the serial iterator exactly.

#include <htslib/bgzf.h>

#include <algorithm>
#include <condition_variable>
#include <cstdio>
#include <cstring>
#include <deque>
#include <map>
#include <mutex>
#include <sys/types.h>
#include <string>
#include <thread>
#include <unordered_map>
#include <utility>
#include <vector>

#include "fragment_line_parser.h"
#include "fragments_internal.h"

namespace macs3 {
namespace internal {

bool IsBgzfFile(const std::string& path) {
  std::FILE* fp = std::fopen(path.c_str(), "rb");
  if (fp == nullptr) return false;
  unsigned char hdr[12];
  bool ok = std::fread(hdr, 1, sizeof(hdr), fp) == sizeof(hdr) &&
            hdr[0] == 0x1f && hdr[1] == 0x8b && hdr[2] == 8 &&
            (hdr[3] & 4) != 0;
  if (ok) {
    const size_t xlen = static_cast<size_t>(hdr[10]) |
                        (static_cast<size_t>(hdr[11]) << 8);
    std::vector<unsigned char> extra(xlen);
    ok = xlen >= 6 && std::fread(extra.data(), 1, xlen, fp) == xlen;
    bool found = false;
    for (size_t i = 0; ok && i + 4 <= xlen;) {
      const size_t slen = static_cast<size_t>(extra[i + 2]) |
                          (static_cast<size_t>(extra[i + 3]) << 8);
      if (extra[i] == 'B' && extra[i + 1] == 'C' && slen == 2) {
        found = true;
        break;
      }
      i += 4 + slen;
    }
    ok = ok && found;
  }
  std::fclose(fp);
  return ok;
}

namespace {

constexpr size_t kChunkBytes = static_cast<size_t>(2) << 20;

struct Chunk {
  uint64_t seq = 0;
  std::vector<char> data;  // data.size() > len: room for a terminating NUL
  size_t len = 0;
};

struct Batch {
  std::vector<FragmentRecord> recs;  // chrom_id is batch-local until delivery
  std::vector<std::string> names;    // batch-local chromosomes, first-seen order
  int64_t n_lines = 0;
  bool has_error = false;
  int64_t error_line = 0;  // 1-based within the batch
  std::string error_reason;
  // With a selection by barcode: every well-formed row of the chunk, kept or
  // not (see macs3::FragmentRowTotals).
  int64_t rows = 0, row_bp = 0;
};

void ParseChunk(Chunk* chunk, Batch* batch, const BarcodeSet* barcodes) {
  char* p = chunk->data.data();
  char* const end = p + chunk->len;
  *end = '\0';
  batch->recs.reserve(chunk->len / 32 + 16);
  std::unordered_map<std::string, int32_t> index;
  int32_t last_id = -1;
  while (p < end) {
    char* nl = static_cast<char*>(std::memchr(p, '\n', end - p));
    char* line = p;
    size_t len;
    if (nl != nullptr) {
      len = static_cast<size_t>(nl - p);
      *nl = '\0';
      p = nl + 1;
    } else {
      len = static_cast<size_t>(end - p);
      p = end;
    }
    ++batch->n_lines;
    if (len > kMaxFragmentLineLen) {
      batch->has_error = true;
      batch->error_line = batch->n_lines;
      batch->error_reason = "line exceeds buffer (65536 bytes)";
      return;
    }
    ParsedFragmentLine parsed;
    const char* reason = nullptr;
    const LineStatus status =
        ParseFragmentLine(line, len, &parsed, &reason, barcodes != nullptr);
    if (status == LineStatus::kSkip) continue;
    if (status == LineStatus::kError) {
      batch->has_error = true;
      batch->error_line = batch->n_lines;
      batch->error_reason = reason;
      return;
    }
    if (barcodes != nullptr) {
      ++batch->rows;
      batch->row_bp += static_cast<int64_t>(parsed.end) - parsed.start;
      if (!barcodes->Contains(parsed.barcode, parsed.barcode_len)) continue;
    }
    if (last_id < 0 || batch->names[last_id] != parsed.chrom) {
      auto it = index.find(parsed.chrom);
      if (it == index.end()) {
        it = index.emplace(parsed.chrom,
                           static_cast<int32_t>(batch->names.size())).first;
        batch->names.push_back(parsed.chrom);
      }
      last_id = it->second;
    }
    FragmentRecord r;
    r.chrom_id = last_id;
    r.start = parsed.start;
    r.end = parsed.end;
    r.count = parsed.count;
    batch->recs.push_back(r);
  }
}

class BgzfParallelFragmentIterator final : public FragmentIterator {
 public:
  BgzfParallelFragmentIterator(const std::string& path, int threads,
                               const BarcodeSet* barcodes)
      : path_(path), barcodes_(barcodes) {
    fp_ = bgzf_open(path.c_str(), "r");
    if (fp_ == nullptr) {
      error_ = "failed to open fragments file: " + path;
      return;
    }
    const int parsers = std::max(1, threads);
    const int inflaters = std::max(1, threads / 2);
    if (inflaters > 1) bgzf_mt(fp_, inflaters, 64);
    max_in_flight_ = static_cast<uint64_t>(2 * parsers + 4);
    producer_ = std::thread([this] { ProducerLoop(); });
    for (int i = 0; i < parsers; ++i) {
      workers_.emplace_back([this] { WorkerLoop(); });
    }
  }

  ~BgzfParallelFragmentIterator() override {
    {
      std::lock_guard<std::mutex> lock(mu_);
      stop_ = true;
    }
    cv_work_.notify_all();
    cv_space_.notify_all();
    cv_result_.notify_all();
    if (producer_.joinable()) producer_.join();
    for (std::thread& t : workers_) t.join();
    if (fp_ != nullptr) bgzf_close(fp_);
  }

  std::string InputPath() const override { return path_; }

  bool RowTotals(FragmentRowTotals* totals) const override {
    if (barcodes_ == nullptr) return false;
    *totals = totals_;
    return true;
  }

  bool Next(FragmentRecord* out) override {
    if (cursor_ >= delivered_.size()) {
      if (!LoadBatch()) return false;
      cursor_ = 0;
    }
    *out = delivered_[cursor_++];
    return true;
  }

  bool NextBatch(const FragmentRecord** records, size_t* count) override {
    if (cursor_ >= delivered_.size()) {
      if (!LoadBatch()) return false;
      cursor_ = 0;
    }
    *records = delivered_.data() + cursor_;
    *count = delivered_.size() - cursor_;
    cursor_ = delivered_.size();
    return true;
  }

  const std::vector<std::string>& ChromNames() const override {
    return chrom_names_;
  }
  const std::string& Error() const override { return error_; }

 private:
  // Fetches the next non-empty batch into delivered_ (global chromosome ids).
  // A batch that ends at a bad line delivers the records before it, and the
  // error is reported on the following call, as the serial iterator does.
  bool LoadBatch() {
    delivered_.clear();
    if (fp_ == nullptr || done_) return false;
    for (;;) {
      if (error_pending_) {
        error_ = path_ + ":" + std::to_string(pending_line_) + ": " +
                 pending_reason_;
        done_ = true;
        return false;
      }
      Batch batch;
      if (!TakeNextBatch(&batch)) {
        done_ = true;
        return false;
      }
      if (batch.has_error) {
        error_pending_ = true;
        pending_line_ = base_line_ + batch.error_line;
        pending_reason_ = batch.error_reason;
      }
      base_line_ += batch.n_lines;
      totals_.rows += batch.rows;
      totals_.row_bp += batch.row_bp;
      if (batch.recs.empty()) continue;
      // Global ids in first-seen order: every name in this batch belongs to a
      // record delivered here, and earlier batches were interned first.
      std::vector<int32_t> to_global(batch.names.size());
      for (size_t i = 0; i < batch.names.size(); ++i) {
        to_global[i] = InternChrom(batch.names[i]);
      }
      for (FragmentRecord& r : batch.recs) r.chrom_id = to_global[r.chrom_id];
      delivered_.swap(batch.recs);
      return true;
    }
  }

  void ProducerLoop() {
    std::vector<char> carry;
    uint64_t seq = 0;
    std::string failure;
    for (;;) {
      std::vector<char> buf(carry.size() + kChunkBytes + 1);
      std::memcpy(buf.data(), carry.data(), carry.size());
      const ssize_t got = bgzf_read(fp_, buf.data() + carry.size(), kChunkBytes);
      // In multi-threaded mode htslib can report a damaged or truncated block
      // through errcode while returning the bytes read so far.
      if (got < 0 || fp_->errcode != 0) {
        failure = "bgzf read error (corrupt or truncated file): " + path_;
        break;
      }
      const size_t total = carry.size() + static_cast<size_t>(got);
      carry.clear();
      const bool eof = static_cast<size_t>(got) < kChunkBytes;
      size_t cut = total;
      bool last = eof;
      if (!eof) {
        size_t nl = total;
        while (nl > 0 && buf[nl - 1] != '\n') --nl;
        if (nl == 0) {
          if (total > kMaxFragmentLineLen) {
            last = true;  // an over-long line: the parser reports it
          } else {
            carry.assign(buf.begin(), buf.begin() + total);
            continue;
          }
        } else {
          cut = nl;
          carry.assign(buf.begin() + cut, buf.begin() + total);
        }
      }
      if (cut > 0) {
        Chunk c;
        c.seq = seq++;
        c.len = cut;
        c.data.swap(buf);
        std::unique_lock<std::mutex> lock(mu_);
        cv_space_.wait(lock, [&] {
          return stop_ || c.seq < consumed_ + max_in_flight_;
        });
        if (stop_) return;
        queue_.push_back(std::move(c));
        lock.unlock();
        cv_work_.notify_one();
      }
      if (last) break;
    }
    {
      std::lock_guard<std::mutex> lock(mu_);
      total_chunks_ = seq;
      producer_done_ = true;
      producer_error_ = failure;
    }
    cv_work_.notify_all();
    cv_result_.notify_all();
  }

  void WorkerLoop() {
    for (;;) {
      Chunk chunk;
      {
        std::unique_lock<std::mutex> lock(mu_);
        cv_work_.wait(lock, [&] {
          return stop_ || !queue_.empty() || producer_done_;
        });
        if (stop_) return;
        if (queue_.empty()) return;  // producer done and nothing left
        chunk = std::move(queue_.front());
        queue_.pop_front();
      }
      Batch batch;
      ParseChunk(&chunk, &batch, barcodes_);
      std::vector<char>().swap(chunk.data);
      {
        std::lock_guard<std::mutex> lock(mu_);
        results_.emplace(chunk.seq, std::move(batch));
      }
      cv_result_.notify_all();
    }
  }

  // Blocks until batch number `consumed_` is ready; false at end of stream or
  // after a producer-side read error (which sets error_).
  bool TakeNextBatch(Batch* out) {
    std::unique_lock<std::mutex> lock(mu_);
    cv_result_.wait(lock, [&] {
      return stop_ || results_.count(consumed_) != 0 ||
             (producer_done_ && consumed_ >= total_chunks_);
    });
    auto it = results_.find(consumed_);
    if (it == results_.end()) {
      if (!producer_error_.empty()) error_ = producer_error_;
      return false;
    }
    *out = std::move(it->second);
    results_.erase(it);
    ++consumed_;
    lock.unlock();
    cv_space_.notify_all();
    return true;
  }

  int32_t InternChrom(const std::string& name) {
    auto it = chrom_index_.find(name);
    if (it == chrom_index_.end()) {
      const int32_t id = static_cast<int32_t>(chrom_names_.size());
      chrom_names_.push_back(name);
      it = chrom_index_.emplace(name, id).first;
    }
    return it->second;
  }

  std::string path_;
  const BarcodeSet* barcodes_ = nullptr;
  FragmentRowTotals totals_;
  BGZF* fp_ = nullptr;
  uint64_t max_in_flight_ = 0;

  std::mutex mu_;
  std::condition_variable cv_work_, cv_space_, cv_result_;
  std::deque<Chunk> queue_;
  std::map<uint64_t, Batch> results_;
  uint64_t consumed_ = 0;  // next batch the caller takes
  uint64_t total_chunks_ = 0;
  bool producer_done_ = false;
  bool stop_ = false;
  std::string producer_error_;
  std::thread producer_;
  std::vector<std::thread> workers_;

  // Caller-side state.
  std::vector<FragmentRecord> delivered_;
  size_t cursor_ = 0;
  int64_t base_line_ = 0;
  bool error_pending_ = false;
  int64_t pending_line_ = 0;
  std::string pending_reason_;
  bool done_ = false;
  std::vector<std::string> chrom_names_;
  std::unordered_map<std::string, int32_t> chrom_index_;
  std::string error_;
};

}  // namespace

std::unique_ptr<FragmentIterator> OpenBgzfParallelFragmentIterator(
    const std::string& path, int threads, const BarcodeSet* barcodes) {
  std::unique_ptr<BgzfParallelFragmentIterator> it(
      new BgzfParallelFragmentIterator(path, threads, barcodes));
  if (!it->Error().empty()) return std::unique_ptr<FragmentIterator>();
  return std::unique_ptr<FragmentIterator>(it.release());
}

}  // namespace internal
}  // namespace macs3
