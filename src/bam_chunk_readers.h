#pragma once

#include "bam_pair_history.h"
#include "pooled_bam_input.h"
#include <algorithm>
#include <array>
#include <atomic>
#include <condition_variable>
#include <cstdlib>
#include <cstring>
#include <fcntl.h>
#include <htslib/bgzf.h>
#include <htslib/hfile.h>
#include <map>
#include <mutex>
#include <sys/stat.h>
#include <thread>
#include <unistd.h>
#include <vector>

namespace chromap {
namespace peaks {

// Regular BAM files of one role read without an index. A worker takes a chunk
// of one file, about kChunkBytes of compressed BGZF blocks, inflates it with
// its own htslib handle and parses its records on the same thread, so no
// inflated block moves between threads and no worker waits for another.
//
// A record can cross chunks, so a chunk does not know where its first record
// starts. The worker takes the first offset from which several records in a
// row have consistent BAM fields, and keeps the head of the record it ends in.
// The merge checks each chunk against the one before it: the record carried
// over must end exactly at the chosen offset. It then parses that record from
// the two heads. A chunk that cannot be checked or fails the check is read
// again by the merge, sequentially, from the known record start, so the rows,
// counts, order checks and errors are those of PooledBamInput::Advance in every
// case. When its next chunk is not ready, the merge reads a chunk itself.
class BamChunkReaders {
 public:
  static constexpr int64_t kChunkBytes = 512 * 1024;
  template <class T>
  using Mapped = std::vector<T, BamHistoryAllocator<T>>;
  struct Row {
    int32_t rank, position, start, end;
  };

 private:
  // The head (up to the 36 fixed bytes) of a record that has not ended, and
  // how many of its bytes earlier chunks hold.
  struct Carry {
    std::array<uint8_t, 36> head;
    unsigned head_size = 0;
    uint64_t seen = 0;
    uint64_t skip = 0;  // first chunk only: header bytes before the first record
  };
  struct Slot {
    int64_t chunk = -1;
    Mapped<Row> rows;
    FragmentInputStats stats;
    bool checked = false;  // order keys of the first and last placed record
    int32_t first_tid = -1, first_pos = -1, last_tid = -1, last_pos = -1;
    bool last = false, ready = false;
    std::string error;  // raised after the rows; prefixed by the path unless own_error
    bool own_error = false;
    bool unchecked = false;  // no first record chosen: the merge reads it again
    uint64_t first = 0;      // offset of the first record that starts in the chunk
    uint64_t size = 0;       // inflated bytes
    std::array<uint8_t, 36> prefix;  // the chunk's first bytes
    Carry tail;              // the record in progress at the end of the chunk
  };
  // Each file has its own lock; the merge waits on `ready` for its next chunk.
  // Claims use the shared lock and read `consumed` and `end_chunk` without it.
  struct File {
    PooledBamInput* input = nullptr;
    int fd = -1;
    int64_t size = 0, first_block = 0;
    uint64_t first_skip = 0;
    int64_t claimed = 0;  // under claim_mutex_
    std::atomic<int64_t> consumed{0}, end_chunk{INT64_MAX};
    std::vector<Slot> slots;
    std::map<int64_t, int64_t> starts;  // chunk -> offset of its first block
    std::mutex mutex;
    std::condition_variable ready;
  };
  struct Walked {
    size_t first = 0, after = 0;  // records starting and ending in the chunk
    bool carried_ends = false;    // the carried record ends in this chunk
    std::string error;
  };
  struct Handle {
    BGZF* bgzf = nullptr;
    Handle() = default;
    Handle(const Handle&) = delete;
    Handle(Handle&& o) noexcept : bgzf(o.bgzf) { o.bgzf = nullptr; }
    ~Handle() {
      if (bgzf) bgzf_close(bgzf);
    }
  };
  struct Scratch {
    std::vector<Handle> handles;
    Mapped<uint8_t> data;
    std::vector<uint8_t> scan;
  };

 public:
  // The merge's view of one file.
  class Source {
   public:
    Source(BamChunkReaders& owner, size_t file)
        : path(owner.files_[file].input->path), owner_(owner), file_(file) {}
    bool Advance(FragmentInputStats& stats) {
      for (;;) {
        if (slot_ && row_ < slot_->rows.size()) {
          const Row& row = slot_->rows[row_++];
          rank = row.rank;
          position = row.position;
          fragment.start = row.start;
          fragment.end = row.end;
          return true;
        }
        if (!owner_.NextChunk(file_, &slot_, stats, &last_tid_, &last_pos_, &tail_)) return false;
        row_ = 0;
      }
    }
    const std::string& path;
    int rank = -1;
    int32_t position = -1;
    Fragment fragment;

   private:
    BamChunkReaders& owner_;
    size_t file_;
    Slot* slot_ = nullptr;
    size_t row_ = 0;
    int32_t last_tid_ = -1, last_pos_ = -1;
    Carry tail_;
  };

  BamChunkReaders(PooledInputs& inputs, int workers) : files_(inputs.size()) {
    window_ = std::max<int64_t>(4, 2 * int64_t(workers));
    // For tests: chunks of a few blocks put many records across chunk ends.
    if (const char* env = std::getenv("RAPIDMACS_BAM_CHUNK_BYTES"))
      if (std::atoll(env) > 0) chunk_bytes_ = std::atoll(env);
    for (size_t f = 0; f < inputs.size(); ++f) {
      auto& file = files_[f];
      file.input = inputs[f].get();
      const int64_t start = bgzf_tell(file.input->file->fp.bgzf);
      file.first_block = start >> 16;
      file.first_skip = uint64_t(start & 0xffff);
      file.fd = open(file.input->path.c_str(), O_RDONLY);
      struct stat st;
      if (file.fd < 0 || fstat(file.fd, &st) != 0) Fail(f, "cannot open input");
      file.size = st.st_size;
      file.slots.resize(size_t(window_));
    }
    merge_.handles.resize(files_.size());
    for (size_t f = 0; f < files_.size(); ++f) sources.emplace_back(new Source(*this, f));
    try {
      for (int w = 0; w < workers; ++w) threads_.emplace_back([this] { Work(); });
    } catch (...) {
      Stop();
      Close();
      throw;
    }
  }
  ~BamChunkReaders() {
    Stop();
    Close();
  }
  BamChunkReaders(const BamChunkReaders&) = delete;
  BamChunkReaders& operator=(const BamChunkReaders&) = delete;

  std::vector<std::unique_ptr<Source>> sources;
  // Chunks the merge joined to the previous one, and chunks it read again.
  size_t joined() const { return joined_; }
  size_t reread() const { return reread_; }

 private:
  [[noreturn]] void Fail(size_t f, const std::string& message) const {
    throw std::runtime_error(files_[f].input->path + ": " + message);
  }
  void Stop() {
    {
      std::lock_guard<std::mutex> lock(claim_mutex_);
      stop_ = true;
    }
    space_.notify_all();
    for (auto& t : threads_) t.join();
    threads_.clear();
  }
  void Close() {
    for (auto& file : files_)
      if (file.fd >= 0) close(file.fd);
  }

  // Called by the merge: release the chunk it has read, wait for the next and
  // join it to the one before.
  bool NextChunk(size_t f, Slot** current, FragmentInputStats& stats, int32_t* last_tid,
                 int32_t* last_pos, Carry* tail) {
    auto& file = files_[f];
    if (*current) {
      const Slot& done = **current;
      if (!done.error.empty()) {
        if (done.own_error) throw std::runtime_error(done.error);
        Fail(f, done.error);
      }
      if (done.last) return false;
      *tail = done.tail;
      {
        std::lock_guard<std::mutex> lock(file.mutex);
        const int64_t consumed = file.consumed.load();
        file.slots[size_t(consumed % window_)] = Slot();
        file.consumed.store(consumed + 1);
      }
      *current = nullptr;
      { std::lock_guard<std::mutex> claim(claim_mutex_); }
      space_.notify_one();
    }
    const int64_t want = file.consumed.load();
    Slot& slot = file.slots[size_t(want % window_)];
    std::unique_lock<std::mutex> lock(file.mutex);
    while (!(slot.ready && slot.chunk == want)) {
      if (want >= file.end_chunk.load()) return false;
      // Read some chunk while this one is not ready.
      size_t g;
      int64_t k;
      if (TryClaim(&g, &k)) {
        lock.unlock();
        Publish(g, k, Process(g, k, merge_));
        lock.lock();
        continue;
      }
      file.ready.wait(lock);
    }
    lock.unlock();
    if (want > 0) Join(f, *tail, &slot, last_tid, last_pos);
    stats.records_read += slot.stats.records_read;
    stats.records_skipped += slot.stats.records_skipped;
    if (slot.checked) {
      if (slot.first_tid < *last_tid || (slot.first_tid == *last_tid && slot.first_pos < *last_pos))
        Fail(f, "BAM records out of coordinate order while pooling");
      *last_tid = slot.last_tid;
      *last_pos = slot.last_pos;
    }
    *current = &slot;
    return true;
  }

  // The record carried from the previous chunk must end where this chunk's
  // first record was taken to start. Parse it from the two heads; otherwise
  // read the chunk again from the record start that is known.
  void Join(size_t f, const Carry& carried, Slot* slot, int32_t* last_tid, int32_t* last_pos) {
    uint64_t expected = 0;
    std::array<uint8_t, 36> head;
    bool joined = !slot->unchecked;
    if (joined && carried.seen) {
      const size_t more = 36 - carried.head_size;
      if (slot->size < more) {
        joined = false;
      } else {
        std::memcpy(head.data(), carried.head.data(), carried.head_size);
        std::memcpy(head.data() + carried.head_size, slot->prefix.data(), more);
        const int32_t length = le_to_i32(head.data());
        if (length < 32 || uint64_t(length) + 4 < carried.seen) joined = false;
        else expected = uint64_t(length) + 4 - carried.seen;
      }
    }
    if (joined && expected != slot->first) joined = false;
    if (!joined) {
      ++reread_;
      Reread(f, carried, slot);
      return;
    }
    ++joined_;
    if (!carried.seen) return;
    // The carried record comes before the chunk's own rows.
    Slot front;
    if (!Record(f, head.data(), &front, last_tid, last_pos)) Fail(f, front.error);
    slot->stats.records_read += front.stats.records_read;
    slot->stats.records_skipped += front.stats.records_skipped;
    if (!front.rows.empty()) slot->rows.insert(slot->rows.begin(), front.rows[0]);
  }

  // The fields of one record with the checks and counts of
  // PooledBamInput::Advance, against the running order keys.
  bool Record(size_t f, const uint8_t* p, Slot* slot, int32_t* last_tid, int32_t* last_pos) const {
    const PooledBamInput& input = *files_[f].input;
    const bam_hdr_t* header = input.header.get();
    const int32_t tid = le_to_i32(p + 4), pos = le_to_i32(p + 8);
    Fragment fragment;
    int64_t bp;
    const bool accept = BampeFragmentFromFields(le_to_u32(p + 16) >> 16, tid, pos,
                                                le_to_i32(p + 28), le_to_i32(p + 32), header,
                                                &fragment, &bp);
    ++slot->stats.records_read;
    if (tid >= 0 && pos >= 0) {
      if (tid >= header->n_targets) {
        slot->error = "invalid BAM reference ID";
        return false;
      }
      if (tid < *last_tid || (tid == *last_tid && pos < *last_pos)) {
        slot->error = "BAM records out of coordinate order while pooling";
        return false;
      }
      *last_tid = tid;
      *last_pos = pos;
    }
    if (accept)
      slot->rows.push_back({input.ranks[size_t(tid)], pos, fragment.start, fragment.end});
    else
      ++slot->stats.records_skipped;
    return true;
  }

  static bool IsBgzfHeader(const uint8_t* p) {
    return p[0] == 0x1f && p[1] == 0x8b && p[2] == 8 && p[3] == 4 && p[10] == 6 && p[11] == 0 &&
           p[12] == 'B' && p[13] == 'C' && p[14] == 2 && p[15] == 0;
  }
  // The first block at or after `from` whose stated size leads to another
  // block header or to the end of the file; the file size if there is none.
  static int64_t Scan(const File& file, int64_t from, std::vector<uint8_t>& buf) {
    buf.resize(32768 + 18);
    for (int64_t base = from; base < file.size;) {
      const ssize_t got = pread(file.fd, buf.data(), buf.size(), base);
      if (got < 18) return file.size;
      for (size_t i = 0; i + 18 <= size_t(got); ++i) {
        if (!IsBgzfHeader(&buf[i])) continue;
        const int64_t next =
            base + int64_t(i) + (int64_t(buf[i + 16]) | int64_t(buf[i + 17]) << 8) + 1;
        if (next == file.size) return base + int64_t(i);
        if (next > file.size) continue;
        uint8_t head[18];
        if (pread(file.fd, head, sizeof head, next) == ssize_t(sizeof head) && IsBgzfHeader(head))
          return base + int64_t(i);
      }
      base += got - 17;
    }
    return file.size;
  }
  int64_t ChunkStart(size_t f, int64_t k, std::vector<uint8_t>& buf) {
    auto& file = files_[f];
    if (k == 0) return file.first_block;
    {
      std::lock_guard<std::mutex> lock(file.mutex);
      const auto it = file.starts.find(k);
      if (it != file.starts.end()) return it->second;
    }
    const int64_t start = Scan(file, file.first_block + k * chunk_bytes_, buf);
    std::lock_guard<std::mutex> lock(file.mutex);
    file.starts.emplace(k, start);
    return start;
  }

  // A chunk of the file whose merge has the fewest chunks ready or in progress.
  bool PickLocked(size_t* f, int64_t* k) {
    int best = -1;
    int64_t fewest = 0;
    for (size_t i = 0; i < files_.size(); ++i) {
      const auto& file = files_[i];
      const int64_t consumed = file.consumed.load();
      if (file.claimed >= file.end_chunk.load() || file.claimed >= consumed + window_) continue;
      if (best < 0 || file.claimed - consumed < fewest) {
        best = int(i);
        fewest = file.claimed - consumed;
      }
    }
    if (best < 0) return false;
    *f = size_t(best);
    *k = files_[*f].claimed++;
    return true;
  }
  bool Claim(size_t* f, int64_t* k) {
    std::unique_lock<std::mutex> lock(claim_mutex_);
    for (;;) {
      if (stop_) return false;
      if (PickLocked(f, k)) return true;
      space_.wait(lock);
    }
  }
  bool TryClaim(size_t* f, int64_t* k) {
    std::lock_guard<std::mutex> lock(claim_mutex_);
    return !stop_ && PickLocked(f, k);
  }

  void Work() {
    Scratch scratch;
    scratch.handles.resize(files_.size());
    size_t f;
    int64_t k;
    while (Claim(&f, &k)) Publish(f, k, Process(f, k, scratch));
  }

  void Publish(size_t f, int64_t k, Slot result) {
    auto& file = files_[f];
    bool wanted;
    {
      std::lock_guard<std::mutex> lock(file.mutex);
      file.starts.erase(k);
      if (result.chunk < 0) {
        // Past the last block: this chunk does not exist.
        if (k < file.end_chunk.load()) file.end_chunk.store(k);
        wanted = true;
      } else {
        result.ready = true;
        file.slots[size_t(k % window_)] = std::move(result);
        wanted = k == file.consumed.load();
      }
    }
    if (wanted) file.ready.notify_one();
  }

  // Inflate and parse chunk k. The first chunk starts at a known record.
  Slot Process(size_t f, int64_t k, Scratch& scratch) {
    auto& file = files_[f];
    Slot result;
    try {
      const int64_t start = ChunkStart(f, k, scratch.scan);
      if (start >= file.size) return result;  // chunk -1: none
      result.chunk = k;
      const int64_t end = ChunkStart(f, k + 1, scratch.scan);
      result.last = end >= file.size;
      bool failed = false;
      Inflate(f, scratch.handles[f], start, end, scratch.data, &failed);
      const auto& data = scratch.data;
      result.size = data.size();
      std::memcpy(result.prefix.data(), data.data(), std::min<size_t>(36, data.size()));
      if (k == 0) {
        Carry in;
        in.skip = file.first_skip;
        ReadFrom(f, data, in, failed, &result);
        return result;
      }
      if (failed) {
        result.unchecked = true;
        return result;
      }
      const size_t first = FirstRecord(f, data);
      if (first == SIZE_MAX) {
        result.unchecked = true;
        return result;
      }
      // Records that start and end in the chunk.
      size_t p = first;
      const size_t n = data.size();
      while (p + 36 <= n) {
        const int32_t length = le_to_i32(data.data() + p);
        if (length < 32) {
          result.unchecked = true;
          return result;
        }
        if (size_t(length) + 4 > n - p) break;
        p += size_t(length) + 4;
      }
      result.first = first;
      result.tail.head_size = unsigned(std::min<size_t>(36, n - p));
      std::memcpy(result.tail.head.data(), data.data() + p, result.tail.head_size);
      result.tail.seen = n - p;
      Walked walked;
      walked.first = first;
      walked.after = p;
      Parse(f, data, Carry(), walked, &result);
      if (result.error.empty() && result.last && result.tail.seen)
        result.error = "truncated or invalid BAM record";
    } catch (const std::exception& e) {
      result.chunk = k;
      result.error = e.what();
      result.own_error = true;
    }
    return result;
  }

  // Read a chunk from a known record start: the first chunk, or one the merge
  // could not join.
  void ReadFrom(size_t f, const Mapped<uint8_t>& data, const Carry& in, bool failed, Slot* slot) const {
    Carry out;
    Walked walked = Walk(data, in, &out);
    if (walked.error.empty() && (failed || (slot->last && (out.head_size || out.seen))))
      walked.error = "truncated or invalid BAM record";
    Parse(f, data, in, walked, slot);
    if (slot->error.empty()) slot->error = walked.error;
    slot->tail = out;
  }
  void Reread(size_t f, const Carry& carried, Slot* slot) {
    auto& file = files_[f];
    const int64_t k = slot->chunk;
    Slot result;
    result.chunk = k;
    try {
      const int64_t start = ChunkStart(f, k, merge_.scan);
      const int64_t end = ChunkStart(f, k + 1, merge_.scan);
      result.last = end >= file.size;
      bool failed = false;
      Inflate(f, merge_.handles[f], start, end, merge_.data, &failed);
      ReadFrom(f, merge_.data, carried, failed, &result);
      std::lock_guard<std::mutex> lock(file.mutex);
      file.starts.erase(k);
      file.starts.erase(k + 1);
    } catch (const std::exception& e) {
      result.error = e.what();
      result.own_error = true;
    }
    result.ready = true;
    *slot = std::move(result);
  }

  // The blocks of [start, end) in order. On a read error keep what was inflated.
  void Inflate(size_t f, Handle& handle, int64_t start, int64_t end, Mapped<uint8_t>& data,
               bool* failed) {
    data.clear();
    if (!handle.bgzf) {
      handle.bgzf = bgzf_open(files_[f].input->path.c_str(), "r");
      if (!handle.bgzf) Fail(f, "cannot open input");
    }
    BGZF* fp = handle.bgzf;
    if (bgzf_seek(fp, start << 16, SEEK_SET) < 0) {
      *failed = true;
      return;
    }
    int64_t at = start;
    while (at < end) {
      if (bgzf_read_block(fp) < 0) {
        *failed = true;
        return;
      }
      const int64_t next = htell(fp->fp);
      if (next <= at) break;  // the file ended early
      const auto* bytes = static_cast<const uint8_t*>(fp->uncompressed_block);
      data.insert(data.end(), bytes, bytes + fp->block_length);
      at = next;
    }
    if (at != end) *failed = true;
  }

  // Whether a record can start here: its fixed fields are consistent with the
  // header and its own length, and its name ends where it says.
  bool Plausible(size_t f, const uint8_t* r, size_t available) const {
    if (available < 36) return false;
    const bam_hdr_t* header = files_[f].input->header.get();
    const int32_t length = le_to_i32(r), tid = le_to_i32(r + 4), pos = le_to_i32(r + 8);
    const unsigned name = r[12], cigar = le_to_u16(r + 16);
    const int32_t sequence = le_to_i32(r + 20), mate_tid = le_to_i32(r + 24),
                  mate_pos = le_to_i32(r + 28);
    if (length < 32 || length > (1 << 28) || name < 1 || sequence < 0) return false;
    if (tid < -1 || tid >= header->n_targets || mate_tid < -1 || mate_tid >= header->n_targets)
      return false;
    if (pos < -1 || mate_pos < -1) return false;
    const uint64_t needed = 32 + uint64_t(name) + 4 * uint64_t(cigar) +
                            (uint64_t(sequence) + 1) / 2 + uint64_t(sequence);
    if (needed > uint64_t(length)) return false;
    if (available >= 36 + size_t(name)) {
      if (r[36 + name - 1] != 0) return false;
      for (unsigned i = 0; i + 1 < name; ++i)
        if (r[36 + i] < 33 || r[36 + i] > 126) return false;
    }
    return true;
  }
  // The first offset from which eight records in a row, or all the records up
  // to the end of the chunk, are plausible. SIZE_MAX if there is none.
  size_t FirstRecord(size_t f, const Mapped<uint8_t>& data) const {
    const uint8_t* d = data.data();
    const size_t n = data.size();
    for (size_t o = 0; o + 36 <= n; ++o) {
      if (!Plausible(f, d + o, n - o)) continue;
      size_t p = o + size_t(le_to_i32(d + o)) + 4;
      int good = 1;
      while (good < 8 && p + 36 <= n && Plausible(f, d + p, n - p)) {
        p += size_t(le_to_i32(d + p)) + 4;
        ++good;
      }
      if (good >= 8 || p + 36 > n) return o;
    }
    return SIZE_MAX;
  }

  // Follow the record lengths from a known start and say how the next chunk begins.
  static Walked Walk(const Mapped<uint8_t>& data, const Carry& in, Carry* out) {
    Walked w;
    const uint8_t* d = data.data();
    const size_t n = data.size();
    size_t p = 0;
    if (in.seen) {
      Carry c = in;
      const size_t take = std::min<size_t>(36 - c.head_size, n);
      std::memcpy(c.head.data() + c.head_size, d, take);
      c.head_size += unsigned(take);
      c.seen += take;
      p = take;
      if (c.head_size < 36) {
        *out = c;
        w.first = w.after = n;
        return w;
      }
      const int32_t length = le_to_i32(c.head.data());
      if (length < 32) {
        w.error = "truncated or invalid BAM record";
        return w;
      }
      const uint64_t rest = uint64_t(length) + 4 - c.seen;
      if (rest > n - p) {
        c.seen += n - p;
        *out = c;
        w.first = w.after = n;
        return w;
      }
      p += size_t(rest);
      w.carried_ends = true;
    } else {
      p = size_t(std::min<uint64_t>(in.skip, n));
    }
    w.first = p;
    while (p + 36 <= n) {
      const int32_t length = le_to_i32(d + p);
      if (length < 32) {
        w.after = p;
        w.error = "truncated or invalid BAM record";
        return w;
      }
      const size_t total = size_t(length) + 4;
      if (total > n - p) break;
      p += total;
    }
    w.after = p;
    out->head_size = unsigned(std::min<size_t>(36, n - p));
    std::memcpy(out->head.data(), d + p, out->head_size);
    out->seen = n - p;
    return w;
  }

  // The fields of each record in order, with order keys local to the chunk:
  // the merge compares the chunk's first key with the one before it.
  void Parse(size_t f, const Mapped<uint8_t>& data, const Carry& in, const Walked& walked,
             Slot* slot) const {
    slot->rows.reserve((walked.after - walked.first) / 256 + 1);
    int32_t last_tid = -1, last_pos = -1;
    auto record = [&](const uint8_t* p) {
      const int32_t tid = le_to_i32(p + 4), pos = le_to_i32(p + 8);
      const bool placed = tid >= 0 && pos >= 0;
      if (!Record(f, p, slot, &last_tid, &last_pos)) return false;
      if (placed && !slot->checked) {
        slot->checked = true;
        slot->first_tid = tid;
        slot->first_pos = pos;
      }
      if (placed) {
        slot->last_tid = tid;
        slot->last_pos = pos;
      }
      return true;
    };
    if (walked.carried_ends) {
      std::array<uint8_t, 36> head = in.head;
      if (in.head_size < 36)
        std::memcpy(head.data() + in.head_size, data.data(), 36 - in.head_size);
      if (!record(head.data())) return;
    }
    for (size_t p = walked.first; p < walked.after;) {
      const uint8_t* r = data.data() + p;
      if (!record(r)) return;
      p += size_t(le_to_i32(r)) + 4;
    }
  }

  std::vector<File> files_;
  int64_t window_ = 4, chunk_bytes_ = kChunkBytes;
  Scratch merge_;
  size_t joined_ = 0, reread_ = 0;  // merge thread only
  std::vector<std::thread> threads_;
  std::mutex claim_mutex_;
  std::condition_variable space_;
  bool stop_ = false;
};

}  // namespace peaks
}  // namespace chromap
