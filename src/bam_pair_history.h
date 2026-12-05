#pragma once

#include <algorithm>
#include <cstdint>
#include <limits>
#include <memory>
#include <sys/mman.h>
#include <vector>

namespace chromap {
namespace peaks {

constexpr int kBamPairWait = 4096;
constexpr int kBamPairSlots = 2 * kBamPairWait;

// Keep large temporary cap buffers out of malloc. On glibc, freeing a large
// mmapped malloc block can raise its mmap threshold for the whole process.
// Later compaction workers would then retain their freed blocks in arenas.
template <class T>
struct BamHistoryAllocator {
  using value_type = T;
  BamHistoryAllocator() = default;
  template <class U> BamHistoryAllocator(const BamHistoryAllocator<U>&) noexcept {}

  T* allocate(size_t n) {
    if (n > std::numeric_limits<size_t>::max() / sizeof(T)) throw std::bad_alloc();
    const size_t bytes = n * sizeof(T);
    if (bytes < kMapBytes) return std::allocator<T>().allocate(n);
    void* ptr = mmap(nullptr, bytes, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
    if (ptr == MAP_FAILED) throw std::bad_alloc();
    return static_cast<T*>(ptr);
  }
  void deallocate(T* ptr, size_t n) noexcept {
    const size_t bytes = n * sizeof(T);
    if (bytes < kMapBytes) std::allocator<T>().deallocate(ptr, n);
    else munmap(ptr, bytes);
  }
  template <class U> bool operator==(const BamHistoryAllocator<U>&) const noexcept { return true; }
  template <class U> bool operator!=(const BamHistoryAllocator<U>&) const noexcept { return false; }

 private:
  static constexpr size_t kMapBytes = 128 * 1024;
};

// A released endpoint can still receive a late duplicate. Only replacement by
// a newer start in the same ring slot expires the old pair counts.
class BamPairHistory {
 public:
  explicit BamPairHistory(bool enabled) : identities_(enabled ? kBamPairSlots : 0) {}

  // Called only for a short pair with a finite cap. A null result means that
  // this start's history has already been replaced.
  int32_t* Count(int32_t start, int32_t end) {
    auto& id = identities_[Slot(start)];
    if (id.start != start) {
      if (id.start > start) return nullptr;
      id.start = start;
      id.size = 1;
      id.ends[0] = {end, 0};
      return &id.ends[0].count;
    }
    for (unsigned i = 0; i < id.size; ++i)
      if (id.ends[i].end == end) return &id.ends[i].count;
    if (id.size == kInline) return SpillCount(start, end);
    auto& next = id.ends[id.size++];
    next = {end, 0};
    return &next.count;
  }

 private:
  static constexpr unsigned kInline = 4;
  struct End {
    int32_t end, count;
  };
  struct Identity {
    int32_t start = -1;
    unsigned size = 0;
    End ends[kInline];
  };
  struct Entry {
    int32_t start, end, count;
  };
  static unsigned Slot(int32_t start) { return unsigned(start) & (kBamPairSlots - 1); }
  static uint64_t Hash(int32_t start, int32_t end) {
    uint64_t key = (uint64_t(uint32_t(start)) << 32) | uint32_t(end);
    key ^= key >> 33;
    key *= UINT64_C(0xff51afd7ed558ccd);
    key ^= key >> 33;
    return key;
  }
  bool Live(const Entry& e) const { return identities_[Slot(e.start)].start == e.start; }

  // Buckets contain one-based indices into a packed array. On a miss reuse
  // the first stale entry, but search through it for a later live match.
  size_t Probe(int32_t start, int32_t end) const {
    const size_t mask = buckets_.size() - 1;
    size_t i = Hash(start, end) & mask, stale = buckets_.size();
    while (buckets_[i]) {
      const Entry& e = entries_[buckets_[i] - 1];
      if (e.start == start && e.end == end) return i;
      if (stale == buckets_.size() && !Live(e)) stale = i;
      i = (i + 1) & mask;
    }
    return stale == buckets_.size() ? i : stale;
  }

  void Rebuild() {
    entries_.erase(std::remove_if(entries_.begin(), entries_.end(),
                                  [&](const Entry& e) { return !Live(e); }), entries_.end());
    size_t capacity = buckets_.size();
    if (!capacity) capacity = 16;
    else if (entries_.size() > capacity / 2) capacity *= 2;
    buckets_.assign(capacity, 0);
    entries_.reserve(capacity - capacity / 4);
    for (size_t i = 0; i < entries_.size(); ++i)
      buckets_[Probe(entries_[i].start, entries_[i].end)] = uint32_t(i + 1);
  }

  int32_t* SpillCount(int32_t start, int32_t end) {
    if (buckets_.empty()) Rebuild();
    size_t bucket = Probe(start, end);
    if (buckets_[bucket]) {
      auto& e = entries_[buckets_[bucket] - 1];
      if (e.start != start || e.end != end) e = {start, end, 0};
      return &e.count;
    }
    if (entries_.size() == buckets_.size() - buckets_.size() / 4) {
      Rebuild();
      bucket = Probe(start, end);
    }
    entries_.push_back({start, end, 0});
    buckets_[bucket] = uint32_t(entries_.size());
    return &entries_.back().count;
  }

  std::vector<Identity, BamHistoryAllocator<Identity>> identities_;
  std::vector<Entry, BamHistoryAllocator<Entry>> entries_;
  std::vector<uint32_t, BamHistoryAllocator<uint32_t>> buckets_;
};

}  // namespace peaks
}  // namespace chromap
