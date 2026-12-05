#pragma once

#include <algorithm>
#include <cstddef>
#include <utility>
#include <vector>

namespace chromap {
namespace peaks {

// Each source with a current record appears exactly once. The comparator
// breaks ties by original file ID, even if exhaustion moves an ID in active_.
template <class Later>
class BamMergeSources {
 public:
  BamMergeSources(std::vector<size_t> active, Later later)
      : active_(std::move(active)), later_(later) {
    if (active_.size() > kScanLimit) std::make_heap(active_.begin(), active_.end(), later_);
  }
  bool Empty() const { return active_.empty(); }

  size_t Take() {
    if (active_.size() > kScanLimit) {
      std::pop_heap(active_.begin(), active_.end(), later_);
      winner_ = active_.size() - 1;
    } else {
      winner_ = 0;
      for (size_t i = 1; i < active_.size(); ++i)
        if (later_(active_[winner_], active_[i])) winner_ = i;
    }
    return active_[winner_];
  }
  void Advanced(bool more) {
    if (!more) {
      active_[winner_] = active_.back();
      active_.pop_back();
    } else if (active_.size() > kScanLimit) {
      std::push_heap(active_.begin(), active_.end(), later_);
    }
  }

 private:
  static constexpr size_t kScanLimit = 4;
  std::vector<size_t> active_;
  Later later_;
  size_t winner_ = 0;
};

}  // namespace peaks
}  // namespace chromap
