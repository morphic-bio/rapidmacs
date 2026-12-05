#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
namespace chromap {
namespace peaks {

// Process one pscore at a time, in descending order. MACS3 rounds the
// genome-size term and each final q assignment to float in compatible mode.
class Macs3QRank {
 public:
  Macs3QRank(int64_t bp, bool float_math)
      : offset_(-std::log10(double(std::max<int64_t>(bp, 1)))), float_math_(float_math) {}
  double Add(double p, int64_t bp) {
    previous_ = std::max(0., std::min(Raw(p, rank_), previous_));
    rank_ += bp;
    return previous_;
  }
  // The q of one pscore before the running minimum, from the base pairs ranked
  // above it plus one. Workers can compute these independently.
  double Raw(double p, int64_t rank) const {
    const double log_rank = std::log10(double(rank));
    return float_math_ ? double(float(float(p) + (log_rank + float(offset_))))
                       : p + log_rank + offset_;
  }

 private:
  double offset_, previous_ = std::numeric_limits<double>::infinity();
  bool float_math_;
  int64_t rank_ = 1;
};
}  // namespace peaks
}  // namespace chromap
