#pragma once
#include <cmath>
#include <cstddef>
#include <utility>
#include <vector>
namespace chromap {
namespace peaks {

// A sum of doubles without rounding errors. The running total is held as a few
// doubles that add up to it exactly: each addition keeps what it rounded away
// (Shewchuk's summation, the one behind Python's math.fsum). Rounded() returns
// the total rounded once, to the nearest double, so a total of 0 is 0 and no
// other total is. The terms and the total must be within the range of a
// double, and doubles must be evaluated as doubles (as on x86-64 and on 64-bit
// ARM). A term that is not finite makes the total what IEEE addition makes it.
class ExactSum {
 public:
  void Clear() {
    parts_.clear();
    special_ = 0.0;
    has_special_ = false;
  }
  void Add(double x) {
    if (!std::isfinite(x)) {
      special_ += x;
      has_special_ = true;
      return;
    }
    size_t kept = 0;
    for (size_t j = 0; j < parts_.size(); ++j) {
      double y = parts_[j];
      if (std::fabs(x) < std::fabs(y)) std::swap(x, y);
      const double hi = x + y;
      const double lo = y - (hi - x);  // what the addition rounded away
      if (lo != 0.0) parts_[kept++] = lo;
      x = hi;
    }
    parts_.resize(kept);
    if (x != 0.0) parts_.push_back(x);
  }
  double Rounded() const {
    if (has_special_) return special_;
    size_t n = parts_.size();
    if (n == 0) return 0.0;
    // Add from the largest part down for as long as the additions are exact.
    double hi = parts_[--n];
    double lo = 0.0;
    while (n > 0) {
      const double x = hi;
      const double y = parts_[--n];
      hi = x + y;
      lo = y - (hi - x);
      if (lo != 0.0) break;
    }
    // Half way between two doubles, the parts that are left decide.
    if (n > 0 && ((lo < 0.0 && parts_[n - 1] < 0.0) || (lo > 0.0 && parts_[n - 1] > 0.0))) {
      const double y = lo * 2.0;
      const double x = hi + y;
      if (y == x - hi) hi = x;
    }
    return hi;
  }

 private:
  std::vector<double> parts_;  // increasing in magnitude, no two overlapping
  double special_ = 0.0;
  bool has_special_ = false;
};
}  // namespace peaks
}  // namespace chromap
