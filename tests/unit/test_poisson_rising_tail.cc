#include "rapidmacs/peak_io.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <vector>

// The scalar MACS3 recurrence, including the stop on the rounded increment.
// Compare the public double result so float conversion cannot hide a change.
static double Reference(float treatment, float background, float pseudo,
                        const std::vector<double>& lg, const std::vector<double>& lf) {
  const double lambda = background + pseudo;
  if (!(lambda > 0)) return 0.0;
  const double log_lambda = std::log(lambda);
  size_t m = std::max(0, int(treatment + pseudo)) + 1;
  double term = m * log_lambda - lf.at(m);
  double sum = term;
  for (;;) {
    term = term + log_lambda - lg.at(++m);
    const double previous = sum;
    sum = std::max(sum, term) + std::log1p(std::exp(-std::fabs(sum - term)));
    if (std::fabs(sum - previous) < 1e-5) break;
  }
  return -(std::round((sum - lambda) / 2.30258509299404568402 * 1e5) / 1e5);
}

int main() {
  // Include a treatment depth above the observed 3,212,745 on heart ATAC.
  const size_t max_index = 4000100;
  std::vector<double> lg(max_index + 1), lf(max_index + 1);
  for (size_t i = 1; i <= max_index; ++i) {
    lg[i] = std::log(double(i));
    lf[i] = lf[i - 1] + lg[i];
  }
  for (float lambda : {0.f, 0.001f, 8.5f, 555.5f, 2048.25f, 32767.75f,
                       32768.f, 75000.125f, 954127.4375f, 1200000.25f}) {
    for (float treatment : {0.f, 3.f, 0.49f * lambda - 272.f, 0.5f * lambda,
                            0.875f * lambda - 8192.f, lambda, lambda + 100.f, 4000000.f}) {
      for (float pseudo : {0.f, 0.375f}) {
        const double wanted = Reference(treatment, lambda, pseudo, lg, lf);
        const double got = chromap::peaks::Macs3BdgcmpPpoisNegLog10P(treatment, lambda, pseudo);
        assert(std::memcmp(&got, &wanted, sizeof(got)) == 0);
      }
    }
  }
  std::cout << "PASS rising Poisson tails match the scalar double result\n";
}
