// The dot product of --macs3-legacy-summits (LegacySlopes in src/bdgpeakcall.cc),
// for tools/check_savgol_dot.py: OpenBLAS's Haswell cblas_ddot.
#include <cmath>
extern "C" void savgol_slopes(int ns, const double* x, int window, const double* w, double* out) {
  const int blocked = window & -16;
  for (int i = 0; i + window <= ns; ++i) {
    const double* v = x + i;
    double acc[16] = {0.0};
    for (int j = 0; j < blocked; j += 16)
      for (int l = 0; l < 16; ++l) acc[l] = std::fma(v[j + l], w[j + l], acc[l]);
    double h[4][2];
    for (int q = 0; q < 4; ++q) {
      h[q][0] = acc[4 * q] + acc[4 * q + 2];
      h[q][1] = acc[4 * q + 1] + acc[4 * q + 3];
    }
    const double a0 = h[0][0] + h[1][0], a1 = h[0][1] + h[1][1];
    const double b0 = h[2][0] + h[3][0], b1 = h[2][1] + h[3][1];
    double dot = (a0 + b0) + (a1 + b1);
    for (int j = blocked; j < window; ++j) dot = dot + v[j] * w[j];
    out[i] = dot;
  }
}
