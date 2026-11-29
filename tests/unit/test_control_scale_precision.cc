#include <cstdint>
#include <cstring>
#include <iostream>

#include "../../src/macs3_control_scales.h"

int main() {
  using namespace chromap::peaks;
  Macs3FragPeakWorkspace ws;
  ws.params.effective_genome_size = 2913022398LL;
  ws.params.llocal_bp = 10000;
  ws.total_fragment_bp = 35285500001LL;
  ws.total_fragment_count = 104028482;
  Macs3FragControlParams params;
  params.treatment_fragment_length_bp = 300.0;
  params.slocal_bp = 1000;
  params.keep_duplicates_all = false;

  // MACS3 first rounds the retained mean to float32 (339.1907653808594).
  // Multiplying it by twice the control count as a Python float gives this
  // integer denominator. Round the final per-window scale only once.
  ControlScales scales{};
  if (!GetControlScales(ws, 83287055, params, &scales)) return 1;
  if (scales.control != 35285500001.0 / 56500399863.0) return 1;
  const float window = static_cast<float>(double(scales.mean) / 10000 * scales.control);
  uint32_t bits;
  std::memcpy(&bits, &window, sizeof(bits));
  if (bits != 0x3c997b42u) return 1;
  std::cout << "PASS matched-control precision for a deep capped library\n";
  return 0;
}
