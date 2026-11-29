#pragma once
#include "rapidmacs/macs3_frag_workspace.h"
namespace chromap {
namespace peaks {
struct ControlScales {
  float mean, treatment;
  double control;  // PeakDetect keeps the ratio at double precision through window scaling.
  float floor;
};
bool GetControlScales(const Macs3FragPeakWorkspace& workspace, int64_t control_total,
                      const Macs3FragControlParams& control_params, ControlScales* scales);
}  // namespace peaks
}  // namespace chromap
