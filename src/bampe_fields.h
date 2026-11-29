#pragma once
#include <algorithm>
#include <limits>
#include <htslib/sam.h>
#include "rapidmacs/fragment_input.h"

namespace chromap {
namespace peaks {
inline bool BampeFragmentFromFields(uint16_t flag, int32_t tid, int64_t pos, int64_t mate_pos, int64_t length, const bam_hdr_t* hdr,
                                    Fragment* f, int64_t* tlen_out) {
  const uint16_t rejected =
      BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FSUPPLEMENTARY;
  if ((flag & rejected) != 0 || (flag & BAM_FPAIRED) == 0 ||
      (flag & BAM_FPROPER_PAIR) == 0 || (flag & BAM_FMUNMAP) != 0 ||
      (flag & BAM_FREAD2) != 0) {
    return false;
  }
  if (tid < 0 || tid >= hdr->n_targets || pos < 0 ||
      mate_pos < 0) {
    return false;
  }
  const int64_t tlen64 = length < 0
                             ? -static_cast<int64_t>(length)
                             : static_cast<int64_t>(length);
  const int64_t start64 = std::min<int64_t>(pos, mate_pos);
  const int64_t end64 = start64 + tlen64;
  if (tlen64 <= 0 || start64 < 0 ||
      end64 > std::numeric_limits<int32_t>::max()) {
    return false;
  }
  const char* target_name = hdr->target_name[tid];
  if (target_name == nullptr || target_name[0] == '\0') return false;
  f->start = static_cast<int32_t>(start64);
  f->end = static_cast<int32_t>(end64);
  f->count = 1;
  *tlen_out = tlen64;
  return true;
}
}  // namespace peaks
}  // namespace chromap
