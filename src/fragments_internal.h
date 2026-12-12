#ifndef RAPIDMACS_FRAGMENTS_INTERNAL_H_
#define RAPIDMACS_FRAGMENTS_INTERNAL_H_

#include <memory>
#include <string>

#include "rapidmacs/fragments.h"

namespace macs3 {
namespace internal {

// True when the first block of `path` is a BGZF block (gzip header with the
// 'BC' extra subfield). Plain text and ordinary gzip streams return false.
bool IsBgzfFile(const std::string& path);

// Block-parallel reader for BGZF fragments files; defined in
// fragments_parallel.cc. Returns null if the file cannot be opened as BGZF
// (the caller then falls back to the serial iterator).
std::unique_ptr<FragmentIterator> OpenBgzfParallelFragmentIterator(
    const std::string& path, int threads, const BarcodeSet* barcodes = nullptr);

}  // namespace internal
}  // namespace macs3

#endif  // RAPIDMACS_FRAGMENTS_INTERNAL_H_
