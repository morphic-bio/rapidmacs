// Read the same fixed fields through a copied buffer and directly from BGZF
// blocks. Split headers, long payloads, filtered records and truncated records.
#include "../../src/bam_fixed_reader.h"
#include <cassert>
#include <cstdlib>
#include <cstring>
#include <unistd.h>
#include <vector>

using namespace chromap::peaks;

static std::vector<uint8_t> Record(int32_t pos, uint32_t flag, size_t payload) {
  std::vector<uint8_t> row(36 + payload);
  i32_to_le(32 + payload, row.data());
  i32_to_le(0, row.data() + 4);
  i32_to_le(pos, row.data() + 8);
  u32_to_le(flag << 16, row.data() + 16);
  i32_to_le(pos + 49, row.data() + 28);
  i32_to_le(50, row.data() + 32);
  return row;
}

int main() {
  char path[] = "/tmp/rapidmacs-bam-block-XXXXXX";
  int fd = mkstemp(path);
  assert(fd >= 0);
  close(fd);
  const char text[] = "@SQ\tSN:chr1\tLN:1000000\n";
  sam_hdr_t* header = sam_hdr_parse(strlen(text), text);
  assert(header);
  for (size_t cutoff : {size_t(0), size_t(11), size_t(88)}) {
    BGZF* output = bgzf_open(path, "w");
    assert(output);
    auto long_row = Record(17, 99, 210000);
    assert(bgzf_write(output, long_row.data(), 5) == 5);
    assert(bgzf_flush(output) == 0);
    assert(bgzf_write(output, long_row.data() + 5, long_row.size() - 5) == ssize_t(long_row.size() - 5));
    auto filtered = Record(18, 147, 2);
    auto accepted = Record(19, 99, 7);
    for (auto row : {filtered, accepted}) {
      assert(bgzf_flush(output) == 0);
      assert(bgzf_write(output, row.data(), row.size()) == ssize_t(row.size()));
    }
    if (cutoff) assert(bgzf_write(output, long_row.data(), cutoff) == ssize_t(cutoff));
    assert(bgzf_close(output) == 0);
    for (bool blocks : {false, true}) for (bool threaded : {false, true}) {
      BGZF* input = bgzf_open(path, "r");
      assert(input);
      if (threaded) assert(bgzf_mt(input, 2, 16) == 0);
      BamFixedReader reader(input, -1, blocks);
      Fragment f;
      int32_t tid, pos;
      assert(reader.Next(header, &tid, &pos, &f) == 1 && tid == 0 && pos == 17 && f.start == 17 && f.end == 67);
      assert(reader.Next(header, &tid, &pos, &f) == 0 && pos == 18);
      assert(reader.Next(header, &tid, &pos, &f) == 1 && pos == 19 && f.start == 19 && f.end == 69);
      assert(reader.Next(header, &tid, &pos, &f) == (cutoff ? -2 : -1));
      assert(bgzf_close(input) == 0);
    }
  }
  // Leave the BGZF header intact and truncate the first compressed member.
  assert(truncate(path, 24) == 0);
  for (bool blocks : {false, true}) for (bool threaded : {false, true}) {
    BGZF* input = bgzf_open(path, "r");
    assert(input);
    if (threaded) assert(bgzf_mt(input, 2, 16) == 0);
    BamFixedReader reader(input, -1, blocks);
    Fragment f;
    int32_t tid, pos;
    assert(reader.Next(header, &tid, &pos, &f) == -2);
    bgzf_close(input);
  }
  sam_hdr_destroy(header);
  unlink(path);
}
