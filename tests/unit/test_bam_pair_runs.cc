#include "../../src/bam_pair_runs.h"
#include <cassert>
#include <iostream>
#include <tuple>

static void CheckPassingBackgrounds() {
  using namespace chromap::peaks::bam_pairs;
  for (float scale : {1.f, 0.23f, 3.7f}) {
    // Include duplicate depths, a zero background, the last dense depth,
    // neighboring off-grid floats on both sides and a distant sparse depth.
    const float t = 7 * scale;
    const float below = std::nextafter(t, 0.f), above = std::nextafter(t, INFINITY);
    const std::vector<uint64_t> keys = {
        Key(65536 * scale, 24), Key(t, 9), Key(above, 15), Key(t, 5), Key(below, 6),
        Key(3 * scale, 0), Key(10 * scale, 7), Key(65535 * scale, 18), Key(1e20f, 31)};
    PassingBackgrounds bounds(scale);
    for (auto key : keys) bounds.Add(key);
    bounds.BuildPrefixMaxima();
    for (float treatment : {0.f, 3 * scale, below, t, above, 10 * scale, 65000 * scale,
                            65535 * scale, 65536 * scale, 90000 * scale, 1e20f}) {
      for (float background : {0.f, 1.f, 5.f, 6.f, 7.f, 9.f, 15.f, 18.f, 24.f, 31.f, 32.f}) {
        const bool expected = std::any_of(keys.begin(), keys.end(), [&](uint64_t key) {
          return uint32_t(key >> 32) <= FloatBits(treatment) && uint32_t(key) >= FloatBits(background);
        });
        assert(bounds.MayPass(FloatBits(treatment), FloatBits(background)) == expected);
      }
    }
  }
}

static void CheckRegionBlocks() {
  using namespace chromap::peaks::bam_pairs;
  const uint64_t keys[] = {Key(2, 6), Key(2, 4), Key(1, 4), Key(2, 7), Key(8, 9)};
  const float scores[] = {5, 6, 1, 2, 8};
  Chromosome chrom;
  PairIndex index;
  const int block = Chromosome::kRegionBlockRows;
  using Row = std::tuple<int32_t, int32_t, uint64_t, bool>;
  std::vector<Row> rows;
  std::vector<float> row_scores;
  int32_t lo = 0;
  for (int i = 0; i < 5 * block + 3; ++i) {
    // Two consecutive blocks fail by different bounds. Resume on an inherited
    // failing pair, then cross another checkpoint on an inherited passing pair.
    int pair = 0;
    if (i < block) pair = i % 2;
    else if (i < 2 * block) pair = 2;
    else if (i <= 3 * block) pair = 3;
    else if (i == 3 * block + 1 || i == 5 * block + 1) pair = 4;
    const int32_t hi = lo + (i % 7 == 0 ? 101 : 1);
    const bool summit = i % 3 == 0;
    chrom.Add(hi, keys[pair], summit, index);
    rows.emplace_back(lo, hi, keys[pair], summit);
    row_scores.push_back(scores[pair]);
    lo = hi;
  }
  assert(chrom.region_blocks.size() == 6);
  for (uint64_t key : chrom.keys)
    chrom.scores.push_back(scores[std::find(keys, keys + 5, key) - keys]);
  for (float cutoff : {0.f, 5.f, 8.f, 9.f}) {
    for (bool inclusive : {false, true}) {
      auto pass = [&](float s) { return inclusive ? s >= cutoff : s > cutoff; };
      std::vector<Row> expected, collected;
      for (size_t i = 0; i < rows.size(); ++i)
        if (pass(row_scores[i])) expected.push_back(rows[i]);
      chrom.ForEachPassing(1.f, pass, [&](int32_t start, int32_t end, uint32_t id, bool summit) {
        collected.emplace_back(start, end, chrom.keys[id], summit);
      });
      assert(collected == expected);
    }
  }
}

int main() {
  using namespace chromap::peaks;
  CheckPassingBackgrounds();
  CheckRegionBlocks();
  // Exercise both signed delta limits, oscillating IDs, new keys, and the
  // extended absolute encoding without allocating a 16-million-key table.
  const uint32_t ids[] = {0, 1, 0, 1, 128, 256, 96, 224, 500, 372, 32500, 65267, 32499,
                          100000, 0xfffffeu, 1000, 0xffffffu, 125, 0x1000000u,
                          UINT32_MAX, UINT32_MAX - 1, 2};
  bam_pairs::PairCursor writer, decoder;
  BamRunBytes payload;
  std::vector<bam_pairs::PairCode> codes;
  for (uint32_t id : ids) {
    auto code = writer.Classify(id);
    codes.push_back(code);
    writer.WriteChange(payload, code, id);
  }
  BamRunBytes::Reader reader(payload);
  for (size_t j = 0; j < codes.size(); ++j) {
    decoder.ReadChange(reader, codes[j]);
    assert(decoder.id == ids[j]);
  }
  bam_pairs::Chromosome wide;
  bam_pairs::PairIndex wide_index;
  wide.Add(8, 0, false, wide_index);
  wide.Add(17, 0, true, wide_index);
  wide.Add(INT32_MAX, 1, false, wide_index);
  const int32_t ends[] = {8, 17, INT32_MAX};
  size_t row = 0;
  wide.ForEach([&](int32_t lo, int32_t hi, uint32_t id, bool changed, bool summit) {
    assert(lo == (row ? ends[row - 1] : 0) && hi == ends[row]);
    assert(id == (row == 2) && changed == (row != 1) && summit == (row == 1));
    ++row;
  });
  assert(row == 3);

  bam_pairs::WorkerScoreMemo memo;
  memo.Reset(9, 2);
  memo.Save(1, 0.5f);
  memo.Save(2, 1.5f);
  memo.Save(3, 2.5f);
  float saved;
  assert(memo.Find(1, &saved) && saved == 0.5f && !memo.Find(3, &saved));
  memo.Reset(1, 2);
  assert(!memo.Find(1, &saved));
  memo.Save(3, 2.5f);
  assert(memo.Find(3, &saved) && saved == 2.5f);

  bam_pairs::Chromosome chrom;
  bam_pairs::PairIndex index;
  const int runs = 33000;
  std::vector<int64_t> counts(2048);
  auto pair = [](int i) { return (i / 3) % 2048; };
  int32_t end = 0;
  for (int i = 0; i < runs; ++i) {
    const int width = i % 11 == 0 ? 8192 : 1;
    end += width;
    counts[pair(i)] += width;
    chrom.Add(end, bam_pairs::Key(float(pair(i)), 0.125f), i % 5 == 0, index);
  }
  assert(chrom.bp == counts);
  std::vector<uint32_t> task_ends;
  for (int pos = 0; pos < runs; pos += 64) {
    uint32_t pairs = std::min(2048, (pos + 2) / 3);
    if (pairs - (task_ends.empty() ? 0 : task_ends.back()) >= 512) task_ends.push_back(pairs);
  }
  assert(chrom.task_ends == task_ends);
  for (auto location : {bam_pairs::PairLocation{0, 0}, {0, INT32_MAX},
                        {UINT32_MAX, 0}, {UINT32_MAX, INT32_MAX}}) {
    assert(location.Reference() < 0);
    auto decoded = bam_pairs::PairLocation::FromReference(location.Reference());
    assert(decoded.chrom == location.chrom && decoded.id == location.id);
  }
  assert(chrom.changes == (runs + 2) / 3 && chrom.index_bytes < chrom.changes);
  int i = 0;
  chrom.ForEach([&](int32_t lo, int32_t hi, uint32_t id, bool changed, bool summit) {
    assert(chrom.keys[id] == bam_pairs::Key(float(pair(i)), 0.125f));
    assert(hi - lo == (i % 11 == 0 ? 8192 : 1));
    assert(changed == (i % 3 == 0) && summit == (i % 5 == 0));
    ++i;
  });
  assert(i == runs);
  std::cout << "PASS compact pair IDs, dictionary growth, spans and summit flags\n";
}
