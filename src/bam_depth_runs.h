#pragma once
#include <queue>
#include "rapidmacs/bampe_stream.h"
namespace chromap {
namespace peaks {
// Depth changes held for one chromosome: every curve and joint correction of
// every piece. Compaction decodes each of them once, so this is the cost that
// orders the per-chromosome loops. The first piece alone says little about a
// chromosome that several readers produced.
inline size_t TotalDepthChanges(const BamChromRuns& c) {
  size_t total = 0;
  for (const auto& curve : c.curves) total += curve.changes;
  for (const auto& curve : c.corrections) total += curve.changes;
  for (const auto& piece : c.pieces) total += TotalDepthChanges(*piece);
  return total;
}

// Interior parts of successive pieces are disjoint. Keep the active cursor
// outside the heap until it reaches the next piece or sparse side curve.
class PieceEvents {
  struct Entry {
    Entry(const BamDepthCurve& c, const BamDepthCurve::Position& at) : cursor(c, at) {}
    BamDepthCurve::Cursor cursor;
    int32_t pos;
    int64_t delta;
  };
  struct Earlier {
    bool operator()(const Entry* a, const Entry* b) const { return a->pos > b->pos; }
  };

 public:
  // Changes at or before `at` are already summed into the caller's depth.
  void Include(const BamDepthCurve& c, const BamDepthCurve::Position& at) {
    if (!at.left) return;
    entries_.emplace_back(new Entry(c, at));
    Entry* e = entries_.back().get();
    if (e->cursor.Next(&e->pos, &e->delta)) pending_.push(e);
  }
  bool Next(int32_t* p, int64_t* d) {
    if (!pending_.empty() && (!active_ || pending_.top()->pos < active_->pos)) {
      auto* next = pending_.top();
      pending_.pop();
      if (active_) pending_.push(active_);
      active_ = next;
    }
    if (!active_) return false;
    *p = active_->pos;
    *d = active_->delta;
    if (!active_->cursor.Next(&active_->pos, &active_->delta)) active_ = nullptr;
    return true;
  }

  // Before the next competing piece, the active cursor has a private stretch.
  // Leave ties, the final coordinate, and every change of cursor to NextRaw.
  unsigned ReadInterior(int64_t& pos, int64_t& change, int64_t& depth, int32_t last,
                        int32_t* ends, int64_t* values, unsigned capacity) {
    Entry* e = active_;
    if (!e) return 0;
    const int32_t limit = pending_.empty() ? last : std::min(last, pending_.top()->pos);
    unsigned used = 0;
    while (used < capacity && pos < e->pos && e->pos < limit) {
      ends[used] = int32_t(pos);
      values[used++] = depth;
      depth += change;
      pos = e->pos;
      change = e->delta;
      if (!e->cursor.Next(&e->pos, &e->delta)) {
        active_ = nullptr;
        break;
      }
    }
    return used;
  }

 private:
  std::vector<std::unique_ptr<Entry>> entries_;
  std::priority_queue<Entry*, std::vector<Entry*>, Earlier> pending_;
  Entry* active_ = nullptr;
};

class BamDepthRuns {
 public:
  static constexpr int64_t kFromStart = INT64_MIN;
  // With `through`, start as if every run ending at or before it had already
  // been read: the next run ends after `through` and has the depth there.
  BamDepthRuns(const BamChromRuns& c, size_t i, int64_t through = kFromStart)
      : BamDepthRuns(c, i, through,
                     c.pieces.empty() ? At(c.curves[i], through) : c.curves[i].Start(),
                     c.pieces.empty() ? At(c.corrections[i], through) : c.corrections[i].Start()) {}
  bool NextRaw(int32_t* pos, int64_t* value) {
    while (!finished_) {
      const int32_t p = std::min<int64_t>(last_, std::min(mpos_, spos_));
      int64_t delta = 0;
      if (p == mpos_) {
        if (pieces_) {
          do {
            delta += md_;
            Load(*pieces_, &mpos_, &md_);
          } while (mpos_ == p);
        } else {
          delta += md_;
          Load(main_, &mpos_, &md_);
        }
      }
      if (p == spos_) {
        delta += sd_;
        Load(side_, &spos_, &sd_);
      }
      finished_ = p == last_;
      const auto previous = depth_;
      depth_ += delta;
      if ((p != first_ || p != 0) && (delta || finished_)) {
        *pos = p;
        *value = previous;
        return true;
      }
    }
    return false;
  }

  unsigned ReadBlock(int32_t* ends, int64_t* values, unsigned capacity) {
    unsigned used = 0;
    while (used < capacity && !finished_) {
      // At the origin a zero-width first run is suppressed by NextRaw.
      if (mpos_ != 0 || first_ != 0) {
        if (pieces_) {
          used += pieces_->ReadInterior(mpos_, md_, depth_, last_, ends + used,
                                       values + used, capacity - used);
        } else {
          const int64_t limit = std::min<int64_t>(last_, spos_);
          while (used < capacity && mpos_ < limit) {
            ends[used] = int32_t(mpos_);
            values[used++] = depth_;
            depth_ += md_;
            Load(main_, &mpos_, &md_);
          }
        }
      }
      if (used < capacity && NextRaw(ends + used, values + used)) ++used;
    }
    return used;
  }

 private:
  static BamDepthCurve::Position At(const BamDepthCurve& c, int64_t through) {
    return through == kFromStart ? c.Start() : c.Skip(through);
  }
  BamDepthRuns(const BamChromRuns& c, size_t i, int64_t through,
               const BamDepthCurve::Position& main_at, const BamDepthCurve::Position& side_at)
      : main_(c.curves[i], main_at), side_(c.corrections[i], side_at) {
    const auto &a = c.curves[i], &b = c.corrections[i];
    if (c.pieces.empty()) {
      if (!a.touched && !b.touched) return;
      first_ = !a.touched ? b.first : !b.touched ? a.first : std::min(a.first, b.first);
      last_ = !a.touched ? b.last : !b.touched ? a.last : std::max(a.last, b.last);
      if (last_ <= through) return;
      depth_ = main_at.sum + side_at.sum;
      Load(main_, &mpos_, &md_);
      Load(side_, &spos_, &sd_);
    } else {
      pieces_.reset(new PieceEvents());
      first_ = INT32_MAX;
      last_ = INT32_MIN;
      std::vector<std::pair<const BamDepthCurve*, BamDepthCurve::Position>> parts;
      auto include = [&](const BamDepthCurve& curve) {
        if (!curve.touched) return;
        first_ = std::min(first_, curve.first);
        last_ = std::max(last_, curve.last);
        if (curve.changes) parts.emplace_back(&curve, curve.Start());
      };
      include(a);
      include(b);
      for (const auto& piece : c.pieces) {
        include(piece->curves[i]);
        include(piece->corrections[i]);
      }
      if (last_ < first_ || last_ <= through) return;
      for (auto& part : parts) {
        if (through != kFromStart) part.second = part.first->Skip(through);
        depth_ += part.second.sum;
        pieces_->Include(*part.first, part.second);
      }
      Load(*pieces_, &mpos_, &md_);
    }
    finished_ = false;
  }
  template <class Cursor>
  static void Load(Cursor& cursor, int64_t* p, int64_t* delta) {
    int32_t pos;
    *p = cursor.Next(&pos, delta) ? int64_t(pos) : INT64_MAX;
  }
  std::unique_ptr<PieceEvents> pieces_;
  BamDepthCurve::Cursor main_, side_;
  int64_t mpos_ = INT64_MAX, spos_ = INT64_MAX, md_ = 0, sd_ = 0, depth_ = 0;
  int32_t first_ = 0, last_ = 0;
  bool finished_ = true;
};
}  // namespace peaks
}  // namespace chromap
