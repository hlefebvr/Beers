// Append-only product-form eta file with O(1) truncation.
// Available under the MIT License; see LICENSE.
//
// B_t = B0 E_1 ... E_t, E_j = I + (eta_j - e_{p_j}) e_{p_j}^T.  Slots are
// numbered 1..t; slot j stores its pivot position and value separately and
// the off-pivot nonzeros in a SoA pool at [start[j-1], start[j]).  Every
// append takes a fresh serial from a process-wide monotone counter; slot 0
// carries the epoch serial.  truncate(t') zeroes the serials of the dropped
// slots, so a mark (t, serial) is valid iff serial(t) == serial: any
// rewrite of a slot <= t would have needed a truncation below t first.
// After truncation the pool is reused from start[t'] on, so the live eta
// work E = start[t] is a function of the live state only.
//
// Row index: per-row contiguous lists of (slot, value, generation),
// ascending in slot; appends add the off-pivot entries and the pivot entry.
// The lists are segments of one flat pool (16-byte entries, capacities of 4
// entries doubling, a full segment moves to the pool end; segments keep
// their place across resets), and an entry carries the 32-bit generation of its append (one
// counter per epoch) instead of the slot serial.  An entry is live iff
// slot <= t and slotGen[slot] == gen.  Before an append to a row,
// its dead tail (slot >= the new slot, or a stale serial) is popped, so a
// row is always a live prefix followed by a dead tail (truncation only
// kills slots above t): traversals stop at the first dead entry, and the
// backward substitution of slot j stops at the first entry with slot >= j.
// Each (row, slot) pair has at most one entry, so the per-slot
// accumulators receive their terms in slot order.  The work counts and the
// refactor trigger use rowCount_ (entries ever appended to the row since
// reset) and rowUsed_ (the pool size).
// A generation counter about to wrap rebuilds the live lists (once per
// 2^32 appends of one epoch).
// It is maintained whenever enabled at reset (simplest: the decision which
// BTRAN path to use is then per call, from E, t and the rhs density).
//
// Sleep: a file whose epoch retired while checkpoints still pin it
// keeps only its live entries -- the eta pool's prefix [0, start[t]) and
// the row lists of the rows touched since the reset, packed in that order
// -- and records the capacities and sizes the buffers had.  wake() puts
// back buffers of exactly those capacities and sizes with the entries at
// their places (rows at their segments), so the woken file, its later
// growth and bytes() are those of a file that never slept; only the bytes
// beyond the live entries were not resident in between.  bytes() of a
// sleeping file reports the capacities it will wake with (the figure the
// cache bounds read, unchanged by sleeping), residentBytes() what it holds.
// Both files of an epoch sleep and wake together (FactorEpoch); nothing but
// the slot serials and counts is read while asleep.
#ifndef LP_IFACE_PIN_ETA_FILE_H_
#define LP_IFACE_PIN_ETA_FILE_H_

#include <cstdint>
#include <vector>

#include "beers/lp/IndexedVector.h"
#include "beers/lp/Tolerances.h"

namespace beers { namespace lp {

// Sleep record of one buffer (EtaFile, CompactEtaFile): the capacity and
// size it wakes with.  sleep() keeps a tight copy of the first `live`
// entries; wake() puts back a buffer of exactly the recorded capacity and
// size, with them for a restore and without for a reuse (whose build
// resets the file).  The vector and DoubleArray reserve calls allocate
// exactly; the entries past `live` are never read before they are written,
// so the woken buffer is not filled (UninitVector, resizeUninitialized)
// and its pages stay untouched until used.
struct SleptBuffer {
  size_t cap = 0, size = 0;
  template <typename V>
  void sleep(V& v, size_t live);
  template <typename V>
  void wake(V& v, bool content) const;
  void sleep(DoubleArray& v, size_t live);
  void wake(DoubleArray& v, bool content) const;
};

// Slots above t of a file with count() slots die: their serials are
// zeroed, so no mark (t', serial) with t' > t matches again.
inline void killSlotSerials(std::vector<uint64_t>& serials, int t, int count) {
  for (int j = t + 1; j <= count; ++j) serials[size_t(j)] = 0;
}

class EtaFile {
 public:
  // New epoch: no slots; m = vector dimension (positions); rowIndex
  // enables the row-wise index.
  void reset(int m, bool rowIndex);

  int count() const { return t_; }
  int dim() const { return m_; }
  uint64_t serial(int t) const { return slotSerial_[size_t(t)]; }
  // Live off-pivot entries E (pool end of the live slots).
  int64_t liveEntries() const { return start_[size_t(t_)]; }
  int64_t rowIndexEntries() const { return int64_t(rowUsed_); }
  bool hasRowIndex() const { return rowIndex_; }
  int pivotPosition(int j) const { return pivotPos_[size_t(j)]; }
  // Refactor cost rule, all per slot so truncation restores
  // them exactly: S_t = stored entries of slots 1..t (= liveEntries()),
  // P_t = sum over j <= t of S_j.
  int64_t storedS() const { return int64_t(start_[size_t(t_)]); }
  int64_t prefixP() const { return prefixP_[size_t(t_)]; }

  // Appends eta (position-indexed; p = pivot position).  Refuses (returns
  // false, nothing stored) when |eta[p]| < tol.updatePivot or not finite.
  bool append(int p, const IndexedVector& eta, const Tolerances& tol);
  // Drops slots above t (t <= count()).  O(count() - t).
  void truncate(int t);
  // Test hook: the generation counter jumps forward to g (never back); at
  // UINT32_MAX the next append rebuilds the row lists, as a wrap does.
  void setNextGenerationForTest(uint32_t g) {
    if (g > genNext_) genNext_ = g;
  }

  // x <- E_t^{-1} ... E_1^{-1} x (FTRAN pass, after the B0 solve).
  // Returns the eta entries touched (slots whose pivot component is
  // nonzero), the work count of the refactor rule.
  int64_t applyForward(IndexedVector& x) const;
  // c <- E_1^{-T} ... E_t^{-T} c (BTRAN pass, before the B0^T solve).
  // useRowIndex selects the row-index path (requires hasRowIndex()).
  // Returns the eta entries touched (dot path: S_t; row path: the row
  // entries visited).
  int64_t applyBackward(IndexedVector& c, bool useRowIndex) const;
  // Heap bytes held; asleep: the bytes it will hold awake.
  size_t bytes() const { return sleep_.on ? sleep_.nominal : residentBytes(); }
  size_t residentBytes() const {
    return heapBytes(start_) + heapBytes(pivotPos_) + heapBytes(pivotVal_) + heapBytes(slotSerial_) +
           heapBytes(prefixP_) + heapBytes(pIdx_) + heapBytes(pVal_) + pool_.capacity() * sizeof(RowEntry) +
           heapBytes(rowSeg_) + heapBytes(slotGen_) + heapBytes(rowTouched_) + heapBytes(acc_) + heapBytes(sleepRows_);
  }
  // Sleep (file comment): capacity bytes of the buffers that sleep,
  // the part of them sleep() would stop holding, sleep, wake.
  size_t sleepableBytes() const {
    return heapBytes(pIdx_) + heapBytes(pVal_) + heapBytes(acc_) + pool_.capacity() * sizeof(RowEntry);
  }
  size_t sleepGain() const;
  void sleep();
  // content = false: for a reuse (the build resets the file), the
  // buffers come back empty of entries.
  void wake(bool content = true);
  bool asleep() const { return sleep_.on; }

 private:
  int64_t applyBackwardDot(IndexedVector& c) const;
  int64_t applyBackwardRows(IndexedVector& c) const;
  void growSlots(int j);

  int m_ = 0;
  int t_ = 0;
  bool rowIndex_ = false;
  // Per slot j (index j; slot 0 unused except serial): start has t+1
  // entries with start[0] = 0, slot j's pool range [start[j-1], start[j]).
  std::vector<int32_t> start_;
  std::vector<int32_t> pivotPos_;
  std::vector<double> pivotVal_;
  std::vector<uint64_t> slotSerial_;
  std::vector<int64_t> prefixP_;  // per slot: P_j
  UninitVector<int32_t> pIdx_;
  DoubleArray pVal_;
  // Row index (contiguous per-row lists in one flat pool; see the file
  // comment).
  struct RowEntry {
    int32_t slot;
    uint32_t gen;
    double value;
  };
  struct RowSeg {
    int32_t begin;  // pool offset of the row's list
    int32_t len;    // entries in the list (live prefix + dead tail)
    int32_t cap;    // pool entries reserved at begin
    int32_t count;  // linked-list length (work counts)
  };
  // 64-byte aligned pool of row entries (capacity only grows).
  class RowPool {
   public:
    RowPool() = default;
    RowPool(const RowPool&) = delete;
    RowPool& operator=(const RowPool&) = delete;
    ~RowPool();
    RowEntry* data() { return data_; }
    const RowEntry* data() const { return data_; }
    // Ensures capacity >= n entries, keeping the first `keep` entries.
    void reserve(size_t n, size_t keep);
    size_t capacity() const { return capacity_; }
    void release();  // frees the entries (capacity 0)

   private:
    RowEntry* data_ = nullptr;
    void* raw_ = nullptr;
    size_t capacity_ = 0;
  };
  void pushRow(int i, int32_t slot, uint32_t gen, double value);
  size_t liveRowEntries() const;
  void growRow(RowSeg& seg);
  void rebuildRows();
  RowPool pool_;
  int32_t poolEnd_ = 0;
  std::vector<RowSeg> rowSeg_;
  std::vector<uint32_t> slotGen_;  // per slot: generation of its append
  uint32_t genNext_ = 1;
  std::vector<int32_t> rowTouched_;  // rows with entries since reset
  int32_t rowUsed_ = 0;
  bool rowTruncated_ = false;  // a truncation since the reset (dead tails possible)
  // Scratch for the row-index BTRAN (per slot accumulators).
  mutable UninitVector<double> acc_;
  // Sleep: the capacities and sizes to wake with, bytes() awake, and
  // the packed live row entries.
  struct Sleep {
    bool on = false;
    size_t nominal = 0;
    SleptBuffer idx, val, acc;
    size_t poolCap = 0;
  } sleep_;
  std::vector<RowEntry> sleepRows_;

 public:
  // Bytes of the sleep fields inside the object (FactorEpoch::bytes).
  static constexpr size_t kSleepFieldBytes = sizeof(Sleep) + sizeof(std::vector<RowEntry>);
};

// Compact (structural-only) eta file (pin_engine_design.md, section 5).  The update of slot
// j exchanges leaving variable lv for entering variable q at position p;
// both are variable ids (structural j < n, logical n + i), positions are
// not needed by the kernels.  A slot stores the pivot value eta_p and the
// STRUCTURAL components {(c, eta_c) : c in S_{j-1} \ {lv}} of B_{j-1}^{-1}
// a_q, keyed by variable id; logical components are never stored (they
// follow from x_{L,i} = a_i^T x_S - b_i for every basis).  Two short
// row patterns complete a slot:
//  - leave pattern (lv logical, row i): (c, a_ic) for c in S_{j-1}, used for
//    x_lv = a_i^T v - b_i in FTRAN and for its transpose in BTRAN;
//  - enter pattern (q logical, row i'): (c, a_i'c) for c in S_0 (the
//    epoch's structural basics), used when the solver expands logical
//    components of positions whose variable entered in this epoch.
// Vectors are v (structural part, by variable, dim n) for FTRAN and the
// pair (t_v by variable, t_b by row) for BTRAN.  Serials and truncation
// work exactly as in EtaFile; live entries count etas plus patterns.
class CompactEtaFile {
 public:
  void reset(int numCol);
  int count() const { return t_; }
  uint64_t serial(int t) const { return slotSerial_[size_t(t)]; }
  int64_t liveEntries() const { return int64_t(etaEnd_[size_t(t_)]) + int64_t(patEnd_[size_t(t_)]); }
  int pivotPosition(int j) const { return pivotPos_[size_t(j)]; }
  // Refactor cost rule, as EtaFile: S_t = liveEntries() (etas plus
  // leave and enter patterns), P_t.
  int64_t storedS() const { return liveEntries(); }
  int64_t prefixP() const { return prefixP_[size_t(t_)]; }
  int32_t leaving(int j) const { return leave_[size_t(j)]; }
  int32_t entering(int j) const { return enter_[size_t(j)]; }
  // Enter pattern of slot j: [enterPatternBegin(j), enterPatternEnd(j)).
  int32_t enterPatternBegin(int j) const { return lvPatEnd_[size_t(j)]; }
  int32_t enterPatternEnd(int j) const { return patEnd_[size_t(j)]; }
  const int32_t* patternVar() const { return pVar_.data(); }
  const double* patternValue() const { return pVal_.data(); }

  // Slot construction: begin(), then pushEta, pushPattern for the leave
  // pattern and endLeavePattern(), pushPattern for the enter pattern, then
  // commit().  Nothing is live until commit.
  void begin();
  void pushEta(int32_t var, double value) {
    eVar_[size_t(eCur_)] = var;
    eVal_[size_t(eCur_)] = value;
    ++eCur_;
  }
  void reserveEta(size_t more);
  void reservePattern(size_t more);
  void pushPattern(int32_t var, double value) {
    pVar_[size_t(pCur_)] = var;
    pVal_[size_t(pCur_)] = value;
    ++pCur_;
  }
  void endLeavePattern() { lvCur_ = pCur_; }
  void commit(int p, int32_t lv, int32_t q, double pivot);
  void truncate(int t);

  // v <- structural part after the slots 1..t (FTRAN); b is the
  // right-hand side by row (dense values, zero where absent).  Returns the
  // entries touched (leave-pattern dots + etas of slots with xp != 0).
  int64_t applyForward(IndexedVector& v, const double* b) const;
  // (t_v, t_b) <- slots t..1 transposed (BTRAN); t_b accumulates into
  // y (by row).  Returns the entries touched.
  int64_t applyBackward(IndexedVector& tv, IndexedVector& y) const;
  // Heap bytes held; asleep: the bytes it will hold awake.
  size_t bytes() const { return sleep_.on ? sleep_.nominal : residentBytes(); }
  size_t residentBytes() const {
    return heapBytes(etaEnd_) + heapBytes(lvPatEnd_) + heapBytes(patEnd_) + heapBytes(pivotPos_) + heapBytes(leave_) +
           heapBytes(enter_) + heapBytes(pivotVal_) + heapBytes(slotSerial_) + heapBytes(prefixP_) + heapBytes(eVar_) +
           heapBytes(pVar_) + heapBytes(eVal_) + heapBytes(pVal_);
  }
  // Sleep, as EtaFile: the eta and pattern pools keep their live
  // prefixes [0, etaEnd[t]) and [0, patEnd[t]).
  size_t sleepableBytes() const { return heapBytes(eVar_) + heapBytes(eVal_) + heapBytes(pVar_) + heapBytes(pVal_); }
  size_t sleepGain() const;
  void sleep();
  void wake(bool content = true);
  bool asleep() const { return sleep_.on; }

 private:
  int n_ = 0;
  int t_ = 0;
  int32_t eCur_ = 0, pCur_ = 0, lvCur_ = 0;
  std::vector<int32_t> etaEnd_, lvPatEnd_, patEnd_;  // per slot (index 0: 0)
  std::vector<int32_t> pivotPos_, leave_, enter_;
  std::vector<double> pivotVal_;
  std::vector<uint64_t> slotSerial_;
  std::vector<int64_t> prefixP_;
  UninitVector<int32_t> eVar_, pVar_;
  DoubleArray eVal_, pVal_;
  struct Sleep {
    bool on = false;
    size_t nominal = 0;
    SleptBuffer eVar, eVal, pVar, pVal;
  } sleep_;

 public:
  static constexpr size_t kSleepFieldBytes = sizeof(Sleep);
};

// Process-wide monotone serial source (never 0).
uint64_t nextFactorSerial();

}}  // namespace beers::lp

#endif
