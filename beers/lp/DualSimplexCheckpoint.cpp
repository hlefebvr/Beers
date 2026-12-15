// Beers LP dual simplex: checkpoints, their expansion and activation
// (DualSimplex members).
// Available under the MIT License; see LICENSE.
#include "beers/lp/DualSimplex.h"

#include <algorithm>
#include <functional>
#include <cmath>
#include <cstdio>

#include "beers/lp/Bits.h"
#include "beers/lp/DualSimplexInternal.h"
#include "beers/lp/ExactSign.h"
#include "beers/lp/Env.h"
#include "beers/lp/Timers.h"
#if defined(__SSE2__)
#include <emmintrin.h>
#endif
#include <cstdlib>
#include <cstring>
#include <limits>

namespace beers { namespace lp {

namespace {
// dst[0..bytes) = src[0..bytes) with non-temporal stores where the
// destination is 16-byte aligned (memcpy for the edges and without SSE2).
void streamCopy(void* dst, const void* src, size_t bytes) {
#if defined(__SSE2__)
  char* d = static_cast<char*>(dst);
  const char* s = static_cast<const char*>(src);
  const size_t head = (16 - (reinterpret_cast<uintptr_t>(d) & 15)) & 15;
  if (bytes < head + 64) {
    std::memcpy(d, s, bytes);
    return;
  }
  std::memcpy(d, s, head);
  d += head;
  s += head;
  bytes -= head;
  size_t k = 0;
  for (; k + 64 <= bytes; k += 64) {
    const __m128i a = _mm_loadu_si128(reinterpret_cast<const __m128i*>(s + k));
    const __m128i b = _mm_loadu_si128(reinterpret_cast<const __m128i*>(s + k + 16));
    const __m128i c = _mm_loadu_si128(reinterpret_cast<const __m128i*>(s + k + 32));
    const __m128i e = _mm_loadu_si128(reinterpret_cast<const __m128i*>(s + k + 48));
    _mm_stream_si128(reinterpret_cast<__m128i*>(d + k), a);
    _mm_stream_si128(reinterpret_cast<__m128i*>(d + k + 16), b);
    _mm_stream_si128(reinterpret_cast<__m128i*>(d + k + 32), c);
    _mm_stream_si128(reinterpret_cast<__m128i*>(d + k + 48), e);
  }
  _mm_sfence();
  std::memcpy(d + k, s + k, bytes - k);
#else
  std::memcpy(dst, src, bytes);
#endif
}

// Lean copies of at least this many bytes (half a core's L2 on the bench
// box) are streamed.
constexpr size_t kStreamCopyBytes = size_t(256) << 10;
template <class T>
void streamAssign(std::vector<T>& dst, const std::vector<T>& src) {
  dst.resize(src.size());
  if (!src.empty()) streamCopy(dst.data(), src.data(), src.size() * sizeof(T));
}
void streamAssign(DoubleArray& dst, const DoubleArray& src) {
  dst.resize(src.size());
  if (src.size()) streamCopy(dst.data(), src.data(), src.size() * sizeof(double));
}
}  // namespace

void DualSimplex::checkpoint(Checkpoint& cp) {
  CycleScope scope_(counters_.extraCycles[kXCheckpoint]);
  cp.stamp = ++checkpointStamps_;
  cp.sinceFresh = itersSinceFresh_;
  cp.toleranceIndex = toleranceIndex_;
  cp.boundIdx.clear();
  cp.boundLower.clear();
  cp.boundUpper.clear();
  cp.costIdx.clear();
  cp.costValue.clear();
  cp.infeasValue.clear();
  cp.baseCostIdx.clear();
  cp.baseCostValue.clear();
  for (int32_t j : costEditList_)
    if (baseCost_[size_t(j)] != lp_.cost()[j]) {
      cp.baseCostIdx.push_back(j);
      cp.baseCostValue.push_back(baseCost_[size_t(j)]);
    }
  {
    const DualState& s = state_;
    DualState& c = cp.state;
    c.n = s.n;
    c.m = s.m;
    // Large copies use streaming stores (most snapshots of large
    // LPs are destroyed unread, and a streamed copy does not evict the
    // live state); small ones stay cached (they are often activated soon).
    if ((17 * (size_t(s.n) + size_t(s.m)) + 12 * size_t(s.m)) >= kStreamCopyBytes) {
      streamAssign(c.head, s.head);
      streamAssign(c.status, s.status);
      streamAssign(c.x, s.x);
      streamAssign(c.d, s.d);
      streamAssign(c.w, s.w);
    } else {
      c.head = s.head;
      c.status = s.status;
      c.x = s.x;
      c.d = s.d;
      c.w = s.w;
    }
    c.infeasList = s.infeasList;
    c.shifted = s.shifted;
    c.wrongSign = s.wrongSign;
    c.objective = s.objective;
    c.valid = s.valid;
    c.pos.clear();
    c.lower.resize(0);
    c.upper.resize(0);
    c.cost.resize(0);
    c.infeasVal.resize(0);
    c.inList.clear();
    for (int32_t r : s.infeasList) cp.infeasValue.push_back(s.infeasVal[size_t(r)]);
    const double* const cl = lp_.colLower();
    const double* const cu = lp_.colUpper();
    const double* const rl = lp_.rowLower();
    const double* const ru = lp_.rowUpper();
    // Columns, then rows (two loops instead of a per-variable
    // column/row select; the same differences in the same order).
    const double* const mc = lp_.cost();
    const size_t nm = size_t(n_) + size_t(m_);
    // Outstanding shifts (see addShift) are re-compared.
    for (int32_t v : s.shifted) noteBoundCost(v);
    if (diffValid_ && diffVersion_ == lp_.version() && 2 * diffDirty_.size() <= nm) {
      // The kept lists with the dirty variables re-compared (see
      // diffDirty_), merged in ascending variable order.  A long dirty
      // list (entry cost perturbations touch every perturbed column) is
      // put in order by a scan of its flags instead of a sort.
      if (64 * diffDirty_.size() <= nm) {
        std::sort(diffDirty_.begin(), diffDirty_.end());
      } else {
        const uint8_t* const fl = diffFlag_.data();
        int32_t* const out = diffDirty_.data();
        size_t k = 0, v = 0;
        for (; v + 8 <= nm; v += 8) {
          uint64_t word;
          std::memcpy(&word, fl + v, sizeof word);
          if (!word) continue;
          for (size_t u = v; u < v + 8; ++u)
            if (fl[u]) out[k++] = int32_t(u);
        }
        for (; v < nm; ++v)
          if (fl[v]) out[k++] = int32_t(v);
      }
      const int32_t* const dv = diffDirty_.data();
      const size_t nd = diffDirty_.size();
      // Runs of kept entries between dirty variables are appended whole.
      {
        const std::vector<int32_t>& idx = diffBoundIdx_;
        const size_t nk = idx.size();
        auto run = [&](size_t from, size_t to) {
          if (from == to) return;
          const std::ptrdiff_t f = std::ptrdiff_t(from), t = std::ptrdiff_t(to);
          cp.boundIdx.insert(cp.boundIdx.end(), idx.begin() + f, idx.begin() + t);
          cp.boundLower.insert(cp.boundLower.end(), diffBoundLower_.begin() + f, diffBoundLower_.begin() + t);
          cp.boundUpper.insert(cp.boundUpper.end(), diffBoundUpper_.begin() + f, diffBoundUpper_.begin() + t);
        };
        size_t a = 0;
        for (size_t q = 0; q < nd; ++q) {
          const int32_t w = dv[q];
          const size_t a0 = a;
          while (a < nk && idx[a] < w) ++a;
          run(a0, a);
          if (a < nk && idx[a] == w) ++a;
          const bool col = w < n_;
          const int k = col ? w : w - n_;
          if (std::memcmp(s.lower.data() + w, (col ? cl : rl) + k, sizeof(double)) != 0 ||
              std::memcmp(s.upper.data() + w, (col ? cu : ru) + k, sizeof(double)) != 0) {
            cp.boundIdx.push_back(w);
            cp.boundLower.push_back(s.lower[size_t(w)]);
            cp.boundUpper.push_back(s.upper[size_t(w)]);
          }
        }
        run(a, nk);
      }
      {
        const std::vector<int32_t>& idx = diffCostIdx_;
        const size_t nk = idx.size();
        auto run = [&](size_t from, size_t to) {
          if (from == to) return;
          const std::ptrdiff_t f = std::ptrdiff_t(from), t = std::ptrdiff_t(to);
          cp.costIdx.insert(cp.costIdx.end(), idx.begin() + f, idx.begin() + t);
          cp.costValue.insert(cp.costValue.end(), diffCostValue_.begin() + f, diffCostValue_.begin() + t);
        };
        size_t a = 0;
        for (size_t q = 0; q < nd; ++q) {
          const int32_t w = dv[q];
          const size_t a0 = a;
          while (a < nk && idx[a] < w) ++a;
          run(a0, a);
          if (a < nk && idx[a] == w) ++a;
          if (!sameBits(s.cost[size_t(w)], w < n_ && mc ? mc[w] : 0.0)) {
            cp.costIdx.push_back(w);
            cp.costValue.push_back(s.cost[size_t(w)]);
          }
        }
        run(a, nk);
      }
    } else {
      auto diff = [&](int from, int to, const double* lo0, const double* up0, const double* c0) {
        for (int v = from; v < to; ++v) {
          const int k = v - from;
          // Bitwise: an edit to -0 on a +0 model bound is a difference
          // too, or the restored state is not the checkpointed one bit for
          // bit.
          if (std::memcmp(s.lower.data() + v, lo0 + k, sizeof(double)) != 0 ||
              std::memcmp(s.upper.data() + v, up0 + k, sizeof(double)) != 0) {
            cp.boundIdx.push_back(v);
            cp.boundLower.push_back(s.lower[size_t(v)]);
            cp.boundUpper.push_back(s.upper[size_t(v)]);
          }
          // Bitwise: an edit back to a zero cost may land on +0 where the
          // model holds -0 (the expansion must reproduce the state exactly).
          if (!sameBits(s.cost[size_t(v)], c0 ? c0[k] : 0.0)) {
            cp.costIdx.push_back(v);
            cp.costValue.push_back(s.cost[size_t(v)]);
          }
        }
      };
      diff(0, n_, cl, cu, mc);
      diff(n_, n_ + m_, rl, ru, nullptr);
    }
    keepDiffLists(cp);
  }
  cp.mark = factor_.mark();
  cp.lp = lp_;
  cp.generation = generation_;
  cp.heldBytes = cp.bytes();
  ++counters_.checkpoints;
}

void DualSimplex::keepDiffLists(const Checkpoint& cp) {
  const size_t nm = size_t(n_) + size_t(m_);
  if (diffFlag_.size() != nm) {
    diffFlag_.assign(nm, 0);
    diffDirty_.clear();
  } else {
    clearDiffDirty();
  }
  diffBoundIdx_.assign(cp.boundIdx.begin(), cp.boundIdx.end());
  diffBoundLower_.assign(cp.boundLower.begin(), cp.boundLower.end());
  diffBoundUpper_.assign(cp.boundUpper.begin(), cp.boundUpper.end());
  diffCostIdx_.assign(cp.costIdx.begin(), cp.costIdx.end());
  diffCostValue_.assign(cp.costValue.begin(), cp.costValue.end());
  diffValid_ = true;
  diffVersion_ = lp_.version();
  // Shifts outstanding now are undone to the base cost later: those
  // variables are dirty from the start (see addShift).
  for (int32_t v : state_.shifted) noteBoundCost(v);
}

void DualSimplex::expandCheckpoint(const Checkpoint& cp, DualState& out) const {
  const DualState& c = cp.state;
  const int n = c.n, m = c.m, nm = n + m;
  out.n = n;
  out.m = m;
  out.head = c.head;
  out.status = c.status;
  out.x = c.x;
  out.d = c.d;
  out.w = c.w;
  out.infeasList = c.infeasList;
  out.shifted = c.shifted;
  out.wrongSign = c.wrongSign;
  out.objective = c.objective;
  out.valid = c.valid;
  out.pos.assign(size_t(nm), -1);
  for (int r = 0; r < m; ++r) out.pos[size_t(c.head[size_t(r)])] = r;
  out.lower.resize(size_t(nm));
  out.upper.resize(size_t(nm));
  out.cost.resize(size_t(nm));
  // The model bounds of the checkpoint's own row set.
  const LpData& L = cp.lp.numRow() == m && cp.lp.numCol() == n ? cp.lp : lp_;
  std::copy(L.colLower(), L.colLower() + n, out.lower.data());
  std::copy(L.rowLower(), L.rowLower() + m, out.lower.data() + n);
  std::copy(L.colUpper(), L.colUpper() + n, out.upper.data());
  std::copy(L.rowUpper(), L.rowUpper() + m, out.upper.data() + n);
  std::copy(L.cost(), L.cost() + n, out.cost.data());
  std::fill(out.cost.data() + n, out.cost.data() + nm, 0.0);
  for (size_t a = 0; a < cp.boundIdx.size(); ++a) {
    out.lower[size_t(cp.boundIdx[a])] = cp.boundLower[a];
    out.upper[size_t(cp.boundIdx[a])] = cp.boundUpper[a];
  }
  for (size_t a = 0; a < cp.costIdx.size(); ++a) out.cost[size_t(cp.costIdx[a])] = cp.costValue[a];
  out.infeasVal.resize(0);
  out.infeasVal.resize(size_t(m));
  out.inList.assign(size_t(m), 0);
  for (size_t a = 0; a < c.infeasList.size(); ++a) {
    const size_t r = size_t(c.infeasList[a]);
    out.inList[r] = 1;
    out.infeasVal[r] = cp.infeasValue[a];
  }
}

bool DualSimplex::activateRows(const Checkpoint& cp) {
  CycleScope scope_(counters_.extraCycles[kXActivate]);
  if (!loaded_ || cp.generation != generation_ || !cp.state.valid) return false;
  ++counters_.activations;
  expandCheckpoint(cp, expandScratch_);
  const DualState& src = expandScratch_;
  // Verification base: a restore by tag keeps the incremental
  // base.  Everything the full pass checks is a function of (x, bounds,
  // status, cost, d) per variable; the variables where the checkpoint
  // differs from the live state become dirty (rows whose dual differs:
  // dirty dual rows), so the base stays exact for everything else.  O(n+m)
  // compares against the O(nnz) full pass.  Cold restores (refactor from
  // statuses) and exchange restores keep the full pass.
  if (verify_.baseValid && cfg_.incrementalVerify) {
    const DualState& a = state_;
    const DualState& b = src;
    const int nm = n_ + m_;
    // Two passes: branch-free flags over the six arrays, then the
    // touches in ascending order, as the single fused loop made them
    // (touchVar / touchDualRow read no state).
    if (activateDiff_.size() < size_t(nm)) activateDiff_.resize(size_t(nm));
    uint8_t* const f = activateDiff_.data();
    {
      const double *const ax = a.x.data(), *const bx = b.x.data();
      const double *const al = a.lower.data(), *const bl = b.lower.data();
      const double *const au = a.upper.data(), *const bu = b.upper.data();
      const double *const ac = a.cost.data(), *const bc = b.cost.data();
      const double *const ad = a.d.data(), *const bd = b.d.data();
      const uint8_t *const as = a.status.data(), *const bs = b.status.data();
      int v = 0;
#if defined(__SSE2__)
      // Two variables per step; _mm_cmpneq_pd is C's != (true when
      // unordered), so the flags are the scalar loop's bit for bit.
      for (; v + 2 <= nm; v += 2) {
        __m128d q = _mm_cmpneq_pd(_mm_loadu_pd(ax + v), _mm_loadu_pd(bx + v));
        q = _mm_or_pd(q, _mm_cmpneq_pd(_mm_loadu_pd(al + v), _mm_loadu_pd(bl + v)));
        q = _mm_or_pd(q, _mm_cmpneq_pd(_mm_loadu_pd(au + v), _mm_loadu_pd(bu + v)));
        q = _mm_or_pd(q, _mm_cmpneq_pd(_mm_loadu_pd(ac + v), _mm_loadu_pd(bc + v)));
        q = _mm_or_pd(q, _mm_cmpneq_pd(_mm_loadu_pd(ad + v), _mm_loadu_pd(bd + v)));
        const int bits = _mm_movemask_pd(q);
        f[v] = uint8_t((bits & 1) | (as[v] != bs[v]));
        f[v + 1] = uint8_t((bits >> 1) | (as[v + 1] != bs[v + 1]));
      }
#endif
      for (; v < nm; ++v)
        f[v] = uint8_t((ax[v] != bx[v]) | (al[v] != bl[v]) | (au[v] != bu[v]) | (as[v] != bs[v]) | (ac[v] != bc[v]) |
                       (ad[v] != bd[v]));
    }
    for (int v = 0; v < nm; ++v) {
      if (!f[v]) continue;
      const size_t k = size_t(v);
      touchVar(v);
      if (v >= n_ && a.d[k] != b.d[k]) touchDualRow(v - n_);
    }
  } else {
    invalidateVerifyBase();
  }
  // LP costs of the checkpoint (costs are state, like the bounds).
  if (!costEditList_.empty() || !cp.baseCostIdx.empty()) {
    for (int32_t j : costEditList_) setBaseCost(j, lp_.cost()[j]);
    for (size_t a = 0; a < cp.baseCostIdx.size(); ++a) setBaseCost(cp.baseCostIdx[a], cp.baseCostValue[a]);
    size_t k = 0;
    for (int32_t j : costEditList_) {
      if (baseCost_[size_t(j)] != lp_.cost()[j])
        costEditList_[k++] = j;
      else
        costEdited_[size_t(j)] = 0;
    }
    costEditList_.resize(k);
  }
  dualFeasibleKnown_ = false;
  exportBoundDuals_ = false;
  hasRay_ = false;
  hasPrimalRay_ = false;
  // Artificial bounds belong to the live state, which is replaced (a
  // checkpoint never holds any: finish releases them).
  for (int32_t v : artList_) artSide_[size_t(v)] = 0;
  artList_.clear();
  artCount_ = 0;
  artM_ = 0;
  needPhase1_ = false;
  const uint8_t* const ns = src.status.data();
  for (int j = 0; j < n_; ++j) {
    const bool on = varEligible(ns[j]);
    if (elig_.isEligible(j) != on) elig_.setEligible(j, on);
  }
  std::swap(state_, expandScratch_);
  // The restored bounds and costs differ from the model exactly at
  // the checkpoint's lists (when it was taken on this table).
  if (cp.lp.version() == lp_.version() && cp.state.n == n_ && cp.state.m == m_)
    keepDiffLists(cp);
  else
    dropDiffLists();
  // A restored mark whose epoch cannot serve the live rows (layoutOk()
  // false: header not rebuildable or a ghost slack nonbasic) refactors.
  if (!factor_.restore(cp.mark) || !factor_.layoutOk()) {
    ++counters_.activationRefactors;
    std::vector<BasisFactor::Replacement> repl;
    if (!factor_.refactor(state_.head.data(), nullptr, nullptr, &repl)) {
      state_.valid = false;
      return false;
    }
    ++counters_.refactors;
    itersSinceRefactor_ = 0;
    if (!repl.empty()) {
      // The checkpoint's basis no longer factors cleanly: repair and
      // recompute (the values of the repaired basis differ).
      for (const auto& rp : repl) {
        state_.pos[size_t(rp.removed)] = -1;
        state_.status[size_t(rp.removed)] = kVarFree;
        placeNonbasic(rp.removed);
        state_.pos[size_t(rp.inserted)] = rp.position;
        state_.status[size_t(rp.inserted)] = kVarBasic;
        state_.w[size_t(rp.position)] = 1.0;
        if (rp.removed < n_) elig_.setEligible(rp.removed, varEligible(state_.status[size_t(rp.removed)]));
      }
      invalidateVerifyBase();
      recomputePrimal();
      recomputeDuals();
      rebuildInfeasibility();
      basisRepaired_ = true;
      fixDualInfeasibility(true);
    }
  }
  // The Harris ramp and the own refactor trigger count the updates on top
  // of the restored factor (they were left at the
  // pre-activate solve's count).
  itersSinceRefactor_ = factor_.numUpdates();
  // An epoch past the update cap (extendPastCap) had fresh values at
  // least every 64 of its iterations, so the checkpoint's own count stands
  // in for its updates; counting all of them made every solve after such
  // an activation recompute x and d and run the full verification.
  const int stale =
      itersSinceRefactor_ > tol_.maxUpdates ? std::min(itersSinceRefactor_, cp.sinceFresh) : itersSinceRefactor_;
  itersSinceFresh_ = std::max(itersSinceFresh_, stale);
  lastObjective_ = kLpInf;
  // The checkpoint's infeasibility set is the one of the tolerance it was
  // taken under.
  if (cp.toleranceIndex != toleranceIndex_) primalToleranceMoved();
  return true;
}

bool DualSimplex::reconcileTo(const LpData& live) {
  // state_ (valid) is on the checkpoint's rows (lp_): rows deleted since get
  // their slacks into the basis, then the state moves onto the live rows.
  std::vector<int32_t> newOfOld;
  mapRowsById(lp_, live, newOfOld);
  std::vector<uint8_t> del(size_t(m_), 0);
  std::vector<int32_t> active;
  int drops = 0;
  for (int i = 0; i < m_; ++i)
    if (newOfOld[size_t(i)] < 0) {
      del[size_t(i)] = 1;
      ++drops;
      if (state_.status[size_t(n_ + i)] != kVarBasic) active.push_back(i);
    }
  ++counters_.reconciles;
  counters_.reconcileDrops += drops;
  counters_.reconcileActive += int64_t(active.size());
  counters_.reconcileAppends += live.numRow() - (m_ - drops);
  bool ok = true;
  if (!active.empty() && !exchangeInSlacks(active, del.data())) {
    ok = false;
    state_.valid = false;
  }
  relayout(live, newOfOld);
  return ok && state_.valid;
}

bool DualSimplex::activate(const Checkpoint& cp) {
  phase1Resume_ = false;
  if (!loaded_ || cp.generation != generation_ || !cp.state.valid) return false;
  if (cp.lp.sameRows(lp_)) return activateRows(cp);
  // Activate on the checkpoint's rows, then reconcile onto the live ones.
  LpData live = lp_;
  invalidateVerifyBase();
  lp_ = cp.lp;
  m_ = lp_.numRow();
  resizeRowArrays();
  factor_.noteLayoutChange();
  buildEligibleFull();
  const bool a1 = activateRows(cp);
  const bool a2 = a1 && reconcileTo(live);
  if (!a1 || !a2) {
    if (!lp_.sameRows(live)) {
      std::vector<int32_t> newOfOld;
      mapRowsById(lp_, live, newOfOld);
      state_.valid = false;
      relayout(live, newOfOld);
    }
    state_.valid = false;
    return false;
  }
  return true;
}

void DualSimplex::checkpointBasis(const Checkpoint& cp, LpBasis& out) const {
  const DualState& s = cp.state;
  std::vector<int32_t> newOfOld;
  mapRowsById(cp.lp.numRow() == s.m ? cp.lp : lp_, lp_, newOfOld);
  out.clear();
  out.valid = true;
  out.exact = false;
  out.col_status.resize(size_t(n_));
  out.row_status.assign(size_t(m_), LpBasisStatus::kBasic);
  auto conv = [](uint8_t st) {
    return st == kVarBasic   ? LpBasisStatus::kBasic
           : st == kVarUpper ? LpBasisStatus::kUpper
           : st == kVarFree  ? LpBasisStatus::kZero
                             : LpBasisStatus::kLower;
  };
  for (int j = 0; j < n_; ++j) out.col_status[size_t(j)] = conv(s.status[size_t(j)]);
  for (int i = 0; i < s.m; ++i) {
    const int k = newOfOld[size_t(i)];
    if (k >= 0) out.row_status[size_t(k)] = conv(s.status[size_t(n_ + i)]);
  }
}

int64_t DualSimplex::boundDifferences(const DualState& s, const double* colLower, const double* colUpper,
                                      const double* rowLower, const double* rowUpper) const {
  // The scaled bound of an edit, as applying the edit writes it.
  int64_t count = 0;
  for (int j = 0; j < n_; ++j)
    count += int64_t(s.lower[size_t(j)] != normBound(colLower[j]) / scale_[size_t(j)] ||
                     s.upper[size_t(j)] != normBound(colUpper[j]) / scale_[size_t(j)]);
  for (int i = 0; i < m_; ++i) {
    const size_t v = size_t(n_ + i);
    count += int64_t(s.lower[v] != normBound(rowLower[i]) / scale_[v] || s.upper[v] != normBound(rowUpper[i]) / scale_[v]);
  }
  return count;
}

}}  // namespace beers::lp
