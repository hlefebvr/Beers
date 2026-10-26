/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#ifndef HIGHS_CUTPOOL_H_
#define HIGHS_CUTPOOL_H_

#include <atomic>
#include <memory>
#include <unordered_map>
#include <vector>

#include "lp_data/HConst.h"
#include "mip/HighsCutSense.h"
#include "mip/HighsDomain.h"
#include "mip/HighsDynamicRowMatrix.h"

class HighsLpRelaxation;

struct HighsCutSet {
  std::vector<HighsInt> cutindices;
  std::vector<HighsInt> cutpools;
  std::vector<HighsInt> ARstart_;
  std::vector<HighsInt> ARindex_;
  std::vector<double> ARvalue_;
  std::vector<double> lower_;  // Currently only ever contains -kHighsInf
  std::vector<double> upper_;

  HighsInt numCuts() const { return cutindices.size(); }

  void resize(HighsInt nnz) {
    HighsInt ncuts = numCuts();
    lower_.resize(ncuts, -kHighsInf);
    upper_.resize(ncuts);
    ARstart_.resize(ncuts + 1);
    ARindex_.resize(nnz);
    ARvalue_.resize(nnz);
  }

  void clear() {
    cutindices.clear();
    cutpools.clear();
    upper_.clear();
    ARstart_.clear();
    ARindex_.clear();
    ARvalue_.clear();
  }

  bool empty() const { return cutindices.empty(); }
};

class HighsCutPool {
 private:
  HighsDynamicRowMatrix matrix_;
  std::vector<double> rhs_;
  std::vector<int16_t> ages_;
  std::deque<std::atomic<int16_t>> numLps_;
  std::deque<std::atomic<uint8_t>>
      ageResetWhileLocked_;      // Was the cut propagated?
  std::vector<bool> hasSynced_;  // Has the cut been globally synced?
  std::vector<double> rownormalization_;
  std::vector<double> maxabscoef_;
  std::vector<uint8_t> rowintegral;
  std::unordered_multimap<uint64_t, HighsInt> hashToCutMap;
  std::vector<HighsDomain::CutpoolPropagation*> propagationDomains;
  std::set<std::pair<HighsInt, HighsInt>> propRows;

  double bestObservedScore;
  double minScoreFactor;
  double minDensityLim;

  std::vector<uint8_t> retracted_;  // see retractCut
  // Per-slot occupancy generation, bumped whenever addCut (re)assigns the
  // slot.  Lets a holder of a pool index (e.g. the provisional-SD verdict)
  // tell whether the slot still holds ITS cut after aging reused the slot;
  // matching on rhs alone mis-fires on coincidentally equal rhs (0.0 is
  // common).
  std::vector<uint32_t> slot_generation_;
  // Diagnostic family tag (0 = unclassified, 1 = bound-product, 2 = global menu), set by
  // the separator right after a successful addCut. Menu tags preserve its
  // no-integral/propagation/clique flags during sync and attribute actual LP
  // delivery; BPC tags feed the counters below. Like the
  // retraction/protection marks it is slot-local and addCut clears it when
  // the matrix reuses a freed slot.  Together the counters answer "how many
  // bound-product cuts did the pool accept, and how many survived aging".
  std::vector<uint8_t> family_;
  int64_t bpc_pool_added_ = 0;
  int64_t bpc_pool_deleted_ = 0;
  void noteCutDeleted(HighsInt cut) {
    if (cut >= 0 && cut < (HighsInt)family_.size() && family_[cut] == 1)
      ++bpc_pool_deleted_;
  }
  void deleteCutNow(HighsInt cut);  // shared by aging-out and retraction

  HighsInt agelim_;
  HighsInt softlimit_;
  HighsInt numLpCuts;
  HighsInt numPropNzs;
  HighsInt numPropRows;
  std::vector<HighsInt> ageDistribution;
  std::vector<std::pair<HighsInt, double>> sortBuffer;

 public:
  HighsInt index_;

  HighsCutPool(HighsInt ncols, HighsInt agelim, HighsInt softlimit,
               HighsInt index)
      : matrix_(ncols),
        agelim_(agelim),
        softlimit_(softlimit),
        numLpCuts(0),
        numPropNzs(0),
        numPropRows(0),
        index_(index) {
    ageDistribution.resize(agelim_ + 1);
    minScoreFactor = 0.9;
    bestObservedScore = 0.0;
    minDensityLim = 0.1 * ncols;
  }
  const HighsDynamicRowMatrix& getMatrix() const { return matrix_; }

  const std::vector<double>& getRhs() const { return rhs_; }

  // 0 for a never-assigned slot; see slot_generation_.
  uint32_t getSlotGeneration(HighsInt cut) const {
    return cut >= 0 && cut < (HighsInt)slot_generation_.size()
               ? slot_generation_[cut]
               : 0;
  }

  bool isDuplicate(size_t hash, double norm, const HighsInt* Rindex,
                   const double* Rvalue, HighsInt Rlen, double rhs);

  void resetAge(HighsInt cut, bool thread_safe = false) {
    if (ages_[cut] > 0) {
      if (thread_safe) {
        ageResetWhileLocked_[cut].store(1, std::memory_order_relaxed);
        return;
      }
      if (matrix_.columnsLinked(cut)) {
        propRows.erase(std::make_pair(ages_[cut], cut));
        propRows.emplace(0, cut);
      }
      ageDistribution[ages_[cut]] -= 1;
      ageDistribution[0] += 1;
      ages_[cut] = 0;
      ageResetWhileLocked_[cut].store(0, std::memory_order_relaxed);
    }
  }

  double getParallelism(HighsInt row1, HighsInt row2) const;

  double getParallelism(HighsInt row1, HighsInt row2,
                        const HighsCutPool& pool2) const;

  void performAging();

  void lpCutRemoved(HighsInt cut, bool thread_safe = false);

  // Force-forget a cut regardless of age: called by a separator that
  // determined (from bound response, not validity) that its cut is
  // bound-neutral vertex churn.  Not in any LP: deleted immediately.
  // Currently in an LP (age -1): deletion is deferred -- the mark keeps it
  // out of future selection (in-LP cuts are never selected) and the actual
  // delete happens when the last LP drops it (lpCutRemoved) or at the next
  // performAging.
  void retractCut(HighsInt cut);

  bool isRetracted(HighsInt cut) const {
    return cut >= 0 && cut < (HighsInt)retracted_.size() &&
           retracted_[cut] != 0;
  }

  // Diagnostic only (see family_): tag a just-added cut as a bound-product
  // cut so the solving report can say how many of them survived aging.
  void setCutFamilyBpc(HighsInt cut) {
    if (cut < 0) return;
    if (cut >= (HighsInt)family_.size()) family_.resize(cut + 1, 0);
    family_[cut] = 1;
    ++bpc_pool_added_;
  }
  int64_t getBpcPoolAdded() const { return bpc_pool_added_; }
  int64_t getBpcPoolDeleted() const { return bpc_pool_deleted_; }

  void addPropagationDomain(HighsDomain::CutpoolPropagation* domain) {
    propagationDomains.push_back(domain);
  }

  void removePropagationDomain(HighsDomain::CutpoolPropagation* domain) {
    for (HighsInt k = propagationDomains.size() - 1; k >= 0; --k) {
      if (propagationDomains[k] == domain) {
        propagationDomains.erase(propagationDomains.begin() + k);
        return;
      }
    }
  }

  void setAgeLimit(HighsInt agelim) {
    agelim_ = agelim;
    ageDistribution.resize(agelim_ + 1);
  }

  void increaseNumLps(HighsInt cut, HighsInt n) {
    assert(numLps_[cut] >= 1);
    numLps_[cut].fetch_add(n, std::memory_order_relaxed);
  };

  void separate(const std::vector<double>& sol, const HighsDomain& domprop,
                HighsCutSet& cutset, double feastol,
                const std::deque<HighsCutPool>& cutpools,
                bool thread_safe = false);

  void separateLpCutsAfterRestart(HighsCutSet& cutset);

  // Serial root-only delivery of exactly one registered, inactive cut.
  // Bypasses efficacy/parallelism selection while retaining ordinary pool
  // reference/age bookkeeping. Requires an empty cutset. No mutation on
  // refusal (deleted/retracted/in-use slot, invalid index or nonempty set).
  bool selectCutForLp(HighsInt cut, HighsCutSet& cutset);

  void setCutFamilyGlobalMenu(HighsInt cut) {
    if (cut < 0) return;
    if (cut >= (HighsInt)family_.size()) family_.resize(cut+1,0);
    family_[cut] = 2;
  }
  bool cutIsGlobalMenu(HighsInt cut) const {
    return cut >= 0 && cut < (HighsInt)family_.size() && family_[cut] == 2;
  }
  bool cutIsIntegral(HighsInt cut) const { return (rowintegral[cut] != 0); }

  HighsInt getNumCuts() const {
    return matrix_.getNumRows() - matrix_.getNumDelRows();
  }

  HighsInt getNumAvailableCuts() const { return getNumCuts() - numLpCuts; }

  double getMaxAbsCutCoef(HighsInt cut) const { return maxabscoef_[cut]; }

  double getRowNormalization(HighsInt cut) const {
    return rownormalization_[cut];
  }

  // Add a cut derived as (Rindex, Rvalue, Rlen, rhs) read in `sense`.  The
  // pool stores every cut as a'x <= rhs, so a kGe caller's coefficients and
  // rhs are negated IN PLACE here; the caller must not negate by hand.
  // `sense` is required -- see HighsCutSense.h for why.
  // The opt-in bypass is for a caller that MUST retain a proved stronger
  // parallel row: ordinary deduplication intentionally ignores RHS. It
  // appends a separate slot and never changes an existing/in-use cut.
  HighsInt addCut(const HighsMipSolver& mipsolver, HighsInt* Rindex,
                  double* Rvalue, HighsInt Rlen, double rhs,
                  HighsCutSense sense, bool integral = false,
                  bool propagate = true, bool extractCliques = true,
                  bool isConflict = false, bool bypass_duplicate_check = false);

  HighsInt getRowLength(HighsInt row) const {
    return matrix_.getRowEnd(row) - matrix_.getRowStart(row);
  }

  void getCut(HighsInt cut, HighsInt& cutlen, const HighsInt*& cutinds,
              const double*& cutvals) const {
    HighsInt start = matrix_.getRowStart(cut);
    cutlen = matrix_.getRowEnd(cut) - start;
    cutinds = matrix_.getARindex() + start;
    cutvals = matrix_.getARvalue() + start;
  }

  void syncCutPool(const HighsMipSolver& mipsolver, HighsCutPool& syncpool);
};

#endif
