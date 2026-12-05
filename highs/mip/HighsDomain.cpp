/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#include "mip/HighsDomain.h"

#include <algorithm>
#include <atomic>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <numeric>
#include <queue>

#include "../extern/pdqsort/pdqsort.h"
#include "mip/HighsConflictPool.h"
#include "mip/HighsCutPool.h"
#include "beers/mip/HighsCutSafety.h"
#include "mip/HighsMipSolverData.h"
#include "beers/data/env_flag.hpp"

#if defined(__GNUC__) || defined(__clang__)
#define HIGHS_DOMAIN_FORCE_INLINE inline __attribute__((always_inline))
#else
#define HIGHS_DOMAIN_FORCE_INLINE inline
#endif

#ifndef NDEBUG
// The incremental activity update and computeMin/MaxActivity sum the same row
// in different orders, so they agree only to ROUNDING -- not to an absolute
// tolerance.  Comparing them against feastol works while activities are
// O(1..1e6), but the bilevel KKT models append dense SD aggregate rows whose
// activities reach ~1e10, and there one ulp of the HighsCDouble compensation
// word already exceeds feastol: the assert then fires on a difference whose
// RELATIVE size is ~1e-16 (measured on general20-20-20-20-20-2: hi words
// identical, lo words 5.8e-06 vs 2.1e-06 against an activity of 4.3e10).
// Scale the tolerance by the activity magnitude, as the rest of the MIP code
// does for activity comparisons.
static bool debugActivitiesAgree(const HighsCDouble& incremental,
                                 const HighsCDouble& recomputed,
                                 double feastol) {
  const double diff = std::fabs(double(incremental - recomputed));
  return diff <= feastol * std::max(1.0, std::fabs(double(recomputed)));
}
#endif

// The product of a coefficient and a bound is formed in double-double
// precision, like the bound-change deltas of computeDelta. A product rounded
// to double loses up to half an ulp of its magnitude, which on huge bounds is
// far above the feasibility tolerance: a recomputed activity then disagrees
// with the incrementally updated one, and the error survives once the bound
// is tightened, so propagation can declare a feasible node infeasible.
static HighsCDouble activityContributionMin(double coef, const double& lb,
                                            const double& ub) {
  if (coef < 0) {
    if (ub == kHighsInf) return -kHighsInf;

    return coef * static_cast<HighsCDouble>(ub);
  } else {
    if (lb == -kHighsInf) return -kHighsInf;

    return coef * static_cast<HighsCDouble>(lb);
  }
}

static HighsCDouble activityContributionMax(double coef, const double& lb,
                                            const double& ub) {
  if (coef < 0) {
    if (lb == -kHighsInf) return kHighsInf;

    return coef * static_cast<HighsCDouble>(lb);
  } else {
    if (ub == kHighsInf) return kHighsInf;

    return coef * static_cast<HighsCDouble>(ub);
  }
}

static HighsCDouble computeDelta(double val, double oldbound, double newbound,
                                 double inf, HighsInt& numinfs) {
  if (oldbound == inf) {
    --numinfs;
    return static_cast<HighsCDouble>(newbound) * val;
  } else if (newbound == inf) {
    ++numinfs;
    return static_cast<HighsCDouble>(-oldbound) * val;
  } else {
    return (static_cast<HighsCDouble>(newbound) -
            static_cast<HighsCDouble>(oldbound)) *
           val;
  }
}

// computeDelta for one column's bound move, with the parts that do not depend
// on the matrix entry evaluated once: the case split on the infinite bounds
// and the HighsCDouble bound difference.  Per entry it does what
// computeDelta's branch does -- the same counter step and the same product
// base * val -- so every delta is bitwise computeDelta's.
namespace {
struct BoundMoveDelta {
  int step;  // change of the row's infinite-contribution counter
  HighsCDouble base;
  BoundMoveDelta(double oldbound, double newbound, double inf) {
    if (oldbound == inf) {
      step = -1;
      base = static_cast<HighsCDouble>(newbound);
    } else if (newbound == inf) {
      step = 1;
      base = static_cast<HighsCDouble>(-oldbound);
    } else {
      step = 0;
      base = static_cast<HighsCDouble>(newbound) -
             static_cast<HighsCDouble>(oldbound);
    }
  }
  HighsCDouble operator()(double val, HighsInt& numinfs) const {
    numinfs += step;
    return base * val;
  }
};
}  // namespace

// The range of a column for the capacity thresholds of propagation.
double HighsDomain::boundRange(double upper_bound, double lower_bound,
                               double tolerance, HighsVarType var_type) const {
  // The range is infinite if one of the bounds is infinite, except while a
  // MIP presolve runs on this domain's solver (any MIP presolve: of a plain
  // MIP, of a sub-MIP, of a restart).  Inside presolve, a continuous column
  // with an infinite bound gets the range upper - lower - 0.3 (upper -
  // lower), which is NaN; every std::max over thresholds drops it, so the
  // column does not raise a row's capacity threshold, and presolve probing
  // derives no reductions from rows that only such a column makes
  // propagable.  On models with complementarity pairs those reductions
  // change the presolved model and cost the search its early incumbents
  // (measured on generalized interdiction under mip-lp).  The tree and the
  // root use the infinite range.  The flag belongs to the solver's data and
  // is set only inside HPresolve::run; no thread propagates this solver's
  // domains while it runs (a restart presolve runs after the tree's workers
  // have stopped, the root probe's threads are joined inside the root).
  if ((lower_bound <= -kHighsInf || upper_bound >= kHighsInf) &&
      !mipsolver->mipdata_->mipPresolveRunning)
    return kHighsInf;
  double range = upper_bound - lower_bound;
  return range - (var_type == HighsVarType::kContinuous
                      ? std::max(0.3 * range, 1000.0 * tolerance)
                      : tolerance);
}

HighsDomain::HighsDomain(HighsMipSolver& mipsolver) : mipsolver(&mipsolver) {
  col_lower_ = mipsolver.model_->col_lower_;
  col_upper_ = mipsolver.model_->col_upper_;
  colLowerPos_.assign(mipsolver.numCol(), -1);
  colUpperPos_.assign(mipsolver.numCol(), -1);
  changedcolsflags_.resize(mipsolver.numCol());
  changedcols_.reserve(mipsolver.numCol());
  // Node-local row bounds start as the model's row bounds; tightened only by
  // row-active complementarity branching.
  row_lower_ = mipsolver.model_->row_lower_;
  row_upper_ = mipsolver.model_->row_upper_;
  rowLowerPos_.assign(mipsolver.numRow(), -1);
  rowUpperPos_.assign(mipsolver.numRow(), -1);
  changedrowsflags_.resize(mipsolver.numRow());
  changedrows_.reserve(mipsolver.numRow());
  infeasible_reason = Reason::unspecified();
  infeasible_ = false;
}

void HighsDomain::addCutpool(HighsCutPool& cutpool) {
  HighsInt cutpoolindex = cutpoolpropagation.size();
  cutpoolpropagation.emplace_back(cutpoolindex, this, cutpool);
}

void HighsDomain::addConflictPool(HighsConflictPool& conflictPool) {
  HighsInt conflictPoolIndex = conflictPoolPropagation.size();
  conflictPoolPropagation.emplace_back(conflictPoolIndex, this, conflictPool);
}

void HighsDomain::ConflictPoolPropagation::linkWatchedLiteral(
    HighsInt linkPos) {
  assert(watchedLiterals_[linkPos].domchg.column != -1);
  HighsInt& head =
      watchedLiterals_[linkPos].domchg.boundtype == HighsBoundType::kLower
          ? colLowerWatched_[watchedLiterals_[linkPos].domchg.column]
          : colUpperWatched_[watchedLiterals_[linkPos].domchg.column];

  watchedLiterals_[linkPos].prev = -1;
  watchedLiterals_[linkPos].next = head;
  if (head != -1) watchedLiterals_[head].prev = linkPos;
  head = linkPos;
}

void HighsDomain::ConflictPoolPropagation::unlinkWatchedLiteral(
    HighsInt linkPos) {
  if (watchedLiterals_[linkPos].domchg.column == -1) return;

  HighsInt& head =
      watchedLiterals_[linkPos].domchg.boundtype == HighsBoundType::kLower
          ? colLowerWatched_[watchedLiterals_[linkPos].domchg.column]
          : colUpperWatched_[watchedLiterals_[linkPos].domchg.column];
  watchedLiterals_[linkPos].domchg.column = -1;
  HighsInt prev = watchedLiterals_[linkPos].prev;
  HighsInt next = watchedLiterals_[linkPos].next;
  if (prev != -1)
    watchedLiterals_[prev].next = next;
  else
    head = next;

  if (next != -1) watchedLiterals_[next].prev = prev;
}

HighsDomain::ConflictPoolPropagation::ConflictPoolPropagation(
    HighsInt conflictpoolindex, HighsDomain* domain,
    HighsConflictPool& conflictpool_)
    : conflictpoolindex(conflictpoolindex),
      domain(domain),
      conflictpool_(&conflictpool_) {
  colLowerWatched_.resize(domain->mipsolver->numCol(), -1);
  colUpperWatched_.resize(domain->mipsolver->numCol(), -1);
  conflictpool_.addPropagationDomain(this);
  // The pool can already hold conflicts when the domain registers, for
  // example when the global domain is rebuilt after a restart.  Watch them as
  // if they had been added after the registration.
  const std::vector<std::pair<HighsInt, HighsInt>>& ranges =
      conflictpool_.getConflictRanges();
  for (HighsInt conflict = 0; conflict != HighsInt(ranges.size()); ++conflict)
    if (ranges[conflict].first != -1) conflictAdded(conflict);
}

HighsDomain::ConflictPoolPropagation::ConflictPoolPropagation(
    const ConflictPoolPropagation& other)
    : conflictpoolindex(other.conflictpoolindex),
      domain(other.domain),
      conflictpool_(other.conflictpool_),
      colLowerWatched_(other.colLowerWatched_),
      colUpperWatched_(other.colUpperWatched_),
      conflictFlag_(other.conflictFlag_),
      propagateConflictInds_(other.propagateConflictInds_),
      watchedLiterals_(other.watchedLiterals_) {
  if (!domain->mipsolver->mipdata_->parallelLockActive() ||
      conflictpool_ != &domain->mipsolver->mipdata_->getConflictPool())
    conflictpool_->addPropagationDomain(this);
}

HighsDomain::ConflictPoolPropagation&
HighsDomain::ConflictPoolPropagation::operator=(
    const ConflictPoolPropagation& other) {
  if (this == &other) return *this;
  if (conflictpool_) conflictpool_->removePropagationDomain(this);
  conflictpoolindex = other.conflictpoolindex;
  domain = other.domain;
  conflictpool_ = other.conflictpool_;
  colLowerWatched_ = other.colLowerWatched_;
  colUpperWatched_ = other.colUpperWatched_;
  conflictFlag_ = other.conflictFlag_;
  propagateConflictInds_ = other.propagateConflictInds_;
  watchedLiterals_ = other.watchedLiterals_;
  assert(!domain->mipsolver->mipdata_->parallelLockActive());
  if (conflictpool_) conflictpool_->addPropagationDomain(this);
  return *this;
}

HighsDomain::ConflictPoolPropagation::~ConflictPoolPropagation() {
  conflictpool_->removePropagationDomain(this);
}

void HighsDomain::ConflictPoolPropagation::conflictDeleted(HighsInt conflict) {
  assert(conflict < static_cast<HighsInt>(conflictFlag_.size()));
  conflictFlag_[conflict] |= 8;
  unlinkWatchedLiteral(2 * conflict);
  unlinkWatchedLiteral(2 * conflict + 1);
}

void HighsDomain::ConflictPoolPropagation::conflictAdded(HighsInt conflict) {
  HighsInt start = conflictpool_->getConflictRanges()[conflict].first;
  HighsInt end = conflictpool_->getConflictRanges()[conflict].second;
  const std::vector<HighsDomainChange>& conflictEntries =
      conflictpool_->getConflictEntryVector();

  if (HighsInt(conflictFlag_.size()) <= conflict) {
    watchedLiterals_.resize(2 * conflict + 2);
    conflictFlag_.resize(conflict + 1);
  }

  HighsInt numWatched = 0;
  for (HighsInt i = start; i != end; ++i) {
    if (domain->isActive(conflictEntries[i])) continue;
    HighsInt watchPos = 2 * conflict + numWatched;
    watchedLiterals_[watchPos].domchg = conflictEntries[i];
    linkWatchedLiteral(watchPos);
    if (++numWatched == 2) break;
  }
  switch (numWatched) {
    case 0: {
      std::array<std::pair<HighsInt, HighsInt>, 2> latestActive;
      HighsInt numActive = 0;
      for (HighsInt i = start; i != end; ++i) {
        HighsInt pos = conflictEntries[i].boundtype == HighsBoundType::kLower
                           ? domain->colLowerPos_[conflictEntries[i].column]
                           : domain->colUpperPos_[conflictEntries[i].column];
        switch (numActive) {
          case 0:
            latestActive[0] = std::make_pair(pos, i);
            numActive = 1;
            break;
          case 1:
            latestActive[1] = std::make_pair(pos, i);
            numActive = 2;
            if (latestActive[0].first < latestActive[1].first)
              std::swap(latestActive[0], latestActive[1]);
            break;
          case 2:
            if (pos > latestActive[1].first) {
              latestActive[1] = std::make_pair(pos, i);
              if (latestActive[0].first < latestActive[1].first)
                std::swap(latestActive[0], latestActive[1]);
            }
        }
      }
      for (HighsInt i = 0; i < numActive; ++i) {
        HighsInt watchPos = 2 * conflict + i;
        watchedLiterals_[watchPos].domchg =
            conflictEntries[latestActive[i].second];
        linkWatchedLiteral(watchPos);
      }
      break;
    }
    case 1: {
      HighsInt latestActive = -1;
      HighsInt latestPos = -1;

      for (HighsInt i = start; i != end; ++i) {
        // the inactive literal is already watched, so only consider the active
        // ones
        if (!domain->isActive(conflictEntries[i])) continue;
        HighsInt pos = conflictEntries[i].boundtype == HighsBoundType::kLower
                           ? domain->colLowerPos_[conflictEntries[i].column]
                           : domain->colUpperPos_[conflictEntries[i].column];
        if (pos > latestPos) {
          latestActive = i;
          latestPos = pos;
        }
      }
      if (latestActive != -1) {
        HighsInt watchPos = 2 * conflict + 1;
        watchedLiterals_[watchPos].domchg = conflictEntries[latestActive];
        linkWatchedLiteral(watchPos);
      }
      break;
    }
    case 2:
      break;
  }

  conflictFlag_[conflict] = numWatched | (conflictFlag_[conflict] & 4);
  markPropagateConflict(conflict);
}

void HighsDomain::ConflictPoolPropagation::markPropagateConflict(
    HighsInt conflict) {
  if (conflictFlag_[conflict] < 2) {
    propagateConflictInds_.push_back(conflict);
    conflictFlag_[conflict] |= 4;
  }
}

void HighsDomain::ConflictPoolPropagation::updateActivityLbChange(
    HighsInt col, double oldbound, double newbound) {
  assert(!domain->infeasible_);

  for (HighsInt i = colLowerWatched_[col]; i != -1;
       i = watchedLiterals_[i].next) {
    HighsInt conflict = i >> 1;

    const HighsDomainChange& domchg = watchedLiterals_[i].domchg;
    uint8_t numInactiveDelta =
        (domchg.boundval > newbound) - (domchg.boundval > oldbound);
    if (numInactiveDelta != 0) {
      conflictFlag_[conflict] += numInactiveDelta;
      markPropagateConflict(conflict);
    }
  }
}

void HighsDomain::ConflictPoolPropagation::updateActivityUbChange(
    HighsInt col, double oldbound, double newbound) {
  assert(!domain->infeasible_);

  for (HighsInt i = colUpperWatched_[col]; i != -1;
       i = watchedLiterals_[i].next) {
    HighsInt conflict = i >> 1;

    const HighsDomainChange& domchg = watchedLiterals_[i].domchg;
    uint8_t numInactiveDelta =
        (domchg.boundval < newbound) - (domchg.boundval < oldbound);
    if (numInactiveDelta != 0) {
      conflictFlag_[conflict] += numInactiveDelta;
      markPropagateConflict(conflict);
    }
  }
}

void HighsDomain::ConflictPoolPropagation::propagateConflict(
    HighsInt conflict) {
  // remove propagate flag, but keep watched and deleted information
  conflictFlag_[conflict] &= (3 | 8);
  // if two inactive literals are watched or conflict has been deleted skip
  if (conflictFlag_[conflict] >= 2) return;

  if (domain->infeasible_) return;

  const std::vector<HighsDomainChange>& entries =
      conflictpool_->getConflictEntryVector();
  HighsInt start = conflictpool_->getConflictRanges()[conflict].first;
  if (start == -1) {
    unlinkWatchedLiteral(2 * conflict);
    unlinkWatchedLiteral(2 * conflict + 1);
    return;
  }
  HighsInt end = conflictpool_->getConflictRanges()[conflict].second;

  WatchedLiteral* watched = watchedLiterals_.data() + 2 * conflict;

  std::array<HighsInt, 2> inactive;
  uint8_t numInactive = 0;
  for (HighsInt i = start; i != end; ++i) {
    if (domain->isActive(entries[i])) continue;

    inactive[numInactive++] = i;
    if (numInactive == 2) break;
  }

  conflictFlag_[conflict] = numInactive;

  switch (numInactive) {
    case 0:
      assert(!domain->infeasible_);
      domain->mipsolver->mipdata_->debugSolution.nodePruned(*domain);
      domain->infeasible_ = true;
      domain->infeasible_reason = Reason::cut(
          domain->cutpoolpropagation.size() + conflictpoolindex, conflict);
      domain->infeasible_pos = domain->domchgstack_.size();
      conflictpool_->resetAge(conflict);
      // printf("conflict propagation found infeasibility\n");
      break;
    case 1: {
      HighsDomainChange domchg = domain->flip(entries[inactive[0]]);
      if (!domain->isActive(domchg)) {
        domain->changeBound(
            domain->flip(entries[inactive[0]]),
            Reason::cut(domain->cutpoolpropagation.size() + conflictpoolindex,
                        conflict));
        conflictpool_->resetAge(conflict);
      }
      // printf("conflict propagation found bound change\n");
      break;
    }
    case 2: {
      if (watched[0].domchg != entries[inactive[0]]) {
        unlinkWatchedLiteral(2 * conflict);
        watched[0].domchg = entries[inactive[0]];
        linkWatchedLiteral(2 * conflict);
      }

      if (watched[1].domchg != entries[inactive[1]]) {
        unlinkWatchedLiteral(2 * conflict + 1);
        watched[1].domchg = entries[inactive[1]];
        linkWatchedLiteral(2 * conflict + 1);
      }

      return;
    }
  }
}

HighsDomain::CutpoolPropagation::CutpoolPropagation(HighsInt cutpoolindex,
                                                    HighsDomain* domain,
                                                    HighsCutPool& cutpool_)
    : cutpoolindex(cutpoolindex), domain(domain), cutpool(&cutpool_) {
  cutpool->addPropagationDomain(this);
  // The pool can already hold cuts when the domain registers, for example
  // when the global domain is rebuilt after presolve returned a restart's cuts
  // to the pool.  Take them up as if they had been added after the
  // registration; without that the activity arrays miss them.
  const HighsDynamicRowMatrix& matrix = cutpool->getMatrix();
  for (HighsInt cut = 0; cut != matrix.getNumRows(); ++cut)
    if (matrix.getRowStart(cut) != -1)
      cutAdded(cut, matrix.columnsLinked(cut));
}

HighsDomain::CutpoolPropagation::CutpoolPropagation(
    const CutpoolPropagation& other)
    : cutpoolindex(other.cutpoolindex),
      domain(other.domain),
      cutpool(other.cutpool),
      activitycuts_(other.activitycuts_),
      activitycutsinf_(other.activitycutsinf_),
      propagatecutflags_(other.propagatecutflags_),
      propagatecutinds_(other.propagatecutinds_),
      capacityThreshold_(other.capacityThreshold_) {
  if (!domain->mipsolver->mipdata_->parallelLockActive() ||
      cutpool != &domain->mipsolver->mipdata_->getCutPool())
    cutpool->addPropagationDomain(this);
}

// Warning: When a domain is copy-assigned, e.g., in `resetLocalDomain`,
// with the line `localdom = getDomain()`, then it is going to notify
// all cut / conflict pools that the original was propagating.
// This would be non-deterministic in the order in which the global
// pool gets notified. Currently, such code is only run in serial.

HighsDomain::CutpoolPropagation& HighsDomain::CutpoolPropagation::operator=(
    const CutpoolPropagation& other) {
  if (this == &other) return *this;
  if (cutpool) cutpool->removePropagationDomain(this);
  cutpoolindex = other.cutpoolindex;
  domain = other.domain;
  cutpool = other.cutpool;
  activitycuts_ = other.activitycuts_;
  activitycutsinf_ = other.activitycutsinf_;
  propagatecutflags_ = other.propagatecutflags_;
  propagatecutinds_ = other.propagatecutinds_;
  capacityThreshold_ = other.capacityThreshold_;
  assert(!domain->mipsolver->mipdata_->parallelLockActive());
  if (cutpool) cutpool->addPropagationDomain(this);
  return *this;
}

HighsDomain::CutpoolPropagation::~CutpoolPropagation() {
  cutpool->removePropagationDomain(this);
}

void HighsDomain::CutpoolPropagation::recomputeCapacityThreshold(HighsInt cut) {
  HighsInt start = cutpool->getMatrix().getRowStart(cut);
  HighsInt end = cutpool->getMatrix().getRowEnd(cut);
  const HighsInt* arindex = cutpool->getMatrix().getARindex();
  const double* arvalue = cutpool->getMatrix().getARvalue();
  capacityThreshold_[cut] = -domain->feastol();
  for (HighsInt i = start; i < end; ++i) {
    if (domain->col_upper_[arindex[i]] == domain->col_lower_[arindex[i]])
      continue;

    double threshold =
        std::fabs(arvalue[i]) * domain->boundRange(domain->col_upper_[arindex[i]],
                                           domain->col_lower_[arindex[i]],
                                           domain->feastol(),
                                           domain->variableType(arindex[i]));

    capacityThreshold_[cut] =
        std::max({capacityThreshold_[cut], threshold, domain->feastol()});
  }
}

void HighsDomain::CutpoolPropagation::cutAdded(HighsInt cut, bool propagate) {
  if (!propagate) {
    if (domain != &domain->mipsolver->mipdata_->getDomain()) return;
    HighsInt start = cutpool->getMatrix().getRowStart(cut);
    HighsInt end = cutpool->getMatrix().getRowEnd(cut);
    const HighsInt* arindex = cutpool->getMatrix().getARindex();
    const double* arvalue = cutpool->getMatrix().getARvalue();

    if (HighsInt(activitycuts_.size()) <= cut) {
      activitycuts_.resize(cut + 1);
      activitycutsinf_.resize(cut + 1);
      propagatecutflags_.resize(cut + 1, 2);
      capacityThreshold_.resize(cut + 1);
    }

    propagatecutflags_[cut] &= ~uint8_t{2};
    domain->computeMinActivity(start, end, arindex, arvalue,
                               activitycutsinf_[cut], activitycuts_[cut]);
  } else {
    HighsInt start = cutpool->getMatrix().getRowStart(cut);
    HighsInt end = cutpool->getMatrix().getRowEnd(cut);
    const HighsInt* arindex = cutpool->getMatrix().getARindex();
    const double* arvalue = cutpool->getMatrix().getARvalue();

    if (HighsInt(activitycuts_.size()) <= cut) {
      activitycuts_.resize(cut + 1);
      activitycutsinf_.resize(cut + 1);
      propagatecutflags_.resize(cut + 1, 2);
      capacityThreshold_.resize(cut + 1);
    }

    propagatecutflags_[cut] &= ~uint8_t{2};
    domain->computeMinActivity(start, end, arindex, arvalue,
                               activitycutsinf_[cut], activitycuts_[cut]);

    recomputeCapacityThreshold(cut);
    markPropagateCut(cut);
  }
}

void HighsDomain::CutpoolPropagation::cutDeleted(
    HighsInt cut, bool deletedOnlyForPropagation) {
  if (deletedOnlyForPropagation &&
      domain == &domain->mipsolver->mipdata_->getDomain()) {
    assert(domain->branchPos_.empty());
    return;
  }

  if (cut < (HighsInt)propagatecutflags_.size()) propagatecutflags_[cut] |= 2;
}

void HighsDomain::CutpoolPropagation::markPropagateCut(HighsInt cut) {
  if (!propagatecutflags_[cut] &&
      (activitycutsinf_[cut] == 1 ||
       (cutpool->getRhs()[cut] - double(activitycuts_[cut]) <=
        capacityThreshold_[cut]))) {
    propagatecutinds_.push_back(cut);
    propagatecutflags_[cut] |= 1;
  }
}

void HighsDomain::CutpoolPropagation::updateActivityLbChange(
    HighsInt col, double oldbound, double newbound, bool threshold,
    bool activity, bool infeasdomain) {
  if (!infeasdomain) assert(!domain->infeasible_);

  if (newbound < oldbound && threshold) {
    cutpool->getMatrix().forEachNegativeColumnEntry(
        col, [&](HighsInt row, double val) {
          domain->updateThresholdLbChange(col, newbound, val,
                                          capacityThreshold_[row]);
          return true;
        });
  }

  if (!activity) return;

  if (!infeasdomain) {
    cutpool->getMatrix().forEachPositiveColumnEntry(
        col, [&](HighsInt row, double val) {
          assert(val > 0);
          HighsCDouble deltamin = computeDelta(
              val, oldbound, newbound, -kHighsInf, activitycutsinf_[row]);
          activitycuts_[row] += deltamin;

          if (deltamin <= 0) {
            domain->updateThresholdLbChange(col, newbound, val,
                                            capacityThreshold_[row]);
            return true;
          }

          if (activitycutsinf_[row] == 0 &&
              activitycuts_[row] - cutpool->getRhs()[row] >
                  domain->mipsolver->mipdata_->feastol) {
            domain->mipsolver->mipdata_->debugSolution.nodePruned(*domain);
            domain->infeasible_ = true;
            domain->infeasible_pos = domain->domchgstack_.size();
            domain->infeasible_reason = Reason::cut(cutpoolindex, row);
            return false;
          }

          markPropagateCut(row);

          return true;
        });
  }

  if (domain->infeasible_) {
    // assert(domain->infeasible_reason.type == cutpoolindex);
    assert(domain->infeasible_reason.index >= 0);
    std::swap(oldbound, newbound);
    cutpool->getMatrix().forEachPositiveColumnEntry(
        col, [&](HighsInt row, double val) {
          assert(val > 0);
          activitycuts_[row] += computeDelta(val, oldbound, newbound,
                                             -kHighsInf, activitycutsinf_[row]);

          if (domain->infeasible_reason.index == row &&
              domain->infeasible_reason.type == cutpoolindex)
            return false;

          return true;
        });
  }
}

void HighsDomain::CutpoolPropagation::updateActivityUbChange(
    HighsInt col, double oldbound, double newbound, bool threshold,
    bool activity, bool infeasdomain) {
  if (!infeasdomain) assert(!domain->infeasible_);

  if (newbound > oldbound && threshold) {
    cutpool->getMatrix().forEachPositiveColumnEntry(
        col, [&](HighsInt row, double val) {
          domain->updateThresholdUbChange(col, newbound, val,
                                          capacityThreshold_[row]);
          return true;
        });
  }

  if (!activity) return;

  if (!infeasdomain) {
    cutpool->getMatrix().forEachNegativeColumnEntry(
        col, [&](HighsInt row, double val) {
          assert(val < 0);
          HighsCDouble deltamin = computeDelta(
              val, oldbound, newbound, kHighsInf, activitycutsinf_[row]);

          activitycuts_[row] += deltamin;

          if (deltamin <= 0) {
            domain->updateThresholdUbChange(col, newbound, val,
                                            capacityThreshold_[row]);
            return true;
          }

          if (activitycutsinf_[row] == 0 &&
              activitycuts_[row] - cutpool->getRhs()[row] >
                  domain->mipsolver->mipdata_->feastol) {
            domain->mipsolver->mipdata_->debugSolution.nodePruned(*domain);
            domain->infeasible_ = true;
            domain->infeasible_pos = domain->domchgstack_.size();
            domain->infeasible_reason = Reason::cut(cutpoolindex, row);
            return false;
          }

          markPropagateCut(row);

          return true;
        });
  }

  if (domain->infeasible_) {
    // assert(domain->infeasible_reason.type == cutpoolindex);
    assert(domain->infeasible_reason.index >= 0);
    std::swap(oldbound, newbound);
    cutpool->getMatrix().forEachNegativeColumnEntry(
        col, [&](HighsInt row, double val) {
          assert(val < 0);
          activitycuts_[row] += computeDelta(val, oldbound, newbound, kHighsInf,
                                             activitycutsinf_[row]);

          if (domain->infeasible_reason.index == row &&
              domain->infeasible_reason.type == cutpoolindex)
            return false;

          return true;
        });
  }
}

namespace highs {
template <>
struct RbTreeTraits<
    HighsDomain::ObjectivePropagation::ObjectiveContributionTree> {
  using KeyType = std::pair<double, HighsInt>;
  using LinkType = HighsInt;
};
}  // namespace highs

class HighsDomain::ObjectivePropagation::ObjectiveContributionTree
    : public highs::CacheMinRbTree<ObjectiveContributionTree> {
  std::vector<ObjectiveContribution>& nodes;

 public:
  ObjectiveContributionTree(ObjectivePropagation* objProp, HighsInt partition)
      : highs::CacheMinRbTree<ObjectiveContributionTree>(
            objProp->contributionPartitionSets[partition].first,
            objProp->contributionPartitionSets[partition].second),
        nodes(objProp->objectiveLowerContributions) {}

  highs::RbTreeLinks<HighsInt>& getRbTreeLinks(HighsInt node) {
    return nodes[node].links;
  }

  const highs::RbTreeLinks<HighsInt>& getRbTreeLinks(HighsInt node) const {
    return nodes[node].links;
  }

  std::pair<double, HighsInt> getKey(HighsInt node) const {
    return std::make_pair(-nodes[node].contribution, nodes[node].col);
  }
};

HighsDomain::ObjectivePropagation::ObjectivePropagation(HighsDomain* domain)
    : domain(domain),
      objFunc(&domain->mipsolver->mipdata_->objectiveFunction),
      cost(domain->mipsolver->model_->col_cost_.data()) {
  const auto& objNonzeros = objFunc->getObjectiveNonzeros();
  const auto& partitionStarts = objFunc->getCliquePartitionStarts();

  HighsInt numPartitions = objFunc->getNumCliquePartitions();

  if (numPartitions != 0) {
    propagationConsBuffer = objFunc->getObjectiveValuesPacked();
    partitionCliqueData.resize(objFunc->getNumCliquePartitions());
  }

  isPropagated = false;
  capacityThreshold = kHighsInf;
  objectiveLower = 0.0;
  numInfObjLower = 0;
  objectiveLowerContributions.resize(partitionStarts[numPartitions]);
  contributionPartitionSets.resize(numPartitions,
                                   std::make_pair(HighsInt{-1}, HighsInt{-1}));

  // for each clique partition first set up all columns as contributing with
  // their largest possible value and then remove the largest contribution of
  // each clique partition. For these columns we do not need to check for finite
  // bounds as they must be binary. We do not assume, however, that they must be
  // unfixed but could be fixed to 0 or 1. We maintain a heap that fulfills the
  // invariant that the largest column may be not fixed to its value with the
  // larger contribution.
  for (HighsInt i = 0; i < numPartitions; ++i) {
    ObjectiveContributionTree contributionTree(this, i);
    partitionCliqueData[i].rhs = 1;
    for (HighsInt j = partitionStarts[i]; j < partitionStarts[i + 1]; ++j) {
      HighsInt col = objNonzeros[j];
      objectiveLowerContributions[j].col = col;
      objectiveLowerContributions[j].partition = i;
      if (cost[col] > 0.0) {
        objectiveLower += cost[col];
        objectiveLowerContributions[j].contribution = cost[col];
        partitionCliqueData[i].rhs -= 1;
        if (domain->col_lower_[col] == 0.0) contributionTree.link(j);
      } else {
        objectiveLowerContributions[j].contribution = -cost[col];
        if (domain->col_upper_[col] == 1.0) contributionTree.link(j);
      }
    }

    HighsInt worstPos = contributionTree.first();
    if (worstPos != -1)
      objectiveLower -= objectiveLowerContributions[worstPos].contribution;
  }

  // add contribution of remaining objective nonzeros
  const HighsInt numObjNz = objNonzeros.size();
  for (HighsInt i = partitionStarts[numPartitions]; i < numObjNz; ++i) {
    HighsInt col = objNonzeros[i];
    if (cost[col] > 0.0) {
      if (domain->col_lower_[col] == -kHighsInf)
        ++numInfObjLower;
      else
        objectiveLower +=
            static_cast<HighsCDouble>(domain->col_lower_[col]) * cost[col];
    } else {
      if (domain->col_upper_[col] == kHighsInf)
        ++numInfObjLower;
      else
        objectiveLower +=
            static_cast<HighsCDouble>(domain->col_upper_[col]) * cost[col];
    }
  }

  recomputeCapacityThreshold();
  debugCheckObjectiveLower();
}

void HighsDomain::ObjectivePropagation::getPropagationConstraint(
    HighsInt domchgStackSize, const double*& vals, const HighsInt*& inds,
    HighsInt& len, double& rhs, HighsInt domchgCol) {
  const HighsInt numPartitions = objFunc->getNumCliquePartitions();
  inds = objFunc->getObjectiveNonzeros().data();
  len = objFunc->getObjectiveNonzeros().size();
  if (numPartitions == 0) {
    vals = objFunc->getObjectiveValuesPacked().data();
    rhs = domain->mipsolver->mipdata_->upper_limit;
    return;
  }
  const auto& partitionStarts = objFunc->getCliquePartitionStarts();

  HighsCDouble tmpRhs = domain->mipsolver->mipdata_->upper_limit;
  for (HighsInt i = 0; i < numPartitions; ++i) {
    HighsInt start = partitionStarts[i];
    HighsInt end = partitionStarts[i + 1];
    double largest = 0.0;
    for (HighsInt j = start; j < end; ++j) {
      HighsInt c = inds[j];
      HighsInt pos;
      // skip the column we might want to explain a bound change for and take
      // the second largest column instead.
      if (c == domchgCol) continue;
      if (cost[c] > 0) {
        double lb = domain->getColLowerPos(c, domchgStackSize, pos);
        if (lb < 1) largest = std::max(largest, cost[c]);
      } else {
        double ub = domain->getColUpperPos(c, domchgStackSize, pos);
        if (ub > 0) largest = std::max(largest, -cost[c]);
      }
    }

    tmpRhs += static_cast<HighsCDouble>(largest) * partitionCliqueData[i].rhs;
    if (partitionCliqueData[i].multiplier != largest) {
      partitionCliqueData[i].multiplier = largest;
      const auto& packedObjVals = objFunc->getObjectiveValuesPacked();
      for (HighsInt j = start; j < end; ++j)
        propagationConsBuffer[j] =
            packedObjVals[j] - std::copysign(largest, packedObjVals[j]);
    }
  }

  vals = propagationConsBuffer.data();
  rhs = double(tmpRhs);
}

void HighsDomain::ObjectivePropagation::recomputeCapacityThreshold() {
  const auto& partitionStarts = objFunc->getCliquePartitionStarts();
  HighsInt numPartitions = objFunc->getNumCliquePartitions();

  capacityThreshold = -domain->feastol();
  for (HighsInt i = 0; i < numPartitions; ++i) {
    ObjectiveContributionTree contributionTree(this, i);
    HighsInt worstPos = contributionTree.first();
    if (worstPos == -1) continue;
    if (domain->isFixed(objectiveLowerContributions[worstPos].col)) continue;

    double contribution = objectiveLowerContributions[worstPos].contribution;
    HighsInt bestPos = contributionTree.last();
    if (bestPos != worstPos)
      contribution -= objectiveLowerContributions[bestPos].contribution;

    capacityThreshold =
        std::max(capacityThreshold, contribution * (1.0 - domain->feastol()));
  }

  const auto& objNonzeros = objFunc->getObjectiveNonzeros();
  const HighsInt numObjNzs = objNonzeros.size();
  for (HighsInt i = partitionStarts[numPartitions]; i < numObjNzs; ++i) {
    HighsInt col = objNonzeros[i];

    capacityThreshold = std::max(
        capacityThreshold,
        std::fabs(cost[col]) *
            domain->boundRange(domain->col_upper_[col], domain->col_lower_[col],
                       domain->feastol(), domain->variableType(col)));
  }
}

void HighsDomain::ObjectivePropagation::updateActivityLbChange(
    HighsInt col, double oldbound, double newbound) {
  if (cost[col] <= 0.0) {
    if (cost[col] != 0.0 && newbound < oldbound) {
      capacityThreshold =
          std::max(capacityThreshold,
                   -cost[col] * domain->boundRange(domain->col_upper_[col], newbound,
                                           domain->feastol(),
                                           domain->variableType(col)));
      isPropagated = false;
    }
    debugCheckObjectiveLower();
    return;
  }

  isPropagated = false;

  HighsInt partitionPos = objFunc->getColCliquePartition(col);
  if (partitionPos == -1) {
    if (oldbound == -kHighsInf)
      --numInfObjLower;
    else
      objectiveLower -= static_cast<HighsCDouble>(oldbound) * cost[col];

    if (newbound == -kHighsInf)
      ++numInfObjLower;
    else
      objectiveLower += static_cast<HighsCDouble>(newbound) * cost[col];

    debugCheckObjectiveLower();

    if (newbound < oldbound) {
      capacityThreshold = std::max(
          capacityThreshold,
          cost[col] * domain->boundRange(domain->col_upper_[col],
                                 domain->col_lower_[col], domain->feastol(),
                                 domain->variableType(col)));
    } else if (numInfObjLower == 0 &&
               objectiveLower > domain->mipsolver->mipdata_->upper_limit) {
      domain->infeasible_ = true;
      domain->infeasible_pos = domain->domchgstack_.size();
      domain->infeasible_reason = Reason::objective();
      updateActivityLbChange(col, newbound, oldbound);
    }
  } else {
    if (newbound == 0.0) {
      assert(oldbound == 1.0);
      // binary lower bound of variable in clique partition is relaxed to 0
      HighsInt partition = objectiveLowerContributions[partitionPos].partition;
      ObjectiveContributionTree contributionTree(this, partition);
      HighsInt currFirst = contributionTree.first();

      contributionTree.link(partitionPos);

      double oldContribution = 0.0;
      if (currFirst != -1)
        oldContribution = objectiveLowerContributions[currFirst].contribution;

      if (partitionPos == contributionTree.first() &&
          objectiveLowerContributions[partitionPos].contribution !=
              oldContribution) {
        objectiveLower += oldContribution;
        objectiveLower -=
            objectiveLowerContributions[partitionPos].contribution;

        // update the capacity threshold with the difference of the new highest
        // contribution position to the lowest contribution as the column with
        // the lowest contribution can be fixed to its bound that yields the
        // highest objective value.
        HighsInt bestPos = contributionTree.last();
        double delta = objectiveLowerContributions[partitionPos].contribution;
        if (bestPos != partitionPos)
          delta -= objectiveLowerContributions[bestPos].contribution;
        capacityThreshold =
            std::max(delta * (1.0 - domain->feastol()), capacityThreshold);
      } else {
        // the new linked column could be the one with the new lowest
        // contribution so update the capacity threshold to ensure propagation
        // runs when it can be fixed to the bound that yields the highest
        // objective value
        capacityThreshold =
            std::max((oldContribution -
                      objectiveLowerContributions[partitionPos].contribution) *
                         (1.0 - domain->feastol()),
                     capacityThreshold);
      }

      debugCheckObjectiveLower();
    } else {
      // binary lower bound of variable in clique partition is tightened to 1
      assert(oldbound == 0.0);
      assert(newbound == 1.0);

      HighsInt partition = objectiveLowerContributions[partitionPos].partition;
      ObjectiveContributionTree contributionTree(this, partition);
      bool wasFirst = contributionTree.first() == partitionPos;
      if (wasFirst)
        objectiveLower +=
            objectiveLowerContributions[partitionPos].contribution;

      contributionTree.unlink(partitionPos);

      if (wasFirst) {
        HighsInt newWorst = contributionTree.first();
        if (newWorst != -1)
          objectiveLower -= objectiveLowerContributions[newWorst].contribution;
      }

      debugCheckObjectiveLower();

      if (numInfObjLower == 0 &&
          objectiveLower > domain->mipsolver->mipdata_->upper_limit) {
        domain->infeasible_ = true;
        domain->infeasible_pos = domain->domchgstack_.size();
        domain->infeasible_reason = Reason::objective();
        updateActivityLbChange(col, newbound, oldbound);
      }
    }
  }
}

void HighsDomain::ObjectivePropagation::updateActivityUbChange(
    HighsInt col, double oldbound, double newbound) {
  if (cost[col] >= 0.0) {
    if (cost[col] != 0.0 && newbound > oldbound) {
      capacityThreshold = std::max(
          capacityThreshold,
          cost[col] * domain->boundRange(newbound, domain->col_lower_[col],
                                 domain->feastol(), domain->variableType(col)));
      isPropagated = false;
    }
    debugCheckObjectiveLower();
    return;
  }

  isPropagated = false;

  HighsInt partitionPos = objFunc->getColCliquePartition(col);
  if (partitionPos == -1) {
    if (oldbound == kHighsInf)
      --numInfObjLower;
    else
      objectiveLower -= static_cast<HighsCDouble>(oldbound) * cost[col];

    if (newbound == kHighsInf)
      ++numInfObjLower;
    else
      objectiveLower += static_cast<HighsCDouble>(newbound) * cost[col];

    debugCheckObjectiveLower();

    if (newbound > oldbound) {
      capacityThreshold = std::max(
          capacityThreshold,
          -cost[col] * domain->boundRange(domain->col_upper_[col],
                                  domain->col_lower_[col], domain->feastol(),
                                  domain->variableType(col)));
    } else if (numInfObjLower == 0 &&
               objectiveLower > domain->mipsolver->mipdata_->upper_limit) {
      domain->infeasible_ = true;
      domain->infeasible_pos = domain->domchgstack_.size();
      domain->infeasible_reason = Reason::objective();
      updateActivityUbChange(col, newbound, oldbound);
    }
  } else {
    if (newbound == 1.0) {
      assert(oldbound == 0.0);
      // binary upper bound of variable in clique partition is relaxed to 1
      HighsInt partition = objectiveLowerContributions[partitionPos].partition;
      ObjectiveContributionTree contributionTree(this, partition);
      HighsInt currFirst = contributionTree.first();

      contributionTree.link(partitionPos);

      double oldContribution = 0.0;
      if (currFirst != -1)
        oldContribution = objectiveLowerContributions[currFirst].contribution;

      if (partitionPos == contributionTree.first() &&
          objectiveLowerContributions[partitionPos].contribution !=
              oldContribution) {
        objectiveLower += oldContribution;
        objectiveLower -=
            objectiveLowerContributions[partitionPos].contribution;

        // update the capacity threshold with the difference of the new highest
        // contribution position to the lowest contribution as the column with
        // the lowest contribution can be fixed to its bound that yields the
        // highest objective value.
        HighsInt bestPos = contributionTree.last();
        double delta = objectiveLowerContributions[partitionPos].contribution;
        if (bestPos != partitionPos)
          delta -= objectiveLowerContributions[bestPos].contribution;
        capacityThreshold =
            std::max(delta * (1.0 - domain->feastol()), capacityThreshold);
      } else {
        // the new linked column could be the one with the new lowest
        // contribution so update the capacity threshold to ensure propagation
        // runs when it can be fixed to the bound that yields the highest
        // objective value
        capacityThreshold =
            std::max((oldContribution -
                      objectiveLowerContributions[partitionPos].contribution) *
                         (1.0 - domain->feastol()),
                     capacityThreshold);
      }

      debugCheckObjectiveLower();
    } else {
      // binary upper bound of variable in clique partition is tightened to 0
      assert(oldbound == 1.0);
      assert(newbound == 0.0);
      HighsInt partition = objectiveLowerContributions[partitionPos].partition;
      ObjectiveContributionTree contributionTree(this, partition);
      bool wasFirst = contributionTree.first() == partitionPos;
      if (wasFirst)
        objectiveLower +=
            objectiveLowerContributions[partitionPos].contribution;

      contributionTree.unlink(partitionPos);

      if (wasFirst) {
        HighsInt newWorst = contributionTree.first();
        if (newWorst != -1)
          objectiveLower -= objectiveLowerContributions[newWorst].contribution;
      }

      debugCheckObjectiveLower();

      if (numInfObjLower == 0 &&
          objectiveLower > domain->mipsolver->mipdata_->upper_limit) {
        domain->infeasible_ = true;
        domain->infeasible_pos = domain->domchgstack_.size();
        domain->infeasible_reason = Reason::objective();
        updateActivityUbChange(col, newbound, oldbound);
      }
    }
  }
}

bool HighsDomain::ObjectivePropagation::shouldBePropagated() const {
  if (isPropagated) return false;
  if (numInfObjLower > 1) return false;
  if (domain->infeasible_) return false;
  double upperLimit = domain->mipsolver->mipdata_->upper_limit;
  if (upperLimit == kHighsInf) return false;
  if (upperLimit - double(objectiveLower) > capacityThreshold) return false;

  return true;
}

void HighsDomain::ObjectivePropagation::debugCheckObjectiveLower() const {
#ifndef NDEBUG
  if (domain->infeasible_) return;
  HighsCDouble lowerFromScratch = 0.0;
  HighsInt numInf = 0;
  const HighsInt numPartitions = objFunc->getNumCliquePartitions();
  const auto& partitionStarts = objFunc->getCliquePartitionStarts();
  const auto& objNonzeros = objFunc->getObjectiveNonzeros();

  const HighsInt numObjNzs = objNonzeros.size();
  for (HighsInt i = 0; i < numPartitions; ++i) {
    HighsInt start = partitionStarts[i];
    HighsInt end = partitionStarts[i + 1];
    double largest = 0.0;
    for (HighsInt j = start; j < end; ++j) {
      HighsInt c = objNonzeros[j];
      if (cost[c] > 0) {
        lowerFromScratch += cost[c];

        if (domain->col_lower_[c] < 1) largest = std::max(largest, cost[c]);
      } else {
        if (domain->col_upper_[c] > 0) largest = std::max(largest, -cost[c]);
      }
    }
    lowerFromScratch -= largest;
  }

  for (HighsInt i = partitionStarts[numPartitions]; i < numObjNzs; ++i) {
    HighsInt col = objNonzeros[i];
    if (cost[col] > 0) {
      if (domain->col_lower_[col] > -kHighsInf)
        lowerFromScratch +=
            static_cast<HighsCDouble>(domain->col_lower_[col]) * cost[col];
      else
        ++numInf;
    } else {
      if (domain->col_upper_[col] < kHighsInf)
        lowerFromScratch +=
            static_cast<HighsCDouble>(domain->col_upper_[col]) * cost[col];
      else
        ++numInf;
    }
  }
  assert(std::fabs(double(lowerFromScratch - objectiveLower)) <=
         domain->feastol());
  assert(numInf == numInfObjLower);
#endif
}

void HighsDomain::ObjectivePropagation::propagate() {
  if (!shouldBePropagated()) return;

  debugCheckObjectiveLower();

  const double upperLimit = domain->mipsolver->mipdata_->upper_limit;
  if (numInfObjLower == 0 && objectiveLower > upperLimit) {
    domain->infeasible_ = true;
    domain->infeasible_pos = domain->domchgstack_.size();
    domain->infeasible_reason = Reason::objective();
    return;
  }

  const auto& objNonzeros = objFunc->getObjectiveNonzeros();

  HighsCDouble capacity = upperLimit - objectiveLower;
  if (numInfObjLower == 1) {
    // Scan non-binary columns for infinite bound contribution until the one
    // column that contributes with an infinite bound is found which is the only
    // column that can be propagated
    HighsInt numCol = objNonzeros.size();
    for (HighsInt i = objFunc->getNumBinariesInObjective(); i < numCol; ++i) {
      HighsInt col = objNonzeros[i];
      if ((cost[col] > 0 && domain->col_lower_[col] != -kHighsInf) ||
          (cost[col] < 0 && domain->col_upper_[col] != kHighsInf))
        continue;
      domain->checkChangeBound(
          cost[col] > 0 ? HighsBoundType::kUpper : HighsBoundType::kLower, col,
          capacity / cost[col], Reason::objective());
      break;
    }
  } else {
    HighsInt numPartitions = objFunc->getNumCliquePartitions();
    while (true) {
      HighsInt numBoundChanges = 0;
      for (HighsInt i = 0; i < numPartitions; ++i) {
        ObjectiveContributionTree contributionTree(this, i);
        HighsInt worst = contributionTree.first();
        if (worst == -1) continue;

        double contribution = objectiveLowerContributions[worst].contribution;

        HighsInt secondWorst = contributionTree.successor(worst);
        if (secondWorst != -1)
          contribution -= objectiveLowerContributions[secondWorst].contribution;

        // the upper limit already uses a tolerance, so we can do a hard cutoff
        if (contribution > capacity) {
          HighsInt col = objectiveLowerContributions[worst].col;
          if (cost[col] > 0) {
            if (domain->col_upper_[col] > 0.0) {
              numBoundChanges++;
              domain->changeBound(HighsBoundType::kUpper, col, 0.0,
                                  Reason::objective());
              if (domain->infeasible_) break;
            }
          } else {
            if (domain->col_lower_[col] < 1.0) {
              numBoundChanges++;
              domain->changeBound(HighsBoundType::kLower, col, 1.0,
                                  Reason::objective());
              if (domain->infeasible_) break;
            }
          }
        } else if (secondWorst != -1) {
          // it might be that we can the column with the lowest possible
          // contribution to its bound value that yields the highest objective
          // contribution.
          HighsInt best = contributionTree.last();
          while (best != contributionTree.first()) {
            // difference to the column with the highest contribution is the
            // objective increase when fixing the column to its bound with the
            // lowest objective contribution. Due to the clique information that
            // means the current column with the highest contribution will
            // contribute with its worst bound.
            if (objectiveLowerContributions[contributionTree.first()]
                        .contribution -
                    objectiveLowerContributions[best].contribution >
                capacity) {
              HighsInt col = objectiveLowerContributions[best].col;
              if (cost[col] > 0) {
                assert(domain->col_lower_[col] < 1.0);
                numBoundChanges++;
                domain->changeBound(HighsBoundType::kLower, col, 1.0,
                                    Reason::objective());
                if (domain->infeasible_) break;
              } else {
                assert(domain->col_upper_[col] > 0.0);
                numBoundChanges++;
                domain->changeBound(HighsBoundType::kUpper, col, 0.0,
                                    Reason::objective());
                if (domain->infeasible_) break;
              }
            } else
              break;

            best = contributionTree.last();
          }

          if (domain->infeasible_) break;
        }
      }

      if (domain->infeasible_) break;

      const HighsInt numObjNzs = objNonzeros.size();
      for (HighsInt i = objFunc->getCliquePartitionStarts()[numPartitions];
           i < numObjNzs; ++i) {
        HighsInt col = objNonzeros[i];

        if (cost[col] > 0) {
          if (domain->checkChangeBound(
                  HighsBoundType::kUpper, col,
                  (capacity +
                   static_cast<HighsCDouble>(domain->col_lower_[col]) *
                       cost[col]) /
                      cost[col],
                  Reason::objective()))
            numBoundChanges++;
        } else {
          if (domain->checkChangeBound(
                  HighsBoundType::kLower, col,
                  (capacity +
                   static_cast<HighsCDouble>(domain->col_upper_[col]) *
                       cost[col]) /
                      cost[col],
                  Reason::objective()))
            numBoundChanges++;
        }
        if (domain->infeasible_) break;
      }
      if (domain->infeasible_) break;

      if (numBoundChanges == 0) break;
      capacity = upperLimit - objectiveLower;
    }
  }

  recomputeCapacityThreshold();
  isPropagated = true;
}

void HighsDomain::computeMinActivity(HighsInt start, HighsInt end,
                                     const HighsInt* ARindex,
                                     const double* ARvalue, HighsInt& ninfmin,
                                     HighsCDouble& activitymin) const {
  if (infeasible_) {
    activitymin = 0.0;
    ninfmin = 0;
    for (HighsInt j = start; j != end; ++j) {
      HighsInt col = ARindex[j];
      double val = ARvalue[j];

      assert(col < int(col_lower_.size()));

      HighsInt tmp;
      double lb = getColLowerPos(col, infeasible_pos - 1, tmp);
      double ub = getColUpperPos(col, infeasible_pos - 1, tmp);
      HighsCDouble contributionmin = activityContributionMin(val, lb, ub);

      if (contributionmin == -kHighsInf)
        ++ninfmin;
      else
        activitymin += contributionmin;
    }

  } else {
    activitymin = 0.0;
    ninfmin = 0;
    for (HighsInt j = start; j != end; ++j) {
      HighsInt col = ARindex[j];
      double val = ARvalue[j];

      assert(col < int(col_lower_.size()));

      HighsCDouble contributionmin =
          activityContributionMin(val, col_lower_[col], col_upper_[col]);

      if (contributionmin == -kHighsInf)
        ++ninfmin;
      else
        activitymin += contributionmin;
    }
  }
  activitymin.renormalize();
}

void HighsDomain::computeMaxActivity(HighsInt start, HighsInt end,
                                     const HighsInt* ARindex,
                                     const double* ARvalue, HighsInt& ninfmax,
                                     HighsCDouble& activitymax) const {
  if (infeasible_) {
    activitymax = 0.0;
    ninfmax = 0;
    for (HighsInt j = start; j != end; ++j) {
      HighsInt col = ARindex[j];
      double val = ARvalue[j];

      assert(col < int(col_lower_.size()));

      HighsInt tmp;
      double lb = getColLowerPos(col, infeasible_pos - 1, tmp);
      double ub = getColUpperPos(col, infeasible_pos - 1, tmp);
      HighsCDouble contributionmin = activityContributionMax(val, lb, ub);

      if (contributionmin == kHighsInf)
        ++ninfmax;
      else
        activitymax += contributionmin;
    }
  } else {
    activitymax = 0.0;
    ninfmax = 0;
    for (HighsInt j = start; j != end; ++j) {
      HighsInt col = ARindex[j];
      double val = ARvalue[j];

      assert(col < int(col_lower_.size()));

      HighsCDouble contributionmin =
          activityContributionMax(val, col_lower_[col], col_upper_[col]);

      if (contributionmin == kHighsInf)
        ++ninfmax;
      else
        activitymax += contributionmin;
    }
  }
  activitymax.renormalize();
}

double HighsDomain::adjustedUb(HighsInt col, HighsCDouble boundVal,
                               bool& accept) const {
  double bound;

  if (mipsolver->isColIntegral(col)) {
    bound = static_cast<double>(floor(boundVal + mipsolver->mipdata_->feastol));
    accept = bound < col_upper_[col] &&
             col_upper_[col] - bound >
                 1000.0 * mipsolver->mipdata_->feastol * std::fabs(bound);
  } else {
    if (std::fabs(double(boundVal) - col_lower_[col]) <=
        mipsolver->mipdata_->epsilon)
      bound = col_lower_[col];
    else
      bound = double(boundVal);
    if (col_upper_[col] == kHighsInf)
      accept = true;
    else if (bound + 1000.0 * mipsolver->mipdata_->feastol < col_upper_[col]) {
      double relativeImprove = col_upper_[col] - bound;
      if (col_lower_[col] != -kHighsInf)
        relativeImprove /= col_upper_[col] - col_lower_[col];
      else
        relativeImprove /=
            std::max(std::fabs(col_upper_[col]), std::fabs(bound));
      accept = relativeImprove >= 0.3;
    } else
      accept = false;
  }

  return bound;
}

double HighsDomain::adjustedLb(HighsInt col, HighsCDouble boundVal,
                               bool& accept) const {
  double bound;

  if (mipsolver->isColIntegral(col)) {
    bound = static_cast<double>(ceil(boundVal - mipsolver->mipdata_->feastol));
    accept = bound > col_lower_[col] &&
             bound - col_lower_[col] >
                 1000.0 * mipsolver->mipdata_->feastol * std::fabs(bound);
  } else {
    if (std::fabs(col_upper_[col] - double(boundVal)) <=
        mipsolver->mipdata_->epsilon)
      bound = col_upper_[col];
    else
      bound = double(boundVal);
    if (col_lower_[col] == -kHighsInf)
      accept = true;
    else if (bound - 1000.0 * mipsolver->mipdata_->feastol > col_lower_[col]) {
      double relativeImprove = bound - col_lower_[col];
      if (col_upper_[col] != kHighsInf)
        relativeImprove /= col_upper_[col] - col_lower_[col];
      else
        relativeImprove /=
            std::max(std::fabs(col_lower_[col]), std::fabs(bound));
      accept = relativeImprove >= 0.3;
    } else
      accept = false;
  }

  return bound;
}

// The range pre-test of propagateRowUpper/Lower.  With
// no infinite contribution, entry j of a row with slack S (rhs minus minimal
// activity for the upper side, maximal activity minus lhs for the lower side)
// can only move its column's bound by S / |a_j|, from the bound that gives
// its minimal (maximal) contribution towards the other one.  When that move
// is at least the column's whole range, the new bound lands on or beyond the
// opposite bound and adjustedUb / adjustedLb reject it: integral columns use
// the range ceil(ub) - floor(lb), which puts floor(bound + feastol) at or
// above ub (ceil(bound - feastol) at or below lb); continuous columns need the
// move to exceed epsilon as well, so the snap to the old bound cannot apply.
// The test runs in double on S and the range, with a margin of 1e-12 times
// the magnitudes involved -- three orders above every rounding step of the
// double / HighsCDouble paths (each at most a few 2^-52 relative) -- so it
// skips only entries the full computation would reject: the deductions, their
// order and every work counter are those of the full loop.
// BEERS_PROP_ROW_SKIP_SHADOW evaluates the test without skipping and counts
// the entries it would have skipped that the full computation accepts.
namespace {
struct PropRowSkipShadow {
  std::atomic<int64_t> tests{0}, skips{0}, mismatches{0};
  ~PropRowSkipShadow() {
    fprintf(stderr,
            "[prop-row-skip-shadow] tests %lld would-skip %lld mismatches "
            "%lld\n",
            (long long)tests.load(), (long long)skips.load(),
            (long long)mismatches.load());
  }
};
// kOff marks a side that has no pre-test (more than one infinite
// contribution, or the other kind of side); the process-wide mode is kOn,
// or kShadow under BEERS_PROP_ROW_SKIP_SHADOW.
enum class PropRowSkip { kOff, kOn, kShadow };
PropRowSkip propRowSkipMode() {
  static const PropRowSkip mode =
      beers::util::beers_env_on("BEERS_PROP_ROW_SKIP_SHADOW", false)
          ? PropRowSkip::kShadow
          : PropRowSkip::kOn;
  return mode;
}
PropRowSkipShadow& propRowSkipShadow() {
  static PropRowSkipShadow shadow;
  return shadow;
}
constexpr double kPropRowSkipRel = 1e-12;
// True when entry (val, column bounds [lb, ub]) of a row with slack `slack`
// cannot yield an accepted bound change; `rowmargin` is kPropRowSkipRel
// times the magnitudes of the row side and its activity.
// The pre-test also applies adjustedUb / adjustedLb's relative-improvement
// rule for continuous columns with two finite bounds: a candidate bound is
// accepted only if it moves the bound by at least 30 % of the range ub - lb,
// and the move is slack / |a_j|.  A move above 0.7 (1 + 1e-9) of the range
// (on the margin-reduced slack, and above epsilon so the snap to the
// opposite bound cannot apply) leaves a relative improvement below
// 0.3 - 7e-10 and is rejected there.
constexpr double kPropRowSkipRelImprove = 0.7 * (1.0 + 1e-9);
inline bool propRowEntryCannotTighten(double val, double lb, double ub,
                                      bool integral, double slack,
                                      double rowmargin, double epsilon) {
  const double a = std::fabs(val);
  const double margin =
      rowmargin +
      kPropRowSkipRel * a * (std::fabs(lb) + std::fabs(ub) + 1.0);
  if (integral) {
    lb = std::floor(lb);
    ub = std::ceil(ub);
  }
  const double range = a * (ub - lb);  // +inf for an infinite bound
  if (!(range >= 0.0)) return false;   // inconsistent bounds or NaN
  const double s = slack - margin;
  if (!(s > a * epsilon)) return false;
  if (s >= range) return true;
  return !integral && range != kHighsInf &&
         s > kPropRowSkipRelImprove * range;
}

// The same kind of pre-test for a side with one infinite contribution, where only that entry can deduce: its column's
// bound on the side of the infinite contribution is infinite, so the
// candidate (side - finite activity) / a_j tightens the opposite bound.  An
// upper-bound candidate c is rejected by adjustedUb when c + 1000 feastol
// >= ub (continuous; lb is -inf, so no snap and no relative rule applies
// first) or floor(c + feastol) >= ub (integral), which c >= ceil(ub) -
// feastol guarantees; a lower-bound candidate symmetrically when c - 1000
// feastol <= lb, or ceil(c - feastol) <= lb, guaranteed by c <= floor(lb) +
// feastol.  c is evaluated in double from the renormalized activity; the
// margin of 1e-12 times |side| + |activity| (over |a_j|), |c|, the bound and
// 1 is orders above the rounding of that evaluation, of the HighsCDouble
// candidate and of the comparisons in adjustedUb / adjustedLb, so the test
// skips only candidates the full computation rejects.  The sole deduction a
// one-infinity side can make is therefore emitted exactly when it was
// before.  Shadowed by BEERS_PROP_ROW_SKIP_SHADOW like the range pre-test.
namespace {
struct PropRowInfSkipShadow {
  std::atomic<int64_t> tests{0}, skips{0}, mismatches{0};
  ~PropRowInfSkipShadow() {
    fprintf(stderr,
            "[prop-row-inf-skip-shadow] tests %lld would-skip %lld "
            "mismatches %lld\n",
            (long long)tests.load(), (long long)skips.load(),
            (long long)mismatches.load());
  }
};
PropRowInfSkipShadow& propRowInfSkipShadow() {
  static PropRowInfSkipShadow shadow;
  return shadow;
}
// True when the infinite-contribution entry (val, [lb, ub]) of a side with
// right-hand side `side` and finite activity part `act` cannot yield an
// accepted bound change; `upper` selects the deduced bound (upper side and
// val > 0, or lower side and val < 0).
inline bool propRowInfEntryCannotTighten(bool upper, double side, double act,
                                         double val, double lb, double ub,
                                         bool integral, double feastol) {
  const double c = (side - act) / val;
  const double bound = upper ? ub : lb;
  if (std::fabs(bound) == kHighsInf) return false;
  const double margin =
      kPropRowSkipRel * ((std::fabs(side) + std::fabs(act)) / std::fabs(val) +
                         std::fabs(c) + std::fabs(bound) + 1.0);
  if (upper) {
    const double t =
        integral ? std::ceil(ub) - feastol : ub - 1000.0 * feastol;
    return c >= t + margin;
  }
  const double t =
      integral ? std::floor(lb) + feastol : lb + 1000.0 * feastol;
  return c <= t - margin;
}
}  // namespace

// Fused capacity threshold -- a model row that propagate() scans with
// propagateRowUpper / propagateRowLower then rescans in
// recomputeCapacityThreshold, with the same column bounds (the scans are
// const; their deductions are applied afterwards).  The first full scan
// computes the threshold in the same entry order with the same expression,
// so the stored value is bitwise the recomputed one.  Rows with more than
// one infinite contribution on both sides, which neither scan visits, keep
// the separate pass.  BEERS_PROP_FUSED_CAPACITY_SHADOW recomputes the threshold
// after every fused scan, keeps the recomputed value and counts bitwise
// differences.
bool propFusedCapacityShadowOn() {
  static const bool on =
      beers::util::beers_env_on("BEERS_PROP_FUSED_CAPACITY_SHADOW", false);
  return on;
}
struct PropFusedCapacityShadow {
  std::atomic<int64_t> checks{0}, mismatches{0};
  ~PropFusedCapacityShadow() {
    fprintf(stderr,
            "[prop-fused-capacity-shadow] checks %lld mismatches %lld\n",
            (long long)checks.load(), (long long)mismatches.load());
  }
};
void propFusedCapacityShadowCheck(double fused, double recomputed) {
  static PropFusedCapacityShadow shadow;
  shadow.checks.fetch_add(1, std::memory_order_relaxed);
  if (std::memcmp(&fused, &recomputed, sizeof(double)) != 0)
    shadow.mismatches.fetch_add(1, std::memory_order_relaxed);
}
}  // namespace

HighsInt HighsDomain::propagateRowUpper(const HighsInt* Rindex,
                                        const double* Rvalue, HighsInt Rlen,
                                        double Rupper,
                                        const HighsCDouble& minactivity,
                                        HighsInt ninfmin,
                                        HighsDomainChange* boundchgs,
                                        double* capacity) const {
  assert(std::isfinite(double(minactivity)));
  if (ninfmin > 1) return 0;
  const double captol = mipsolver->mipdata_->feastol;
  double cap = -captol;
  HighsInt numchgs = 0;
  const PropRowSkip skipmode =
      ninfmin == 0 ? propRowSkipMode() : PropRowSkip::kOff;
  // The one-infinity side's pre-test (shadowed with the range pre-test).
  const PropRowSkip infskipmode =
      ninfmin == 1 ? propRowSkipMode() : PropRowSkip::kOff;
  const double skipslack = Rupper - double(minactivity);
  const double skiprowmargin =
      kPropRowSkipRel * (std::fabs(Rupper) + std::fabs(double(minactivity)));
  const double skipeps = mipsolver->mipdata_->epsilon;
  for (HighsInt i = 0; i != Rlen; ++i) {
    if (capacity) {
      // recomputeCapacityThreshold's loop body, fused (see propagate())
      const double lb = col_lower_[Rindex[i]], ub = col_upper_[Rindex[i]];
      if (ub != lb) {
        const double threshold =
            std::fabs(Rvalue[i]) *
            boundRange(ub, lb, captol, mipsolver->variableType(Rindex[i]));
        cap = std::max({cap, threshold, captol});
      }
    }
    bool wouldskip = false;
    if (skipmode != PropRowSkip::kOff) {
      wouldskip = propRowEntryCannotTighten(
          Rvalue[i], col_lower_[Rindex[i]], col_upper_[Rindex[i]],
          mipsolver->isColIntegral(Rindex[i]), skipslack, skiprowmargin,
          skipeps);
      if (wouldskip && skipmode == PropRowSkip::kOn) continue;
    }
    const HighsInt numchgsbefore = numchgs;
    HighsCDouble minresact;
    HighsCDouble actcontribution = activityContributionMin(
        Rvalue[i], col_lower_[Rindex[i]], col_upper_[Rindex[i]]);
    bool infskiptest = false;
    if (ninfmin == 1) {
      if (actcontribution != -kHighsInf) continue;
      if (infskipmode != PropRowSkip::kOff) {
        infskiptest = true;
        wouldskip = propRowInfEntryCannotTighten(
            Rvalue[i] > 0, Rupper, double(minactivity), Rvalue[i],
            col_lower_[Rindex[i]], col_upper_[Rindex[i]],
            mipsolver->isColIntegral(Rindex[i]), mipsolver->mipdata_->feastol);
        if (wouldskip && infskipmode == PropRowSkip::kOn) continue;
      }

      minresact = minactivity;
    } else {
      minresact = minactivity - actcontribution;
    }

    HighsCDouble boundVal = (Rupper - minresact) / Rvalue[i];
    if (std::fabs(double(boundVal) * kHighsTiny) > mipsolver->mipdata_->feastol)
      continue;

    if (Rvalue[i] > 0) {
      bool accept;

      double bound = adjustedUb(Rindex[i], boundVal, accept);
      if (accept)
        boundchgs[numchgs++] = {bound, Rindex[i], HighsBoundType::kUpper};

    } else {
      bool accept;

      double bound = adjustedLb(Rindex[i], boundVal, accept);
      if (accept)
        boundchgs[numchgs++] = {bound, Rindex[i], HighsBoundType::kLower};
    }
    if (skipmode == PropRowSkip::kShadow) {
      PropRowSkipShadow& shadow = propRowSkipShadow();
      shadow.tests.fetch_add(1, std::memory_order_relaxed);
      if (wouldskip) {
        shadow.skips.fetch_add(1, std::memory_order_relaxed);
        if (numchgs != numchgsbefore)
          shadow.mismatches.fetch_add(1, std::memory_order_relaxed);
      }
    } else if (infskiptest && infskipmode == PropRowSkip::kShadow) {
      PropRowInfSkipShadow& shadow = propRowInfSkipShadow();
      shadow.tests.fetch_add(1, std::memory_order_relaxed);
      if (wouldskip) {
        shadow.skips.fetch_add(1, std::memory_order_relaxed);
        if (numchgs != numchgsbefore)
          shadow.mismatches.fetch_add(1, std::memory_order_relaxed);
      }
    }
  }

  if (capacity) *capacity = cap;
  return numchgs;
}

HighsInt HighsDomain::propagateRowLower(const HighsInt* Rindex,
                                        const double* Rvalue, HighsInt Rlen,
                                        double Rlower,
                                        const HighsCDouble& maxactivity,
                                        HighsInt ninfmax,
                                        HighsDomainChange* boundchgs,
                                        double* capacity) const {
  assert(std::isfinite(double(maxactivity)));
  if (ninfmax > 1) return 0;
  const double captol = mipsolver->mipdata_->feastol;
  double cap = -captol;
  HighsInt numchgs = 0;
  const PropRowSkip skipmode =
      ninfmax == 0 ? propRowSkipMode() : PropRowSkip::kOff;
  // The one-infinity side's pre-test (shadowed with the range pre-test).
  const PropRowSkip infskipmode =
      ninfmax == 1 ? propRowSkipMode() : PropRowSkip::kOff;
  const double skipslack = double(maxactivity) - Rlower;
  const double skiprowmargin =
      kPropRowSkipRel * (std::fabs(Rlower) + std::fabs(double(maxactivity)));
  const double skipeps = mipsolver->mipdata_->epsilon;
  for (HighsInt i = 0; i != Rlen; ++i) {
    if (capacity) {
      // recomputeCapacityThreshold's loop body, fused (see propagate())
      const double lb = col_lower_[Rindex[i]], ub = col_upper_[Rindex[i]];
      if (ub != lb) {
        const double threshold =
            std::fabs(Rvalue[i]) *
            boundRange(ub, lb, captol, mipsolver->variableType(Rindex[i]));
        cap = std::max({cap, threshold, captol});
      }
    }
    bool wouldskip = false;
    if (skipmode != PropRowSkip::kOff) {
      wouldskip = propRowEntryCannotTighten(
          Rvalue[i], col_lower_[Rindex[i]], col_upper_[Rindex[i]],
          mipsolver->isColIntegral(Rindex[i]), skipslack, skiprowmargin,
          skipeps);
      if (wouldskip && skipmode == PropRowSkip::kOn) continue;
    }
    const HighsInt numchgsbefore = numchgs;
    HighsCDouble maxresact;
    HighsCDouble actcontribution = activityContributionMax(
        Rvalue[i], col_lower_[Rindex[i]], col_upper_[Rindex[i]]);
    bool infskiptest = false;
    if (ninfmax == 1) {
      if (actcontribution != kHighsInf) continue;
      if (infskipmode != PropRowSkip::kOff) {
        infskiptest = true;
        wouldskip = propRowInfEntryCannotTighten(
            Rvalue[i] < 0, Rlower, double(maxactivity), Rvalue[i],
            col_lower_[Rindex[i]], col_upper_[Rindex[i]],
            mipsolver->isColIntegral(Rindex[i]), mipsolver->mipdata_->feastol);
        if (wouldskip && infskipmode == PropRowSkip::kOn) continue;
      }

      maxresact = maxactivity;
    } else {
      maxresact = maxactivity - actcontribution;
    }

    HighsCDouble boundVal = (Rlower - maxresact) / Rvalue[i];
    if (std::fabs(double(boundVal) * kHighsTiny) > mipsolver->mipdata_->feastol)
      continue;

    if (Rvalue[i] < 0) {
      bool accept;

      double bound = adjustedUb(Rindex[i], boundVal, accept);
      if (accept)
        boundchgs[numchgs++] = {bound, Rindex[i], HighsBoundType::kUpper};
    } else {
      bool accept;

      double bound = adjustedLb(Rindex[i], boundVal, accept);
      if (accept)
        boundchgs[numchgs++] = {bound, Rindex[i], HighsBoundType::kLower};
    }
    if (skipmode == PropRowSkip::kShadow) {
      PropRowSkipShadow& shadow = propRowSkipShadow();
      shadow.tests.fetch_add(1, std::memory_order_relaxed);
      if (wouldskip) {
        shadow.skips.fetch_add(1, std::memory_order_relaxed);
        if (numchgs != numchgsbefore)
          shadow.mismatches.fetch_add(1, std::memory_order_relaxed);
      }
    } else if (infskiptest && infskipmode == PropRowSkip::kShadow) {
      PropRowInfSkipShadow& shadow = propRowInfSkipShadow();
      shadow.tests.fetch_add(1, std::memory_order_relaxed);
      if (wouldskip) {
        shadow.skips.fetch_add(1, std::memory_order_relaxed);
        if (numchgs != numchgsbefore)
          shadow.mismatches.fetch_add(1, std::memory_order_relaxed);
      }
    }
  }

  if (capacity) *capacity = cap;
  return numchgs;
}

// A row whose two sides both propagate is scanned once.  The per-entry code of each side is that of
// propagateRowUpper / propagateRowLower; the sides read the same column
// bounds (deductions are applied after the scan), the capacity threshold is
// the same expression over the same entries in the same order, and the
// lower side's deductions are written behind the upper side's in entry
// order.  The output array, its counts and the threshold are therefore those
// of the two separate calls.  The separate calls remain for the shadow
// instruments (BEERS_PROP_ROW_SKIP_SHADOW, BEERS_PROP_FUSED_CAPACITY_SHADOW),
// which therefore also check this identity.

void HighsDomain::propagateRowBoth(
    const HighsInt* Rindex, const double* Rvalue, HighsInt Rlen, double Rupper,
    const HighsCDouble& minactivity, HighsInt ninfmin, double Rlower,
    const HighsCDouble& maxactivity, HighsInt ninfmax,
    HighsDomainChange* boundchgs, HighsInt& nup, HighsInt& nlo,
    double* capacity) const {
  assert(std::isfinite(double(minactivity)));
  assert(std::isfinite(double(maxactivity)));
  assert(ninfmin <= 1 && ninfmax <= 1);
  const double captol = mipsolver->mipdata_->feastol;
  const double feastol = mipsolver->mipdata_->feastol;
  double cap = -captol;
  assert(propRowSkipMode() == PropRowSkip::kOn);
  const bool skipup = ninfmin == 0;
  const bool skiplo = ninfmax == 0;
  const bool infskipup = ninfmin == 1;
  const bool infskiplo = ninfmax == 1;
  const double upslack = Rupper - double(minactivity);
  const double upmargin =
      kPropRowSkipRel * (std::fabs(Rupper) + std::fabs(double(minactivity)));
  const double loslack = double(maxactivity) - Rlower;
  const double lomargin =
      kPropRowSkipRel * (std::fabs(Rlower) + std::fabs(double(maxactivity)));
  const double skipeps = mipsolver->mipdata_->epsilon;
  HighsDomainChange* lobuf = boundchgs + Rlen;
  HighsInt nu = 0, nl = 0;
  for (HighsInt i = 0; i != Rlen; ++i) {
    const HighsInt col = Rindex[i];
    const double val = Rvalue[i];
    const double lb = col_lower_[col], ub = col_upper_[col];
    if (capacity && ub != lb) {
      const double threshold =
          std::fabs(val) *
          boundRange(ub, lb, captol, mipsolver->variableType(col));
      cap = std::max({cap, threshold, captol});
    }
    const bool integral = (skipup || skiplo) && mipsolver->isColIntegral(col);
    // upper side (propagateRowUpper's loop body)
    if (!(skipup && propRowEntryCannotTighten(val, lb, ub, integral, upslack,
                                              upmargin, skipeps))) {
      const HighsCDouble actcontribution = activityContributionMin(val, lb, ub);
      bool take = true;
      HighsCDouble minresact;
      if (ninfmin == 1) {
        if (actcontribution != -kHighsInf ||
            (infskipup && propRowInfEntryCannotTighten(
                              val > 0, Rupper, double(minactivity), val, lb,
                              ub, mipsolver->isColIntegral(col), feastol)))
          take = false;
        else
          minresact = minactivity;
      } else {
        minresact = minactivity - actcontribution;
      }
      if (take) {
        HighsCDouble boundVal = (Rupper - minresact) / val;
        if (!(std::fabs(double(boundVal) * kHighsTiny) > feastol)) {
          bool accept;
          if (val > 0) {
            double bound = adjustedUb(col, boundVal, accept);
            if (accept) boundchgs[nu++] = {bound, col, HighsBoundType::kUpper};
          } else {
            double bound = adjustedLb(col, boundVal, accept);
            if (accept) boundchgs[nu++] = {bound, col, HighsBoundType::kLower};
          }
        }
      }
    }
    // lower side (propagateRowLower's loop body)
    if (!(skiplo && propRowEntryCannotTighten(val, lb, ub, integral, loslack,
                                              lomargin, skipeps))) {
      const HighsCDouble actcontribution = activityContributionMax(val, lb, ub);
      bool take = true;
      HighsCDouble maxresact;
      if (ninfmax == 1) {
        if (actcontribution != kHighsInf ||
            (infskiplo && propRowInfEntryCannotTighten(
                              val < 0, Rlower, double(maxactivity), val, lb,
                              ub, mipsolver->isColIntegral(col), feastol)))
          take = false;
        else
          maxresact = maxactivity;
      } else {
        maxresact = maxactivity - actcontribution;
      }
      if (take) {
        HighsCDouble boundVal = (Rlower - maxresact) / val;
        if (!(std::fabs(double(boundVal) * kHighsTiny) > feastol)) {
          bool accept;
          if (val < 0) {
            double bound = adjustedUb(col, boundVal, accept);
            if (accept) lobuf[nl++] = {bound, col, HighsBoundType::kUpper};
          } else {
            double bound = adjustedLb(col, boundVal, accept);
            if (accept) lobuf[nl++] = {bound, col, HighsBoundType::kLower};
          }
        }
      }
    }
  }
  if (nl > 0 && nu != Rlen) std::copy(lobuf, lobuf + nl, boundchgs + nu);
  nup = nu;
  nlo = nl;
  if (capacity) *capacity = cap;
}

// BEERS_PROP_ROW_ANCHOR_SHADOW: every anchored lookup is compared with a full
// scan of its row (capacity threshold and the single infinite entry of each
// scanned side); counts printed at exit.  The lookup equals the full scan
// only while every bound write since the anchor went through the
// domain-change stack (doChangeBound), which is also what lets an anchor
// survive backtrack() to an empty stack.  Assert-enabled builds always
// check.
namespace {
struct PropRowAnchorShadow {
  bool on = false;
  std::atomic<int64_t> lookups{0}, mismatches{0};
  PropRowAnchorShadow()
      : on(beers::util::beers_env_on("BEERS_PROP_ROW_ANCHOR_SHADOW",
                                            false)) {}
  ~PropRowAnchorShadow() {
    if (!on) return;
    fprintf(stderr,
            "[prop-row-anchor-shadow] lookups %lld mismatches %lld\n",
            (long long)lookups.load(), (long long)mismatches.load());
  }
};
PropRowAnchorShadow& propRowAnchorShadow() {
  static PropRowAnchorShadow shadow;
  return shadow;
}
#ifdef NDEBUG
constexpr bool kAnchorAssert = false;
#else
constexpr bool kAnchorAssert = true;
#endif
}  // namespace

void HighsDomain::anchoredRowShadowCheck(HighsInt row, bool upscan,
                                         bool loscan, double cap,
                                         HighsInt ucol, HighsInt lcol) const {
  const double feastol = mipsolver->mipdata_->feastol;
  const HighsInt start = mipsolver->mipdata_->ARstart_[row];
  const HighsInt end = mipsolver->mipdata_->ARstart_[row + 1];
  double fullcap = -feastol;
  HighsInt nfu = 0, nfl = 0, fu = -1, fl = -1;
  for (HighsInt p = start; p != end; ++p) {
    const HighsInt col = mipsolver->mipdata_->ARindex_[p];
    const double val = mipsolver->mipdata_->ARvalue_[p];
    const double lb = col_lower_[col], ub = col_upper_[col];
    if (ub != lb)
      fullcap = std::max(
          {fullcap,
           std::fabs(val) * boundRange(ub, lb, feastol, variableType(col)),
           feastol});
    if (upscan && activityContributionMin(val, lb, ub) == -kHighsInf) {
      ++nfu;
      fu = col;
    }
    if (loscan && activityContributionMax(val, lb, ub) == kHighsInf) {
      ++nfl;
      fl = col;
    }
  }
  const bool same = fullcap == cap && (!upscan || (nfu == 1 && fu == ucol)) &&
                    (!loscan || (nfl == 1 && fl == lcol));
  PropRowAnchorShadow& shadow = propRowAnchorShadow();
  shadow.lookups.fetch_add(1, std::memory_order_relaxed);
  if (!same) shadow.mismatches.fetch_add(1, std::memory_order_relaxed);
  assert(same);
}

// Anchored scans of long model rows: see AnchoredRow in HighsDomain.h.
bool HighsDomain::anchoredRowScan(HighsInt row, bool propRowBoth,
                                  HighsDomainChange* boundchgs,
                                  HighsInt& nup, HighsInt& nlo) {
  const double feastol = mipsolver->mipdata_->feastol;
  const HighsInt minf = activitymininf_[row];
  const HighsInt maxf = activitymaxinf_[row];
  // propagate()'s side conditions; the renormalizations it performs in
  // between do not change the activities' values
  const bool doupper =
      row_upper_[row] != kHighsInf &&
      (maxf != 0 || activitymax_[row] > row_upper_[row] + feastol);
  const bool dolower =
      row_lower_[row] != -kHighsInf &&
      (minf != 0 || activitymin_[row] < row_lower_[row] - feastol);
  if (!doupper && !dolower) return false;
  const bool upscan = doupper && minf <= 1;
  const bool loscan = dolower && maxf <= 1;
  if ((upscan && minf == 0) || (loscan && maxf == 0)) return false;

  if (anchoredRowId_.size() != size_t(mipsolver->numRow())) {
    anchoredRowsClear();
    anchoredRowId_.assign(mipsolver->numRow(), -1);
    const auto& ARstart = mipsolver->mipdata_->ARstart_;
    for (HighsInt i = 0; i != mipsolver->numRow(); ++i)
      if (ARstart[i + 1] - ARstart[i] >= kAnchoredRowMinLen) {
        anchoredRowId_[i] = anchoredRows_.size();
        anchoredRows_.emplace_back();
      }
  }
  if (anchoredRowId_[row] < 0) return false;
  AnchoredRow& a = anchoredRows_[anchoredRowId_[row]];

  double cap;
  HighsInt ucol = -1, lcol = -1;
  double uval = 0.0, lval = 0.0;
  if (!anchoredRowLookup(row, a, upscan, loscan, cap, ucol, uval, lcol,
                         lval)) {
    anchoredRowRebuild(row, a);
    return false;
  }
  // BEERS_PROP_ROW_ANCHOR_SHADOW (and every assert-enabled build): check
  // the lookup against a full scan of the row.
  if (propRowAnchorShadow().on || kAnchorAssert)
    anchoredRowShadowCheck(row, upscan, loscan, cap, ucol, lcol);

  // the renormalizations propagate() performs on this row, in its order
  if (doupper && propRowBoth && minf <= 1) {
    activitymin_[row].renormalize();
    if (!(dolower && maxf <= 1)) activitymin_[row].renormalize();
  } else if (doupper) {
    activitymin_[row].renormalize();
  }
  if (dolower) activitymax_[row].renormalize();

  nup = upscan ? propagateRowUpper(&ucol, &uval, 1, row_upper_[row],
                                   activitymin_[row], minf, boundchgs)
               : 0;
  nlo = loscan ? propagateRowLower(&lcol, &lval, 1, row_lower_[row],
                                   activitymax_[row], maxf, boundchgs + nup)
               : 0;
  capacityThreshold_[row] = cap;
  return true;
}

bool HighsDomain::anchoredRowLookup(HighsInt row, const AnchoredRow& a,
                                    bool upscan, bool loscan, double& cap,
                                    HighsInt& ucol, double& uval,
                                    HighsInt& lcol, double& lval) const {
  const HighsInt T = domchgstack_.size();
  if (a.q < 0 || a.q > T) return false;
  const HighsInt len = mipsolver->mipdata_->ARstart_[row + 1] -
                       mipsolver->mipdata_->ARstart_[row];
  int64_t budget = len / 4;
  const double captol = mipsolver->mipdata_->feastol;
  const HighsLp& model = *mipsolver->model_;
  const HighsInt* Astart = model.a_matrix_.start_.data();
  const HighsInt* Aindex = model.a_matrix_.index_.data();
  const double* Avalue = model.a_matrix_.value_.data();
  cap = a.cap;
  bool mingone[2] = {false, false}, maxgone[2] = {false, false};
  HighsInt nu = 0, nl = 0;
  for (HighsInt k = a.q; k != T; ++k) {
    const HighsDomainChange& c = domchgstack_[k];
    if (c.isRow) continue;
    const HighsInt col = c.column;
    HighsInt p = Astart[col];
    const HighsInt pend = Astart[col + 1];
    budget -= 1 + (pend - p);
    if (budget < 0) return false;
    while (p != pend && Aindex[p] != row) ++p;
    if (p == pend) continue;
    if (col == a.witness) return false;
    const double val = Avalue[p];
    const double lb = col_lower_[col], ub = col_upper_[col];
    if (ub != lb)
      cap = std::max({cap,
                      std::fabs(val) * boundRange(ub, lb, captol,
                                                  variableType(col)),
                      captol});
    for (HighsInt b = 0; b != 2; ++b) {
      if (a.infmincol[b] == col) mingone[b] = true;
      if (a.infmaxcol[b] == col) maxgone[b] = true;
    }
    if (upscan && activityContributionMin(val, lb, ub) == -kHighsInf &&
        !(nu > 0 && ucol == col)) {
      ++nu;
      ucol = col;
      uval = val;
    }
    if (loscan && activityContributionMax(val, lb, ub) == kHighsInf &&
        !(nl > 0 && lcol == col)) {
      ++nl;
      lcol = col;
      lval = val;
    }
  }
  if (upscan) {
    if (a.ninfmin > 2) return false;
    for (HighsInt b = 0; b != a.ninfmin; ++b)
      if (!mingone[b]) {
        ++nu;
        ucol = a.infmincol[b];
        uval = a.infminval[b];
      }
    if (nu != 1) return false;
  }
  if (loscan) {
    if (a.ninfmax > 2) return false;
    for (HighsInt b = 0; b != a.ninfmax; ++b)
      if (!maxgone[b]) {
        ++nl;
        lcol = a.infmaxcol[b];
        lval = a.infmaxval[b];
      }
    if (nl != 1) return false;
  }
  return true;
}

void HighsDomain::anchoredRowRebuild(HighsInt row, AnchoredRow& a) {
  const HighsInt T = domchgstack_.size();
  const HighsInt start = mipsolver->mipdata_->ARstart_[row];
  const HighsInt end = mipsolver->mipdata_->ARstart_[row + 1];
  // the anchor sits just below the last branching (a probe's tentative
  // change, a node's branching decision), unless the changes since then
  // exceed what a lookup may walk: then at the current state
  HighsInt q = branchPos_.empty() ? 0 : branchPos_.back();
  if (T - q > (end - start) / 4) q = T;
  // column bounds at stack size q: the bound before the first change of
  // that side in stack[q, T)
  if (anchoredColSlot_.size() != size_t(mipsolver->numCol()))
    anchoredColSlot_.assign(mipsolver->numCol(), -1);
  anchoredOv_.clear();
  for (HighsInt k = q; k != T; ++k) {
    const HighsDomainChange& c = domchgstack_[k];
    if (c.isRow) continue;
    HighsInt& slot = anchoredColSlot_[c.column];
    if (slot < 0) {
      slot = anchoredOv_.size();
      anchoredOv_.push_back({c.column, col_lower_[c.column],
                             col_upper_[c.column], false, false});
    }
    AnchoredOverride& ov = anchoredOv_[slot];
    if (c.boundtype == HighsBoundType::kLower) {
      if (!ov.lbset) {
        ov.lb = prevboundval_[k].first;
        ov.lbset = true;
      }
    } else if (!ov.ubset) {
      ov.ub = prevboundval_[k].first;
      ov.ubset = true;
    }
  }
  const double captol = mipsolver->mipdata_->feastol;
  const HighsInt* ARindex = mipsolver->mipdata_->ARindex_.data();
  const double* ARvalue = mipsolver->mipdata_->ARvalue_.data();
  double cap = -captol;
  HighsInt witness = -1;
  a.ninfmin = 0;
  a.ninfmax = 0;
  for (HighsInt i = start; i != end; ++i) {
    const HighsInt col = ARindex[i];
    const double val = ARvalue[i];
    const HighsInt slot = anchoredColSlot_[col];
    const double lb = slot < 0 ? col_lower_[col] : anchoredOv_[slot].lb;
    const double ub = slot < 0 ? col_upper_[col] : anchoredOv_[slot].ub;
    if (ub != lb) {
      // recomputeCapacityThreshold's step; the witness is the entry that
      // last raised the maximum (the first unfixed entry raises it to at
      // least the floor)
      const double next = std::max(
          {cap, std::fabs(val) * boundRange(ub, lb, captol, variableType(col)),
           captol});
      if (next != cap) witness = col;
      cap = next;
    }
    if (activityContributionMin(val, lb, ub) == -kHighsInf) {
      if (a.ninfmin < 2) {
        a.infmincol[a.ninfmin] = col;
        a.infminval[a.ninfmin] = val;
      }
      a.ninfmin = std::min<HighsInt>(a.ninfmin + 1, 3);
    }
    if (activityContributionMax(val, lb, ub) == kHighsInf) {
      if (a.ninfmax < 2) {
        a.infmaxcol[a.ninfmax] = col;
        a.infmaxval[a.ninfmax] = val;
      }
      a.ninfmax = std::min<HighsInt>(a.ninfmax + 1, 3);
    }
  }
  for (const AnchoredOverride& ov : anchoredOv_) anchoredColSlot_[ov.col] = -1;
  for (HighsInt b = a.ninfmin; b < 2; ++b) a.infmincol[b] = -1;
  for (HighsInt b = a.ninfmax; b < 2; ++b) a.infmaxcol[b] = -1;
  a.q = q;
  a.cap = cap;
  a.witness = witness;
  anchoredMaxQ_ = std::max(anchoredMaxQ_, q);
}

// markPropagate's test for a row whose queue flag is clear.  The activity
// updates check the flag before they ask, so their per-entry loops call this
// directly; it is forced inline there (as a call it was 9-11 % of the probe's
// apply + undo on the OR cells).  The row is queued when either side can
// propagate; both tests only read the row's state, so evaluating the side the
// update moved first (kMinActivityMoved: the upper side, which reads the
// minimal activity, else the lower side) and stopping at the first true one
// gives the same answer and the same queue.
template <bool kMinActivityMoved>
HIGHS_DOMAIN_FORCE_INLINE void HighsDomain::markPropagateUnqueued(
    HighsInt row) {
  // Use node-local row bounds (equal to the model bounds unless row-active
  // branching tightened this row) so a tightened row keeps re-propagating.
  const double rowlower = row_lower_[row];
  const double rowupper = row_upper_[row];
  auto proplower = [&]() {
    return rowlower != -kHighsInf &&
           (activitymininf_[row] != 0 ||
            activitymin_[row] < rowlower - mipsolver->mipdata_->feastol) &&
           (activitymaxinf_[row] == 1 ||
            (double(activitymax_[row]) - rowlower) <= capacityThreshold_[row]);
  };
  auto propupper = [&]() {
    return rowupper != kHighsInf &&
           (activitymaxinf_[row] != 0 ||
            activitymax_[row] > rowupper + mipsolver->mipdata_->feastol) &&
           (activitymininf_[row] == 1 ||
            (rowupper - double(activitymin_[row])) <= capacityThreshold_[row]);
  };

  if (kMinActivityMoved ? (propupper() || proplower())
                        : (proplower() || propupper())) {
    propagateinds_.push_back(row);
    propagateflags_[row] = 1;
  }
}

void HighsDomain::updateThresholdLbChange(HighsInt col, double newbound,
                                          double val, double& threshold) const {
  if (newbound != col_upper_[col]) {
    double thresholdNew =
        std::fabs(val) * boundRange(col_upper_[col], newbound,
                                    mipsolver->mipdata_->feastol,
                                    variableType(col));

    // the new threshold is now the maximum of the new threshold and the current
    // one
    threshold =
        std::max({threshold, thresholdNew, mipsolver->mipdata_->feastol});
  }
}

void HighsDomain::updateThresholdUbChange(HighsInt col, double newbound,
                                          double val, double& threshold) const {
  if (newbound != col_lower_[col]) {
    double thresholdNew =
        std::fabs(val) * boundRange(newbound, col_lower_[col],
                                    mipsolver->mipdata_->feastol,
                                    variableType(col));

    // the new threshold is now the maximum of the new threshold and the current
    // one
    threshold =
        std::max({threshold, thresholdNew, mipsolver->mipdata_->feastol});
  }
}

void HighsDomain::updateActivityLbChange(HighsInt col, double oldbound,
                                         double newbound) {
  auto mip = mipsolver->model_;
  HighsInt start = mip->a_matrix_.start_[col];
  HighsInt end = mip->a_matrix_.start_[col + 1];
  prop_work_ += end - start;

  assert(!infeasible_);

  if (objProp_.isActive() && objProp_.hasCost(col)) {
    objProp_.updateActivityLbChange(col, oldbound, newbound);
    if (infeasible_) return;
  }

  const BoundMoveDelta movedelta(oldbound, newbound, -kHighsInf);
  // updateThresholdLbChange's entry-independent part, evaluated once, on
  // the first entry that needs it: a tightening moves no threshold.
  const bool thr_on = newbound != col_upper_[col];
  double thr_range = 0.0;
  bool thr_ready = false;
  const double thr_feastol = mipsolver->mipdata_->feastol;
  auto movethreshold = [&](double val, double& threshold) {
    if (thr_on) {
      if (!thr_ready) {
        thr_range = boundRange(col_upper_[col], newbound, thr_feastol,
                               variableType(col));
        thr_ready = true;
      }
      threshold = std::max({threshold, std::fabs(val) * thr_range, thr_feastol});
    }
  };

  for (HighsInt i = start; i != end; ++i) {
    if (mip->a_matrix_.value_[i] > 0) {
      // INFINITY-REMOVAL MARK.  computeDelta expresses a bound move off
      // +-inf as `newbound * val`, i.e. RELATIVE TO THE FINITE PART only: the
      // activity genuinely improved from an infinite contribution to a finite
      // one, but a delta cannot express that and routinely comes out 0 or with
      // the "relaxing" sign.  The delta-sign guard below then takes its
      // `continue` and skips markPropagate on exactly the event that ENABLES
      // propagateRowUpper/Lower -- both require ninf <= 1, so dropping an
      // infinite contributor is precisely when a previously un-propagatable
      // row becomes propagatable.  Removing an infinity is ALWAYS a tightening
      // (min activity rises off -inf / max activity falls off +inf), so
      // snapshot the counter and let the guard see it.
      //
      // Marking a row is a SCHEDULING hint only: propagateRow* re-derives
      // every bound from the exact current activities, so this widens WHEN a
      // row is examined, never WHAT may be deduced.
      //
      // Found on mushroom-best, whose KKT stationarity chain runs through the
      // free equality-row duals: without this, forcing even all 8466 dual
      // literals produced zero deductions.  (docs: reported in the
      // mushroom-best FBBT investigation, 2026-09-03.)
      const HighsInt ninf_before_a = activitymininf_[mip->a_matrix_.index_[i]];
      HighsCDouble deltamin = movedelta(
          mip->a_matrix_.value_[i], activitymininf_[mip->a_matrix_.index_[i]]);
      activitymin_[mip->a_matrix_.index_[i]] += deltamin;

#ifndef NDEBUG
      {
        HighsInt tmpinf;
        HighsCDouble tmpminact;
        computeMinActivity(
            mipsolver->mipdata_->ARstart_[mip->a_matrix_.index_[i]],
            mipsolver->mipdata_->ARstart_[mip->a_matrix_.index_[i] + 1],
            mipsolver->mipdata_->ARindex_.data(),
            mipsolver->mipdata_->ARvalue_.data(), tmpinf, tmpminact);
        assert(debugActivitiesAgree(activitymin_[mip->a_matrix_.index_[i]],
                                    tmpminact,
                                    mipsolver->mipdata_->feastol));
        assert(tmpinf == activitymininf_[mip->a_matrix_.index_[i]]);
      }
#endif

      if (recordRedundantRows_ &&
          mip->row_lower_[mip->a_matrix_.index_[i]] != -kHighsInf &&
          mip->row_upper_[mip->a_matrix_.index_[i]] == kHighsInf)
        updateRedundantRows(mip->a_matrix_.index_[i]);

      if (deltamin <= 0 &&
          activitymininf_[mip->a_matrix_.index_[i]] >= ninf_before_a) {
        movethreshold(mip->a_matrix_.value_[i],
                      capacityThreshold_[mip->a_matrix_.index_[i]]);
        continue;
      }

      if (mip->row_upper_[mip->a_matrix_.index_[i]] != kHighsInf &&
          activitymininf_[mip->a_matrix_.index_[i]] == 0 &&
          activitymin_[mip->a_matrix_.index_[i]] -
                  mip->row_upper_[mip->a_matrix_.index_[i]] >
              mipsolver->mipdata_->feastol) {
        mipsolver->mipdata_->debugSolution.nodePruned(*this);
        infeasible_ = true;
        infeasible_pos = domchgstack_.size();
        infeasible_reason = Reason::modelRowUpper(mip->a_matrix_.index_[i]);
        end = i + 1;
        break;
      }

      if (activitymininf_[mip->a_matrix_.index_[i]] <= 1 &&
          !propagateflags_[mip->a_matrix_.index_[i]] &&
          mip->row_upper_[mip->a_matrix_.index_[i]] != kHighsInf)
        markPropagateUnqueued<true>(mip->a_matrix_.index_[i]);
    } else {
      // Infinity-removal mark: see updateActivityLbChange's first branch.
      const HighsInt ninf_before_b = activitymaxinf_[mip->a_matrix_.index_[i]];
      HighsCDouble deltamax = movedelta(
          mip->a_matrix_.value_[i], activitymaxinf_[mip->a_matrix_.index_[i]]);
      activitymax_[mip->a_matrix_.index_[i]] += deltamax;

#ifndef NDEBUG
      {
        HighsInt tmpinf;
        HighsCDouble tmpmaxact;
        computeMaxActivity(
            mipsolver->mipdata_->ARstart_[mip->a_matrix_.index_[i]],
            mipsolver->mipdata_->ARstart_[mip->a_matrix_.index_[i] + 1],
            mipsolver->mipdata_->ARindex_.data(),
            mipsolver->mipdata_->ARvalue_.data(), tmpinf, tmpmaxact);
        assert(debugActivitiesAgree(activitymax_[mip->a_matrix_.index_[i]],
                                    tmpmaxact,
                                    mipsolver->mipdata_->feastol));
        assert(tmpinf == activitymaxinf_[mip->a_matrix_.index_[i]]);
      }
#endif

      if (recordRedundantRows_ &&
          mip->row_lower_[mip->a_matrix_.index_[i]] == -kHighsInf &&
          mip->row_upper_[mip->a_matrix_.index_[i]] != kHighsInf)
        updateRedundantRows(mip->a_matrix_.index_[i]);

      if (deltamax >= 0 &&
          activitymaxinf_[mip->a_matrix_.index_[i]] >= ninf_before_b) {
        movethreshold(mip->a_matrix_.value_[i],
                      capacityThreshold_[mip->a_matrix_.index_[i]]);
        continue;
      }

      if (mip->row_lower_[mip->a_matrix_.index_[i]] != -kHighsInf &&
          activitymaxinf_[mip->a_matrix_.index_[i]] == 0 &&
          mip->row_lower_[mip->a_matrix_.index_[i]] -
                  activitymax_[mip->a_matrix_.index_[i]] >
              mipsolver->mipdata_->feastol) {
        mipsolver->mipdata_->debugSolution.nodePruned(*this);
        infeasible_ = true;
        infeasible_pos = domchgstack_.size();
        infeasible_reason = Reason::modelRowLower(mip->a_matrix_.index_[i]);
        end = i + 1;
        break;
      }

      if (activitymaxinf_[mip->a_matrix_.index_[i]] <= 1 &&
          !propagateflags_[mip->a_matrix_.index_[i]] &&
          mip->row_lower_[mip->a_matrix_.index_[i]] != -kHighsInf)
        markPropagateUnqueued<false>(mip->a_matrix_.index_[i]);
    }
  }

  if (infeasible_) {
    assert(infeasible_reason.type == Reason::kModelRowLower ||
           infeasible_reason.type == Reason::kModelRowUpper);
    assert(infeasible_reason.index == mip->a_matrix_.index_[end - 1]);
  } else {
    // Explanation: If cutpoolpropagation[i] returns infeasible,
    // we still need to update the domain threshold values using
    // cutpoolpropagation[j], j > i, and reverse the activity
    // changes made by cutpoolpropagation[j] j < i.
    HighsInt infeascutpool = -1;
    const HighsInt ncutpoolprop =
        static_cast<HighsInt>(cutpoolpropagation.size());
    for (HighsInt i = 0; i != ncutpoolprop; ++i) {
      if (!infeasible_) {
        cutpoolpropagation[i].updateActivityLbChange(col, oldbound, newbound,
                                                     true, true, infeasible_);
        if (infeasible_) infeascutpool = i;
      } else {
        cutpoolpropagation[i].updateActivityLbChange(col, oldbound, newbound,
                                                     true, false, infeasible_);
      }
    }
    for (HighsInt i = 0; i < infeascutpool; ++i) {
      cutpoolpropagation[i].updateActivityLbChange(col, oldbound, newbound,
                                                   false, true, infeasible_);
    }
  }

  if (infeasible_) {
    std::swap(oldbound, newbound);
    for (HighsInt i = start; i != end; ++i) {
      if (mip->a_matrix_.value_[i] > 0) {
        activitymin_[mip->a_matrix_.index_[i]] +=
            computeDelta(mip->a_matrix_.value_[i], oldbound, newbound,
                         -kHighsInf, activitymininf_[mip->a_matrix_.index_[i]]);
      } else {
        activitymax_[mip->a_matrix_.index_[i]] +=
            computeDelta(mip->a_matrix_.value_[i], oldbound, newbound,
                         -kHighsInf, activitymaxinf_[mip->a_matrix_.index_[i]]);
      }
    }

    if (objProp_.isActive() && objProp_.hasCost(col)) {
      objProp_.updateActivityLbChange(col, oldbound, newbound);
    }

    return;
  } else {
    for (ConflictPoolPropagation& conflictprop : conflictPoolPropagation)
      conflictprop.updateActivityLbChange(col, oldbound, newbound);
  }
}

void HighsDomain::updateActivityUbChange(HighsInt col, double oldbound,
                                         double newbound) {
  auto mip = mipsolver->model_;
  HighsInt start = mip->a_matrix_.start_[col];
  HighsInt end = mip->a_matrix_.start_[col + 1];
  prop_work_ += end - start;

  assert(!infeasible_);

  if (objProp_.isActive() && objProp_.hasCost(col)) {
    objProp_.updateActivityUbChange(col, oldbound, newbound);
    if (infeasible_) return;
  }

  const BoundMoveDelta movedelta(oldbound, newbound, kHighsInf);
  // updateThresholdUbChange's entry-independent part, evaluated once, on
  // the first entry that needs it: a tightening moves no threshold.
  const bool thr_on = newbound != col_lower_[col];
  double thr_range = 0.0;
  bool thr_ready = false;
  const double thr_feastol = mipsolver->mipdata_->feastol;
  auto movethreshold = [&](double val, double& threshold) {
    if (thr_on) {
      if (!thr_ready) {
        thr_range = boundRange(newbound, col_lower_[col], thr_feastol,
                               variableType(col));
        thr_ready = true;
      }
      threshold = std::max({threshold, std::fabs(val) * thr_range, thr_feastol});
    }
  };

  for (HighsInt i = start; i != end; ++i) {
    if (mip->a_matrix_.value_[i] > 0) {
      // Infinity-removal mark: see updateActivityLbChange's first branch.
      const HighsInt ninf_before_c = activitymaxinf_[mip->a_matrix_.index_[i]];
      HighsCDouble deltamax = movedelta(
          mip->a_matrix_.value_[i], activitymaxinf_[mip->a_matrix_.index_[i]]);
      activitymax_[mip->a_matrix_.index_[i]] += deltamax;

#ifndef NDEBUG
      {
        HighsInt tmpinf;
        HighsCDouble tmpmaxact;
        computeMaxActivity(
            mipsolver->mipdata_->ARstart_[mip->a_matrix_.index_[i]],
            mipsolver->mipdata_->ARstart_[mip->a_matrix_.index_[i] + 1],
            mipsolver->mipdata_->ARindex_.data(),
            mipsolver->mipdata_->ARvalue_.data(), tmpinf, tmpmaxact);
        assert(debugActivitiesAgree(activitymax_[mip->a_matrix_.index_[i]],
                                    tmpmaxact,
                                    mipsolver->mipdata_->feastol));
        assert(tmpinf == activitymaxinf_[mip->a_matrix_.index_[i]]);
      }
#endif

      if (recordRedundantRows_ &&
          mip->row_lower_[mip->a_matrix_.index_[i]] == -kHighsInf &&
          mip->row_upper_[mip->a_matrix_.index_[i]] != kHighsInf)
        updateRedundantRows(mip->a_matrix_.index_[i]);

      if (deltamax >= 0 &&
          activitymaxinf_[mip->a_matrix_.index_[i]] >= ninf_before_c) {
        movethreshold(mip->a_matrix_.value_[i],
                      capacityThreshold_[mip->a_matrix_.index_[i]]);
        continue;
      }

      if (mip->row_lower_[mip->a_matrix_.index_[i]] != -kHighsInf &&
          activitymaxinf_[mip->a_matrix_.index_[i]] == 0 &&
          mip->row_lower_[mip->a_matrix_.index_[i]] -
                  activitymax_[mip->a_matrix_.index_[i]] >
              mipsolver->mipdata_->feastol) {
        mipsolver->mipdata_->debugSolution.nodePruned(*this);
        infeasible_ = true;
        infeasible_pos = domchgstack_.size();
        infeasible_reason = Reason::modelRowLower(mip->a_matrix_.index_[i]);
        end = i + 1;
        break;
      }

      if (activitymaxinf_[mip->a_matrix_.index_[i]] <= 1 &&
          !propagateflags_[mip->a_matrix_.index_[i]] &&
          mip->row_lower_[mip->a_matrix_.index_[i]] != -kHighsInf) {
        markPropagateUnqueued<false>(mip->a_matrix_.index_[i]);
      }
    } else {
      // Infinity-removal mark: see updateActivityLbChange's first branch.
      const HighsInt ninf_before_d = activitymininf_[mip->a_matrix_.index_[i]];
      HighsCDouble deltamin = movedelta(
          mip->a_matrix_.value_[i], activitymininf_[mip->a_matrix_.index_[i]]);
      activitymin_[mip->a_matrix_.index_[i]] += deltamin;

#ifndef NDEBUG
      {
        HighsInt tmpinf;
        HighsCDouble tmpminact;
        computeMinActivity(
            mipsolver->mipdata_->ARstart_[mip->a_matrix_.index_[i]],
            mipsolver->mipdata_->ARstart_[mip->a_matrix_.index_[i] + 1],
            mipsolver->mipdata_->ARindex_.data(),
            mipsolver->mipdata_->ARvalue_.data(), tmpinf, tmpminact);
        assert(debugActivitiesAgree(activitymin_[mip->a_matrix_.index_[i]],
                                    tmpminact,
                                    mipsolver->mipdata_->feastol));
        assert(tmpinf == activitymininf_[mip->a_matrix_.index_[i]]);
      }
#endif

      if (recordRedundantRows_ &&
          mip->row_lower_[mip->a_matrix_.index_[i]] != -kHighsInf &&
          mip->row_upper_[mip->a_matrix_.index_[i]] == kHighsInf)
        updateRedundantRows(mip->a_matrix_.index_[i]);

      if (deltamin <= 0 &&
          activitymininf_[mip->a_matrix_.index_[i]] >= ninf_before_d) {
        movethreshold(mip->a_matrix_.value_[i],
                      capacityThreshold_[mip->a_matrix_.index_[i]]);
        continue;
      }

      if (mip->row_upper_[mip->a_matrix_.index_[i]] != kHighsInf &&
          activitymininf_[mip->a_matrix_.index_[i]] == 0 &&
          activitymin_[mip->a_matrix_.index_[i]] -
                  mip->row_upper_[mip->a_matrix_.index_[i]] >
              mipsolver->mipdata_->feastol) {
        mipsolver->mipdata_->debugSolution.nodePruned(*this);
        infeasible_ = true;
        infeasible_pos = domchgstack_.size();
        infeasible_reason = Reason::modelRowUpper(mip->a_matrix_.index_[i]);
        end = i + 1;
        break;
      }

      if (activitymininf_[mip->a_matrix_.index_[i]] <= 1 &&
          !propagateflags_[mip->a_matrix_.index_[i]] &&
          mip->row_upper_[mip->a_matrix_.index_[i]] != kHighsInf) {
        markPropagateUnqueued<true>(mip->a_matrix_.index_[i]);
      }
    }
  }

  if (infeasible_) {
    assert(infeasible_reason.type == Reason::kModelRowLower ||
           infeasible_reason.type == Reason::kModelRowUpper);
    assert(infeasible_reason.index == mip->a_matrix_.index_[end - 1]);
  } else {
    // Explanation: If cutpoolpropagation[i] returns infeasible,
    // we still need to update the domain threshold values using
    // cutpoolpropagation[j], j > i, and reverse the activity
    // changes made by cutpoolpropagation[j] j < i.
    HighsInt infeascutpool = -1;
    const HighsInt ncutpoolprop =
        static_cast<HighsInt>(cutpoolpropagation.size());
    for (HighsInt i = 0; i != ncutpoolprop; ++i) {
      if (!infeasible_) {
        cutpoolpropagation[i].updateActivityUbChange(col, oldbound, newbound,
                                                     true, true, infeasible_);
        if (infeasible_) infeascutpool = i;
      } else {
        cutpoolpropagation[i].updateActivityUbChange(col, oldbound, newbound,
                                                     true, false, infeasible_);
      }
    }
    for (HighsInt i = 0; i < infeascutpool; ++i) {
      cutpoolpropagation[i].updateActivityUbChange(col, oldbound, newbound,
                                                   false, true, infeasible_);
    }
  }

  if (infeasible_) {
    std::swap(oldbound, newbound);
    for (HighsInt i = start; i != end; ++i) {
      if (mip->a_matrix_.value_[i] > 0) {
        activitymax_[mip->a_matrix_.index_[i]] +=
            computeDelta(mip->a_matrix_.value_[i], oldbound, newbound,
                         kHighsInf, activitymaxinf_[mip->a_matrix_.index_[i]]);
      } else {
        activitymin_[mip->a_matrix_.index_[i]] +=
            computeDelta(mip->a_matrix_.value_[i], oldbound, newbound,
                         kHighsInf, activitymininf_[mip->a_matrix_.index_[i]]);
      }
    }

    if (objProp_.isActive() && objProp_.hasCost(col)) {
      objProp_.updateActivityUbChange(col, oldbound, newbound);
    }

    return;
  } else {
    for (ConflictPoolPropagation& conflictprop : conflictPoolPropagation)
      conflictprop.updateActivityUbChange(col, oldbound, newbound);
  }
}

void HighsDomain::clearPropagationQueues() {
  for (HighsInt row : propagateinds_) propagateflags_[row] = 0;
  propagateinds_.clear();
  for (auto& cutpoolprop : cutpoolpropagation) {
    for (HighsInt cut : cutpoolprop.propagatecutinds_)
      cutpoolprop.propagatecutflags_[cut] &= 2;
    cutpoolprop.propagatecutinds_.clear();
  }
  for (auto& conflictprop : conflictPoolPropagation) {
    for (HighsInt conflict : conflictprop.propagateConflictInds_)
      conflictprop.conflictFlag_[conflict] &= (3 | 8);
    conflictprop.propagateConflictInds_.clear();
  }
}

bool HighsDomain::upperBoundChangeInfeasible(HighsInt col,
                                             double newub) const {
  const HighsLp& mip = *mipsolver->model_;
  const double oldub = col_upper_[col];
  if (newub >= oldub) return false;
  const double feastol = mipsolver->mipdata_->feastol;
  for (HighsInt i = mip.a_matrix_.start_[col];
       i != mip.a_matrix_.start_[col + 1]; ++i) {
    const HighsInt row = mip.a_matrix_.index_[i];
    const double val = mip.a_matrix_.value_[i];
    if (val > 0) {
      if (mip.row_lower_[row] == -kHighsInf) continue;
      HighsInt ninf = activitymaxinf_[row];
      const HighsCDouble act =
          activitymax_[row] + computeDelta(val, oldub, newub, kHighsInf, ninf);
      if (ninf == 0 && mip.row_lower_[row] - act > feastol) return true;
    } else {
      if (mip.row_upper_[row] == kHighsInf) continue;
      HighsInt ninf = activitymininf_[row];
      const HighsCDouble act =
          activitymin_[row] + computeDelta(val, oldub, newub, kHighsInf, ninf);
      if (ninf == 0 && act - mip.row_upper_[row] > feastol) return true;
    }
  }
  return false;
}

void HighsDomain::recomputeCapacityThreshold(HighsInt row) {
  HighsInt start = mipsolver->mipdata_->ARstart_[row];
  HighsInt end = mipsolver->mipdata_->ARstart_[row + 1];

  capacityThreshold_[row] = -feastol();
  for (HighsInt i = start; i < end; ++i) {
    HighsInt col = mipsolver->mipdata_->ARindex_[i];

    if (col_upper_[col] == col_lower_[col]) continue;

    double threshold = std::fabs(mipsolver->mipdata_->ARvalue_[i]) *
                       boundRange(col_upper_[col], col_lower_[col], feastol(),
                                  variableType(col));

    capacityThreshold_[row] =
        std::max({capacityThreshold_[row], threshold, feastol()});
  }
}

void HighsDomain::updateRedundantRows(HighsInt row) {
  if (!isRedundantRow(row)) {
    // row that was found to be redundant should not be non-redundant
    assert(redundantRows_.find(row) == nullptr);
    return;
  }
  // row is redundant
  redundantRows_.insert(row);
}

double HighsDomain::getRedundantRowValue(HighsInt row) const {
  if (mipsolver->rowLower(row) != -kHighsInf) {
    assert(mipsolver->rowUpper(row) == kHighsInf);
    return static_cast<double>(activitymin_[row] - mipsolver->rowLower(row));
  } else {
    assert(mipsolver->rowUpper(row) != kHighsInf);
    return static_cast<double>(activitymax_[row] - mipsolver->rowUpper(row));
  }
}

bool HighsDomain::isRedundantRow(HighsInt row) const {
  return (getMinActivity(row) >= mipsolver->rowLower(row) - feastol() &&
          getMaxActivity(row) <= mipsolver->rowUpper(row) + feastol());
}

void HighsDomain::markPropagateCut(Reason reason) {
  switch (reason.type) {
    case Reason::kUnknown:
    case Reason::kCliqueTable:
    case Reason::kBranching:
    case Reason::kModelRowLower:
    case Reason::kModelRowUpper:
    case Reason::kConflictingBounds:
    case Reason::kObjective:
      break;
    default:
      assert(reason.type >= 0 &&
             reason.type < HighsInt(cutpoolpropagation.size() +
                                    conflictPoolPropagation.size()));
      if (reason.type < (HighsInt)cutpoolpropagation.size())
        cutpoolpropagation[reason.type].markPropagateCut(reason.index);
      else
        conflictPoolPropagation[reason.type - cutpoolpropagation.size()]
            .markPropagateConflict(reason.index);
  }
}

void HighsDomain::markPropagate(HighsInt row) {
  if (!propagateflags_[row]) markPropagateUnqueued<false>(row);
}

void HighsDomain::computeRowActivities() {
  // Re-seed the five row-indexed vectors below from the model, not just resize
  // them.  This is upstream's de-facto "the model changed" hook, and the fork
  // added row-indexed state to the domain that it did not cover:
  //
  //   * row_lower_/row_upper_ were snapshotted ONCE in the constructor.
  //     runSetup rounds integral rows' bounds AFTER that snapshot
  //     (ceil/floor at HighsMipSolverData.cpp), so the domain kept the looser
  //     un-rounded values and propagated with them, feeding stale bounds into
  //     the node LP via HighsLpRelaxation::resetToGlobalDomain.
  //     REACHABLE ON THE PRESOLVE-OFF PATH ONLY.  With presolve on, HPresolve
  //     rounds integral rows' sides itself during implied-integrality
  //     detection and setupDomainPropagation rebuilds the domain from that
  //     model, so runSetup's rounding finds nothing left to round.  Measured:
  //     over 23 curated bilevel instances and 4 vanilla MIPs, 63 calls, ZERO
  //     with any differing row bound; the synthetic fractional-RHS MIP differs
  //     on 5/5 rows only under --presolve off.
  //   * rowLowerPos_/rowUpperPos_/changedrowsflags_ were only sized in the
  //     constructor, so if numRow grew between the last full domain rebuild
  //     and here, propagate() read row_upper_[i] past the end.
  //
  // Safe to re-seed here: both callers (runSetup and setupDomainPropagation)
  // run on the GLOBAL domain during setup, never on a node-local domain that
  // has row-active complementarity pins on its stack -- which is the only
  // thing that ever makes these differ from the model.  Measured over the same
  // 63 calls: domchgstack_, changedrows_ and changedcols_ were empty at EVERY
  // one, so resetting rowLowerPos_/changedrows_ cannot orphan a live stack
  // entry.
  //
  // NOT covered here, deliberately: propagateflags_ is resized (old values
  // retained) and propagateinds_ is only reserved, never cleared -- see the
  // resize block below.  They are row-indexed too, and they are the pair
  // propagate() dereferences, so if numRow ever DID change across this call a
  // stale propagateinds_ entry would index propagateflags_ out of range.  Not
  // reproducible today (sizes matched numCol/numRow at all 63 calls); left
  // alone rather than changing propagation state on an unmeasured path.
  row_lower_ = mipsolver->model_->row_lower_;
  row_upper_ = mipsolver->model_->row_upper_;
  anchoredRowsClear();
  rowLowerPos_.assign(mipsolver->numRow(), -1);
  rowUpperPos_.assign(mipsolver->numRow(), -1);
  changedrowsflags_.assign(mipsolver->numRow(), 0);
  changedrows_.clear();
  changedrows_.reserve(mipsolver->numRow());

  activitymin_.resize(mipsolver->numRow());
  activitymininf_.resize(mipsolver->numRow());
  activitymax_.resize(mipsolver->numRow());
  activitymaxinf_.resize(mipsolver->numRow());
  capacityThreshold_.resize(mipsolver->numRow());
  propagateflags_.resize(mipsolver->numRow());
  propagateinds_.reserve(mipsolver->numRow());

  for (HighsInt i = 0; i != mipsolver->numRow(); ++i) {
    HighsInt start = mipsolver->mipdata_->ARstart_[i];
    HighsInt end = mipsolver->mipdata_->ARstart_[i + 1];

    computeMinActivity(start, end, mipsolver->mipdata_->ARindex_.data(),
                       mipsolver->mipdata_->ARvalue_.data(), activitymininf_[i],
                       activitymin_[i]);
    computeMaxActivity(start, end, mipsolver->mipdata_->ARindex_.data(),
                       mipsolver->mipdata_->ARvalue_.data(), activitymaxinf_[i],
                       activitymax_[i]);

    recomputeCapacityThreshold(i);

    if ((activitymininf_[i] <= 1 && mipsolver->rowUpper(i) != kHighsInf) ||
        (activitymaxinf_[i] <= 1 && mipsolver->rowLower(i) != -kHighsInf)) {
      markPropagate(i);
      // propagateflags_[i] = 1;
      // propagateinds_.push_back(i);
    }
  }
}

double HighsDomain::doChangeRowBound(const HighsDomainChange& boundchg,
                                     bool complmarks) {
  // boundchg.column is a row index here.  Row-bound tightenings do not alter
  // column activities; they constrain the row and are flushed to the LP (and,
  // once wired, drive row -> column propagation).  We only record the change
  // and mark the row for flushing.
  const HighsInt row = boundchg.column;
  double oldbound;
  if (boundchg.boundtype == HighsBoundType::kLower) {
    oldbound = row_lower_[row];
    row_lower_[row] = boundchg.boundval;
  } else {
    oldbound = row_upper_[row];
    row_upper_[row] = boundchg.boundval;
  }
  if (oldbound != boundchg.boundval) {
    if (!changedrowsflags_[row]) {
      changedrowsflags_[row] = 1;
      changedrows_.push_back(row);
    }
    // A tightened row bound must be propagated to re-derive implied column
    // bounds.  Row activities are unchanged, so markPropagate's activity-based
    // heuristic may decline to queue it; force it onto the propagation queue.
    if (!propagateflags_[row]) {
      propagateflags_[row] = 1;
      propagateinds_.push_back(row);
    }
    if (complmarks) complMarkRowPairsForRow(row);
  }
  return oldbound;
}

double HighsDomain::doChangeBound(const HighsDomainChange& boundchg,
                                  bool complmarks) {
  if (boundchg.isRow) return doChangeRowBound(boundchg, complmarks);

  double oldbound;

  if (boundchg.boundtype == HighsBoundType::kLower) {
    oldbound = col_lower_[boundchg.column];
    col_lower_[boundchg.column] = boundchg.boundval;
    if (oldbound != boundchg.boundval) {
      if (!infeasible_)
        updateActivityLbChange(boundchg.column, oldbound, boundchg.boundval);

      if (!isChangedCol(boundchg.column)) {
        changedcolsflags_[boundchg.column] = 1;
        changedcols_.push_back(boundchg.column);
      }
    }
  } else {
    oldbound = col_upper_[boundchg.column];
    col_upper_[boundchg.column] = boundchg.boundval;
    if (oldbound != boundchg.boundval) {
      if (!infeasible_)
        updateActivityUbChange(boundchg.column, oldbound, boundchg.boundval);

      if (!isChangedCol(boundchg.column)) {
        changedcolsflags_[boundchg.column] = 1;
        changedcols_.push_back(boundchg.column);
      }
    }
  }

  // Complementarity dirty-set: this is the single writer of col_lower_/
  // col_upper_, so marking here covers propagation tightenings, branching,
  // implications AND backtrack restorations (a restored bound can re-arm a
  // pair rule, e.g. col_upper_[lam] popping back above 0 while the s side
  // stays tight).  Unconditional on infeasible_: bounds changed either way.
  if (complmarks && oldbound != boundchg.boundval) {
    complMarkColDirty(boundchg.column);
    complMarkRowPairsForCol(boundchg.column);
  }

  return oldbound;
}

void HighsDomain::changeRowBound(HighsDomainChange boundchg, Reason reason) {
  // Row-active branching: tighten a node-local row bound (boundchg.column is a
  // row index).  Mirrors the column path but on row_lower_/row_upper_, without
  // the column-only clique/binary/debug machinery.
  const HighsInt row = boundchg.column;
  assert(row >= 0 && row < (HighsInt)row_upper_.size());

  HighsInt prevPos;
  if (boundchg.boundtype == HighsBoundType::kLower) {
    if (boundchg.boundval <= row_lower_[row]) {
      if (reason.type != Reason::kBranching) return;
      boundchg.boundval = row_lower_[row];
    }
    if (boundchg.boundval > row_upper_[row]) {
      if (boundchg.boundval - row_upper_[row] > mipsolver->mipdata_->feastol) {
        if (!infeasible_) {
          infeasible_pos = domchgstack_.size();
          infeasible_ = true;
          infeasible_reason = Reason::conflictingBounds(domchgstack_.size());
        }
      } else {
        boundchg.boundval = row_upper_[row];
        if (boundchg.boundval == row_lower_[row]) return;
      }
    }
    prevPos = rowLowerPos_[row];
    rowLowerPos_[row] = domchgstack_.size();
  } else {
    if (boundchg.boundval >= row_upper_[row]) {
      if (reason.type != Reason::kBranching) return;
      boundchg.boundval = row_upper_[row];
    }
    if (boundchg.boundval < row_lower_[row]) {
      if (row_lower_[row] - boundchg.boundval > mipsolver->mipdata_->feastol) {
        if (!infeasible_) {
          infeasible_pos = domchgstack_.size();
          infeasible_ = true;
          infeasible_reason = Reason::conflictingBounds(domchgstack_.size());
        }
      } else {
        boundchg.boundval = row_lower_[row];
        if (boundchg.boundval == row_upper_[row]) return;
      }
    }
    prevPos = rowUpperPos_[row];
    rowUpperPos_[row] = domchgstack_.size();
  }

  if (reason.type == Reason::kBranching)
    branchPos_.push_back(domchgstack_.size());

  assert(prevPos < (HighsInt)domchgstack_.size());

  // Mirror the column path (see changeBound below): the debug solution has to
  // be told about row-typed changes too.  changeBound delegates here and
  // returns, so without this call NO row change was ever reported -- the
  // instrument could evaluate them (HighsDebugSol::rowActivity) but was never
  // handed one.  A row-active complementarity pin that legitimately excludes
  // the debug solution therefore left conflictingBounds empty, and the next
  // ordinary deduction inside that node was blamed for the exclusion.
  mipsolver->mipdata_->debugSolution.boundChangeAdded(
      *this, boundchg, reason.type == Reason::kBranching);

  double oldbound = doChangeBound(boundchg);

  pushDomchgFlags(prevPos, reason.type == Reason::kBranching);
  prevboundval_.emplace_back(oldbound, prevPos);
  domchgstack_.push_back(boundchg);
  domchgreason_.push_back(reason);
}

void HighsDomain::changeBound(HighsDomainChange boundchg, Reason reason) {
  if (tl_probe_side_thread && this == &mipsolver->mipdata_->getDomain())
    probeSideThreadHit("global domain bound change");
  if (boundchg.isRow) {
    changeRowBound(boundchg, reason);
    return;
  }
  assert(boundchg.column >= 0);
  assert(boundchg.column < (HighsInt)col_upper_.size());
  // assert(infeasible_ == 0);
  // if (reason.type == Reason::kObjective) {
  //   if (!mipsolver->submip)
  //     printf("objective propagator changed %s bound of column %d to %g\n",
  //            boundchg.boundtype == HighsBoundType::kLower ? "lower" :
  //            "upper", boundchg.column, boundchg.boundval);
  // }

  HighsInt prevPos;
  if (boundchg.boundtype == HighsBoundType::kLower) {
    if (mipsolver->isColIntegral(boundchg.column)) {
      boundchg.boundval = std::ceil(boundchg.boundval - feastol());
    }
    if (boundchg.boundval <= col_lower_[boundchg.column]) {
      if (reason.type != Reason::kBranching) return;
      boundchg.boundval = col_lower_[boundchg.column];
    }
    if (boundchg.boundval > col_upper_[boundchg.column]) {
      if (boundchg.boundval - col_upper_[boundchg.column] >
          mipsolver->mipdata_->feastol) {
        mipsolver->mipdata_->debugSolution.nodePruned(*this);
        if (!infeasible_) {
          infeasible_pos = domchgstack_.size();
          infeasible_ = true;
          infeasible_reason = Reason::conflictingBounds(domchgstack_.size());
        }
      } else {
        boundchg.boundval = col_upper_[boundchg.column];
        if (boundchg.boundval == col_lower_[boundchg.column]) return;
      }
    }

    prevPos = colLowerPos_[boundchg.column];
    colLowerPos_[boundchg.column] = domchgstack_.size();
  } else {
    if (mipsolver->isColIntegral(boundchg.column)) {
      boundchg.boundval = std::floor(boundchg.boundval + feastol());
    }
    if (boundchg.boundval >= col_upper_[boundchg.column]) {
      if (reason.type != Reason::kBranching) return;
      boundchg.boundval = col_upper_[boundchg.column];
    }
    if (boundchg.boundval < col_lower_[boundchg.column]) {
      if (col_lower_[boundchg.column] - boundchg.boundval >
          mipsolver->mipdata_->feastol) {
        mipsolver->mipdata_->debugSolution.nodePruned(*this);
        if (!infeasible_) {
          infeasible_pos = domchgstack_.size();
          infeasible_ = true;
          infeasible_reason = Reason::conflictingBounds(domchgstack_.size());
        }
      } else {
        boundchg.boundval = col_lower_[boundchg.column];
        if (boundchg.boundval == col_upper_[boundchg.column]) return;
      }
    }

    prevPos = colUpperPos_[boundchg.column];
    colUpperPos_[boundchg.column] = domchgstack_.size();
  }

  mipsolver->mipdata_->debugSolution.boundChangeAdded(
      *this, boundchg, reason.type == Reason::kBranching);

  if (reason.type == Reason::kBranching)
    branchPos_.push_back(domchgstack_.size());

  assert(prevPos < (HighsInt)domchgstack_.size());

  bool binary = isBinary(boundchg.column);

  double oldbound = doChangeBound(boundchg);

  pushDomchgFlags(prevPos, reason.type == Reason::kBranching);
  prevboundval_.emplace_back(oldbound, prevPos);
  domchgstack_.push_back(boundchg);
  domchgreason_.push_back(reason);

  if (binary && !infeasible_ && isFixed(boundchg.column)) {
    mipsolver->mipdata_->cliquetable.addImplications(
        *this, boundchg.column, col_lower_[boundchg.column] > 0.5);
    if (!infeasible_) {
      mipsolver->mipdata_->implications.applyImplications(
          *this, boundchg.column, col_lower_[boundchg.column] > 0.5);
    }
  }
}

bool HighsDomain::checkChangeBound(HighsBoundType boundtype, HighsInt col,
                                   HighsCDouble boundval, Reason reason) {
  if (std::abs(static_cast<double>(boundval * kHighsTiny)) > feastol())
    return false;
  bool accept;
  double bound = boundtype == HighsBoundType::kLower
                     ? adjustedLb(col, boundval, accept)
                     : adjustedUb(col, boundval, accept);
  if (!accept) return false;
  changeBound(boundtype, col, bound, reason);
  return true;
}

void HighsDomain::setDomainChangeStack(
    const std::vector<HighsDomainChange>& domchgstack) {
  infeasible_ = false;
  mipsolver->mipdata_->debugSolution.resetDomain(*this);

  if (!domchgstack_.empty())
    for (const HighsDomainChange& domchg : domchgstack_) posSlot(domchg) = -1;

  prevboundval_.clear();
  domchgstack_.clear();
  stackFloor_ = 0;
  stackWatchPos_ = -1;
  complMarksLivePos_ = 0;
  anchoredRowsInvalidate();
  domchgreason_.clear();
  domchgflags_.clear();
  branchPos_.clear();
  HighsInt stacksize = domchgstack.size();
  for (HighsInt k = 0; k != stacksize; ++k) {
    if (domchgstack[k].boundtype == HighsBoundType::kLower &&
        domchgstack[k].boundval <= curLower(domchgstack[k]))
      continue;
    if (domchgstack[k].boundtype == HighsBoundType::kUpper &&
        domchgstack[k].boundval >= curUpper(domchgstack[k]))
      continue;

    changeBound(domchgstack[k], Reason::unspecified());

    if (infeasible_) break;
  }
}

void HighsDomain::setDomainChangeStack(
    const std::vector<HighsDomainChange>& domchgstack,
    const std::vector<HighsInt>& branchingPositions) {
  infeasible_ = false;
  mipsolver->mipdata_->debugSolution.resetDomain(*this);

  if (!domchgstack_.empty())
    for (const HighsDomainChange& domchg : domchgstack_) posSlot(domchg) = -1;

  prevboundval_.clear();
  domchgstack_.clear();
  stackFloor_ = 0;
  stackWatchPos_ = -1;
  complMarksLivePos_ = 0;
  anchoredRowsInvalidate();
  domchgreason_.clear();
  domchgflags_.clear();
  branchPos_.clear();
  HighsInt stacksize = domchgstack.size();
  HighsInt k = 0;
  for (HighsInt branchPos : branchingPositions) {
    for (; k < branchPos; ++k) {
      if (domchgstack[k].boundtype == HighsBoundType::kLower &&
          domchgstack[k].boundval <= curLower(domchgstack[k]))
        continue;
      if (domchgstack[k].boundtype == HighsBoundType::kUpper &&
          domchgstack[k].boundval >= curUpper(domchgstack[k]))
        continue;

      changeBound(domchgstack[k], Reason::unspecified());
      if (!infeasible_) propagate();
      if (infeasible_) return;
    }

    if (k == stacksize) return;

    // For redundant branching bound changes we need to be more careful due to
    // symmetry handling. If these bound changes are redundant simply because
    // the corresponding subtree was enumerated and hence the global bound
    // updated, then we still need to keep their status as branching variables
    // for computing correct stabilizers. They can, however, be safely dropped
    // if they are either strictly redundant in the global domain, or if there
    // is already a local bound change that makes the branching change
    // redundant.
    if (domchgstack[k].boundtype == HighsBoundType::kLower) {
      if (domchgstack[k].boundval <= curLower(domchgstack[k])) {
        if (domchgstack[k].boundval < curLower(domchgstack[k]))
          continue;
        if (lowerPosRef(domchgstack[k]) != -1) continue;
      }
    } else {
      if (domchgstack[k].boundval >= curUpper(domchgstack[k])) {
        if (domchgstack[k].boundval > curUpper(domchgstack[k]))
          continue;
        if (upperPosRef(domchgstack[k]) != -1) continue;
      }
    }

    changeBound(domchgstack[k], Reason::branching());
    if (!infeasible_) propagate();
    if (infeasible_) return;
  }

  for (; k < stacksize; ++k) {
    // Tell the debug solution about EVERY entry of the node's stack, including
    // those already in effect -- a propagate() in the loop above may already
    // have derived this exact bound.  Skipping the notification for them left
    // a change that is BOTH on the node's stack AND in force absent from
    // conflictingBounds, so a later non-branching deduction in the same node
    // looked as though it had excluded the debug solution unaided: a false
    // "EXCLUDED" report, and a false nodePruned assert.  (Observed on
    // general20-20-10-20-20-4: row 37 pinned to equality at lb 1.03125 by the
    // branch, debug-solution activity 0.712838, zero tracked entries.)
    mipsolver->mipdata_->debugSolution.boundChangeAdded(*this, domchgstack[k],
                                                        true);

    if (domchgstack[k].boundtype == HighsBoundType::kLower &&
        domchgstack[k].boundval <= curLower(domchgstack[k]))
      continue;
    if (domchgstack[k].boundtype == HighsBoundType::kUpper &&
        domchgstack[k].boundval >= curUpper(domchgstack[k]))
      continue;

    changeBound(domchgstack[k], Reason::unspecified());
    if (!infeasible_) propagate();
    if (infeasible_) break;
  }
}

void HighsDomain::backtrackToGlobal() {
  HighsInt k = HighsInt(domchgstack_.size()) - 1;
  bool old_infeasible = infeasible_;
  Reason old_reason = infeasible_reason;

  if (infeasible_ && infeasible_pos == HighsInt(domchgstack_.size())) {
    assert(old_infeasible);
    assert(k == HighsInt(domchgstack_.size()) - 1);
    infeasible_ = false;
    infeasible_reason = Reason::unspecified();
  }

  while (k >= 0) {
    double prevbound = prevboundval_[k].first;
    HighsInt prevpos = prevboundval_[k].second;
    assert(prevpos < k);

    mipsolver->mipdata_->debugSolution.boundChangeRemoved(*this,
                                                          domchgstack_[k]);

    {
      HighsInt& slot = posSlot(domchgstack_[k]);
      assert(slot == k);
      slot = prevpos;
    }

    if (prevbound != domchgstack_[k].boundval) {
      // change back to global bound
      doChangeBound({prevbound, domchgstack_[k].column,
                     domchgstack_[k].boundtype, domchgstack_[k].isRow});
    }

    if (infeasible_ && infeasible_pos == k) {
      assert(old_infeasible);
      assert(k == HighsInt(domchgstack_.size()) - 1);
      infeasible_ = false;
      infeasible_reason = Reason::unspecified();
    }

    --k;
  }

  if (old_infeasible) {
    markPropagateCut(old_reason);
    infeasible_reason = Reason::unspecified();
    infeasible_ = false;
  }

  HighsInt numreason = domchgreason_.size();
  for (HighsInt i = k + 1; i < numreason; ++i)
    markPropagateCut(domchgreason_[i]);

  domchgstack_.clear();

  stackFloor_ = 0;
  stackWatchPos_ = -1;
  complMarksLivePos_ = 0;
  anchoredRowsInvalidate();
  prevboundval_.clear();
  domchgreason_.clear();
  domchgflags_.clear();
  branchPos_.clear();
}

HighsDomainChange HighsDomain::backtrack() {
  HighsInt k = HighsInt(domchgstack_.size()) - 1;
  bool old_infeasible = infeasible_;
  Reason old_reason = infeasible_reason;

  if (infeasible_ && infeasible_pos == HighsInt(domchgstack_.size())) {
    assert(old_infeasible);
    assert(k == HighsInt(domchgstack_.size()) - 1);
    infeasible_ = false;
    infeasible_reason = Reason::unspecified();
  }
  while (k >= 0) {
    double prevbound = prevboundval_[k].first;
    HighsInt prevpos = prevboundval_[k].second;
    assert(prevpos < k);

    mipsolver->mipdata_->debugSolution.boundChangeRemoved(*this,
                                                          domchgstack_[k]);

    {
      HighsInt& slot = posSlot(domchgstack_[k]);
      assert(slot == k);
      slot = prevpos;
    }
    if (prevpos != -1) domchgflags_[prevpos] &= ~kDomchgSuperseded;

    // change back to global bound; an entry pushed after the last flag
    // clearing still has its complementarity marks set
    doChangeBound({prevbound, domchgstack_[k].column,
                   domchgstack_[k].boundtype, domchgstack_[k].isRow},
                  k < complMarksLivePos_);

    if (infeasible_ && infeasible_pos == k) {
      assert(old_infeasible);
      assert(k == HighsInt(domchgstack_.size()) - 1);
      infeasible_ = false;
      infeasible_reason = Reason::unspecified();
    }

    if (domchgreason_[k].type == Reason::kBranching) {
      branchPos_.pop_back();
      break;
    }

    --k;
  }

  if (old_infeasible) {
    markPropagateCut(old_reason);
    infeasible_reason = Reason::unspecified();
    infeasible_ = false;
  }

  HighsInt numreason = domchgreason_.size();
  for (HighsInt i = k + 1; i < numreason; ++i)
    markPropagateCut(domchgreason_[i]);

  if (k < 0) {
    if (stackWatchPos_ > 0) stackWatchPos_ = -1;
    anchoredRowsBacktracked(0);
    domchgstack_.clear();
    stackFloor_ = 0;
    complMarksLivePos_ = 0;
    prevboundval_.clear();
    domchgreason_.clear();
    domchgflags_.clear();
    branchPos_.clear();
    return HighsDomainChange({0.0, -1, HighsBoundType::kLower});
  }

  HighsDomainChange backtrackboundchg = domchgstack_[k];
  domchgstack_.erase(domchgstack_.begin() + k, domchgstack_.end());
  if (stackFloor_ > k) stackFloor_ = k;
  if (stackWatchPos_ > k) stackWatchPos_ = -1;
  if (complMarksLivePos_ > k) complMarksLivePos_ = k;
  anchoredRowsBacktracked(k);
  domchgreason_.resize(k);
  prevboundval_.resize(k);
  domchgflags_.resize(k);

  return backtrackboundchg;
}

bool HighsDomain::propagate() {
  std::vector<HighsInt> propagateinds;

  auto havePropagationRows = [&]() {
    if (!propagateinds_.empty()) return true;

    if (objProp_.isActive() && objProp_.shouldBePropagated()) return true;

    for (const auto& cutpoolprop : cutpoolpropagation) {
      if (!cutpoolprop.propagatecutinds_.empty()) return true;
    }

    for (const auto& conflictprop : conflictPoolPropagation) {
      if (!conflictprop.propagateConflictInds_.empty()) return true;
    }

    return false;
  };

  if (!havePropagationRows()) return false;

  size_t changedboundsize = 2 * mipsolver->mipdata_->ARvalue_.size();

  for (const auto& cutpoolprop : cutpoolpropagation)
    changedboundsize = std::max(
        changedboundsize, cutpoolprop.cutpool->getMatrix().nonzeroCapacity());

  // Scratch space for the bound changes a propagation round deduces; reuse a
  // per-object buffer (it only ever grows) instead of a per-call allocation.
  // Per-object, NOT static: the parallel root probe's workers propagate on
  // their own private HighsDomain copies concurrently, and
  // propagate() is not re-entrant on a single domain, so one buffer per
  // domain is safe. (perf measurements: docs/internal/misc.md)
  if (changedboundbuf_.size() < changedboundsize)
    changedboundbuf_.resize(changedboundsize);
  HighsDomainChange* changedbounds = changedboundbuf_.data();

  HighsInt rounds = 0;
  while (havePropagationRows()) {
    if (propagateRoundLimit_ >= 0 && rounds++ >= propagateRoundLimit_) break;
    if (objProp_.isActive()) objProp_.propagate();

    const HighsInt numConflictPools = conflictPoolPropagation.size();
    for (HighsInt conflictPool = 0; conflictPool < numConflictPools;
         ++conflictPool) {
      auto& conflictprop = conflictPoolPropagation[conflictPool];
      while (!conflictprop.propagateConflictInds_.empty()) {
        propagateinds.swap(conflictprop.propagateConflictInds_);

        for (HighsInt conflict : propagateinds)
          conflictprop.propagateConflict(conflict);

        propagateinds.clear();
      }
    }

    if (!propagateinds_.empty()) {
      propagateinds.swap(propagateinds_);

      HighsInt numproprows = propagateinds.size();
      prop_work_ += numproprows;
      const HighsInt* ARstart = mipsolver->mipdata_->ARstart_.data();
      for (HighsInt i = 0; i != numproprows; ++i) {
        HighsInt row = propagateinds[i];
        propagateflags_[row] = 0;
        prop_row_entries_ += ARstart[row + 1] - ARstart[row];
      }

      if (!infeasible_) {
        propRowNumChangedBounds_.assign(
            numproprows, std::make_pair(HighsInt{0}, HighsInt{0}));

        // Both sides in one scan, except under the shadow instruments,
        // which need the separate per-side scans.
        const bool propRowBoth =
            propRowSkipMode() != PropRowSkip::kShadow &&
            !propFusedCapacityShadowOn();
        auto propagateIndex = [&](HighsInt k) {
          HighsInt i = propagateinds[k];
          HighsInt start = mipsolver->mipdata_->ARstart_[i];
          HighsInt end = mipsolver->mipdata_->ARstart_[i + 1];
          HighsInt Rlen = end - start;
          const HighsInt* Rindex = mipsolver->mipdata_->ARindex_.data() + start;
          const double* Rvalue = mipsolver->mipdata_->ARvalue_.data() + start;
          // A long row whose scanned sides each have one infinite
          // contribution, from its anchor
          if (Rlen >= kAnchoredRowMinLen &&
              anchoredRowScan(i, propRowBoth, &changedbounds[2 * start],
                              propRowNumChangedBounds_[k].first,
                              propRowNumChangedBounds_[k].second))
            return;
          bool recomputeCapThreshold = false;
          // The first full scan of the row below also computes its capacity
          // threshold
          double fusedcap = 0.0;
          bool havecap = false;

          // Use the node-local (mutable) row bounds so that row-active
          // complementarity branching, which tightens row_upper_/row_lower_,
          // propagates to implied column bounds.  These equal the model row
          // bounds for every row that has not been branched on.
          // Both sides in one scan when propRowBoth (same output).
          const bool doupper =
              row_upper_[i] != kHighsInf &&
              (activitymaxinf_[i] != 0 ||
               activitymax_[i] > row_upper_[i] + mipsolver->mipdata_->feastol);
          if (doupper && propRowBoth && activitymininf_[i] <= 1) {
            activitymin_[i].renormalize();
            const bool dolower =
                row_lower_[i] != -kHighsInf &&
                (activitymininf_[i] != 0 ||
                 activitymin_[i] <
                     row_lower_[i] - mipsolver->mipdata_->feastol);
            if (dolower && activitymaxinf_[i] <= 1) {
              activitymax_[i].renormalize();
              propagateRowBoth(Rindex, Rvalue, Rlen, row_upper_[i],
                               activitymin_[i], activitymininf_[i],
                               row_lower_[i], activitymax_[i],
                               activitymaxinf_[i], &changedbounds[2 * start],
                               propRowNumChangedBounds_[k].first,
                               propRowNumChangedBounds_[k].second,
                               &fusedcap);
              capacityThreshold_[i] = fusedcap;
              return;
            }
          }
          if (doupper) {
            activitymin_[i].renormalize();
            const bool cap = activitymininf_[i] <= 1;
            propRowNumChangedBounds_[k].first = propagateRowUpper(
                Rindex, Rvalue, Rlen, row_upper_[i], activitymin_[i],
                activitymininf_[i], &changedbounds[2 * start],
                cap ? &fusedcap : nullptr);
            havecap = cap;

            recomputeCapThreshold = true;
          }

          if (row_lower_[i] != -kHighsInf &&
              (activitymininf_[i] != 0 ||
               activitymin_[i] < row_lower_[i] - mipsolver->mipdata_->feastol)) {
            activitymax_[i].renormalize();
            const bool cap = !havecap && activitymaxinf_[i] <= 1;
            propRowNumChangedBounds_[k].second = propagateRowLower(
                Rindex, Rvalue, Rlen, row_lower_[i], activitymax_[i],
                activitymaxinf_[i],
                &changedbounds[2 * start + propRowNumChangedBounds_[k].first],
                cap ? &fusedcap : nullptr);
            havecap = havecap || cap;

            recomputeCapThreshold = true;
          }

          if (recomputeCapThreshold) {
            if (!havecap) {
              recomputeCapacityThreshold(i);
            } else if (propFusedCapacityShadowOn()) {
              recomputeCapacityThreshold(i);
              propFusedCapacityShadowCheck(fusedcap, capacityThreshold_[i]);
            } else {
              capacityThreshold_[i] = fusedcap;
            }
          }
        };

        // printf("numproprows (model): %" HIGHSINT_FORMAT "\n", numproprows);

        for (HighsInt k = 0; k != numproprows; ++k) propagateIndex(k);

        for (HighsInt k = 0; k != numproprows; ++k) {
          HighsInt i = propagateinds[k];

          if (propRowNumChangedBounds_[k].first != 0) {
            HighsInt start = 2 * mipsolver->mipdata_->ARstart_[i];
            HighsInt end = start + propRowNumChangedBounds_[k].first;
            for (HighsInt j = start; j != end && !infeasible_; ++j)
              changeBound(changedbounds[j], Reason::modelRowUpper(i));

            if (infeasible_) break;
          }
          if (propRowNumChangedBounds_[k].second != 0) {
            HighsInt start = 2 * mipsolver->mipdata_->ARstart_[i] +
                             propRowNumChangedBounds_[k].first;
            HighsInt end = start + propRowNumChangedBounds_[k].second;
            for (HighsInt j = start; j != end && !infeasible_; ++j)
              changeBound(changedbounds[j], Reason::modelRowLower(i));

            if (infeasible_) break;
          }
        }
      }

      propagateinds.clear();
    }

    const HighsInt numpools = cutpoolpropagation.size();
    for (HighsInt cutpool = 0; cutpool != numpools; ++cutpool) {
      auto& cutpoolprop = cutpoolpropagation[cutpool];
      if (!cutpoolprop.propagatecutinds_.empty()) {
        propagateinds.swap(cutpoolprop.propagatecutinds_);

        HighsInt numproprows = propagateinds.size();
      prop_work_ += numproprows;
        const HighsDynamicRowMatrix& cutmatrix =
            cutpoolprop.cutpool->getMatrix();
        for (HighsInt i = 0; i != numproprows; ++i) {
          HighsInt cut = propagateinds[i];
          cutpoolprop.propagatecutflags_[cut] &= 2;
          if (!(cutpoolprop.propagatecutflags_[cut] & 2))
            prop_row_entries_ +=
                cutmatrix.getRowEnd(cut) - cutmatrix.getRowStart(cut);
        }

        if (!infeasible_) {
          propRowNumChangedBounds_.assign(
              numproprows, std::make_pair(HighsInt{0}, HighsInt{0}));

          auto propagateIndex = [&](HighsInt k) {
            HighsInt i = propagateinds[k];
            // first check if cut is marked as deleted
            if (cutpoolprop.propagatecutflags_[i] & 2) return;

            HighsInt Rlen;
            const HighsInt* Rindex;
            const double* Rvalue;
            cutpoolprop.cutpool->getCut(i, Rlen, Rindex, Rvalue);
            cutpoolprop.activitycuts_[i].renormalize();

            propRowNumChangedBounds_[k].first = propagateRowUpper(
                Rindex, Rvalue, Rlen, cutpoolprop.cutpool->getRhs()[i],
                cutpoolprop.activitycuts_[i], cutpoolprop.activitycutsinf_[i],
                &changedbounds[cutpoolprop.cutpool->getMatrix().getRowStart(
                    i)]);

            cutpoolprop.recomputeCapacityThreshold(i);
          };

          // printf("numproprows (cuts): %" HIGHSINT_FORMAT "\n", numproprows);

          for (HighsInt k = 0; k != numproprows; ++k) propagateIndex(k);

          for (HighsInt k = 0; k != numproprows; ++k) {
            HighsInt i = propagateinds[k];
            if (propRowNumChangedBounds_[k].first != 0) {
              cutpoolprop.cutpool->resetAge(
                  i, mipsolver->mipdata_->parallelLockActive());
              HighsInt start = cutpoolprop.cutpool->getMatrix().getRowStart(i);
              HighsInt end = start + propRowNumChangedBounds_[k].first;
              for (HighsInt j = start; j != end && !infeasible_; ++j)
                changeBound(changedbounds[j], Reason::cut(cutpool, i));
            }

            if (infeasible_) break;
          }
        }

        propagateinds.clear();
      }
    }

    // After the generic queues have drained, complementarity deductions from
    // the tightened bounds may fix additional pair sides; their bound
    // changes re-seed the queues, so the loop continues to a joint fixpoint.
    // Terminates: every deduction sets an upper bound to zero or pins a row,
    // each of which can happen at most once per pair.
    static const bool node_profile = std::getenv("BEERS_NODE_PROFILE") != nullptr;
    if (!infeasible_ && !havePropagationRows()) {
      if (node_profile) {
        const size_t _c0 = domchgstack_.size();
        const bool _inf0 = infeasible_;
        const double _t0 = mipsolver->timer_.read();
        propagateComplementarity();
        mipsolver->mipdata_->compl_prop_time_ += mipsolver->timer_.read() - _t0;
        mipsolver->mipdata_->compl_prop_changes_ +=
            (int64_t)(domchgstack_.size() - _c0);
        if (!_inf0 && infeasible_) ++mipsolver->mipdata_->compl_prop_infeas_;
        ++mipsolver->mipdata_->compl_prop_calls_;
      } else {
        propagateComplementarity();
      }
    }
  }

  return true;
}

void HighsDomain::complEnsureAdjacency() {
  const auto& pairs = mipsolver->model_->bilevel_.pairs;
  const auto& row_pairs = mipsolver->model_->bilevel_.row_pairs;
  const HighsInt numCol = mipsolver->numCol();
  const HighsInt numRow = mipsolver->numRow();
  if (complAdj_ && complAdj_->pairs_data == (const void*)pairs.data() &&
      complAdj_->num_pairs == pairs.size() && complAdj_->num_col == numCol &&
      complAdj_->rp_data == (const void*)row_pairs.data() &&
      complAdj_->num_row_pairs == row_pairs.size() &&
      complAdj_->num_row == numRow)
    return;

  // (Re)build: pair data or column space changed under this domain (fresh
  // domain, presolve/restart remap).  The stale dirty state describes the
  // old pair vector, so discard it and force a full rescan.
  auto adj = std::make_shared<ComplPairAdjacency>();
  adj->pairs_data = (const void*)pairs.data();
  adj->num_pairs = pairs.size();
  adj->num_col = numCol;
  adj->colStart.assign(numCol + 1, 0);
  auto validCol = [&](HighsInt c) { return c >= 0 && c < numCol; };
  for (const auto& pair : pairs) {
    if (validCol(pair.first)) ++adj->colStart[pair.first + 1];
    if (validCol(pair.second)) ++adj->colStart[pair.second + 1];
  }
  for (HighsInt c = 0; c < numCol; ++c)
    adj->colStart[c + 1] += adj->colStart[c];
  adj->colEntry.resize(adj->colStart[numCol]);
  std::vector<HighsInt> fill(adj->colStart.begin(), adj->colStart.end() - 1);
  for (size_t k = 0; k < pairs.size(); ++k) {
    if (validCol(pairs[k].first))
      adj->colEntry[fill[pairs[k].first]++] = (HighsInt)k;
    if (validCol(pairs[k].second))
      adj->colEntry[fill[pairs[k].second]++] = (HighsInt)k;
  }
  // Row pairs: row -> pairs, lam -> pairs, and which columns touch a row
  // that has a pair (so complMarkRowPairsForCol can skip the column walk for
  // the vast majority of columns).
  adj->rp_data = (const void*)row_pairs.data();
  adj->num_row_pairs = row_pairs.size();
  adj->num_row = numRow;
  adj->rowStart.assign(numRow + 1, 0);
  adj->lamStart.assign(numCol + 1, 0);
  adj->colTouchesRowPair.assign(numCol, 0);
  auto validRow = [&](HighsInt r) { return r >= 0 && r < numRow; };
  for (const auto& rp : row_pairs) {
    if (validRow(rp.first)) ++adj->rowStart[rp.first + 1];
    if (validCol(rp.second)) ++adj->lamStart[rp.second + 1];
  }
  for (HighsInt r = 0; r < numRow; ++r) adj->rowStart[r + 1] += adj->rowStart[r];
  for (HighsInt c = 0; c < numCol; ++c) adj->lamStart[c + 1] += adj->lamStart[c];
  adj->rowEntry.resize(adj->rowStart[numRow]);
  adj->lamEntry.resize(adj->lamStart[numCol]);
  {
    std::vector<HighsInt> rfill(adj->rowStart.begin(), adj->rowStart.end() - 1);
    std::vector<HighsInt> lfill(adj->lamStart.begin(), adj->lamStart.end() - 1);
    for (size_t k = 0; k < row_pairs.size(); ++k) {
      if (validRow(row_pairs[k].first))
        adj->rowEntry[rfill[row_pairs[k].first]++] = (HighsInt)k;
      if (validCol(row_pairs[k].second))
        adj->lamEntry[lfill[row_pairs[k].second]++] = (HighsInt)k;
    }
  }
  if (!row_pairs.empty()) {
    const auto& ARstart = mipsolver->mipdata_->ARstart_;
    const auto& ARindex = mipsolver->mipdata_->ARindex_;
    if ((HighsInt)ARstart.size() >= numRow + 1) {
      for (HighsInt r = 0; r < numRow; ++r) {
        if (adj->rowStart[r] == adj->rowStart[r + 1]) continue;
        for (HighsInt k = ARstart[r]; k < ARstart[r + 1]; ++k)
          if (validCol(ARindex[k])) adj->colTouchesRowPair[ARindex[k]] = 1;
      }
    } else {
      // No row-wise matrix yet: be conservative, every column may touch a
      // paired row (the marking then walks the column's rows itself).
      std::fill(adj->colTouchesRowPair.begin(), adj->colTouchesRowPair.end(), 1);
    }
  }
  if (!row_pairs.empty()) {
    const HighsLp* mip = mipsolver->model_;
    const auto& Astart = mip->a_matrix_.start_;
    const auto& Aindex = mip->a_matrix_.index_;
    adj->markStart.assign(numCol + 1, 0);
    auto rowPairs = [&](HighsInt row) {
      return validRow(row) ? adj->rowStart[row + 1] - adj->rowStart[row] : 0;
    };
    for (HighsInt c = 0; c < numCol; ++c) {
      HighsInt n = adj->lamStart[c + 1] - adj->lamStart[c];
      if (adj->colTouchesRowPair[c])
        for (HighsInt k = Astart[c]; k < Astart[c + 1]; ++k)
          n += rowPairs(Aindex[k]);
      adj->markStart[c + 1] = adj->markStart[c] + n;
    }
    adj->markEntry.resize(adj->markStart[numCol]);
    for (HighsInt c = 0; c < numCol; ++c) {
      HighsInt pos = adj->markStart[c];
      for (HighsInt i = adj->lamStart[c]; i < adj->lamStart[c + 1]; ++i)
        adj->markEntry[pos++] = adj->lamEntry[i];
      if (!adj->colTouchesRowPair[c]) continue;
      for (HighsInt k = Astart[c]; k < Astart[c + 1]; ++k) {
        const HighsInt row = Aindex[k];
        if (!validRow(row)) continue;
        for (HighsInt i = adj->rowStart[row]; i < adj->rowStart[row + 1]; ++i)
          adj->markEntry[pos++] = adj->rowEntry[i];
      }
    }
  }
  complAdj_ = std::move(adj);
  complPairDirty_.assign(pairs.size(), 0);
  complDirtyPairs_.clear();
  complInpassHeap_.clear();
  complCursor_ = -1;
  complFullScan_ = true;
  complRowPairDirty_.assign(row_pairs.size(), 0);
  complDirtyRowPairs_.clear();
  complRowInpassHeap_.clear();
  complRowCursor_ = -1;
  complRowFullScan_ = true;
  complMarksLivePos_ = (HighsInt)domchgstack_.size();
}

void HighsDomain::complMarkRowPairsForCol(HighsInt col) {
  if (!complAdj_ || complAdj_->num_row_pairs == 0) return;
  const ComplPairAdjacency& adj = *complAdj_;
  if (col < 0 || col >= adj.num_col) return;
  // the lam pairs of col, then the pairs of every row of col (markEntry)
  for (HighsInt i = adj.markStart[col]; i < adj.markStart[col + 1]; ++i)
    complMarkRowPair(adj.markEntry[i]);
}

void HighsDomain::complMarkRowPairsForRow(HighsInt row) {
  if (!complAdj_ || complAdj_->num_row_pairs == 0) return;
  const ComplPairAdjacency& adj = *complAdj_;
  if (row < 0 || row >= adj.num_row) return;
  for (HighsInt i = adj.rowStart[row]; i < adj.rowStart[row + 1]; ++i)
    complMarkRowPair(adj.rowEntry[i]);
}

bool HighsDomain::propagateComplementarity() {
  const auto& pairs = mipsolver->model_->bilevel_.pairs;
  const auto& row_pairs = mipsolver->model_->bilevel_.row_pairs;
  if (pairs.empty() && row_pairs.empty()) return false;
  if (infeasible_) return false;
  // This call may clear dirty flags (and marks the changes it makes during
  // its sweep, which it may consume again): from here on only entries pushed
  // after it returns are known to have their marks set.
  struct MarksLiveOnExit {
    HighsDomain& d;
    ~MarksLiveOnExit() {
      d.complMarksLivePos_ = (HighsInt)d.domchgstack_.size();
    }
  } marks_live_on_exit{*this};

  // Node-level analogue of HPresolve::complementarityBoundTighten, using the
  // domain's own (node-local) bounds and incrementally maintained row
  // activities as certificates.  Sound in any (sub)domain: the deductions
  // only claim validity relative to this domain's bounds.  If both sides are
  // provably positive, changeBound detects the bound crossing and marks the
  // domain infeasible, pruning the node.
  // Deduction classes, the bit mask of the option bilevel_compl_propagation:
  // 1 = column pairs, 2 = row residual nonbinding -> dual zero,
  // 4 = dual positive -> pin row active.
  // Default 5 (1+4).  With the scale-aware trigger margins below every
  // PAIRWISE combination (masks 3, 5, 6) is sound; mask 7 (all three) still
  // churns -- the three-way cascade exceeds the pairwise margins -- and is
  // not recommended. (mask history + measurements: docs/propagation_hardening.md)
  const int prop_mask = (int)mipsolver->options_mip_->bilevel_compl_propagation;
  if (prop_mask == 0) return false;

  static const bool prop_verbose =
      std::getenv("BEERS_COMPL_PROP_VERBOSE") != nullptr;
  // Atomics: this runs concurrently on the private domain copies of the
  // parallel root probe's workers and the tree workers (TSAN-confirmed race
  // as plain statics).
  static std::atomic<size_t> prop_calls{0}, prop_changes{0};
  const size_t my_call =
      1 + prop_calls.fetch_add(1, std::memory_order_relaxed);
  if (prop_verbose && (my_call <= 20 || my_call % 1000 == 0))
    fprintf(stderr, "[compl-prop] calls=%zu changes=%zu stack=%zu infeas=%d\n",
            my_call, prop_changes.load(std::memory_order_relaxed),
            domchgstack_.size(), (int)infeasible_);

  const double feastol = mipsolver->mipdata_->feastol;
  const HighsInt numCol = mipsolver->numCol();
  bool changed = false;

  if (prop_mask & 1) {
    // Dirty-set filtering: a pure visitation filter over the column pairs.
    // The rules below read only the four member bounds; doChangeBound marks
    // every incident pair on any member-bound mutation, and a visited pair's
    // trigger is false afterwards (or re-firing is a changeBound no-op), so
    // skipping clean pairs cannot skip a firing.  Visitation order matches
    // the unfiltered ascending pass exactly (see complMarkColDirty and the
    // sweep below), keeping domchgstack_ bit-identical.
    complEnsureAdjacency();

    auto processPair = [&](HighsInt pairIdx) {
      const auto& pair = pairs[pairIdx];
      const HighsInt s = pair.first;
      const HighsInt lam = pair.second;
      if (s < 0 || s >= numCol || lam < 0 || lam >= numCol) return;
      // The s side is measured as its residual from the pair's reference
      // bound (see HighsComplementarityPair): residual provably positive
      // means the local domain keeps the column strictly away from that
      // bound; pinning the s side means moving the column's far bound ONTO
      // the reference bound.  bound_val == 0 with lower side reproduces the
      // historic at-zero rules exactly.
      const double bv = pair.bound_val;
      const bool residual_pos = pair.at_upper
                                    ? col_upper_[s] < bv - feastol
                                    : col_lower_[s] > bv + feastol;
      const bool s_unpinned =
          pair.at_upper ? col_lower_[s] < bv : col_upper_[s] > bv;
      if (residual_pos && col_upper_[lam] > 0.0) {
        // s provably away from its reference bound: the dual must be zero.
        if (prop_verbose)
          fprintf(stderr,
                  "[prop-r1] s=%d [%g,%g] bv=%g up=%d -> lam=%d [%g,%g] := 0\n",
                  (int)s, col_lower_[s], col_upper_[s], bv, (int)pair.at_upper,
                  (int)lam, col_lower_[lam], col_upper_[lam]);
        changeBound({0.0, lam, HighsBoundType::kUpper}, Reason::unspecified());
        changed = true;
        prop_changes.fetch_add(1, std::memory_order_relaxed);
      } else if (col_lower_[lam] > feastol && s_unpinned) {
        // dual provably positive: the s side must sit at its reference bound.
        if (prop_verbose)
          fprintf(stderr,
                  "[prop-r2] lam=%d [%g,%g] -> s=%d [%g,%g] pin %s %g up=%d\n",
                  (int)lam, col_lower_[lam], col_upper_[lam], (int)s,
                  col_lower_[s], col_upper_[s],
                  pair.at_upper ? "lb" : "ub", bv, (int)pair.at_upper);
        changeBound({bv, s,
                     pair.at_upper ? HighsBoundType::kLower
                                   : HighsBoundType::kUpper},
                    Reason::unspecified());
        changed = true;
        prop_changes.fetch_add(1, std::memory_order_relaxed);
      }
    };

    if (complFullScan_) {
      // Full pass, identical to the historic loop.  Pre-existing marks are
      // subsumed by the pass; marks generated DURING it (cursor stays -1, so
      // they land on complDirtyPairs_) are consumed as the pass reaches them
      // -- a mark behind the pass position survives for the next call, just
      // as the historic code caught it on its next pass.
      for (HighsInt p : complDirtyPairs_) complPairDirty_[p] = 0;
      complDirtyPairs_.clear();
      const HighsInt numPairs = (HighsInt)pairs.size();
      prop_work_ += numPairs;  // full scan: every pair examined
      prop_pair_work_ += numPairs;
      for (HighsInt k = 0; k < numPairs; ++k) {
        if (infeasible_) return changed;  // keep complFullScan_: rescan later
        complPairDirty_[k] = 0;
        processPair(k);
      }
      complFullScan_ = false;
    } else if (complDirtyPairs_.size() >= pairs.size() / 8) {
      // Dense flag sweep for high dirty fractions (mass-propagation rounds):
      // the heap sweep below costs O(D log D) with cache-hostile sifts and
      // loses to a plain O(#pairs) flag walk once D is a sizable fraction of
      // the pairs (measured 3x slower on eilA101-2's root rounds).  Same
      // visitation semantics: ascending index over flagged pairs; cursor
      // stays -1, so in-sweep marks land on complDirtyPairs_ -- one at an
      // index still ahead keeps its flag until this sweep reaches it (its
      // list entry goes stale), one at or behind the position stays flagged
      // for the next call, exactly like the full scan handles its marks.
      const HighsInt numPairs = (HighsInt)pairs.size();
      prop_work_ += numPairs;  // flag sweep: every pair's flag examined
      prop_pair_work_ += numPairs;
      for (HighsInt k = 0; k < numPairs; ++k) {
        if (!complPairDirty_[k]) continue;
        // On infeasibility everything still flagged is already on the list
        // (pre-sweep entries and in-sweep marks alike), so just stop.
        if (infeasible_) return changed;
        complPairDirty_[k] = 0;
        processPair(k);
      }
      // Compact: drop entries whose flag was consumed by this sweep.
      complDirtyPairs_.erase(
          std::remove_if(complDirtyPairs_.begin(), complDirtyPairs_.end(),
                         [&](HighsInt p) { return !complPairDirty_[p]; }),
          complDirtyPairs_.end());
    } else {
      // Incremental sweep in ascending pair index.  Marks made during the
      // sweep with index > cursor join it via the min-heap (the historic
      // pass would still reach them); marks at or behind the cursor wait on
      // complDirtyPairs_ for the next call (the historic pass had already
      // passed them, catching them one propagate round later).
      std::vector<HighsInt>& work = complInpassHeap_;  // empty between calls
      assert(work.empty());
      work.swap(complDirtyPairs_);
      prop_work_ += (int64_t)work.size();  // dirty pass: listed pairs only
      prop_pair_work_ += (int64_t)work.size();
      std::make_heap(work.begin(), work.end(), std::greater<HighsInt>());
      while (!work.empty()) {
        if (infeasible_) {
          // Salvage: everything still flagged stays queued for later calls.
          complDirtyPairs_.insert(complDirtyPairs_.end(), work.begin(),
                                  work.end());
          work.clear();
          complCursor_ = -1;
          return changed;
        }
        std::pop_heap(work.begin(), work.end(), std::greater<HighsInt>());
        const HighsInt k = work.back();
        work.pop_back();
        if (!complPairDirty_[k]) continue;  // duplicate entry
        complPairDirty_[k] = 0;
        complCursor_ = k;
        processPair(k);
        complCursor_ = -1;
      }
    }
  }

  // Row pairs (2026-09-15): dirty-set filtered like the column pairs.  A row
  // pair's rules read the row's activity bounds, lam's bounds and the row's
  // own bounds; doChangeBound marks the pairs of every row a changed column
  // appears in plus the pairs where the column is lam, doChangeRowBound marks
  // the row's pairs, so a clean pair's trigger cannot have become true.
  // Visitation order matches the historic ascending loop (same cursor /
  // heap scheme as above).  BEERS_COMPL_ROWDIRTY_CHECK=1 re-runs the full scan
  // after the filtered pass and reports any firing the filter missed.
  if ((prop_mask & 6) && !row_pairs.empty()) {
    static const bool rowdirty_check =
        std::getenv("BEERS_COMPL_ROWDIRTY_CHECK") != nullptr;
    complEnsureAdjacency();
    size_t row_fires = 0;
    auto processRowPair = [&](HighsInt k) {
      const auto& pair = row_pairs[k];

    if (infeasible_) return;
    const HighsInt row = pair.first;
    const HighsInt lam = pair.second;
    if (row < 0 || row >= (HighsInt)row_upper_.size() || lam < 0 ||
        lam >= numCol)
      return;
    // The pair's stored side and reference bound replace the historic
    // bound-structure reading (<= -> upper, >= -> lower, ranged skipped):
    // residual = at_upper ? bound_val - activity : activity - bound_val.
    const double bv = pair.bound_val;
    // Resolved when the node has pinned the row active AT this pair's
    // reference bound (the opposite-side bound moved to bound_val) -- the
    // per-pair form of the old "node interval collapsed" test, which they
    // coincide with while rows are one-sided.
    if (pair.at_upper ? row_lower_[row] >= bv - feastol
                      : row_upper_[row] <= bv + feastol)
      return;
    const double s_sign = pair.at_upper ? 1.0 : -1.0;

    // Residual provably positive (the row can never bind under the current
    // bounds): the dual must be zero.  CONTRACT: the certificate margin is
    // scale-aware -- activity bounds accumulate tolerance-level errors
    // amplified by the row coefficients, and a bare feastol margin chains
    // with the column-pair deduction into excluding every eps-complementary
    // optimum; require the margin to dominate 10x the row inf-norm times
    // feastol.  The inf-norm reuses the precomputed maxAbsRowCoef (same
    // value by construction; no per-call row rescan), keeping the
    // max(1.0, .) floor. (incident + measurements: docs/propagation_hardening.md)
    const auto& maxAbsRowCoef = mipsolver->mipdata_->maxAbsRowCoef;
    const double row_scale = row < (HighsInt)maxAbsRowCoef.size()
                                 ? std::max(1.0, maxAbsRowCoef[row])
                                 : 1.0;

    // Dynamism guard (propagation_hardening.md item 4): the margin above
    // scales with the row's LARGEST coefficient, but a row that mixes a
    // huge and a tiny coefficient (the shape of a big-M row) can still lose
    // precision when its activity is summed, independent of how generous
    // that margin is.  Refuse the certificate on such rows rather than trust
    // it. Uses the precomputed min/max (no row rescan).
    constexpr double max_dynamism = 1e8;
    const auto& minAbsRowCoef = mipsolver->mipdata_->minAbsRowCoef;
    if (row < (HighsInt)minAbsRowCoef.size() && minAbsRowCoef[row] > 0.0 &&
        maxAbsRowCoef[row] > minAbsRowCoef[row] * max_dynamism)
      return;

    const double margin = feastol * std::max(1.0, 10.0 * row_scale);
    const bool nonbinding = s_sign > 0
                                ? getMaxActivity(row) < bv - margin
                                : getMinActivity(row) > bv + margin;
    if (nonbinding) {
      if ((prop_mask & 2) && col_upper_[lam] > 0.0) {
        changeBound({0.0, lam, HighsBoundType::kUpper}, Reason::unspecified());
        changed = true;
        ++row_fires;
      }
      return;
    }

    // Dual provably positive: the row must bind; pin it active exactly like
    // the primal-tight child of row-active branching.  CONTRACT: the trigger
    // margin is scale-aware like the nonbinding certificate above (a
    // bare-feastol trigger re-created the no-incumbent cascade); the pair's
    // own row bounds the dual column's inf-norm, so reuse row_scale rather
    // than rescanning rows.
    // (incident + perf measurements: docs/propagation_hardening.md)
    const double lam_scale = row_scale;
    if ((prop_mask & 4) &&
        col_lower_[lam] > feastol * std::max(1.0, 10.0 * lam_scale)) {
      const HighsDomainChange rowChg =
          s_sign > 0
              ? HighsDomainChange{bv, row, HighsBoundType::kLower, true}
              : HighsDomainChange{bv, row, HighsBoundType::kUpper, true};
      changeBound(rowChg, Reason::unspecified());
      changed = true;
        ++row_fires;
    }
      };
    const HighsInt numRowPairs = (HighsInt)row_pairs.size();
    if (complRowFullScan_) {
      for (HighsInt p : complDirtyRowPairs_) complRowPairDirty_[p] = 0;
      complDirtyRowPairs_.clear();
      prop_work_ += numRowPairs;
      prop_pair_work_ += numRowPairs;
      for (HighsInt k = 0; k < numRowPairs; ++k) {
        if (infeasible_) return changed;  // keep complRowFullScan_
        complRowPairDirty_[k] = 0;
        processRowPair(k);
      }
      complRowFullScan_ = false;
    } else if (complDirtyRowPairs_.size() >= (size_t)numRowPairs / 8) {
      prop_work_ += numRowPairs;
      prop_pair_work_ += numRowPairs;
      for (HighsInt k = 0; k < numRowPairs; ++k) {
        if (!complRowPairDirty_[k]) continue;
        if (infeasible_) return changed;
        complRowPairDirty_[k] = 0;
        processRowPair(k);
      }
      complDirtyRowPairs_.erase(
          std::remove_if(complDirtyRowPairs_.begin(), complDirtyRowPairs_.end(),
                         [&](HighsInt p) { return !complRowPairDirty_[p]; }),
          complDirtyRowPairs_.end());
    } else {
      std::vector<HighsInt>& work = complRowInpassHeap_;
      assert(work.empty());
      work.swap(complDirtyRowPairs_);
      prop_work_ += (int64_t)work.size();
      prop_pair_work_ += (int64_t)work.size();
      std::make_heap(work.begin(), work.end(), std::greater<HighsInt>());
      while (!work.empty()) {
        if (infeasible_) {
          complDirtyRowPairs_.insert(complDirtyRowPairs_.end(), work.begin(),
                                     work.end());
          work.clear();
          complRowCursor_ = -1;
          return changed;
        }
        std::pop_heap(work.begin(), work.end(), std::greater<HighsInt>());
        const HighsInt k = work.back();
        work.pop_back();
        if (!complRowPairDirty_[k]) continue;
        complRowPairDirty_[k] = 0;
        complRowCursor_ = k;
        processRowPair(k);
        complRowCursor_ = -1;
      }
    }
    if (rowdirty_check && !infeasible_) {
      // Verification: the filter claims every pair with a true trigger was
      // visited.  Re-run the unfiltered scan; any firing now is a miss.
      const size_t fires_before = row_fires;
      for (HighsInt k = 0; k < numRowPairs && !infeasible_; ++k)
        processRowPair(k);
      static std::atomic<size_t> missed{0}, checks{0};
      checks.fetch_add(1, std::memory_order_relaxed);
      if (row_fires > fires_before) {
        const size_t m = missed.fetch_add(row_fires - fires_before,
                                          std::memory_order_relaxed) +
                         (row_fires - fires_before);
        fprintf(stderr,
                "[rowdirty-check] MISSED %zu row-pair firing(s) (total %zu "
                "over %zu checks)\n",
                row_fires - fires_before, m,
                checks.load(std::memory_order_relaxed));
      }
    }
  }

  return changed;
}

double HighsDomain::getColLowerPos(HighsInt col, HighsInt stackpos,
                                   HighsInt& pos) const {
  double lb = col_lower_[col];
  pos = colLowerPos_[col];
  while (pos > stackpos || (pos != -1 && prevboundval_[pos].first == lb)) {
    lb = prevboundval_[pos].first;
    pos = prevboundval_[pos].second;
  }
  return lb;
}

double HighsDomain::getColUpperPos(HighsInt col, HighsInt stackpos,
                                   HighsInt& pos) const {
  double ub = col_upper_[col];
  pos = colUpperPos_[col];
  while (pos > stackpos || (pos != -1 && prevboundval_[pos].first == ub)) {
    ub = prevboundval_[pos].first;
    pos = prevboundval_[pos].second;
  }
  return ub;
}

void HighsDomain::conflictAnalysis(HighsConflictPool& conflictPool,
                                   HighsDomain& globaldom,
                                   HighsPseudocost& pseudocost) {
  // Complementarity branchings are disjunctions over PAIRS of variables
  // (ub(s)=0 OR ub(lambda)=0); the conflict machinery assumes the negation of
  // a branching bound is the complementary bound of the SAME variable, which
  // does not hold here -- derived conflicts can cut off feasible regions.
  if (!mipsolver->model_->bilevel_.pairs.empty() ||
      !mipsolver->model_->bilevel_.row_pairs.empty())
    return;

  if (&globaldom == this) return;
  if (globaldom.infeasible() || !infeasible_) return;
  if (stackHasRowChange()) return;

  // Not sure how this should be modified for the workers.
  globaldom.propagate();
  if (globaldom.infeasible()) return;

  ConflictSet conflictSet(*this, globaldom);

  conflictSet.conflictAnalysis(conflictPool, pseudocost);
}

void HighsDomain::conflictAnalysis(const HighsInt* proofinds,
                                   const double* proofvals, HighsInt prooflen,
                                   double proofrhs,
                                   HighsConflictPool& conflictPool,
                                   HighsDomain& globaldom,
                                   HighsPseudocost& pseudocost) {
  // Complementarity branchings are disjunctions over PAIRS of variables
  // (ub(s)=0 OR ub(lambda)=0); the conflict machinery assumes the negation of
  // a branching bound is the complementary bound of the SAME variable, which
  // does not hold here -- derived conflicts can cut off feasible regions.
  if (!mipsolver->model_->bilevel_.pairs.empty() ||
      !mipsolver->model_->bilevel_.row_pairs.empty())
    return;

  if (&globaldom == this) return;

  if (globaldom.infeasible()) return;
  if (stackHasRowChange()) return;

  globaldom.propagate();
  if (globaldom.infeasible()) return;

  ConflictSet conflictSet(*this, globaldom);
  conflictSet.conflictAnalysis(proofinds, proofvals, prooflen, proofrhs,
                               conflictPool, pseudocost);
}

void HighsDomain::conflictAnalyzeReconvergence(
    const HighsDomainChange& domchg, const HighsInt* proofinds,
    const double* proofvals, HighsInt prooflen, double proofrhs,
    HighsConflictPool& conflictPool, HighsDomain& globaldom,
    HighsPseudocost& pseudocost) {
  // Complementarity branchings are disjunctions over PAIRS of variables
  // (ub(s)=0 OR ub(lambda)=0); the conflict machinery assumes the negation of
  // a branching bound is the complementary bound of the SAME variable, which
  // does not hold here -- derived conflicts can cut off feasible regions.
  if (!mipsolver->model_->bilevel_.pairs.empty() ||
      !mipsolver->model_->bilevel_.row_pairs.empty())
    return;

  if (&globaldom == this) return;

  if (globaldom.infeasible()) return;

  globaldom.propagate();
  if (globaldom.infeasible()) return;

  ConflictSet conflictSet(*this, globaldom);

  HighsInt ninfmin;
  HighsCDouble activitymin;
  globaldom.computeMinActivity(0, prooflen, proofinds, proofvals, ninfmin,
                               activitymin);
  if (ninfmin != 0) return;

  if (!conflictSet.explainBoundChangeLeq(
          conflictSet.reconvergenceFrontier,
          ConflictSet::LocalDomChg{HighsInt(domchgstack_.size()), domchg},
          proofinds, proofvals, prooflen, proofrhs, double(activitymin)))
    return;

  if (10 * conflictSet.resolvedDomainChanges.size() >
      1000 + 3 * mipsolver->mipdata_->integral_cols.size())
    return;

  conflictSet.reconvergenceFrontier.insert(
      conflictSet.resolvedDomainChanges.begin(),
      conflictSet.resolvedDomainChanges.end());

  HighsInt depth = branchPos_.size();

  while (depth > 0) {
    HighsInt branchPos = branchPos_[depth - 1];
    if (domchgstack_[branchPos].boundval != prevboundval_[branchPos].first)
      break;

    --depth;
  }

  conflictSet.resolveDepth(conflictSet.reconvergenceFrontier, depth, 0,
                           pseudocost);
  conflictPool.addReconvergenceCut(*this, conflictSet.reconvergenceFrontier,
                                   domchg);
}

void HighsDomain::tightenCoefficients(HighsInt* inds, double* vals,
                                      HighsInt len, double& rhs) const {
  HighsCDouble maxactivity = 0;

  for (HighsInt i = 0; i != len; ++i) {
    if (vals[i] > 0) {
      if (col_upper_[inds[i]] == kHighsInf) return;

      maxactivity += static_cast<HighsCDouble>(col_upper_[inds[i]]) * vals[i];
    } else {
      if (col_lower_[inds[i]] == -kHighsInf) return;

      maxactivity += static_cast<HighsCDouble>(col_lower_[inds[i]]) * vals[i];
    }
  }

  HighsCDouble maxabscoef = maxactivity - rhs;
  if (maxabscoef > mipsolver->mipdata_->feastol) {
    HighsCDouble upper = rhs;
    HighsInt tightened = 0;
    for (HighsInt i = 0; i != len; ++i) {
      if (mipsolver->isColContinuous(inds[i])) continue;
      if (vals[i] > maxabscoef) {
        HighsCDouble delta = vals[i] - maxabscoef;
        upper -= delta * col_upper_[inds[i]];
        vals[i] = double(maxabscoef);
        ++tightened;
      } else if (vals[i] < -maxabscoef) {
        HighsCDouble delta = -vals[i] - maxabscoef;
        upper += delta * col_lower_[inds[i]];
        vals[i] = -double(maxabscoef);
        ++tightened;
      }
    }

    if (tightened != 0) {
      // printf("tightened %" HIGHSINT_FORMAT " coefficients, rhs changed from
      // %g to %g\n",
      //       tightened, rhs, double(upper));
      rhs = double(upper);
    }
  }
}

double HighsDomain::getMinCutActivity(const HighsCutPool& cutpool,
                                      HighsInt cut) const {
  for (auto& cutpoolprop : cutpoolpropagation) {
    if (cutpoolprop.cutpool == &cutpool) {
      // assert((cutpoolprop.propagatecutflags_[cut] & 2) == 0);

      return cut < (HighsInt)cutpoolprop.propagatecutflags_.size() &&
                     (cutpoolprop.propagatecutflags_[cut] & 2) == 0 &&
                     cutpoolprop.activitycutsinf_[cut] == 0
                 ? double(cutpoolprop.activitycuts_[cut])
                 : -kHighsInf;
    }
  }

  return -kHighsInf;
}

bool HighsDomain::isFixing(const HighsDomainChange& domchg) const {
  double otherbound = domchg.boundtype == HighsBoundType::kUpper
                          ? col_lower_[domchg.column]
                          : col_upper_[domchg.column];
  return std::fabs(domchg.boundval - otherbound) <=
         mipsolver->mipdata_->epsilon;
}

HighsDomainChange HighsDomain::flip(const HighsDomainChange& domchg) const {
  if (domchg.boundtype == HighsBoundType::kLower) {
    HighsDomainChange flipped{domchg.boundval - mipsolver->mipdata_->feastol,
                              domchg.column, HighsBoundType::kUpper};
    if (mipsolver->isColIntegral(domchg.column))
      flipped.boundval = std::floor(flipped.boundval);
    return flipped;
  } else {
    HighsDomainChange flipped{domchg.boundval + mipsolver->mipdata_->feastol,
                              domchg.column, HighsBoundType::kLower};
    if (mipsolver->isColIntegral(domchg.column))
      flipped.boundval = std::ceil(flipped.boundval);
    return flipped;
  }
}

double HighsDomain::feastol() const { return mipsolver->mipdata_->feastol; }

void HighsDomain::debugCheckStoredConflict(
    const HighsDomainChange* entries, HighsInt len,
    HighsInt numUnweakenedLeading) const {
  mipsolver->mipdata_->debugSolution.checkStoredConflict(entries, len,
                                                        numUnweakenedLeading);
}

HighsDomain::ConflictSet::ConflictSet(HighsDomain& localdom_,
                                      const HighsDomain& globaldom_)
    : localdom(localdom_),
      globaldom(globaldom_),
      reasonSideFrontier(),
      reconvergenceFrontier(),
      resolveQueue(),
      resolvedDomainChanges() {}

static inline double computePrio(double val, double bound, double globalbound,
                                 int64_t numnodes) {
  return std::fabs(val * (bound - globalbound) *
                   static_cast<double>(1 + numnodes));
}

bool HighsDomain::ConflictSet::explainBoundChangeGeq(
    const std::set<LocalDomChg>& currentFrontier, const LocalDomChg& domchg,
    const HighsInt* inds, const double* vals, HighsInt len, double rhs,
    double maxAct) {
  if (maxAct == kHighsInf || std::abs(maxAct) > kHighsInvMacheps) return false;

  // get the coefficient value of the column for which we want to explain
  // the bound change
  double domchgVal = 0;

  resolveBuffer.reserve(len);
  resolveBuffer.clear();
  const auto& nodequeue = localdom.mipsolver->mipdata_->nodequeue;
  HighsCDouble M = maxAct;
  for (HighsInt i = 0; i < len; ++i) {
    HighsInt col = inds[i];

    if (col == domchg.domchg.column) {
      domchgVal = vals[i];
      continue;
    }

    ResolveCandidate cand;
    cand.valuePos = i;

    if (vals[i] > 0) {
      double ub = localdom.getColUpperPos(col, domchg.pos, cand.boundPos);
      if (globaldom.col_upper_[col] <= ub || cand.boundPos == -1) continue;
      auto it =
          currentFrontier.find(LocalDomChg{cand.boundPos, HighsDomainChange()});
      if (it != currentFrontier.end()) {
        cand.baseBound = it->domchg.boundval;
        if (cand.baseBound != globaldom.col_upper_[col])
          M += vals[i] * (static_cast<HighsCDouble>(cand.baseBound) -
                          globaldom.col_upper_[col]);
        if (cand.baseBound <= ub) continue;
      } else
        cand.baseBound = globaldom.col_upper_[col];

      cand.delta = vals[i] * (ub - cand.baseBound);
      cand.prio = computePrio(vals[i], ub, globaldom.col_upper_[col],
                              nodequeue.numNodesDown(col));
    } else {
      double lb = localdom.getColLowerPos(col, domchg.pos, cand.boundPos);
      if (globaldom.col_lower_[col] >= lb || cand.boundPos == -1) continue;
      auto it =
          currentFrontier.find(LocalDomChg{cand.boundPos, HighsDomainChange()});

      if (it != currentFrontier.end()) {
        cand.baseBound = it->domchg.boundval;
        if (cand.baseBound != globaldom.col_lower_[col])
          M += vals[i] * (static_cast<HighsCDouble>(cand.baseBound) -
                          globaldom.col_lower_[col]);
        if (cand.baseBound >= lb) continue;
      } else
        cand.baseBound = globaldom.col_lower_[col];

      cand.delta = vals[i] * (lb - cand.baseBound);
      cand.prio = computePrio(vals[i], lb, globaldom.col_lower_[col],
                              nodequeue.numNodesUp(col));
    }

    resolveBuffer.push_back(cand);
  }

  if (domchgVal == 0) return false;

  pdqsort(resolveBuffer.begin(), resolveBuffer.end());

  // to explain the bound change we start from the bound constraint,
  // multiply it by the columns coefficient in the constraint. Then the
  // bound constraint is a0 * x0 >= b0 and the constraint
  // a0 * x0 + \sum ai * xi >= b. Let the max activity of \sum ai xi be M,
  // then the constraint yields the bound a0 * x0 >= b - M. If M is
  // sufficiently small the bound constraint is implied. Therefore we
  // decrease M by updating it with the stronger local bounds until
  // M <= b - b0 holds.
  double b0 = domchg.domchg.boundval;
  if (!localdom.mipsolver->isColContinuous(domchg.domchg.column)) {
    // in case of an integral variable the bound was rounded and can be
    // relaxed by 1-feastol. We use 1 - 10 * feastol for numerical safety.
    if (domchg.domchg.boundtype == HighsBoundType::kLower)
      b0 -= (1.0 - 10 * localdom.mipsolver->mipdata_->feastol);
    else
      b0 += (1.0 - 10 * localdom.mipsolver->mipdata_->feastol);
  } else {
    // for a continuous variable we relax the bound by epsilon to
    // accommodate for tiny rounding errors
    if (domchg.domchg.boundtype == HighsBoundType::kLower)
      b0 -= localdom.mipsolver->mipdata_->epsilon;
    else
      b0 += localdom.mipsolver->mipdata_->epsilon;
  }

  // now multiply the bound constraint with the coefficient value in the
  // constraint to obtain b0
  b0 *= domchgVal;

  // compute the lower bound of M that is necessary
  double Mupper = rhs - b0;

  // M is the current residual activity initially
  if (domchgVal < 0)
    M -= static_cast<HighsCDouble>(domchgVal) *
         globaldom.col_lower_[domchg.domchg.column];
  else
    M -= static_cast<HighsCDouble>(domchgVal) *
         globaldom.col_upper_[domchg.domchg.column];

  return resolveLinearGeq(M, Mupper, vals);
}

bool HighsDomain::ConflictSet::explainBoundChangeLeq(
    const std::set<LocalDomChg>& currentFrontier, const LocalDomChg& domchg,
    const HighsInt* inds, const double* vals, HighsInt len, double rhs,
    double minAct) {
  if (minAct == -kHighsInf || std::abs(minAct) > kHighsInvMacheps) return false;
  // get the coefficient value of the column for which we want to explain
  // the bound change
  double domchgVal = 0;

  resolveBuffer.reserve(len);
  resolveBuffer.clear();
  const auto& nodequeue = localdom.mipsolver->mipdata_->nodequeue;
  HighsCDouble M = minAct;
  for (HighsInt i = 0; i < len; ++i) {
    HighsInt col = inds[i];

    if (col == domchg.domchg.column) {
      domchgVal = vals[i];
      continue;
    }

    ResolveCandidate cand;
    cand.valuePos = i;

    if (vals[i] > 0) {
      double lb = localdom.getColLowerPos(col, domchg.pos, cand.boundPos);
      if (globaldom.col_lower_[col] >= lb || cand.boundPos == -1) continue;
      auto it =
          currentFrontier.find(LocalDomChg{cand.boundPos, HighsDomainChange()});

      if (it != currentFrontier.end()) {
        cand.baseBound = it->domchg.boundval;
        if (cand.baseBound != globaldom.col_lower_[col])
          M += vals[i] * (static_cast<HighsCDouble>(cand.baseBound) -
                          globaldom.col_lower_[col]);
        if (cand.baseBound >= lb) continue;
      } else
        cand.baseBound = globaldom.col_lower_[col];

      cand.delta = vals[i] * (lb - cand.baseBound);
      cand.prio = computePrio(vals[i], lb, globaldom.col_lower_[col],
                              nodequeue.numNodesUp(col));
    } else {
      double ub = localdom.getColUpperPos(col, domchg.pos, cand.boundPos);
      if (globaldom.col_upper_[col] <= ub || cand.boundPos == -1) continue;
      auto it =
          currentFrontier.find(LocalDomChg{cand.boundPos, HighsDomainChange()});
      if (it != currentFrontier.end()) {
        cand.baseBound = it->domchg.boundval;
        if (cand.baseBound != globaldom.col_upper_[col])
          M += vals[i] * (static_cast<HighsCDouble>(cand.baseBound) -
                          globaldom.col_upper_[col]);
        if (cand.baseBound <= ub) continue;
      } else
        cand.baseBound = globaldom.col_upper_[col];

      cand.delta = vals[i] * (ub - cand.baseBound);
      cand.prio = computePrio(vals[i], ub, globaldom.col_upper_[col],
                              nodequeue.numNodesDown(col));
    }

    resolveBuffer.push_back(cand);
  }

  if (domchgVal == 0) return false;

  pdqsort(resolveBuffer.begin(), resolveBuffer.end());

  assert(domchgVal != 0);

  // to explain the bound change we start from the bound constraint,
  // multiply it by the columns coefficient in the constraint. Then the
  // bound constraint is a0 * x0 <= b0 and the constraint
  // a0 * x0 + \sum ai * xi <= b. Let the min activity of \sum ai xi be M,
  // then the constraint yields the bound a0 * x0 <= b - M. If M is
  // sufficiently large the bound constraint is implied. Therefore we
  // increase M by updating it with the stronger local bounds until
  // M >= b - b0 holds.
  double b0 = domchg.domchg.boundval;
  if (!localdom.mipsolver->isColContinuous(domchg.domchg.column)) {
    // in case of an integral variable the bound was rounded and can be
    // relaxed by 1-feastol. We use 1 - 10 * feastol for numerical safety
    if (domchg.domchg.boundtype == HighsBoundType::kLower)
      b0 -= (1.0 - 10 * localdom.mipsolver->mipdata_->feastol);
    else
      b0 += (1.0 - 10 * localdom.mipsolver->mipdata_->feastol);
  } else {
    // for a continuous variable we relax the bound by epsilon to
    // accommodate for tiny rounding errors
    if (domchg.domchg.boundtype == HighsBoundType::kLower)
      b0 -= localdom.mipsolver->mipdata_->epsilon;
    else
      b0 += localdom.mipsolver->mipdata_->epsilon;
  }

  // now multiply the bound constraint with the coefficient value in the
  // constraint to obtain b0
  b0 *= domchgVal;

  // compute the lower bound of M that is necessary
  double Mlower = rhs - b0;

  // M is the global residual activity initially
  if (domchgVal < 0)
    M -= static_cast<HighsCDouble>(domchgVal) *
         globaldom.col_upper_[domchg.domchg.column];
  else
    M -= static_cast<HighsCDouble>(domchgVal) *
         globaldom.col_lower_[domchg.domchg.column];

  return resolveLinearLeq(M, Mlower, vals);
}

bool HighsDomain::ConflictSet::resolveLinearGeq(HighsCDouble M, double Mupper,
                                                const double* vals) {
  resolvedDomainChanges.clear();
  double covered = double(M - Mupper);
  if (covered > 0) {
    for (const auto& reasonDomchg : resolveBuffer) {
      LocalDomChg locdomchg;
      locdomchg.pos = reasonDomchg.boundPos;
      locdomchg.domchg = localdom.domchgstack_[reasonDomchg.boundPos];
      M += reasonDomchg.delta;
      resolvedDomainChanges.push_back(locdomchg);
      assert(resolvedDomainChanges.back().pos >= 0);
      assert(resolvedDomainChanges.back().pos <
             (HighsInt)localdom.domchgstack_.size());
      covered = double(M - Mupper);
      if (covered <= 0) break;
    }

    if (covered > 0) return false;

    if (covered < -localdom.feastol()) {
      // there is room for relaxing bounds / dropping unneeded bound changes
      // from the explanation
      // HighsInt numRelaxed = 0;
      // HighsInt numDropped = 0;
      for (HighsInt k = resolvedDomainChanges.size() - 1; k >= 0; --k) {
        ResolveCandidate& reasonDomchg = resolveBuffer[k];
        LocalDomChg& locdomchg = resolvedDomainChanges[k];
        HighsInt i = reasonDomchg.valuePos;
        HighsInt col = locdomchg.domchg.column;
        if (locdomchg.domchg.boundtype == HighsBoundType::kLower) {
          double lb = locdomchg.domchg.boundval;
          double glb = reasonDomchg.baseBound;
          double relaxLb =
              double(((Mupper - (M - reasonDomchg.delta)) / vals[i]) + glb);
          if (!localdom.mipsolver->isColContinuous(col))
            relaxLb = std::ceil(relaxLb);

          if (relaxLb - lb >= -localdom.feastol()) continue;

          locdomchg.domchg.boundval = relaxLb;

          // only drop if the explanation stays valid without this entry
          if (relaxLb - glb <= localdom.mipsolver->mipdata_->epsilon &&
              M - reasonDomchg.delta - Mupper <= localdom.feastol()) {
            // domain change can be fully removed from conflict
            HighsInt last = resolvedDomainChanges.size() - 1;
            std::swap(resolvedDomainChanges[last], resolvedDomainChanges[k]);
            resolvedDomainChanges.resize(last);

            M -= reasonDomchg.delta;
            // ++numDropped;
          } else {
            if (!localdom.walkBoundChain(locdomchg.pos, relaxLb, HighsInt{1}))
              return false;

            // bound can be relaxed
            M += vals[i] * (static_cast<HighsCDouble>(relaxLb) - lb);
            // ++numRelaxed;
          }

          covered = double(M - Mupper);
          if (covered >= -localdom.feastol()) break;
        } else {
          double ub = locdomchg.domchg.boundval;
          double gub = reasonDomchg.baseBound;
          double relaxUb =
              double(((Mupper - (M - reasonDomchg.delta)) / vals[i]) + gub);
          if (!localdom.mipsolver->isColContinuous(col))
            relaxUb = std::floor(relaxUb);

          if (relaxUb - ub <= localdom.feastol()) continue;

          locdomchg.domchg.boundval = relaxUb;

          // only drop if the explanation stays valid without this entry
          if (relaxUb - gub >= -localdom.mipsolver->mipdata_->epsilon &&
              M - reasonDomchg.delta - Mupper <= localdom.feastol()) {
            // domain change can be fully removed from conflict
            HighsInt last = resolvedDomainChanges.size() - 1;
            std::swap(resolvedDomainChanges[last], resolvedDomainChanges[k]);
            resolvedDomainChanges.resize(last);

            M -= reasonDomchg.delta;
            // ++numDropped;
          } else {
            // bound can be relaxed
            if (!localdom.walkBoundChain(locdomchg.pos, relaxUb, HighsInt{-1}))
              return false;

            M += vals[i] * (static_cast<HighsCDouble>(relaxUb) - ub);
            // ++numRelaxed;
          }

          covered = double(M - Mupper);
          if (covered >= -localdom.feastol()) break;
        }
      }

      // if (numRelaxed + numDropped)
      //   printf("relaxed %d and dropped %d of %d resolved domain changes\n",
      //          (int)numRelaxed, (int)numDropped,
      //          (int)resolvedDomainChanges.size());

      assert(covered <= localdom.mipsolver->mipdata_->feastol);
    }
  }

  return true;
}

bool HighsDomain::ConflictSet::resolveLinearLeq(HighsCDouble M, double Mlower,
                                                const double* vals) {
  resolvedDomainChanges.clear();
  double covered = double(M - Mlower);
  if (covered < 0) {
    for (const auto& reasonDomchg : resolveBuffer) {
      LocalDomChg locdomchg;
      locdomchg.pos = reasonDomchg.boundPos;
      locdomchg.domchg = localdom.domchgstack_[reasonDomchg.boundPos];
      M += reasonDomchg.delta;
      resolvedDomainChanges.push_back(locdomchg);
      assert(resolvedDomainChanges.back().pos >= 0);
      assert(resolvedDomainChanges.back().pos <
             (HighsInt)localdom.domchgstack_.size());
      covered = double(M - Mlower);
      if (covered >= 0) break;
    }

    if (covered < 0) {
      // printf("local bounds reach only value of %.12g, need at least
      // %.12g\n",
      //        M, Mlower);
      return false;
    }

    if (covered > localdom.feastol()) {
      // there is room for relaxing bounds / dropping unneeded bound changes
      // from the explanation
      // HighsInt numRelaxed = 0;
      // HighsInt numDropped = 0;
      for (HighsInt k = resolvedDomainChanges.size() - 1; k >= 0; --k) {
        ResolveCandidate& reasonDomchg = resolveBuffer[k];
        LocalDomChg& locdomchg = resolvedDomainChanges[k];
        HighsInt i = reasonDomchg.valuePos;
        HighsInt col = locdomchg.domchg.column;
        if (locdomchg.domchg.boundtype == HighsBoundType::kLower) {
          double lb = locdomchg.domchg.boundval;
          double glb = reasonDomchg.baseBound;
          double relaxLb =
              double(((Mlower - (M - reasonDomchg.delta)) / vals[i]) + glb);
          if (!localdom.mipsolver->isColContinuous(col))
            relaxLb = std::ceil(relaxLb);

          if (relaxLb - lb >= -localdom.feastol()) continue;

          locdomchg.domchg.boundval = relaxLb;

          // only drop if the explanation stays valid without this entry
          if (relaxLb - glb <= localdom.mipsolver->mipdata_->epsilon &&
              M - reasonDomchg.delta - Mlower >= -localdom.feastol()) {
            // domain change can be fully removed from conflict
            HighsInt last = resolvedDomainChanges.size() - 1;
            std::swap(resolvedDomainChanges[last], resolvedDomainChanges[k]);
            resolvedDomainChanges.resize(last);

            M -= reasonDomchg.delta;
            // ++numDropped;
          } else {
            // bound can be relaxed
            if (!localdom.walkBoundChain(locdomchg.pos, relaxLb, HighsInt{1}))
              return false;

            M += vals[i] * (static_cast<HighsCDouble>(relaxLb) - lb);
            // ++numRelaxed;
          }

          covered = double(M - Mlower);
          if (covered <= localdom.feastol()) break;
        } else {
          double ub = locdomchg.domchg.boundval;
          double gub = reasonDomchg.baseBound;
          double relaxUb =
              double(((Mlower - (M - reasonDomchg.delta)) / vals[i]) + gub);
          if (!localdom.mipsolver->isColContinuous(col))
            relaxUb = std::floor(relaxUb);

          if (relaxUb - ub <= localdom.feastol()) continue;

          locdomchg.domchg.boundval = relaxUb;

          // only drop if the explanation stays valid without this entry
          if (relaxUb - gub >= -localdom.mipsolver->mipdata_->epsilon &&
              M - reasonDomchg.delta - Mlower >= -localdom.feastol()) {
            // domain change can be fully removed from conflict
            HighsInt last = resolvedDomainChanges.size() - 1;
            std::swap(resolvedDomainChanges[last], resolvedDomainChanges[k]);
            resolvedDomainChanges.resize(last);

            M -= reasonDomchg.delta;
            // ++numDropped;
          } else {
            // bound can be relaxed
            if (!localdom.walkBoundChain(locdomchg.pos, relaxUb, HighsInt{-1}))
              return false;

            M += vals[i] * (static_cast<HighsCDouble>(relaxUb) - ub);
            // ++numRelaxed;
          }

          covered = double(M - Mlower);
          if (covered <= localdom.feastol()) break;
        }
      }

      // if (numRelaxed + numDropped)
      //   printf("relaxed %d and dropped %d of %d resolved domain changes\n",
      //          (int)numRelaxed, (int)numDropped,
      //          (int)resolvedDomainChanges.size());

      assert(covered >= -localdom.mipsolver->mipdata_->feastol);
    }
  }
  return true;
}

bool HighsDomain::ConflictSet::explainInfeasibility() {
  switch (localdom.infeasible_reason.type) {
    case Reason::kUnknown:
    case Reason::kBranching:
      return false;
    case Reason::kConflictingBounds: {
      resolvedDomainChanges.clear();
      HighsInt conflictingBoundPos = localdom.infeasible_reason.index;
      HighsInt col = localdom.domchgstack_[conflictingBoundPos].column;

      resolvedDomainChanges.push_back(LocalDomChg{
          conflictingBoundPos, localdom.domchgstack_[conflictingBoundPos]});

      HighsInt otherBoundPos;
      if (localdom.domchgstack_[conflictingBoundPos].boundtype ==
          HighsBoundType::kLower) {
        double ub =
            localdom.getColUpperPos(col, conflictingBoundPos, otherBoundPos);
        assert(localdom.domchgstack_[conflictingBoundPos].boundval - ub >
               +localdom.mipsolver->mipdata_->feastol);
      } else {
        double lb =
            localdom.getColLowerPos(col, conflictingBoundPos, otherBoundPos);
        assert(localdom.domchgstack_[conflictingBoundPos].boundval - lb <
               -localdom.mipsolver->mipdata_->feastol);
      }
      if (otherBoundPos != -1)
        resolvedDomainChanges.push_back(
            LocalDomChg{otherBoundPos, localdom.domchgstack_[otherBoundPos]});
      return true;
    }
    case Reason::kCliqueTable:
      assert(false);
      return false;
    case Reason::kModelRowLower: {
      HighsInt rowIndex = localdom.infeasible_reason.index;

      // retrieve the matrix values of the cut
      HighsInt len;
      const HighsInt* inds;
      const double* vals;
      localdom.mipsolver->mipdata_->getRow(rowIndex, len, inds, vals);

      double maxAct = globaldom.getMaxActivity(rowIndex);

      return explainInfeasibilityGeq(
          inds, vals, len, localdom.mipsolver->rowLower(rowIndex), maxAct);
    }
    case Reason::kModelRowUpper: {
      HighsInt rowIndex = localdom.infeasible_reason.index;

      // retrieve the matrix values of the cut
      HighsInt len;
      const HighsInt* inds;
      const double* vals;
      localdom.mipsolver->mipdata_->getRow(rowIndex, len, inds, vals);

      double minAct = globaldom.getMinActivity(rowIndex);

      return explainInfeasibilityLeq(
          inds, vals, len, localdom.mipsolver->rowUpper(rowIndex), minAct);
    }
    case Reason::kObjective: {
      HighsInt len;
      const HighsInt* inds;
      const double* vals;
      double rhs;

      localdom.objProp_.getPropagationConstraint(localdom.infeasible_pos, vals,
                                                 inds, len, rhs);

      HighsInt ninfmin;
      HighsCDouble minAct;
      globaldom.computeMinActivity(0, len, inds, vals, ninfmin, minAct);
      // This case should only happen when a globally unbounded column is
      // bounded in the local domain, e.g., by a branching choice in some
      // heuristic.
      if (ninfmin > 0) return false;

      return explainInfeasibilityLeq(inds, vals, len, rhs, double(minAct));
    }
    default:
      assert(localdom.infeasible_reason.type >= 0);
      assert(localdom.infeasible_reason.type <
             HighsInt(localdom.cutpoolpropagation.size() +
                      localdom.conflictPoolPropagation.size()));

      if (localdom.infeasible_reason.type <
          (HighsInt)localdom.cutpoolpropagation.size()) {
        HighsInt cutpoolIndex = localdom.infeasible_reason.type;
        HighsInt cutIndex = localdom.infeasible_reason.index;

        // retrieve the matrix values of the cut
        HighsInt len;
        const HighsInt* inds;
        const double* vals;
        localdom.cutpoolpropagation[cutpoolIndex].cutpool->getCut(cutIndex, len,
                                                                  inds, vals);

        double minAct = globaldom.getMinCutActivity(
            *localdom.cutpoolpropagation[cutpoolIndex].cutpool, cutIndex);

        return explainInfeasibilityLeq(inds, vals, len,
                                       localdom.cutpoolpropagation[cutpoolIndex]
                                           .cutpool->getRhs()[cutIndex],
                                       minAct);
      } else {
        HighsInt conflictPoolIndex = localdom.infeasible_reason.type -
                                     localdom.cutpoolpropagation.size();
        HighsInt conflictIndex = localdom.infeasible_reason.index;

        if (localdom.conflictPoolPropagation[conflictPoolIndex]
                .conflictFlag_[conflictIndex] &
            8)
          return false;

        // retrieve the conflict entries
        auto conflictRange =
            localdom.conflictPoolPropagation[conflictPoolIndex]
                .conflictpool_->getConflictRanges()[conflictIndex];
        const HighsDomainChange* conflict =
            localdom.conflictPoolPropagation[conflictPoolIndex]
                .conflictpool_->getConflictEntryVector()
                .data() +
            conflictRange.first;
        HighsInt len = conflictRange.second - conflictRange.first;

        return explainInfeasibilityConflict(conflict, len);
      }
  }
}

bool HighsDomain::ConflictSet::explainInfeasibilityConflict(
    const HighsDomainChange* conflict, HighsInt len) {
  resolvedDomainChanges.clear();
  for (HighsInt i = 0; i < len; ++i) {
    if (globaldom.isActive(conflict[i])) continue;

    HighsInt pos;
    if (conflict[i].boundtype == HighsBoundType::kLower) {
      double lb = localdom.getColLowerPos(conflict[i].column,
                                          localdom.infeasible_pos, pos);
      if (pos == -1 || lb < conflict[i].boundval) return false;

      if (!localdom.walkBoundChain(pos, conflict[i].boundval, HighsInt{1}))
        return false;
    } else {
      double ub = localdom.getColUpperPos(conflict[i].column,
                                          localdom.infeasible_pos, pos);
      if (pos == -1 || ub > conflict[i].boundval) return false;

      if (!localdom.walkBoundChain(pos, conflict[i].boundval, HighsInt{-1}))
        return false;
    }

    resolvedDomainChanges.push_back(LocalDomChg{pos, conflict[i]});
  }

  return true;
}

bool HighsDomain::ConflictSet::explainInfeasibilityGeq(const HighsInt* inds,
                                                       const double* vals,
                                                       HighsInt len, double rhs,
                                                       double maxAct) {
  if (maxAct == kHighsInf || std::abs(maxAct) > kHighsInvMacheps) return false;

  HighsInt infeasible_pos = kHighsIInf;
  if (localdom.infeasible_) infeasible_pos = localdom.infeasible_pos;

  resolveBuffer.reserve(len);
  resolveBuffer.clear();
  const auto& nodequeue = localdom.mipsolver->mipdata_->nodequeue;
  for (HighsInt i = 0; i < len; ++i) {
    HighsInt col = inds[i];

    ResolveCandidate cand;
    cand.valuePos = i;

    if (vals[i] > 0) {
      double ub = localdom.getColUpperPos(col, infeasible_pos, cand.boundPos);
      cand.baseBound = globaldom.col_upper_[col];
      if (cand.baseBound <= ub || cand.boundPos == -1) continue;
      cand.delta = vals[i] * (ub - cand.baseBound);
      cand.prio = computePrio(vals[i], ub, globaldom.col_upper_[col],
                              nodequeue.numNodesDown(col));
    } else {
      double lb = localdom.getColLowerPos(col, infeasible_pos, cand.boundPos);
      cand.baseBound = globaldom.col_lower_[col];
      if (cand.baseBound >= lb || cand.boundPos == -1) continue;
      cand.delta = vals[i] * (lb - cand.baseBound);
      cand.prio = computePrio(vals[i], lb, globaldom.col_lower_[col],
                              nodequeue.numNodesUp(col));
    }

    resolveBuffer.push_back(cand);
  }

  pdqsort(resolveBuffer.begin(), resolveBuffer.end());

  // compute the lower bound of M that is necessary
  double Mupper = rhs - std::max(10.0, std::fabs(rhs)) *
                            localdom.mipsolver->mipdata_->feastol;

  assert(reasonSideFrontier.empty());
  return resolveLinearGeq(maxAct, Mupper, vals);
}

bool HighsDomain::ConflictSet::explainInfeasibilityLeq(const HighsInt* inds,
                                                       const double* vals,
                                                       HighsInt len, double rhs,
                                                       double minAct) {
  if (minAct == -kHighsInf || std::abs(minAct) > kHighsInvMacheps) return false;

  HighsInt infeasible_pos = kHighsIInf;
  if (localdom.infeasible_) infeasible_pos = localdom.infeasible_pos;

  resolveBuffer.reserve(len);
  resolveBuffer.clear();
  const auto& nodequeue = localdom.mipsolver->mipdata_->nodequeue;
  for (HighsInt i = 0; i < len; ++i) {
    HighsInt col = inds[i];

    ResolveCandidate cand;
    cand.valuePos = i;

    if (vals[i] > 0) {
      double lb = localdom.getColLowerPos(col, infeasible_pos, cand.boundPos);
      cand.baseBound = globaldom.col_lower_[col];
      if (cand.baseBound >= lb || cand.boundPos == -1) continue;
      cand.delta = vals[i] * (lb - cand.baseBound);
      cand.prio = computePrio(vals[i], lb, globaldom.col_lower_[col],
                              nodequeue.numNodesUp(col));
    } else {
      double ub = localdom.getColUpperPos(col, infeasible_pos, cand.boundPos);
      cand.baseBound = globaldom.col_upper_[col];
      if (cand.baseBound <= ub || cand.boundPos == -1) continue;
      cand.delta = vals[i] * (ub - cand.baseBound);
      cand.prio = computePrio(vals[i], ub, globaldom.col_upper_[col],
                              nodequeue.numNodesDown(col));
    }

    resolveBuffer.push_back(cand);
  }

  pdqsort(resolveBuffer.begin(), resolveBuffer.end());

  // compute the lower bound of M that is necessary
  double Mlower = rhs + std::max(10.0, std::fabs(rhs)) *
                            localdom.mipsolver->mipdata_->feastol;

  return resolveLinearLeq(minAct, Mlower, vals);
}

bool HighsDomain::ConflictSet::explainBoundChange(
    const std::set<LocalDomChg>& currentFrontier, LocalDomChg domchg) {
  switch (localdom.domchgreason_[domchg.pos].type) {
    case Reason::kUnknown:
    case Reason::kBranching:
    case Reason::kConflictingBounds:
      return false;
    case Reason::kCliqueTable: {
      HighsInt col = localdom.domchgreason_[domchg.pos].index >> 1;
      HighsInt val = localdom.domchgreason_[domchg.pos].index & 1;
      resolvedDomainChanges.clear();
      HighsInt boundPos;
      if (val) {
        assert(localdom.colLowerPos_[col] >= 0);
        assert(localdom.colLowerPos_[col] <
               (HighsInt)localdom.domchgstack_.size());

        localdom.getColLowerPos(col, domchg.pos, boundPos);
      } else {
        assert(localdom.colUpperPos_[col] >= 0);
        assert(localdom.colUpperPos_[col] <
               (HighsInt)localdom.domchgstack_.size());

        localdom.getColUpperPos(col, domchg.pos, boundPos);
      }

      if (boundPos != -1)
        resolvedDomainChanges.push_back(
            LocalDomChg{boundPos, localdom.domchgstack_[boundPos]});

      return true;
    }
    case Reason::kModelRowLower: {
      HighsInt rowIndex = localdom.domchgreason_[domchg.pos].index;

      // retrieve the matrix values of the cut
      HighsInt len;
      const HighsInt* inds;
      const double* vals;
      localdom.mipsolver->mipdata_->getRow(rowIndex, len, inds, vals);

      double maxAct = globaldom.getMaxActivity(rowIndex);

      return explainBoundChangeGeq(currentFrontier, domchg, inds, vals, len,
                                   localdom.mipsolver->rowLower(rowIndex),
                                   maxAct);
    }
    case Reason::kModelRowUpper: {
      HighsInt rowIndex = localdom.domchgreason_[domchg.pos].index;

      // retrieve the matrix values of the cut
      HighsInt len;
      const HighsInt* inds;
      const double* vals;
      localdom.mipsolver->mipdata_->getRow(rowIndex, len, inds, vals);

      double minAct = globaldom.getMinActivity(rowIndex);

      return explainBoundChangeLeq(currentFrontier, domchg, inds, vals, len,
                                   localdom.mipsolver->rowUpper(rowIndex),
                                   minAct);
    }
    case Reason::kObjective: {
      HighsInt len;
      const HighsInt* inds;
      const double* vals;
      double rhs;

      localdom.objProp_.getPropagationConstraint(domchg.pos, vals, inds, len,
                                                 rhs, domchg.domchg.column);

      HighsInt ninfmin;
      HighsCDouble minAct;
      globaldom.computeMinActivity(0, len, inds, vals, ninfmin, minAct);
      // todo: treat case with a single infinite contribution
      if (ninfmin > 0) return false;

      return explainBoundChangeLeq(currentFrontier, domchg, inds, vals, len,
                                   rhs, double(minAct));
    }
    default:
      assert(localdom.domchgreason_[domchg.pos].type >= 0);
      assert(localdom.domchgreason_[domchg.pos].type <
             (HighsInt)(localdom.cutpoolpropagation.size() +
                        localdom.conflictPoolPropagation.size()));
      if (localdom.domchgreason_[domchg.pos].type <
          (HighsInt)localdom.cutpoolpropagation.size()) {
        HighsInt cutpoolIndex = localdom.domchgreason_[domchg.pos].type;
        HighsInt cutIndex = localdom.domchgreason_[domchg.pos].index;

        // retrieve the matrix values of the cut
        HighsInt len;
        const HighsInt* inds;
        const double* vals;
        localdom.cutpoolpropagation[cutpoolIndex].cutpool->getCut(cutIndex, len,
                                                                  inds, vals);
        double minAct = globaldom.getMinCutActivity(
            *localdom.cutpoolpropagation[cutpoolIndex].cutpool, cutIndex);

        return explainBoundChangeLeq(currentFrontier, domchg, inds, vals, len,
                                     localdom.cutpoolpropagation[cutpoolIndex]
                                         .cutpool->getRhs()[cutIndex],
                                     minAct);
      } else {
        HighsInt conflictPoolIndex = localdom.domchgreason_[domchg.pos].type -
                                     localdom.cutpoolpropagation.size();
        HighsInt conflictIndex = localdom.domchgreason_[domchg.pos].index;

        if (localdom.conflictPoolPropagation[conflictPoolIndex]
                .conflictFlag_[conflictIndex] &
            8)
          break;

        // retrieve the conflict entries
        auto conflictRange =
            localdom.conflictPoolPropagation[conflictPoolIndex]
                .conflictpool_->getConflictRanges()[conflictIndex];
        const HighsDomainChange* conflict =
            localdom.conflictPoolPropagation[conflictPoolIndex]
                .conflictpool_->getConflictEntryVector()
                .data() +
            conflictRange.first;
        HighsInt len = conflictRange.second - conflictRange.first;

        return explainBoundChangeConflict(domchg, conflict, len);
      }
  }

  return false;
}

bool HighsDomain::ConflictSet::explainBoundChangeConflict(
    const LocalDomChg& locdomchg, const HighsDomainChange* conflict,
    HighsInt len) {
  resolvedDomainChanges.clear();
  auto domchg = localdom.flip(locdomchg.domchg);
  bool foundDomchg = false;
  for (HighsInt i = 0; i < len; ++i) {
    if (!foundDomchg && conflict[i].column == domchg.column &&
        conflict[i].boundtype == domchg.boundtype) {
      if (conflict[i].boundtype == HighsBoundType::kLower) {
        if (conflict[i].boundval <= domchg.boundval) {
          foundDomchg = true;
          continue;
        }
      } else {
        if (conflict[i].boundval >= domchg.boundval) {
          foundDomchg = true;
          continue;
        }
      }
    }
    if (globaldom.isActive(conflict[i])) continue;

    HighsInt pos;
    if (conflict[i].boundtype == HighsBoundType::kLower) {
      double lb =
          localdom.getColLowerPos(conflict[i].column, locdomchg.pos - 1, pos);

      if (pos == -1 || lb < conflict[i].boundval) return false;

      if (!localdom.walkBoundChain(pos, conflict[i].boundval, HighsInt{1}))
        return false;
    } else {
      double ub =
          localdom.getColUpperPos(conflict[i].column, locdomchg.pos - 1, pos);

      if (pos == -1 || ub > conflict[i].boundval) return false;

      if (!localdom.walkBoundChain(pos, conflict[i].boundval, HighsInt{-1}))
        return false;
    }

    resolvedDomainChanges.push_back(
        LocalDomChg{pos, localdom.domchgstack_[pos]});
  }

  return foundDomchg;
}

void HighsDomain::ConflictSet::pushQueue(
    std::set<LocalDomChg>::iterator domchg) {
  resolveQueue.emplace_back(domchg);
  std::push_heap(
      resolveQueue.begin(), resolveQueue.end(),
      [](const std::set<LocalDomChg>::iterator& a,
         const std::set<LocalDomChg>::iterator& b) { return a->pos < b->pos; });
}

std::set<HighsDomain::ConflictSet::LocalDomChg>::iterator
HighsDomain::ConflictSet::popQueue() {
  assert(!resolveQueue.empty());
  std::pop_heap(
      resolveQueue.begin(), resolveQueue.end(),
      [](const std::set<LocalDomChg>::iterator& a,
         const std::set<LocalDomChg>::iterator& b) { return a->pos < b->pos; });
  std::set<LocalDomChg>::iterator elem = resolveQueue.back();
  resolveQueue.pop_back();
  return elem;
}

void HighsDomain::ConflictSet::clearQueue() { resolveQueue.clear(); }

HighsInt HighsDomain::ConflictSet::queueSize() const {
  return resolveQueue.size();
}

bool HighsDomain::ConflictSet::resolvable(HighsInt domChgPos) const {
  assert(domChgPos >= 0);
  assert(domChgPos < (HighsInt)localdom.domchgreason_.size());
  // printf("domchgPos: %d\n", domChgPos);
  // printf("stacksize: %ld\n", localdom.domchgreason_.size());
  switch (localdom.domchgreason_[domChgPos].type) {
    case Reason::kBranching:
    case Reason::kUnknown:
      return false;
    default:
      return true;
  }
}

HighsInt HighsDomain::ConflictSet::resolveDepth(std::set<LocalDomChg>& frontier,
                                                HighsInt depthLevel,
                                                HighsInt stopSize,
                                                HighsPseudocost& pseudocost,
                                                HighsInt minResolve,
                                                bool increaseConflictScore) {
  clearQueue();
  LocalDomChg startPos =
      LocalDomChg{depthLevel == 0 ? 0 : localdom.branchPos_[depthLevel - 1] + 1,
                  HighsDomainChange()};
  while (depthLevel < (HighsInt)localdom.branchPos_.size()) {
    HighsInt branchPos = localdom.branchPos_[depthLevel];
    if (localdom.domchgstack_[branchPos].boundval !=
        localdom.prevboundval_[branchPos].first)
      break;
    // printf("skipping redundant depth\n");
    ++depthLevel;
  }

  auto iterEnd =
      depthLevel == (HighsInt)localdom.branchPos_.size()
          ? frontier.end()
          : frontier.upper_bound(LocalDomChg{localdom.branchPos_[depthLevel],
                                             HighsDomainChange()});
  bool empty = true;
  for (auto it = frontier.lower_bound(startPos); it != iterEnd; ++it) {
    assert(it != frontier.end());
    empty = false;
    if (resolvable(it->pos)) pushQueue(it);
  }

  if (empty) return -1;

  HighsInt numResolved = 0;

  while (queueSize() > stopSize ||
         (queueSize() > 0 && numResolved < minResolve)) {
    std::set<LocalDomChg>::iterator pos = popQueue();
    if (!explainBoundChange(frontier, *pos)) continue;

    ++numResolved;
    frontier.erase(pos);
    for (const LocalDomChg& i : resolvedDomainChanges) {
      auto insertResult = insertIntoFrontier(frontier, i);
      if (insertResult.second) {
        if (increaseConflictScore) {
          if (localdom.domchgstack_[i.pos].boundtype == HighsBoundType::kLower)
            pseudocost.increaseConflictScoreUp(
                localdom.domchgstack_[i.pos].column);
          else
            pseudocost.increaseConflictScoreDown(
                localdom.domchgstack_[i.pos].column);
        }
        if (i.pos >= startPos.pos && resolvable(i.pos))
          pushQueue(insertResult.first);
      }
    }
  }

  return numResolved;
}

std::pair<std::set<HighsDomain::ConflictSet::LocalDomChg>::iterator, bool>
HighsDomain::ConflictSet::insertIntoFrontier(std::set<LocalDomChg>& frontier,
                                             const LocalDomChg& locdomchg) {
  // the frontier is ordered by stack position only, so if an entry for the
  // same position already exists, keep the stronger of the two relaxed bounds
  auto insertResult = frontier.insert(locdomchg);
  if (!insertResult.second) {
    double& bound = insertResult.first->domchg.boundval;
    if (locdomchg.domchg.boundtype == HighsBoundType::kLower)
      bound = std::max(bound, locdomchg.domchg.boundval);
    else
      bound = std::min(bound, locdomchg.domchg.boundval);
  }
  return insertResult;
}

HighsInt HighsDomain::ConflictSet::computeCuts(HighsInt depthLevel,
                                               HighsConflictPool& conflictPool,
                                               HighsPseudocost& pseudocost) {
  HighsInt numResolved = resolveDepth(
      reasonSideFrontier, depthLevel, 1, pseudocost,
      depthLevel == (HighsInt)localdom.branchPos_.size() ? 1 : 0, true);
  if (numResolved == -1) return -1;
  HighsInt numConflicts = 0;
  if (numResolved > 0) {
    // add conflict cut
    localdom.mipsolver->mipdata_->debugSolution.checkConflictReasonFrontier(
        reasonSideFrontier, localdom.domchgstack_);

    conflictPool.addConflictCut(localdom, reasonSideFrontier);
    ++numConflicts;
  }

  // if the queue size is 1 then we have a resolvable UIP that is not the
  // branch vertex
  if (queueSize() == 1) {
    LocalDomChg uip = *popQueue();
    clearQueue();

    // compute the UIP reconvergence cut
    reconvergenceFrontier.clear();
    reconvergenceFrontier.insert(uip);
    HighsInt numResolved =
        resolveDepth(reconvergenceFrontier, depthLevel, 0, pseudocost);

    if (numResolved > 0 && reconvergenceFrontier.count(uip) == 0) {
      localdom.mipsolver->mipdata_->debugSolution
          .checkConflictReconvergenceFrontier(reconvergenceFrontier, uip,
                                              localdom.domchgstack_);
      conflictPool.addReconvergenceCut(localdom, reconvergenceFrontier,
                                       uip.domchg);
      ++numConflicts;
    }
  }

  return numConflicts;
}

void HighsDomain::ConflictSet::conflictAnalysis(HighsConflictPool& conflictPool,
                                                HighsPseudocost& pseudocost) {
  resolvedDomainChanges.reserve(localdom.domchgstack_.size());

  if (!explainInfeasibility()) return;

  pseudocost.increaseConflictWeight();

  for (const LocalDomChg& locdomchg : resolvedDomainChanges) {
    if (locdomchg.domchg.boundtype == HighsBoundType::kLower) {
      pseudocost.increaseConflictScoreUp(locdomchg.domchg.column);
    } else {
      pseudocost.increaseConflictScoreDown(locdomchg.domchg.column);
    }
  }

  if (10 * resolvedDomainChanges.size() >
      1000 + 3 * localdom.mipsolver->mipdata_->integral_cols.size())
    return;

  for (const LocalDomChg& locdomchg : resolvedDomainChanges)
    insertIntoFrontier(reasonSideFrontier, locdomchg);

  localdom.mipsolver->mipdata_->debugSolution.checkConflictReasonFrontier(
      reasonSideFrontier, localdom.domchgstack_);

  HighsInt numConflicts = 0;
  HighsInt lastDepth = localdom.branchPos_.size();
  // printf("start conflict analysis\n");
  HighsInt currDepth;
  for (currDepth = lastDepth; currDepth >= 0; --currDepth) {
    if (currDepth > 0) {
      // skip redundant branching changes which are just added for symmetry
      // handling
      HighsInt branchpos = localdom.branchPos_[currDepth - 1];
      if (localdom.domchgstack_[branchpos].boundval ==
          localdom.prevboundval_[branchpos].first) {
        --lastDepth;
        continue;
      }
    }
    HighsInt numNewConflicts = computeCuts(currDepth, conflictPool, pseudocost);
    // if the depth level was empty, do not consider it
    if (numNewConflicts == -1) {
      --lastDepth;
      continue;
    }

    numConflicts += numNewConflicts;
    // if no conflict was found in the first non-empty depth level we stop here
    if (numConflicts == 0) break;
    // if no conflict was found in this depth level and all conflicts of the
    // first 5 non-empty depth levels are generated we stop here
    if (lastDepth - currDepth >= 4 && numNewConflicts == 0) break;
  }

  // if we stopped in the highest non-empty depth it means no conflicts where
  // added yet. We want to at least add the current conflict frontier as it
  // means the bound change leading to infeasibility was the last branching
  // itself and hence should have been propagated in the previous depth but was
  // not, e.g. because the threshold for an integral variable was not reached.
  if (currDepth == lastDepth)
    conflictPool.addConflictCut(localdom, reasonSideFrontier);
}

void HighsDomain::ConflictSet::conflictAnalysis(const HighsInt* proofinds,
                                                const double* proofvals,
                                                HighsInt prooflen,
                                                double proofrhs,
                                                HighsConflictPool& conflictPool,
                                                HighsPseudocost& pseudocost) {
  resolvedDomainChanges.reserve(localdom.domchgstack_.size());

  HighsInt ninfmin;
  HighsCDouble activitymin;
  globaldom.computeMinActivity(0, prooflen, proofinds, proofvals, ninfmin,
                               activitymin);
  if (ninfmin != 0) return;

  if (!explainInfeasibilityLeq(proofinds, proofvals, prooflen, proofrhs,
                               double(activitymin)))
    return;

  pseudocost.increaseConflictWeight();
  for (const LocalDomChg& locdomchg : resolvedDomainChanges) {
    if (locdomchg.domchg.boundtype == HighsBoundType::kLower)
      pseudocost.increaseConflictScoreUp(locdomchg.domchg.column);
    else
      pseudocost.increaseConflictScoreDown(locdomchg.domchg.column);
  }

  if (10 * resolvedDomainChanges.size() >
      1000 + 3 * localdom.mipsolver->mipdata_->integral_cols.size())
    return;

  reasonSideFrontier.insert(resolvedDomainChanges.begin(),
                            resolvedDomainChanges.end());

  assert(resolvedDomainChanges.size() == reasonSideFrontier.size());

  localdom.mipsolver->mipdata_->debugSolution.checkConflictReasonFrontier(
      reasonSideFrontier, localdom.domchgstack_);

  HighsInt numConflicts = 0;
  HighsInt lastDepth = localdom.branchPos_.size();
  HighsInt currDepth;
  for (currDepth = lastDepth; currDepth >= 0; --currDepth) {
    if (currDepth > 0) {
      // skip redundant branching changes which are just added for symmetry
      // handling
      HighsInt branchpos = localdom.branchPos_[currDepth - 1];
      if (localdom.domchgstack_[branchpos].boundval ==
          localdom.prevboundval_[branchpos].first) {
        --lastDepth;
        continue;
      }
    }
    HighsInt numNewConflicts = computeCuts(currDepth, conflictPool, pseudocost);
    // if the depth level was empty, do not consider it
    if (numNewConflicts == -1) {
      --lastDepth;
      continue;
    }

    numConflicts += numNewConflicts;
    // if no conflict was found in the first non-empty depth level we stop here
    if (numConflicts == 0) break;
    // if no conflict was found in this depth level and all conflicts of the
    // first 5 non-empty depth levels are generated we stop here
    if (lastDepth - currDepth >= 4 && numNewConflicts == 0) break;
  }

  // if we stopped in the highest non-empty depth it means no conflicts where
  // added yet. We want to at least add the current conflict frontier as it
  // means the bound change leading to infeasibility was the last branching
  // itself and hence should have been propagated in the previous depth but was
  // not, e.g. because the threshold for an integral variable was not reached.
  if (currDepth == lastDepth)
    conflictPool.addConflictCut(localdom, reasonSideFrontier);
}
