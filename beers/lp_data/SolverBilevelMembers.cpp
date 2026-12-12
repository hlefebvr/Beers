/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Members of Highs written for Beers: the bilevel annotations of the model
// (complementarity pairs, strong-duality template and capacity bound,
// follower objective and free duals, preparation time, driver model) and
// the MIP heuristic hook; and the remap of the annotations through a column
// or row deletion (beers/lp_data/BilevelAnnotationDeletion.h).  The forked
// beers/forked/lp_data/Highs.cpp and HighsInterface.cpp keep the upstream
// members.
#include "Highs.h"

#include <algorithm>
#include <cassert>
#include <csignal>
#include <functional>
#include <iostream>
#include <memory>
#include <sstream>

#include "beers/data/env_flag.hpp"
#include "io/Filereader.h"
#include "io/LoadOptions.h"
#include "ipm/IpxWrapper.h"
#include "lp_data/HighsCallbackStruct.h"
#include "lp_data/HighsInfoDebug.h"
#include "lp_data/HighsLpSolverObject.h"
#include "lp_data/HighsSimplex.h"
#include "lp_data/HighsSolve.h"
#include "mip/HighsMipSolver.h"
#include "model/HighsHessianUtils.h"
#include "parallel/HighsParallel.h"
#include "presolve/ICrashX.h"
#include "simplex/HSimplex.h"
#include "simplex/HSimplexDebug.h"
#include "util/HighsSort.h"
#include "beers/lp_data/BilevelAnnotationDeletion.h"
#include "lp_data/HighsLpUtils.h"
#include "lp_data/HighsModelUtils.h"
#include "util/HighsMatrixUtils.h"

HighsStatus Highs::setMipHeuristicHook(HighsMipHeuristicHook* hook) {
  this->callback_.mip_heuristic_hook = hook;
  return HighsStatus::kOk;
}

HighsStatus Highs::addComplementarityPair(HighsInt s_col, HighsInt lam_col,
                                          bool at_upper) {
  if (s_col < 0 || s_col >= model_.lp_.num_col_ ||
      lam_col < 0 || lam_col >= model_.lp_.num_col_) {
    highsLogUser(options_.log_options, HighsLogType::kError,
                 "addComplementarityPair: column index out of range\n");
    return HighsStatus::kError;
  }
  // The residual is measured from a model bound of s_col, so that bound must
  // be finite: an upper-side pair on a col_upper == inf column (or lower-side
  // on col_lower == -inf) would have an infinite residual and could never be
  // branched primal-tight.
  double s_bound = at_upper ? model_.lp_.col_upper_[s_col]
                            : model_.lp_.col_lower_[s_col];
  if (s_bound <= -kHighsInf || s_bound >= kHighsInf) {
    highsLogUser(options_.log_options, HighsLogType::kError,
                 "addComplementarityPair: s_col %d has no finite %s bound\n",
                 int(s_col), at_upper ? "upper" : "lower");
    return HighsStatus::kError;
  }
  // Snap a negligible reference bound to exactly zero: the residual differs
  // by <= 1e-12 (far below any feasibility tolerance), and every consumer
  // that special-cases bound-aware pairs tests `at_upper || bound_val != 0`
  // -- a 1e-13 lower bound must not flip a semantically-historic pair into
  // the bound-aware regime (which quarantines restarts and globalization).
  if (std::fabs(s_bound) <= 1e-12) s_bound = 0.0;
  // Pairs on integer columns are not supported: integer-only presolve
  // transforms (gcd-based substitutions, shift-to-zero) rescale and shift
  // integer columns without checking pair membership, which would corrupt
  // the pair's bound_val snapshot in-presolve, before the remap's
  // drop-defence sees the model.  The bilevel layer never registers such a
  // pair (the lower level is an LP); reject it at the API boundary.
  if (!model_.lp_.integrality_.empty() &&
      model_.lp_.integrality_[s_col] != HighsVarType::kContinuous) {
    highsLogUser(options_.log_options, HighsLogType::kError,
                 "addComplementarityPair: s_col %d is an integer column; "
                 "complementarity pairs are only supported on continuous "
                 "columns\n",
                 int(s_col));
    return HighsStatus::kError;
  }
  // NOTE: bound_val is a SNAPSHOT.  Changing s_col's bounds after
  // registration does not update it; tightening strictly inside the
  // reference bound is handled (it forces the dual to zero), but loosening
  // past it would silently weaken the pair -- don't.
  // MIP solver code assumes integrality_ is populated when isMip() is true.
  // Populate it with kContinuous on the first pair registration.
  if (model_.lp_.bilevel_.pairs.empty() &&
      model_.lp_.integrality_.empty()) {
    model_.lp_.integrality_.assign(model_.lp_.num_col_,
                                   HighsVarType::kContinuous);
  }
  model_.lp_.bilevel_.pairs.push_back(
      {s_col, lam_col, at_upper, s_bound});
  return HighsStatus::kOk;
}

HighsStatus Highs::setSdTemplate(const HighsLp::SdTemplate& tmpl) {
  model_.lp_.bilevel_.sd_template = tmpl;
  return HighsStatus::kOk;
}

HighsStatus Highs::setSdCapBound(
    const HighsLp::SdCapBoundData& capbound) {
  model_.lp_.bilevel_.sd_capbound = capbound;
  return HighsStatus::kOk;
}

HighsStatus Highs::setBilevelPrepTime(
    const HighsLp::BilevelAnnotations::BilevelPrepTime& prep) {
  model_.lp_.bilevel_.prep_time = prep;
  return HighsStatus::kOk;
}

HighsStatus Highs::setBilevelFollowerObjective(
    const HighsLp::BilevelAnnotations::BilevelFollowerObjective&
        obj) {
  model_.lp_.bilevel_.follower_obj = obj;
  return HighsStatus::kOk;
}

HighsStatus Highs::setFollowerFreeDuals(
    const HighsLp::BilevelAnnotations::FollowerFreeDuals& fd) {
  model_.lp_.bilevel_.follower_free_duals = fd;
  return HighsStatus::kOk;
}

HighsStatus Highs::setBilevelDriverModel(const bool from_driver) {
  model_.lp_.bilevel_.from_driver = from_driver;
  return HighsStatus::kOk;
}

HighsStatus Highs::setSdExactRows(const bool sd_exact_rows) {
  model_.lp_.bilevel_.sd_exact_rows = sd_exact_rows;
  return HighsStatus::kOk;
}

HighsStatus Highs::addComplementarityRowPair(HighsInt row, HighsInt lam_col,
                                             HighsInt at_upper) {
  if (row < 0 || row >= model_.lp_.num_row_ || lam_col < 0 ||
      lam_col >= model_.lp_.num_col_) {
    highsLogUser(options_.log_options, HighsLogType::kError,
                 "addComplementarityRowPair: index out of range\n");
    return HighsStatus::kError;
  }
  const double rl = model_.lp_.row_lower_[row];
  const double ru = model_.lp_.row_upper_[row];
  const bool lower_finite = rl > -kHighsInf;
  const bool upper_finite = ru < kHighsInf;
  // A FREE row can never bind: the pair would force lam_col == 0 outright,
  // which is a bound change, not a complementarity.  An EQUALITY row has
  // residual identically zero: the pair is trivially resolved and holds for
  // every dual value, so registering it can only mislead consumers that
  // count/branch pairs.  Both are caller errors.
  if (!lower_finite && !upper_finite) {
    highsLogUser(options_.log_options, HighsLogType::kError,
                 "addComplementarityRowPair: row %d is FREE; its residual is "
                 "unbounded and the pair could never bind\n",
                 int(row));
    return HighsStatus::kError;
  }
  if (lower_finite && upper_finite && rl == ru) {
    highsLogUser(options_.log_options, HighsLogType::kError,
                 "addComplementarityRowPair: row %d is an EQUALITY row; its "
                 "residual is identically zero and the pair is trivially "
                 "resolved\n",
                 int(row));
    return HighsStatus::kError;
  }
  bool side_at_upper;
  if (at_upper < 0) {
    // Infer the side from a one-sided row's structure: <= rows measure the
    // residual from the upper bound, >= rows from the lower.  A RANGED row
    // (both bounds finite and different) binds at either side, so an
    // inferred registration stays an error: each pair covers ONE side, and
    // the caller must say which (two calls register both sides).
    if (lower_finite && upper_finite) {
      highsLogUser(options_.log_options, HighsLogType::kError,
                   "addComplementarityRowPair: row %d is a RANGED row "
                   "(%g <= row <= %g); pass at_upper explicitly to select "
                   "which bound this pair's residual is measured from\n",
                   int(row), rl, ru);
      return HighsStatus::kError;
    }
    side_at_upper = upper_finite;
  } else {
    side_at_upper = at_upper != 0;
  }
  // The residual is measured from the chosen row bound, so it must be
  // finite: an upper-side pair on a row_upper == inf row (or lower-side on
  // row_lower == -inf) would have an infinite residual and could never be
  // branched row-active.
  const double bound_val = side_at_upper ? ru : rl;
  if (bound_val <= -kHighsInf || bound_val >= kHighsInf) {
    highsLogUser(options_.log_options, HighsLogType::kError,
                 "addComplementarityRowPair: row %d has no finite %s bound\n",
                 int(row), side_at_upper ? "upper" : "lower");
    return HighsStatus::kError;
  }
  // MIP solver code assumes integrality_ is populated when isMip() is true.
  if (model_.lp_.bilevel_.pairs.empty() &&
      model_.lp_.bilevel_.row_pairs.empty() &&
      model_.lp_.integrality_.empty()) {
    model_.lp_.integrality_.assign(model_.lp_.num_col_,
                                   HighsVarType::kContinuous);
  }
  model_.lp_.bilevel_.row_pairs.push_back(
      {row, lam_col, side_at_upper, bound_val});
  return HighsStatus::kOk;
}

namespace beers {

// Build the old -> new index map that a deletion induces: map[old] is the
// entry's index after compaction, or -1 if the entry was deleted.  The walk
// mirrors deleteBasisEntries / HighsLp::delete{Cols,Rows}FromVectors exactly,
// so the map IS the permutation those applied.
std::vector<HighsInt> buildDeleteIndexMap(
    const HighsIndexCollection& index_collection, const HighsInt entry_dim) {
  std::vector<HighsInt> new_index(entry_dim, -1);
  HighsInt from_k;
  HighsInt to_k;
  limits(index_collection, from_k, to_k);
  if (from_k > to_k) {
    // Nothing is deleted, so the map is the identity
    for (HighsInt entry = 0; entry < entry_dim; entry++) new_index[entry] = entry;
    return new_index;
  }
  HighsInt delete_from_entry;
  HighsInt delete_to_entry;
  HighsInt keep_from_entry;
  HighsInt keep_to_entry = -1;
  HighsInt current_set_entry = 0;
  HighsInt new_num_entry = 0;
  for (HighsInt k = from_k; k <= to_k; k++) {
    updateOutInIndex(index_collection, delete_from_entry, delete_to_entry,
                     keep_from_entry, keep_to_entry, current_set_entry);
    if (k == from_k) {
      // The entries before the first deletion are kept, unshifted
      for (HighsInt entry = 0; entry < delete_from_entry; entry++)
        new_index[entry] = entry;
      new_num_entry = delete_from_entry;
    }
    if (delete_to_entry >= entry_dim - 1) break;
    for (HighsInt entry = keep_from_entry; entry <= keep_to_entry; entry++)
      new_index[entry] = new_num_entry++;
    if (keep_to_entry >= entry_dim - 1) break;
  }
  return new_index;
}

// Push a column and/or row deletion through lp.bilevel_.
//
// Every index in BilevelAnnotations addresses THIS LP (see the
// INDEX-SPACE CONTRACT on HighsLp::bilevel_), so a deletion that compacts the
// column or row space silently re-points them at unrelated columns/rows --
// exactly the failure the struct exists to prevent.  Nothing else in
// delete{Cols,Rows}Interface touches bilevel_, so this is the only remap on
// the Highs-interface path (presolve has its own, in HighsMipSolverData).
//
// The two member classes get different treatment, because dropping them is
// not equally sound:
//  - `pairs` / `row_pairs` are MODEL SEMANTICS (s_i * lambda_i = 0 is part of
//    the problem).  Dropping one relaxes the model, so surviving pairs are
//    remapped and a pair that loses a member is reported as a user error --
//    it cannot be expressed against the LP that remains.
//  - `sd_capbound` / `sd_template` are derived CUT-GENERATION bookkeeping tied
//    to the exact model they were built from.  Dropping them only costs cuts
//    (weaker, never wrong), and neither has per-entry survival semantics --
//    both describe partitions of one bilinear block, where dropping a single
//    term would be unsound.  So any deletion invalidates them wholesale.
void deleteBilevelAnnotations(HighsLp& lp,
                                     const std::vector<HighsInt>* col_map,
                                     const std::vector<HighsInt>* row_map,
                                     const HighsLogOptions& log_options) {
  if (lp.bilevel_.empty()) return;
  auto map_index = [](const std::vector<HighsInt>* map, HighsInt ix) {
    if (!map) return ix;  // that space was not touched by this deletion
    return (ix >= 0 && ix < static_cast<HighsInt>(map->size())) ? (*map)[ix]
                                                                : -1;
  };

  HighsInt num_dropped = 0;
  if (!lp.bilevel_.pairs.empty()) {
    std::vector<HighsLp::ComplementarityPair> kept;
    kept.reserve(lp.bilevel_.pairs.size());
    for (const auto& pair : lp.bilevel_.pairs) {
      const HighsInt first = map_index(col_map, pair.first);
      const HighsInt second = map_index(col_map, pair.second);
      if (first < 0 || second < 0) {
        num_dropped++;
        continue;
      }
      kept.push_back({first, second, pair.at_upper, pair.bound_val});
    }
    lp.bilevel_.pairs.swap(kept);
  }
  if (!lp.bilevel_.row_pairs.empty()) {
    std::vector<HighsLp::ComplementarityRowPair> kept;
    kept.reserve(lp.bilevel_.row_pairs.size());
    for (const auto& pair : lp.bilevel_.row_pairs) {
      const HighsInt first = map_index(row_map, pair.first);
      const HighsInt second = map_index(col_map, pair.second);
      if (first < 0 || second < 0) {
        num_dropped++;
        continue;
      }
      kept.push_back({first, second, pair.at_upper, pair.bound_val});
    }
    lp.bilevel_.row_pairs.swap(kept);
  }
  if (num_dropped)
    highsLogUser(log_options, HighsLogType::kError,
                 "deleteCols/deleteRows: %d complementarity pair(s) lost a "
                 "member and have been dropped; the model is now a RELAXATION "
                 "of the one those pairs were registered against\n",
                 int(num_dropped));

  // The free-dual scope list: a selector, so surviving entries are simply
  // renumbered and deleted columns drop out (sound: an absent entry only
  // means one bound is not committed).  Re-stamped with the new width when
  // it was stamped against the pre-deletion one; any other stamp stays
  // mismatched and the consumer keeps refusing.
  if (col_map && !lp.bilevel_.follower_free_duals.empty()) {
    auto& fd = lp.bilevel_.follower_free_duals;
    const bool stamped =
        fd.published_num_col == static_cast<HighsInt>(col_map->size());
    std::vector<HighsInt> kept;
    kept.reserve(fd.cols.size());
    for (const HighsInt c : fd.cols) {
      const HighsInt nc = map_index(col_map, c);
      if (nc >= 0) kept.push_back(nc);
    }
    fd.cols.swap(kept);
    fd.published_num_col = stamped ? lp.num_col_ : -1;
  }

  // Exactly the three disjuncts BilevelAnnotations::empty() tests, so
  // empty() can never early-out of a clear this would have performed.
  // Deliberately coarse on the row path: the base form carries only COLUMN
  // indices, so a pure row deletion cannot invalidate it, yet it is
  // discarded anyway -- the same over-conservatism `links` already had.
  // Costs cuts, never correctness, and no in-tree caller deletes rows or
  // columns after the template is installed.
  const bool had_cut_data = !lp.bilevel_.sd_capbound.empty() ||
                            !lp.bilevel_.sd_template.links.empty() ||
                            !lp.bilevel_.sd_template.base_index.empty();
  if (had_cut_data) {
    lp.bilevel_.sd_capbound.clear();
    lp.bilevel_.sd_template = HighsLp::SdTemplate();
    highsLogUser(log_options, HighsLogType::kWarning,
                 "deleteCols/deleteRows: strong-duality cut data is indexed "
                 "against the pre-deletion model and has been discarded\n");
  }
}

}  // namespace beers
