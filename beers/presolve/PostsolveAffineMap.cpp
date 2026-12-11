/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Members of HighsPostsolveStack written for Beers: the affine map from the
// presolved columns back to the original ones.  The forked
// beers/forked/presolve/HighsPostsolveStack.cpp keeps the upstream members.
#include "presolve/HighsPostsolveStack.h"

#include <numeric>
#include <set>

#include "lp_data/HConst.h"
#include "lp_data/HighsModelUtils.h"
#include "lp_data/HighsOptions.h"
#include "util/HighsCDouble.h"
#include "util/HighsUtils.h"

namespace presolve {

bool HighsPostsolveStack::buildAffinePrimalMap(
    const std::vector<HighsInt>& requested_cols, AffinePrimalMap& out) {
  out.expr.clear();

  // ---- Pass 0: collect the column-defining records in postsolve order
  // (last pushed first), mirroring undo()'s pop sequence exactly.  Row-only
  // reductions are popped (to advance the stream position) and skipped.
  struct Rec {
    ReductionType type;
    HighsInt col = -1;   // defined column (original space)
    HighsInt col2 = -1;  // second defined column (DuplicateColumn)
    double a = 0.0;      // scale / coefSubst
    double b = 0.0;      // constant / rhs / fixValue
    HighsBasisStatus fix_type = HighsBasisStatus::kNonbasic;  // FixedCol
    std::vector<Nonzero> deps;  // dependency columns with coefficients
  };
  std::vector<Rec> recs;
  recs.reserve(reductions.size());

  reductionValues.resetPosition();
  std::vector<Nonzero> rvals, cvals;
  for (size_t i = reductions.size(); i > 0; --i) {
    Rec rec;
    rec.type = reductions[i - 1].first;
    switch (rec.type) {
      case ReductionType::kLinearTransform: {
        LinearTransform r;
        reductionValues.pop(r);
        rec.col = r.col;
        rec.a = r.scale;
        rec.b = r.constant;
        break;
      }
      case ReductionType::kFreeColSubstitution: {
        FreeColSubstitution r;
        reductionValues.pop(cvals);
        reductionValues.pop(rvals);
        reductionValues.pop(r);
        rec.col = r.col;
        rec.b = r.rhs;
        rec.deps = rvals;  // includes col itself with its row coefficient
        break;
      }
      case ReductionType::kDoubletonEquation: {
        DoubletonEquation r;
        reductionValues.pop(cvals);
        reductionValues.pop(r);
        rec.col = r.colSubst;
        rec.a = r.coefSubst;
        rec.b = r.rhs;
        rec.deps.emplace_back(r.col, r.coef);
        break;
      }
      case ReductionType::kEqualityRowAddition: {
        EqualityRowAddition r;
        reductionValues.pop(rvals);
        reductionValues.pop(r);
        break;
      }
      case ReductionType::kEqualityRowAdditions: {
        EqualityRowAdditions r;
        reductionValues.pop(cvals);
        reductionValues.pop(rvals);
        reductionValues.pop(r);
        break;
      }
      case ReductionType::kSingletonRow: {
        SingletonRow r;
        reductionValues.pop(r);
        break;
      }
      case ReductionType::kFixedCol: {
        FixedCol r;
        reductionValues.pop(cvals);
        reductionValues.pop(r);
        rec.col = r.col;
        rec.b = r.fixValue;
        rec.fix_type = r.fixType;
        break;
      }
      case ReductionType::kRedundantRow: {
        RedundantRow r;
        reductionValues.pop(r);
        break;
      }
      case ReductionType::kForcingRow: {
        ForcingRow r;
        reductionValues.pop(rvals);
        reductionValues.pop(r);
        break;
      }
      case ReductionType::kForcingColumn: {
        ForcingColumn r;
        reductionValues.pop(cvals);
        reductionValues.pop(r);
        rec.col = r.col;  // piecewise recovery: poisoned
        break;
      }
      case ReductionType::kForcingColumnRemovedRow: {
        ForcingColumnRemovedRow r;
        reductionValues.pop(rvals);
        reductionValues.pop(r);
        break;
      }
      case ReductionType::kDuplicateRow: {
        DuplicateRow r;
        reductionValues.pop(r);
        break;
      }
      case ReductionType::kDuplicateColumn: {
        DuplicateColumn r;
        reductionValues.pop(r);
        rec.col = r.col;  // piecewise split: both poisoned (pair rewrite
        rec.col2 = r.duplicateCol;  // via out.dup, see pass 2)
        rec.a = r.colScale;
        break;
      }
      case ReductionType::kSlackColSubstitution: {
        SlackColSubstitution r;
        reductionValues.pop(rvals);
        reductionValues.pop(r);
        rec.col = r.col;
        rec.b = r.rhs;
        rec.deps = rvals;  // includes col itself with its row coefficient
        break;
      }
      case ReductionType::kParallelColAbsorb: {
        // forward-map only: defines no column in postsolve
        ParallelColAbsorb r;
        reductionValues.pop(r);
        break;
      }
      default:
        return false;  // unknown reduction: cannot certify the stream
    }
    recs.push_back(std::move(rec));
  }

  // ---- Pass 1: needed-column set.  A record's dependencies were alive at
  // its push time, so their defining records were pushed LATER (= appear
  // EARLIER in postsolve order); marking in presolve order (recs reversed)
  // reaches every transitive dependency in one sweep.
  std::set<HighsInt> needed(requested_cols.begin(), requested_cols.end());
  for (auto it = recs.rbegin(); it != recs.rend(); ++it) {
    const Rec& rec = *it;
    if (rec.col < 0) continue;
    if (!needed.count(rec.col) && !(rec.col2 >= 0 && needed.count(rec.col2)))
      continue;
    for (const Nonzero& d : rec.deps)
      if (d.index != rec.col) needed.insert(d.index);
    // DuplicateColumn: the pair rewrite needs the MERGED variable's
    // expression, which lives on in `col`'s slot through the reductions
    // pushed after the merge -- mark col so those records compose it.
    if (rec.type == ReductionType::kDuplicateColumn) needed.insert(rec.col);
  }

  // ---- Pass 2: compose expressions in postsolve order.  A dependency is
  // either a surviving presolved column (lazy unit init below -- safe,
  // because a dep whose defining record exists appears EARLIER in postsolve
  // order and is already composed) or already-composed.
  const HighsInt n_pres = (HighsInt)origColIndex.size();
  std::vector<HighsInt> pres_of((size_t)std::max(origNumCol, HighsInt{0}),
                                HighsInt{-1});
  for (HighsInt j = 0; j < n_pres; ++j)
    if (origColIndex[j] >= 0 && origColIndex[j] < origNumCol)
      pres_of[origColIndex[j]] = j;

  std::map<HighsInt, AffinePrimalMap::Expr>& exprs = out.expr;
  auto getExpr = [&](HighsInt oc) -> const AffinePrimalMap::Expr& {
    auto it = exprs.find(oc);
    if (it != exprs.end()) return it->second;
    AffinePrimalMap::Expr e;
    if (oc >= 0 && oc < origNumCol && pres_of[oc] >= 0) {
      e.lin.emplace_back(pres_of[oc], 1.0);
      // a surviving column whose BOUNDS carry an optimality-based fixing
      e.chosen = origColOptimalityFix(oc);
    } else {
      e.poisoned = true;  // no defining record and not surviving
      e.cause = AffinePrimalMap::PoisonCause::kNoRecord;
      e.cause_col = oc;
    }
    return exprs.emplace(oc, std::move(e)).first->second;
  };
  // Compose  (rhs - sum_{k != col} a_k x_k) / a_col  from dep expressions.
  auto composeSubstitution = [&](const Rec& rec) {
    double a_col = 0.0;
    for (const Nonzero& d : rec.deps)
      if (d.index == rec.col) a_col = d.value;
    AffinePrimalMap::Expr e;
    if (a_col == 0.0) {
      e.poisoned = true;
      e.cause = AffinePrimalMap::PoisonCause::kZeroPivot;
      e.cause_col = rec.col;
      exprs[rec.col] = std::move(e);
      return;
    }
    std::map<HighsInt, double> acc;
    double cst = rec.b / a_col;
    bool poisoned = false;
    for (const Nonzero& d : rec.deps) {
      if (d.index == rec.col) continue;
      const AffinePrimalMap::Expr& de = getExpr(d.index);
      e.chosen = e.chosen || de.chosen;  // contaminated by a chosen dep
      if (de.poisoned) {
        poisoned = true;
        e.cause = de.cause;  // propagate the ORIGIN, not "dependency"
        e.cause_col = de.cause_col;
        break;
      }
      const double s = -d.value / a_col;
      cst += s * de.constant;
      for (const auto& t : de.lin) acc[t.first] += s * t.second;
    }
    e.poisoned = poisoned;
    if (!poisoned) {
      e.constant = cst;
      for (const auto& t : acc)
        if (std::abs(t.second) > 1e-13) e.lin.emplace_back(t.first, t.second);
    }
    exprs[rec.col] = std::move(e);
  };

  for (const Rec& rec : recs) {
    if (rec.col < 0) continue;
    if (!needed.count(rec.col) && !(rec.col2 >= 0 && needed.count(rec.col2)))
      continue;
    // PRE-MERGE-TRANSFORM GUARD (review finding C1): a record processed
    // here AFTER a DuplicateColumn entry was captured redefines one of the
    // pair's members BEFORE the merge in presolve time -- the captured
    // z = col + scale*dup is then an identity over the TRANSFORMED
    // members, while the pair rewrite substitutes ORIGINAL-space
    // coefficients, silently dropping the transform's shift/scale from
    // the rewritten form.  No sound rewrite exists through that
    // composition, so the pair fails closed: invalidate both members'
    // entries.  (Reachable via implied-integer bound shifts, doubleton
    // scaling, and restart scaleMIP followed by a parallel-column merge.)
    for (HighsInt m : {rec.col, rec.col2}) {
      if (m < 0) continue;
      auto dit = out.dup.find(m);
      if (dit == out.dup.end() || !dit->second.z_ok) continue;
      dit->second.z_ok = false;
      auto pit = out.dup.find(dit->second.partner);
      if (pit != out.dup.end()) pit->second.z_ok = false;
    }
    switch (rec.type) {
      case ReductionType::kLinearTransform: {
        // undo: x = scale * x' + constant, applied to the current expr
        AffinePrimalMap::Expr e = getExpr(rec.col);
        for (auto& t : e.lin) t.second *= rec.a;
        e.constant = e.constant * rec.a + rec.b;
        exprs[rec.col] = std::move(e);
        break;
      }
      case ReductionType::kFixedCol: {
        // FORCED only for removedFixedCol (fixType kNonbasic): the column's
        // bounds had collapsed, so every feasible point has this value.
        // fixedColAtLower / AtUpper / AtZero record a value presolve CHOSE
        // (empty column by cost sign, dominated column, dual fixing, the
        // complementarity member empty-column rule, forcing-row fixings --
        // the last is in fact forced, but the record does not say so, and
        // anything we cannot classify is treated as chosen).
        AffinePrimalMap::Expr e;
        e.constant = rec.b;
        // ... and a removedFixedCol whose bounds collapsed only because of
        // an OPTIMALITY-based fixing (origColOptimalityFix_: the C5
        // redundancy release's lambda := 0) is chosen too.
        e.chosen = rec.fix_type != HighsBasisStatus::kNonbasic ||
                   origColOptimalityFix(rec.col);
        e.fix_type = (int)rec.fix_type;
        exprs[rec.col] = std::move(e);
        break;
      }
      case ReductionType::kDoubletonEquation: {
        // x_subst = (rhs - coef * x_col) / coefSubst
        const AffinePrimalMap::Expr& de = getExpr(rec.deps[0].index);
        AffinePrimalMap::Expr e;
        e.poisoned = de.poisoned;
        e.chosen = de.chosen;
        if (e.poisoned) {
          e.cause = de.cause;
          e.cause_col = de.cause_col;
        }
        if (!e.poisoned) {
          const double s = -rec.deps[0].value / rec.a;
          e.constant = rec.b / rec.a + s * de.constant;
          for (const auto& t : de.lin)
            if (std::abs(s * t.second) > 1e-13)
              e.lin.emplace_back(t.first, s * t.second);
        }
        exprs[rec.col] = std::move(e);
        break;
      }
      case ReductionType::kFreeColSubstitution:
      case ReductionType::kSlackColSubstitution: {
        composeSubstitution(rec);
        break;
      }
      case ReductionType::kForcingColumn: {
        AffinePrimalMap::Expr e;
        e.poisoned = true;
        e.cause = AffinePrimalMap::PoisonCause::kForcingColumn;
        e.cause_col = rec.col;
        exprs[rec.col] = std::move(e);
        break;
      }
      case ReductionType::kDuplicateColumn: {
        // The individual recoveries are piecewise (undo picks a feasible
        // split of the merged value), so both members are poisoned for
        // direct use.  But the MERGED variable  z = col + scale * dup  is
        // exactly what the current expression of `col` describes at this
        // point of the composition (the merge happened before every
        // record processed so far, i.e. z lives in col's slot from here
        // back to the presolved space) -- capture it for the pairwise
        // proportional rewrite before overwriting.
        AffinePrimalMap::DupInfo di;
        di.scale = rec.a;
        {
          const AffinePrimalMap::Expr& ze = getExpr(rec.col);
          di.z_ok = !ze.poisoned;
          if (di.z_ok) {
            di.zlin = ze.lin;
            di.zconst = ze.constant;
          } else {
            di.z_cause = ze.cause;
            di.z_cause_col = ze.cause_col;
          }
        }
        di.partner = rec.col2;
        di.is_col = true;
        out.dup[rec.col] = di;
        di.partner = rec.col;
        di.is_col = false;
        out.dup[rec.col2] = std::move(di);

        AffinePrimalMap::Expr e;
        e.poisoned = true;
        e.cause = AffinePrimalMap::PoisonCause::kDuplicateColumn;
        e.cause_col = rec.col;
        exprs[rec.col] = e;
        if (rec.col2 >= 0) {
          e.cause_col = rec.col2;
          exprs[rec.col2] = e;
        }
        break;
      }
      default:
        break;
    }
  }

  // Materialise entries for every requested column (surviving columns get
  // their unit expression here if no record touched them).
  for (HighsInt oc : requested_cols) (void)getExpr(oc);
  return true;
}

}  // namespace presolve
