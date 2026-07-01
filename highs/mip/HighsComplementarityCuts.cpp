/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file mip/HighsComplementarityCuts.cpp
 * @brief Balas (1971) intersection cuts from complementarity disjunctions.
 *
 * For each violated complementarity pair (s_i, λ_i) with s_i* > 0 AND λ_i* > 0
 * at the current LP vertex x*, both variables are basic.  Let r_s and r_λ be
 * their respective basis-row indices.
 *
 * For each non-basic variable v at its lower bound lb_v:
 *   ȳ_{r,v} = (B^{-1}A)_{r,v}   (reduced row entry from getReducedRow)
 *   t_{s,v} = s_i* / ȳ_{r_s,v}  if ȳ_{r_s,v} > ε_rel * max(1, s_i*)
 *   t_{λ,v} = λ_i* / ȳ_{r_λ,v}  if ȳ_{r_λ,v} > ε_rel * max(1, λ_i*)
 *   t_v = min(t_{s,v}, t_{λ,v})
 *   Cut term: (x_v − lb_v) / t_v
 *
 * For non-basics at their upper bound ub_v, the direction is reversed
 * (ȳ must be negative to drive a basic variable down to 0):
 *   t_{s,v} = s_i* / (−ȳ_{r_s,v})  if −ȳ_{r_s,v} > ε_rel * max(1, s_i*)
 *   Cut term: (ub_v − x_v) / t_v
 *
 * Non-basic row slacks follow the same pattern using B^{-1} rows directly.
 *
 * The intersection cut is: ∑_{v: t_v < ∞} cut_term(v) ≥ 1
 *
 * Validity: any bilevel-feasible solution has s_i = 0 or λ_i = 0, so it lies
 * outside Q = {s_i > 0 AND λ_i > 0}.  The intersection-cut theorem (Balas 1971)
 * guarantees that such points satisfy the cut.  No integrality is needed.
 */

#include "mip/HighsComplementarityCuts.h"

#include <algorithm>
#include <cmath>
#include <utility>
#include <vector>

#include "Highs.h"
#include "lp_data/HConst.h"
#include "lp_data/HighsLp.h"
#include "mip/HighsCutPool.h"
#include "mip/HighsLpRelaxation.h"
#include "mip/HighsMipSolverData.h"

// Relative threshold for tableau / B^{-1} entries to suppress numerical noise.
// Applied as ε_rel * max(1, |variable_value|) to handle large dual values.
static constexpr double kEpsRel = 1e-7;
// Step values outside [kMinStep, kMaxStep] are treated as infinite.
static constexpr double kMinStep = 1e-10;
static constexpr double kMaxStep = 1e10;
// Default cut cap (overridden at runtime by mip_complementarity_cut_limit).
static constexpr HighsInt kDefaultCutLimit = 10;

void HighsComplementarityCuts::separateLpSolution(
    HighsLpRelaxation& lpRelaxation, HighsLpAggregator& /*lpAggregator*/,
    HighsTransformedLp& /*transLp*/, HighsCutPool& cutpool) {
  Highs& lp = lpRelaxation.getLpSolver();
  if (!lp.hasInvert()) return;

  const HighsMipSolver& mip = lpRelaxation.getMipSolver();
  const auto& pairs = mip.model_->complementarity_pairs_;
  if (pairs.empty()) return;

  // This intersection-cut derivation supports only column-based pairs.  With
  // row-based (constraint) complementarity, row-active branching tightens LL
  // rows to equalities in the node LP; the cut derived from that basis is not
  // valid on the rest of the subtree and can cut off the true optimum.  Skip
  // complementarity cuts when row pairs are present -- making them row-aware
  // is future work.
  if (!mip.model_->complementarity_row_pairs_.empty()) return;

  // Respect the enable/disable flag and frequency setting.
  if (!mip.options_mip_->mip_complementarity_cuts) return;

  const bool atRoot = (mip.mipdata_->num_nodes == 0);
  if (atRoot && !mip.options_mip_->mip_complementarity_root_cuts) return;
  if (!atRoot && !mip.options_mip_->mip_complementarity_node_cuts) return;

  const HighsInt freq = mip.options_mip_->mip_complementarity_cut_frequency;
  if (freq <= 0) return;
  if (freq > 1 && (mip.mipdata_->num_nodes % freq) != 0) return;

  if (atRoot &&
      cutpool.getNumAvailableCuts() > mip.options_mip_->mip_pool_soft_limit)
    return;

  const HighsSolution& sol = lp.getSolution();
  const HighsBasis& basis = lp.getBasis();
  const HighsLp& model_lp = lp.getLp();
  const HighsSparseMatrix& A = model_lp.a_matrix_;

  const HighsInt numCol = lp.getNumCol();
  const HighsInt numRow = lp.getNumRow();
  const double feastol = mip.mipdata_->feastol;

  // Map LP column → basis row (-1 if non-basic).
  std::vector<HighsInt> col_to_basis_row(numCol, -1);
  {
    const HighsInt* basisinds = lp.getBasicVariablesArray();
    for (HighsInt r = 0; r < numRow; ++r) {
      HighsInt bv = basisinds[r];
      if (bv >= 0 && bv < numCol) col_to_basis_row[bv] = r;
    }
  }

  // Collect violated pairs sorted by product s_i * λ_i (largest first).
  struct ViolatedPair {
    HighsInt col_s, col_l, r_s, r_l;
    double violation;
  };
  std::vector<ViolatedPair> violated;
  violated.reserve(pairs.size());
  for (const auto& [col_s, col_l] : pairs) {
    double s_val = sol.col_value[col_s];
    double l_val = sol.col_value[col_l];
    if (s_val <= feastol || l_val <= feastol) continue;
    HighsInt r_s = col_to_basis_row[col_s];
    HighsInt r_l = col_to_basis_row[col_l];
    if (r_s < 0 || r_l < 0) continue;
    violated.push_back({col_s, col_l, r_s, r_l, s_val * l_val});
  }
  const HighsInt cut_limit = mip.options_mip_->mip_complementarity_cut_limit > 0
                                 ? mip.options_mip_->mip_complementarity_cut_limit
                                 : kDefaultCutLimit;

  if (violated.empty()) return;

  // Process most-violated pairs first.
  // At the root node (num_nodes == 0) use a larger cap (100) for aggressive
  // root cutting; at interior nodes use the configured cut_limit.
  std::sort(violated.begin(), violated.end(),
            [](const ViolatedPair& a, const ViolatedPair& b) {
              return a.violation > b.violation;
            });

  const HighsInt n_violated = static_cast<HighsInt>(violated.size());
  const HighsInt effective_limit =
      (atRoot && mip.options_mip_->mip_complementarity_root_cuts)
          ? HighsInt{100}
          : cut_limit;

  if (n_violated > effective_limit)
    violated.resize(effective_limit);

  // Reusable dense buffers.
  std::vector<double> tableau_row_s(numCol), tableau_row_l(numCol);
  std::vector<double> bi_row_s(numRow), bi_row_l(numRow);
  std::vector<double> cut_coeff(numCol);
  std::vector<double> row_inv_t(numRow);
  std::vector<HighsInt> cut_inds;
  std::vector<double> cut_vals;

  HighsInt cutsAdded = 0;
  for (const auto& vp : violated) {
    const HighsInt col_s = vp.col_s, col_l = vp.col_l;
    const HighsInt r_s = vp.r_s, r_l = vp.r_l;
    const double s_val = sol.col_value[col_s];
    const double l_val = sol.col_value[col_l];

    const double eps_s = kEpsRel * std::max(1.0, s_val);
    const double eps_l = kEpsRel * std::max(1.0, l_val);

    // Tableau rows (B^{-1}A)_{r,:} for structural column steps.
    if (lp.getReducedRow(r_s, tableau_row_s.data()) != HighsStatus::kOk)
      continue;
    if (lp.getReducedRow(r_l, tableau_row_l.data()) != HighsStatus::kOk)
      continue;

    // B^{-1} rows for row-slack steps.
    if (lp.getBasisInverseRow(r_s, bi_row_s.data()) != HighsStatus::kOk)
      continue;
    if (lp.getBasisInverseRow(r_l, bi_row_l.data()) != HighsStatus::kOk)
      continue;

    std::fill(cut_coeff.begin(), cut_coeff.end(), 0.0);
    std::fill(row_inv_t.begin(), row_inv_t.end(), 0.0);
    double cut_rhs = 1.0;
    bool has_finite = false;

    // --- Structural (column) non-basics ---
    for (HighsInt j = 0; j < numCol; ++j) {
      const HighsBasisStatus st = basis.col_status[j];
      if (st == HighsBasisStatus::kBasic) continue;

      const double ys = tableau_row_s[j];
      const double yl = tableau_row_l[j];

      if (st == HighsBasisStatus::kLower || st == HighsBasisStatus::kZero) {
        // Non-basic at lower bound: increasing x_j decreases basic vars.
        const double t_s = (ys > eps_s) ? s_val / ys : kHighsInf;
        const double t_l = (yl > eps_l) ? l_val / yl : kHighsInf;
        const double t_j = std::min(t_s, t_l);
        if (t_j < kMinStep || t_j > kMaxStep) continue;

        const double inv_t = 1.0 / t_j;
        const double lb_j = model_lp.col_lower_[j];
        cut_coeff[j] += inv_t;
        cut_rhs += lb_j * inv_t;
        has_finite = true;

      } else if (st == HighsBasisStatus::kUpper) {
        // Non-basic at upper bound: decreasing x_j decreases basic vars
        // when ys < 0 (equivalently, -ys > 0).
        const double neg_ys = -ys;
        const double neg_yl = -yl;
        const double t_s = (neg_ys > eps_s) ? s_val / neg_ys : kHighsInf;
        const double t_l = (neg_yl > eps_l) ? l_val / neg_yl : kHighsInf;
        const double t_j = std::min(t_s, t_l);
        if (t_j < kMinStep || t_j > kMaxStep) continue;

        const double inv_t = 1.0 / t_j;
        const double ub_j = model_lp.col_upper_[j];
        cut_coeff[j] -= inv_t;
        cut_rhs -= ub_j * inv_t;
        has_finite = true;
      }
    }

    // --- Row-slack non-basics ---
    for (HighsInt k = 0; k < numRow; ++k) {
      const HighsBasisStatus rst = basis.row_status[k];
      if (rst == HighsBasisStatus::kBasic) continue;
      if (model_lp.row_upper_[k] - model_lp.row_lower_[k] <= feastol) continue;

      const double bi_s = bi_row_s[k];
      const double bi_l = bi_row_l[k];

      double t_k, sign, bound;
      if (rst == HighsBasisStatus::kLower) {
        const double t_s = (bi_s > eps_s) ? s_val / bi_s : kHighsInf;
        const double t_l = (bi_l > eps_l) ? l_val / bi_l : kHighsInf;
        t_k = std::min(t_s, t_l);
        sign = 1.0;
        bound = model_lp.row_lower_[k];
      } else if (rst == HighsBasisStatus::kUpper) {
        const double neg_bi_s = -bi_s;
        const double neg_bi_l = -bi_l;
        const double t_s = (neg_bi_s > eps_s) ? s_val / neg_bi_s : kHighsInf;
        const double t_l = (neg_bi_l > eps_l) ? l_val / neg_bi_l : kHighsInf;
        t_k = std::min(t_s, t_l);
        sign = -1.0;
        bound = model_lp.row_upper_[k];
      } else {
        continue;
      }

      if (t_k < kMinStep || t_k > kMaxStep) continue;

      row_inv_t[k] = sign / t_k;
      cut_rhs += sign * bound / t_k;
      has_finite = true;
    }

    if (!has_finite) continue;

    // Expand row-slack contributions into column coefficients via A.
    bool any_row_slack = false;
    for (HighsInt k = 0; k < numRow; ++k)
      if (row_inv_t[k] != 0.0) { any_row_slack = true; break; }

    if (any_row_slack) {
      if (A.isColwise()) {
        for (HighsInt j = 0; j < numCol; ++j) {
          for (HighsInt el = A.start_[j]; el < A.start_[j + 1]; ++el) {
            const HighsInt k = A.index_[el];
            if (row_inv_t[k] != 0.0)
              cut_coeff[j] += row_inv_t[k] * A.value_[el];
          }
        }
      } else {
        for (HighsInt k = 0; k < numRow; ++k) {
          if (row_inv_t[k] == 0.0) continue;
          for (HighsInt el = A.start_[k]; el < A.start_[k + 1]; ++el)
            cut_coeff[A.index_[el]] += row_inv_t[k] * A.value_[el];
        }
      }
      std::fill(row_inv_t.begin(), row_inv_t.end(), 0.0);
    }

    // Collect nonzeros and add to cut pool.
    cut_inds.clear();
    cut_vals.clear();
    for (HighsInt j = 0; j < numCol; ++j) {
      if (std::abs(cut_coeff[j]) > 1e-10) {
        cut_inds.push_back(j);
        cut_vals.push_back(cut_coeff[j]);
      }
    }
    if (cut_inds.empty()) continue;

    // Normalize by max coefficient to improve LP numerical conditioning.
    double maxc = 0.0;
    for (double v : cut_vals) maxc = std::max(maxc, std::abs(v));
    if (maxc > 1e-10) {
      for (double& v : cut_vals) v /= maxc;
      cut_rhs /= maxc;
    }

    if (atRoot) {
      // Intersection cut is a'x >= rhs; cut pool stores as a'x <= rhs.
      // Negate to get -a'x <= -rhs (equivalent).
      for (double& v : cut_vals) v = -v;
      cutpool.addCut(mip, cut_inds.data(), cut_vals.data(),
                     static_cast<HighsInt>(cut_inds.size()), -cut_rhs,
                     /*integral=*/false, /*propagate=*/false,
                     /*extractCliques=*/false);
      for (double& v : cut_vals) v = -v;
    } else {
      lpRelaxation.addLocalCut(cut_inds.data(), cut_vals.data(),
                               static_cast<HighsInt>(cut_inds.size()), cut_rhs);
    }
    ++cutsAdded;
  }
  (void)cutsAdded;
}
