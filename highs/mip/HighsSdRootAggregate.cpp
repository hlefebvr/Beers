/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
#include "mip/HighsSdRootAggregate.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <vector>

#include "Highs.h"
#include "mip/HighsCutSense.h"
#include "mip/HighsMipSolverData.h"

namespace {

// A block row in local storage:  for the lin_sd row  coeffs >= lo
// (up = +inf), for a facet row  coeffs <= up  (lo = -inf).  Coefficients
// are kept locally so the dual aggregation never queries the aux solver's
// matrix back.
struct BlockRow {
  std::vector<HighsInt> index;
  std::vector<double> value;
  double lo = -kHighsInf;
  double up = kHighsInf;
  // Facet metadata for the regime corners: family 1/2 = classic McCormick
  // OE1/OE2, 3/4 = compl-substituted C1/C2 (same tags as the mode-1
  // sd_facet_family_); -1 for lin_sd.  link = position in tmpl.links.
  int family = -1;
  HighsInt link = -1;
};

// Interval of a linear form over the current column boxes; +-inf-safe.
void formInterval(const std::vector<HighsInt>& idx,
                  const std::vector<double>& val,
                  const std::vector<double>& cl, const std::vector<double>& cu,
                  double& lo, double& hi) {
  lo = hi = 0.0;
  for (size_t k = 0; k < idx.size(); ++k) {
    const double a = val[k];
    const double l = cl[idx[k]];
    const double u = cu[idx[k]];
    if (a > 0) {
      lo += a > 0 && l <= -kHighsInf ? -kHighsInf : a * l;
      hi += u >= kHighsInf ? kHighsInf : a * u;
    } else {
      lo += u >= kHighsInf ? -kHighsInf : a * u;
      hi += l <= -kHighsInf ? kHighsInf : a * l;
    }
  }
}

// Intersect a live (presolved-box) interval with the template's stored
// original-space interval; on a crossed (numerically empty) intersection
// keep the stored one -- the conservative pre-presolve information.
void intersectBox(double live_lo, double live_hi, double stored_lo,
                  double stored_hi, double& lo, double& hi) {
  lo = std::max(live_lo, stored_lo);
  hi = std::min(live_hi, stored_hi);
  if (lo > hi + 1e-9) {
    lo = stored_lo;
    hi = stored_hi;
  }
}

double envFrac(const char* name, double dflt) {
  const char* v = std::getenv(name);
  if (!v || !*v) return dflt;
  char* end = nullptr;
  const double x = std::strtod(v, &end);
  return end && end != v ? x : dflt;
}

}  // namespace

HighsInt addSdRootAggregateCuts(HighsMipSolverData& mipdata) {
  const HighsMipSolver& mipsolver = mipdata.mipsolver;
  if (mipsolver.submip) return 0;
  const HighsLp::HighsSdTemplate& tmpl = mipsolver.model_->bilevel_.sd_template;
  if (!tmpl.aggregate_root || tmpl.links.empty()) return 0;

  HighsLpRelaxation& lp = mipdata.getLp();
  const HighsLp& rlp = lp.getLp();
  const HighsBasis root_basis = lp.getLpSolver().getBasis();
  if (!root_basis.valid ||
      (HighsInt)root_basis.col_status.size() != rlp.num_col_ ||
      (HighsInt)root_basis.row_status.size() != rlp.num_row_)
    return 0;

  // Budget: a slice of the solve's own time limit -- unlike mode 1 this LP
  // runs INSIDE the -t accounting.  Out of budget -> no cuts (there is no
  // block to "keep" on this path).
  const double tl = mipsolver.options_mip_->time_limit;
  double budget = kHighsInf;
  if (tl < kHighsInf) {
    const double remaining = tl - mipsolver.timer_.read();
    if (remaining <= 0) return 0;
    budget = std::min(envFrac("HBS_SD_AGGREGATE_LP_FRAC", 0.01) * tl,
                      remaining);
  }

  const HighsInt nrow0 = rlp.num_row_;
  const HighsInt ncol0 = rlp.num_col_;
  const HighsInt nl = (HighsInt)tmpl.links.size();

  // ---- per-link boxes: presolved-space interval intersected with the
  // template's stored original-space bounds (all in ORIGINAL u/expr values;
  // u = u_scale*w[u_col] + u_shift, expr = f'w + expr_shift). ----
  std::vector<double> u_lo(nl), u_hi(nl), e_lo(nl), e_hi(nl);
  std::vector<double> v_lo(nl, -kHighsInf), v_hi(nl, kHighsInf);
  for (HighsInt p = 0; p < nl; ++p) {
    const HighsLp::HighsSdLink& lk = tmpl.links[p];
    const double s = lk.u_scale, h = lk.u_shift;
    const double wl = rlp.col_lower_[lk.u_col];
    const double wu = rlp.col_upper_[lk.u_col];
    double ul = s > 0 ? (wl <= -kHighsInf ? -kHighsInf : s * wl + h)
                      : (wu >= kHighsInf ? -kHighsInf : s * wu + h);
    double uh = s > 0 ? (wu >= kHighsInf ? kHighsInf : s * wu + h)
                      : (wl <= -kHighsInf ? kHighsInf : s * wl + h);
    intersectBox(ul, uh, lk.u_lb, lk.u_ub, u_lo[p], u_hi[p]);

    double fl, fh;
    formInterval(lk.expr_index, lk.expr_value, rlp.col_lower_, rlp.col_upper_,
                 fl, fh);
    if (fl > -kHighsInf) fl += lk.expr_shift;
    if (fh < kHighsInf) fh += lk.expr_shift;
    intersectBox(fl, fh, lk.expr_lb, lk.expr_ub, e_lo[p], e_hi[p]);

    if (lk.has_compl_form) {
      double gl, gh;
      formInterval(lk.expr2_index, lk.expr2_value, rlp.col_lower_,
                   rlp.col_upper_, gl, gh);
      if (gl > -kHighsInf) gl += lk.expr2_shift;
      if (gh < kHighsInf) gh += lk.expr2_shift;
      intersectBox(gl, gh, lk.expr2_lb, lk.expr2_ub, v_lo[p], v_hi[p]);
    }
  }

  // ---- coverage gate (the mode-1 rule, post-presolve): one link without a
  // classic facet leaves its z unbounded above and makes lin_sd vacuous for
  // EVERY link -- an incomplete sum is not a valid inequality. ----
  for (HighsInt p = 0; p < nl; ++p) {
    const bool have1 = e_hi[p] < kHighsInf && u_lo[p] > -kHighsInf;
    const bool have2 = u_hi[p] < kHighsInf && e_lo[p] > -kHighsInf;
    if (!have1 && !have2) {
      std::printf(
          "[sd-root-agg] skipped: link %d has no classic overestimator in "
          "presolved space\n",
          (int)p);
      return 0;
    }
  }

  // ---- assemble the block rows in local storage.  z column of link p is
  // aux column ncol0 + p. ----
  std::vector<BlockRow> block;
  block.reserve(1 + 4 * nl);
  {
    // lin_sd:  base'w + sum_p z_p >= -base_const
    BlockRow r;
    std::map<HighsInt, double> acc;
    for (size_t k = 0; k < tmpl.base_index.size(); ++k)
      acc[tmpl.base_index[k]] += tmpl.base_value[k];
    for (HighsInt p = 0; p < nl; ++p) acc[ncol0 + p] += 1.0;
    for (const auto& t : acc) {
      if (t.second == 0.0) continue;
      r.index.push_back(t.first);
      r.value.push_back(t.second);
    }
    r.lo = -tmpl.base_const;
    block.push_back(std::move(r));
  }
  // Facet emitter:  z_p + G'w <= R,  G given as an accumulation map.
  auto emitFacet = [&](HighsInt p, int family,
                       const std::map<HighsInt, double>& G, double R) {
    BlockRow r;
    r.index.push_back(ncol0 + p);
    r.value.push_back(1.0);
    for (const auto& t : G) {
      if (t.second == 0.0) continue;
      r.index.push_back(t.first);
      r.value.push_back(t.second);
    }
    r.up = R;
    r.family = family;
    r.link = p;
    block.push_back(std::move(r));
  };
  HighsInt nfac[5] = {0, 0, 0, 0, 0};
  for (HighsInt p = 0; p < nl; ++p) {
    const HighsLp::HighsSdLink& lk = tmpl.links[p];
    const double s = lk.u_scale, h = lk.u_shift;
    const double g = lk.expr_shift;
    // OE1:  z <= Eu*u + Ul*expr - Ul*Eu   (family 1)
    if (e_hi[p] < kHighsInf && u_lo[p] > -kHighsInf) {
      const double Eu = e_hi[p], Ul = u_lo[p];
      std::map<HighsInt, double> G;
      G[lk.u_col] += -Eu * s;
      for (size_t k = 0; k < lk.expr_index.size(); ++k)
        G[lk.expr_index[k]] += -Ul * lk.expr_value[k];
      emitFacet(p, 1, G, -Ul * Eu + Eu * h + Ul * g);
      ++nfac[1];
    }
    // OE2:  z <= Uh*expr + El*u - Uh*El   (family 2)
    if (u_hi[p] < kHighsInf && e_lo[p] > -kHighsInf) {
      const double Uh = u_hi[p], El = e_lo[p];
      std::map<HighsInt, double> G;
      G[lk.u_col] += -El * s;
      for (size_t k = 0; k < lk.expr_index.size(); ++k)
        G[lk.expr_index[k]] += -Uh * lk.expr_value[k];
      emitFacet(p, 2, G, -Uh * El + Uh * g + El * h);
      ++nfac[2];
    }
    if (!lk.has_compl_form) continue;
    const double b = lk.compl_b, g2 = lk.expr2_shift;
    // C1:  z <= (b - Vl)*u - Ul*v + Ul*Vl   (family 3), with the mode-1
    // dominance merge: at Ul == 0 it collapses to z <= (b - Vl)*u, which
    // the OE1 coefficient Eu implies whenever (b - Vl) >= Eu (u >= 0).
    if (u_lo[p] > -kHighsInf && v_lo[p] > -kHighsInf) {
      const double Ul = u_lo[p], Vl = v_lo[p];
      const bool dominated =
          Ul == 0.0 && e_hi[p] < kHighsInf && (b - Vl) >= e_hi[p];
      if (!dominated) {
        std::map<HighsInt, double> G;
        G[lk.u_col] += -(b - Vl) * s;
        for (size_t k = 0; k < lk.expr2_index.size(); ++k)
          G[lk.expr2_index[k]] += Ul * lk.expr2_value[k];
        emitFacet(p, 3, G, Ul * Vl + (b - Vl) * h - Ul * g2);
        ++nfac[3];
      }
    }
    // C2:  z <= (b - Vh)*u - Uh*v + Uh*Vh   (family 4)
    if (u_hi[p] < kHighsInf && v_hi[p] < kHighsInf) {
      const double Uh = u_hi[p], Vh = v_hi[p];
      std::map<HighsInt, double> G;
      G[lk.u_col] += -(b - Vh) * s;
      for (size_t k = 0; k < lk.expr2_index.size(); ++k)
        G[lk.expr2_index[k]] += Uh * lk.expr2_value[k];
      emitFacet(p, 4, G, Uh * Vh + (b - Vh) * h - Uh * g2);
      ++nfac[4];
    }
  }

  // ---- aux LP: root LP copy + z columns + block rows, warm from the root
  // basis (z nonbasic at zero, block-row slacks basic -- a consistent basis,
  // so the solve is a dual-simplex cleanup, not a second cold root). ----
  const double t0 = mipsolver.timer_.read();
  // HBS_SD_AGGREGATE_WARM (default 1): warm-start the aux LP from the root
  // basis, presolve off -- the cheap path this mode exists for.  =0 solves
  // it cold with its own presolve, reproducing mode 1's simplex trajectory:
  // the dual CERTIFICATE depends on which optimal basis the simplex
  // reaches (docs/sd_aggregation.md, aux-corner experiment), and the warm
  // path reaches a different one (interKP: 1415-nnz row vs mode 1's 1297).
  const bool warm = envFrac("HBS_SD_AGGREGATE_WARM", 1.0) != 0.0;
  Highs aux;
  aux.setOptionValue("output_flag", false);
  aux.setOptionValue("presolve", warm ? kHighsOffString : kHighsOnString);
  aux.setOptionValue("threads", 1);
  if (budget < kHighsInf) aux.setOptionValue("time_limit", budget);
  {
    HighsLp auxlp = rlp;
    auxlp.integrality_.clear();
    auxlp.bilevel_ = decltype(auxlp.bilevel_)();
    if (aux.passModel(std::move(auxlp)) != HighsStatus::kOk) return 0;
  }
  {
    const std::vector<double> zeros(nl, 0.0);
    std::vector<double> lbs(nl, -kHighsInf), ubs(nl, kHighsInf);
    if (aux.addCols(nl, zeros.data(), lbs.data(), ubs.data(), 0, nullptr,
                    nullptr, nullptr) != HighsStatus::kOk)
      return 0;
  }
  for (const BlockRow& r : block)
    if (aux.addRow(r.lo, r.up, (HighsInt)r.index.size(), r.index.data(),
                   r.value.data()) != HighsStatus::kOk)
      return 0;
  if (warm) {
    HighsBasis b = root_basis;
    b.col_status.resize(ncol0 + nl, HighsBasisStatus::kZero);
    b.row_status.resize(nrow0 + (HighsInt)block.size(),
                        HighsBasisStatus::kBasic);
    aux.setBasis(b, "HighsSdRootAggregate");
  }
  if (aux.run() != HighsStatus::kOk ||
      aux.getModelStatus() != HighsModelStatus::kOptimal) {
    std::printf("[sd-root-agg] aux LP not optimal (%s); no cuts\n",
                aux.modelStatusToString(aux.getModelStatus()).c_str());
    return 0;
  }

  // ---- dual aggregation of the BLOCK rows only (rows nrow0..): a
  // nonnegative combination of valid rows, taking each row's bound on the
  // side its multiplier sign makes valid.  Every z is free and zero-cost,
  // so dual feasibility prices it out exactly; a residual z coefficient
  // (free column, no box to charge it to) kills the row. ----
  const std::vector<double>& rdual = aux.getSolution().row_dual;
  std::vector<double> agg(ncol0 + nl, 0.0);
  double rhs = 0.0;
  bool sides_ok = true;
  for (size_t r = 0; r < block.size(); ++r) {
    const double y = rdual[nrow0 + r];
    if (std::abs(y) <= 1e-12) continue;
    const double side = y > 0 ? block[r].lo : block[r].up;
    if (std::abs(side) >= kHighsInf) {
      sides_ok = false;
      break;
    }
    rhs += y * side;
    for (size_t k = 0; k < block[r].index.size(); ++k)
      agg[block[r].index[k]] += y * block[r].value[k];
  }
  bool have_agg_row = sides_ok;
  if (have_agg_row) {
    double scale = std::abs(rhs);
    for (HighsInt c = 0; c < ncol0; ++c)
      scale = std::max(scale, std::abs(agg[c]));
    for (HighsInt c = ncol0; c < ncol0 + nl; ++c)
      if (std::abs(agg[c]) > 1e-7 * std::max(1.0, scale)) {
        std::printf("[sd-root-agg] z coefficients did not cancel (residual "
                    "%g); no aux-LP cut\n",
                    agg[c]);
        have_agg_row = false;
        break;
      }
  }
  std::vector<HighsInt> inds;
  std::vector<double> vals;
  if (have_agg_row) {
    for (HighsInt c = 0; c < ncol0; ++c)
      if (std::abs(agg[c]) > 1e-11) {
        inds.push_back(c);
        vals.push_back(agg[c]);
      }
    if (inds.empty()) {
      // Vacuous: no block row carries a dual, the block does not move the
      // root LP.  The corners are pure box arithmetic and still go in.
      std::printf("[sd-root-agg] vacuous (block does not move the root LP); "
                  "no aux-LP cut\n");
      have_agg_row = false;
    }
  }
  // HBS_SD_AGGREGATE_PROTECT (default 1): exempt the pooled cuts from
  // every aging path and force their re-entry when violated (see
  // HighsCutPool::setProtected).  Without it the aux-LP row -- the bound
  // carrier -- ages out on its first slack stretch and cannot come back
  // through the density-biased separation score; measured 2-5x tree
  // inflation on interKP/OR/2AP.  =0 restores the unprotected first shot.
  const bool protect = envFrac("HBS_SD_AGGREGATE_PROTECT", 1.0) != 0.0;
  HighsInt pooled = 0;
  if (have_agg_row) {
    if (std::getenv("HBS_SD_ROOT_AGG_DEBUG")) {
      const std::vector<double>& x = lp.getSolution().col_value;
      double act = 0.0;
      for (size_t k = 0; k < inds.size(); ++k) act += vals[k] * x[inds[k]];
      std::printf("[sd-root-agg] debug: agg row activity %.6g vs rhs %.6g "
                  "(violation %.6g), %d nnz\n",
                  act, rhs, rhs - act, (int)inds.size());
    }
    const HighsInt cut = mipdata.getCutPool().addCut(
        mipsolver, inds.data(), vals.data(), (HighsInt)inds.size(), rhs,
        HighsCutSense::kGe,
        /*integral=*/false, /*propagate=*/true,
        /*extractCliques=*/false);
    if (protect) mipdata.getCutPool().setProtected(cut);
    ++pooled;
  }

  // ---- regime corners (HBS_SD_AGGREGATE_CORNERS, default on): one PURE
  // row per facet family,  base + sum_p OE_{f,p} >= 0.  Substituting any
  // valid upper estimate for z_p keeps the row valid; a family missing on
  // even one link leaves that z unbounded and the row vacuous, so it is
  // emitted only under full coverage.  They do NOT depend on the duals. ----
  HighsInt corners = 0;
  if (envFrac("HBS_SD_AGGREGATE_CORNERS", 1.0) != 0.0) {
    for (int fam = 1; fam <= 4; ++fam) {
      if (nfac[fam] != nl) continue;
      std::map<HighsInt, double> acc;
      for (size_t k = 0; k < tmpl.base_index.size(); ++k)
        acc[tmpl.base_index[k]] += tmpl.base_value[k];
      double crhs = -tmpl.base_const;
      for (const BlockRow& r : block) {
        if (r.family != fam) continue;
        crhs -= r.up;
        for (size_t k = 0; k < r.index.size(); ++k) {
          if (r.index[k] >= ncol0) continue;  // the z entry itself
          acc[r.index[k]] -= r.value[k];
        }
      }
      std::vector<HighsInt> ci;
      std::vector<double> cv;
      for (const auto& t : acc)
        if (std::abs(t.second) > 1e-11) {
          ci.push_back(t.first);
          cv.push_back(t.second);
        }
      if (ci.empty()) continue;
      if (std::getenv("HBS_SD_ROOT_AGG_DEBUG")) {
        std::printf("[sd-root-agg] debug: corner fam %d rhs %.12g nnz %d:",
                    fam, crhs, (int)ci.size());
        for (size_t k = 0; k < ci.size() && k < 12; ++k)
          std::printf(" %d:%.12g", (int)ci[k], cv[k]);
        std::printf("\n");
      }
      const HighsInt cut = mipdata.getCutPool().addCut(
          mipsolver, ci.data(), cv.data(), (HighsInt)ci.size(), crhs,
          HighsCutSense::kGe, /*integral=*/false,
          /*propagate=*/true,
          /*extractCliques=*/false);
      if (protect) mipdata.getCutPool().setProtected(cut);
      ++corners;
      ++pooled;
    }
  }

  std::printf(
      "[sd-root-agg] %d link(s), %d facet(s): pooled %d cut(s) (%s aux-LP "
      "row, %d corner(s)) in %.2fs, %lld simplex iterations; root LP %.6g -> "
      "aux LP %.6g\n",
      (int)nl, (int)(block.size() - 1), (int)pooled,
      have_agg_row ? "1" : "no", (int)corners,
      mipsolver.timer_.read() - t0,
      (long long)aux.getInfo().simplex_iteration_count, lp.getObjective(),
      aux.getInfo().objective_function_value);
  return pooled;
}
