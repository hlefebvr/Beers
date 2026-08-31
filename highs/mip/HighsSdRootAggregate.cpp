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

// The derived rows, base-model space (a'x >= rhs each), plus the aux
// solve's byproducts the delivery wrappers need.
struct SdAggDerivation {
  bool have_agg_row = false;
  std::vector<HighsInt> agg_inds;
  std::vector<double> agg_vals;
  double agg_rhs = 0.0;
  struct Corner {
    int family;
    std::vector<HighsInt> inds;
    std::vector<double> vals;
    double rhs;
  };
  std::vector<Corner> corners;
  // Aux optimal basis in the full aux space (ncol0+nl cols, nrow0+nblock
  // rows); the rows wrapper restricts it to warm-start the root LP.
  HighsBasis aux_basis;
  HighsInt ncol0 = 0, nrow0 = 0, nl = 0, nblock = 0;
  double aux_obj = 0.0;
  long long iters = 0;
  double secs = 0.0;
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

// Core derivation, shared by both delivery wrappers: rebuild the z-block
// over `base`'s columns from the presolved-space template, solve the aux
// LP (warm from `warm_basis` when given, else cold with its own presolve),
// dual-aggregate the block rows into one row and assemble the pure-family
// regime corners.  Returns false when nothing was derived (gate failures,
// aux not optimal, budget).  All output rows read  a'x >= rhs.
bool deriveSdRootAggregate(const HighsMipSolver& mipsolver, const HighsLp& base,
                           const HighsLp::HighsSdTemplate& tmpl,
                           const HighsBasis* warm_basis, SdAggDerivation& out) {
  // No fractional cap: this LP IS the root-scale solve of this design (the
  // root LP warm-starts off its basis), and the root LP is not capped
  // either.  Mode 1's HBS_SD_AGGREGATE_LP_FRAC cap made sense there
  // because its fallback kept the block (status quo); here a cap-out
  // would waste the spent time AND lose all SD content.  Only the solve's
  // own -t remaining time applies -- if the aux runs into it, the whole
  // solve is out of time regardless.
  const double tl = mipsolver.options_mip_->time_limit;
  double budget = kHighsInf;
  if (tl < kHighsInf) {
    budget = tl - mipsolver.timer_.read();
    if (budget <= 0) return false;
  }

  const HighsInt nrow0 = base.num_row_;
  const HighsInt ncol0 = base.num_col_;
  const HighsInt nl = (HighsInt)tmpl.links.size();
  out.ncol0 = ncol0;
  out.nrow0 = nrow0;
  out.nl = nl;

  // ---- per-link boxes: presolved-space interval intersected with the
  // template's stored original-space bounds (all in ORIGINAL u/expr values;
  // u = u_scale*w[u_col] + u_shift, expr = f'w + expr_shift). ----
  std::vector<double> u_lo(nl), u_hi(nl), e_lo(nl), e_hi(nl);
  std::vector<double> v_lo(nl, -kHighsInf), v_hi(nl, kHighsInf);
  for (HighsInt p = 0; p < nl; ++p) {
    const HighsLp::HighsSdLink& lk = tmpl.links[p];
    const double s = lk.u_scale, h = lk.u_shift;
    const double wl = base.col_lower_[lk.u_col];
    const double wu = base.col_upper_[lk.u_col];
    double ul = s > 0 ? (wl <= -kHighsInf ? -kHighsInf : s * wl + h)
                      : (wu >= kHighsInf ? -kHighsInf : s * wu + h);
    double uh = s > 0 ? (wu >= kHighsInf ? kHighsInf : s * wu + h)
                      : (wl <= -kHighsInf ? kHighsInf : s * wl + h);
    intersectBox(ul, uh, lk.u_lb, lk.u_ub, u_lo[p], u_hi[p]);

    double fl, fh;
    formInterval(lk.expr_index, lk.expr_value, base.col_lower_,
                 base.col_upper_, fl, fh);
    if (fl > -kHighsInf) fl += lk.expr_shift;
    if (fh < kHighsInf) fh += lk.expr_shift;
    intersectBox(fl, fh, lk.expr_lb, lk.expr_ub, e_lo[p], e_hi[p]);

    if (lk.has_compl_form) {
      double gl, gh;
      formInterval(lk.expr2_index, lk.expr2_value, base.col_lower_,
                   base.col_upper_, gl, gh);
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
      return false;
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
  out.nblock = (HighsInt)block.size();

  // ---- aux LP: base copy + z columns + block rows.  Warm from the given
  // basis (z nonbasic at zero, block-row slacks basic -- consistent, so the
  // solve is a dual-simplex cleanup); cold with its own presolve otherwise
  // (the rows path runs before any root LP exists). ----
  const double t0 = mipsolver.timer_.read();
  Highs aux;
  aux.setOptionValue("output_flag", false);
  aux.setOptionValue("presolve",
                     warm_basis ? kHighsOffString : kHighsOnString);
  aux.setOptionValue("threads", 1);
  if (budget < kHighsInf) aux.setOptionValue("time_limit", budget);
  {
    HighsLp auxlp = base;
    auxlp.integrality_.clear();
    auxlp.bilevel_ = decltype(auxlp.bilevel_)();
    if (aux.passModel(std::move(auxlp)) != HighsStatus::kOk) return false;
  }
  {
    const std::vector<double> zeros(nl, 0.0);
    std::vector<double> lbs(nl, -kHighsInf), ubs(nl, kHighsInf);
    if (aux.addCols(nl, zeros.data(), lbs.data(), ubs.data(), 0, nullptr,
                    nullptr, nullptr) != HighsStatus::kOk)
      return false;
  }
  for (const BlockRow& r : block)
    if (aux.addRow(r.lo, r.up, (HighsInt)r.index.size(), r.index.data(),
                   r.value.data()) != HighsStatus::kOk)
      return false;
  if (warm_basis) {
    HighsBasis b = *warm_basis;
    b.col_status.resize(ncol0 + nl, HighsBasisStatus::kZero);
    b.row_status.resize(nrow0 + (HighsInt)block.size(),
                        HighsBasisStatus::kBasic);
    aux.setBasis(b, "HighsSdRootAggregate");
  }
  if (aux.run() != HighsStatus::kOk ||
      aux.getModelStatus() != HighsModelStatus::kOptimal) {
    std::printf("[sd-root-agg] aux LP not optimal (%s); no rows\n",
                aux.modelStatusToString(aux.getModelStatus()).c_str());
    return false;
  }
  out.aux_basis = aux.getBasis();
  out.aux_obj = aux.getInfo().objective_function_value;
  out.iters = aux.getInfo().simplex_iteration_count;
  out.secs = mipsolver.timer_.read() - t0;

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
  out.have_agg_row = sides_ok;
  if (out.have_agg_row) {
    double scale = std::abs(rhs);
    for (HighsInt c = 0; c < ncol0; ++c)
      scale = std::max(scale, std::abs(agg[c]));
    for (HighsInt c = ncol0; c < ncol0 + nl; ++c)
      if (std::abs(agg[c]) > 1e-7 * std::max(1.0, scale)) {
        std::printf("[sd-root-agg] z coefficients did not cancel (residual "
                    "%g); no aux-LP row\n",
                    agg[c]);
        out.have_agg_row = false;
        break;
      }
  }
  if (out.have_agg_row) {
    for (HighsInt c = 0; c < ncol0; ++c)
      if (std::abs(agg[c]) > 1e-11) {
        out.agg_inds.push_back(c);
        out.agg_vals.push_back(agg[c]);
      }
    out.agg_rhs = rhs;
    if (out.agg_inds.empty()) {
      // Vacuous: no block row carries a dual, the block does not move the
      // root LP.  The corners are pure box arithmetic and still go in.
      std::printf("[sd-root-agg] vacuous (block does not move the root LP); "
                  "no aux-LP row\n");
      out.have_agg_row = false;
    }
  }

  // ---- regime corners (HBS_SD_AGGREGATE_CORNERS, default on): one PURE
  // row per facet family,  base + sum_p OE_{f,p} >= 0.  Substituting any
  // valid upper estimate for z_p keeps the row valid; a family missing on
  // even one link leaves that z unbounded and the row vacuous, so it is
  // emitted only under full coverage.  They do NOT depend on the duals. ----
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
      SdAggDerivation::Corner cr;
      cr.family = fam;
      for (const auto& t : acc)
        if (std::abs(t.second) > 1e-11) {
          cr.inds.push_back(t.first);
          cr.vals.push_back(t.second);
        }
      if (cr.inds.empty()) continue;
      cr.rhs = crhs;
      if (std::getenv("HBS_SD_ROOT_AGG_DEBUG")) {
        const size_t cap =
            envFrac("HBS_SD_ROOT_AGG_DEBUG", 1.0) >= 2.0 ? cr.inds.size() : 12;
        std::printf("[sd-root-agg] debug: corner fam %d rhs %.12g nnz %d:",
                    fam, cr.rhs, (int)cr.inds.size());
        for (size_t k = 0; k < cr.inds.size() && k < cap; ++k)
          std::printf(" %d:%.12g", (int)cr.inds[k], cr.vals[k]);
        std::printf("\n");
      }
      out.corners.push_back(std::move(cr));
    }
  }
  return true;
}

}  // namespace

HighsInt addSdRootAggregateModelRows(HighsMipSolverData& mipdata) {
  HighsMipSolver& mipsolver = mipdata.mipsolver;
  if (mipsolver.submip) return 0;
  if (envFrac("HBS_SD_AGGREGATE_ROWS", 1.0) == 0.0) return 0;
  if (mipdata.sd_root_agg_rows_done) return 0;
  const HighsLp::HighsSdTemplate& tmpl = mipsolver.model_->bilevel_.sd_template;
  if (!tmpl.aggregate_root || tmpl.links.empty()) return 0;
  // Rows are appended to the presolved model IN PLACE, so this path needs
  // model_ to be the mutable presolve copy (okSetInput repoints it there;
  // orig_model_ is const).
  if (mipsolver.model_ != &mipdata.presolvedModel) return 0;

  SdAggDerivation d;
  if (!deriveSdRootAggregate(mipsolver, mipdata.presolvedModel, tmpl,
                             /*warm_basis=*/nullptr, d))
    return 0;
  // A successful derivation is final for this solve even if it produced
  // nothing (vacuous, no corners): the cut path at the root would re-derive
  // the same emptiness from marginally different bounds.
  mipdata.sd_root_agg_rows_done = true;

  // Debug harness: stash the rows and DON'T append -- the solve then runs
  // clean (correct optimum), and cleanup evaluates every stashed row at the
  // final presolved-space incumbent, printing true violations.
  if (envFrac("HBS_SD_ROOT_AGG_CHECK", 0.0) != 0.0) {
    if (d.have_agg_row)
      mipdata.sd_rows_check_.push_back(
          {d.agg_inds, d.agg_vals, d.agg_rhs, "agg-row"});
    for (const auto& cr : d.corners)
      mipdata.sd_rows_check_.push_back(
          {cr.inds, cr.vals, cr.rhs,
           "corner-fam-" + std::to_string(cr.family)});
    // Interval max-activity over the presolved box: a row with
    // maxact < rhs is infeasible for the whole box -- with valid bounds
    // that proves the ROW invalid; maxact >= rhs while propagation still
    // derives a conflict points at the propagator instead.
    for (const auto& r : mipdata.sd_rows_check_) {
      double maxact = 0.0;
      bool inf_act = false;
      for (size_t k = 0; k < r.inds.size(); ++k) {
        const double a = r.vals[k];
        const double bnd = a > 0
                               ? mipdata.presolvedModel.col_upper_[r.inds[k]]
                               : mipdata.presolvedModel.col_lower_[r.inds[k]];
        if (std::abs(bnd) >= kHighsInf) {
          inf_act = true;
          break;
        }
        maxact += a * bnd;
      }
      std::printf("[sd-root-agg] CHECK %s: box max-activity %s rhs %.12g "
                  "margin %.6g\n",
                  r.label.c_str(),
                  inf_act ? "inf" : std::to_string(maxact).c_str(), r.rhs,
                  inf_act ? kHighsInf : maxact - r.rhs);
    }
    std::printf("[sd-root-agg] CHECK mode: %zu row(s) stashed, none "
                "appended\n",
                mipdata.sd_rows_check_.size());
    return 0;
  }

  // Append as PERMANENT model rows through a Highs wrapper (setup-time
  // only; keeps the HighsLp invariants without hand-editing the matrix).
  const HighsInt nnew = (d.have_agg_row ? 1 : 0) + (HighsInt)d.corners.size();
  if (nnew == 0) return 0;
  {
    const size_t pairs0 = mipdata.presolvedModel.bilevel_.pairs.size();
    const size_t rpairs0 = mipdata.presolvedModel.bilevel_.row_pairs.size();
    Highs h;
    h.setOptionValue("output_flag", false);
    if (h.passModel(std::move(mipdata.presolvedModel)) != HighsStatus::kOk)
      return 0;
    if (d.have_agg_row)
      h.addRow(d.agg_rhs, kHighsInf, (HighsInt)d.agg_inds.size(),
               d.agg_inds.data(), d.agg_vals.data());
    // HBS_SD_ROOT_AGG_ONLY_FAM: 0 (default) all families; 12 = classic
    // McCormick corners only (drop the compl-substituted 3/4); f = that
    // family alone (isolation).
    const int only_fam = (int)envFrac("HBS_SD_ROOT_AGG_ONLY_FAM", 0.0);
    for (const auto& cr : d.corners) {
      if (only_fam == 12 && cr.family > 2) continue;
      if (only_fam != 0 && only_fam != 12 && cr.family != only_fam) continue;
      h.addRow(cr.rhs, kHighsInf, (HighsInt)cr.inds.size(), cr.inds.data(),
               cr.vals.data());
    }
    mipdata.presolvedModel = h.getLp();
    // The domain, row-wise matrix and propagation coefficients were built
    // INSIDE presolve (HPresolve calls setupDomainPropagation before this
    // hook runs), sized for the row count WITHOUT these rows; runSetup
    // rebuilds the transpose but NOT the domain's per-row state, and the
    // mismatch produced garbage activities (a fabricated x <= -9.5e-4 from
    // a row with 1.9e5 slack, proving false infeasibility on OR5x250).
    // Rebuild the whole propagation state over the extended model.
    mipdata.setupDomainPropagation();
    if (std::getenv("HBS_SD_ROOT_AGG_DEBUG")) {
      // Read the appended rows back from the model and print them for a
      // direct diff against the derivation.
      const HighsLp& m = mipdata.presolvedModel;
      std::vector<std::map<HighsInt, double>> back(m.num_row_ - d.nrow0);
      for (HighsInt c = 0; c < m.num_col_; ++c)
        for (HighsInt k = m.a_matrix_.start_[c]; k < m.a_matrix_.start_[c + 1];
             ++k)
          if (m.a_matrix_.index_[k] >= d.nrow0)
            back[m.a_matrix_.index_[k] - d.nrow0][c] = m.a_matrix_.value_[k];
      for (size_t r = 0; r < back.size(); ++r) {
        std::printf("[sd-root-agg] debug: model row %d lo %.12g nnz %d:",
                    (int)(d.nrow0 + r), m.row_lower_[d.nrow0 + r],
                    (int)back[r].size());
        int cnt = 0;
        for (const auto& t : back[r]) {
          if (++cnt > 6) break;
          std::printf(" %d:%.12g", (int)t.first, t.second);
        }
        std::printf("\n");
      }
    }
    if (std::getenv("HBS_SD_ROOT_AGG_DEBUG")) {
      std::printf("[sd-root-agg] debug: round trip pairs %zu -> %zu, "
                  "row_pairs %zu -> %zu, rows %d, integrality %zu\n",
                  pairs0, mipdata.presolvedModel.bilevel_.pairs.size(),
                  rpairs0, mipdata.presolvedModel.bilevel_.row_pairs.size(),
                  (int)mipdata.presolvedModel.num_row_,
                  mipdata.presolvedModel.integrality_.size());
      Highs chk;
      chk.setOptionValue("output_flag", false);
      HighsLp chklp = mipdata.presolvedModel;
      chklp.integrality_.clear();
      chklp.bilevel_ = decltype(chklp.bilevel_)();
      chk.passModel(std::move(chklp));
      chk.run();
      std::printf("[sd-root-agg] debug: appended-model LP relaxation: %s "
                  "obj %.6g\n",
                  chk.modelStatusToString(chk.getModelStatus()).c_str(),
                  chk.getInfo().objective_function_value);
    }
  }

  // Root LP warm start from the restricted aux basis -- DEFAULT OFF
  // (HBS_SD_AGGREGATE_SEED_BASIS=1 re-enables).  Measured on sdagg-root-300:
  // the seed buys nothing where the aggregation bites (interKP-500 10.79s
  // seeded vs 10.71s cold) because the root LP is cheap next to the tree,
  // and on the degenerate xu family it steers the root to a bad vertex the
  // whole tree inherits (xuLarge900-9: 149s/961 nodes seeded vs 14s/53
  // cold; five xuLarge instances regressed 18-144s, one to timeout).
  if (envFrac("HBS_SD_AGGREGATE_SEED_BASIS", 0.0) != 0.0) {
    HighsBasis& frb = mipdata.firstrootbasis;
    frb.col_status.assign(d.aux_basis.col_status.begin(),
                          d.aux_basis.col_status.begin() + d.ncol0);
    frb.row_status.assign(d.aux_basis.row_status.begin(),
                          d.aux_basis.row_status.begin() + d.nrow0);
    if (d.have_agg_row) frb.row_status.push_back(HighsBasisStatus::kLower);
    for (size_t k = 0; k < d.corners.size(); ++k)
      frb.row_status.push_back(HighsBasisStatus::kBasic);
    frb.valid = true;
    frb.alien = true;
    frb.useful = true;
  }

  std::printf(
      "[sd-root-agg] %d link(s), %d facet(s): appended %d PERMANENT row(s) "
      "(%s aux-LP row, %d corner(s)) in %.2fs, %lld simplex iterations; aux "
      "LP %.6g\n",
      (int)d.nl, (int)(d.nblock - 1), (int)nnew, d.have_agg_row ? "1" : "no",
      (int)d.corners.size(), d.secs, d.iters, d.aux_obj);
  return nnew;
}

HighsInt addSdRootAggregateCuts(HighsMipSolverData& mipdata) {
  const HighsMipSolver& mipsolver = mipdata.mipsolver;
  if (mipsolver.submip) return 0;
  // The rows path already delivered (or definitively failed to derive) at
  // presolve time; never double-deliver.
  if (mipdata.sd_root_agg_rows_done) return 0;
  const HighsLp::HighsSdTemplate& tmpl = mipsolver.model_->bilevel_.sd_template;
  if (!tmpl.aggregate_root || tmpl.links.empty()) return 0;

  HighsLpRelaxation& lp = mipdata.getLp();
  const HighsLp& rlp = lp.getLp();
  const HighsBasis root_basis = lp.getLpSolver().getBasis();
  if (!root_basis.valid ||
      (HighsInt)root_basis.col_status.size() != rlp.num_col_ ||
      (HighsInt)root_basis.row_status.size() != rlp.num_row_)
    return 0;

  // HBS_SD_AGGREGATE_WARM (default 1): warm-start the aux LP from the root
  // basis, presolve off -- the cheap path.  =0 solves it cold with its own
  // presolve (certificate-identity experiment: the dual certificate depends
  // on which optimal basis the simplex reaches; interKP measured 1415-nnz
  // warm vs 1197-nnz cold vs mode 1's 1297 -- same tree size for all).
  const bool warm = envFrac("HBS_SD_AGGREGATE_WARM", 1.0) != 0.0;
  SdAggDerivation d;
  if (!deriveSdRootAggregate(mipsolver, rlp, tmpl,
                             warm ? &root_basis : nullptr, d))
    return 0;

  // HBS_SD_AGGREGATE_PROTECT (default 1): exempt the pooled cuts from
  // every aging path and force their re-entry when violated (see
  // HighsCutPool::setProtected).  Without it the aux-LP row -- the bound
  // carrier -- ages out on its first slack stretch and cannot come back
  // through the density-biased separation score; measured 2-5x tree
  // inflation on interKP/OR/2AP.  =0 restores the unprotected first shot.
  const bool protect = envFrac("HBS_SD_AGGREGATE_PROTECT", 1.0) != 0.0;
  HighsInt pooled = 0;
  if (d.have_agg_row) {
    if (std::getenv("HBS_SD_ROOT_AGG_DEBUG")) {
      const std::vector<double>& x = lp.getSolution().col_value;
      double act = 0.0;
      for (size_t k = 0; k < d.agg_inds.size(); ++k)
        act += d.agg_vals[k] * x[d.agg_inds[k]];
      std::printf("[sd-root-agg] debug: agg row activity %.6g vs rhs %.6g "
                  "(violation %.6g), %d nnz\n",
                  act, d.agg_rhs, d.agg_rhs - act, (int)d.agg_inds.size());
    }
    const HighsInt cut = mipdata.getCutPool().addCut(
        mipsolver, d.agg_inds.data(), d.agg_vals.data(),
        (HighsInt)d.agg_inds.size(), d.agg_rhs, HighsCutSense::kGe,
        /*integral=*/false, /*propagate=*/true,
        /*extractCliques=*/false);
    if (protect) mipdata.getCutPool().setProtected(cut);
    ++pooled;
  }
  for (auto& cr : d.corners) {
    const HighsInt cut = mipdata.getCutPool().addCut(
        mipsolver, cr.inds.data(), cr.vals.data(), (HighsInt)cr.inds.size(),
        cr.rhs, HighsCutSense::kGe, /*integral=*/false,
        /*propagate=*/true,
        /*extractCliques=*/false);
    if (protect) mipdata.getCutPool().setProtected(cut);
    ++pooled;
  }

  std::printf(
      "[sd-root-agg] %d link(s), %d facet(s): pooled %d cut(s) (%s aux-LP "
      "row, %d corner(s)) in %.2fs, %lld simplex iterations; root LP %.6g -> "
      "aux LP %.6g\n",
      (int)d.nl, (int)(d.nblock - 1), (int)pooled, d.have_agg_row ? "1" : "no",
      (int)d.corners.size(), d.secs, d.iters, lp.getObjective(), d.aux_obj);
  return pooled;
}
