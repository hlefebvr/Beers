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
#include <set>
#include <vector>

#include "Highs.h"
#include "mip/HighsCutSafety.h"
#include "mip/HighsCutSense.h"
#include "mip/HighsMipSolverData.h"

namespace {

// A block row in local storage:  for the lin_sd row  coeffs >= lo
// (up = +inf), for a facet row  coeffs <= up  (lo = -inf).  Coefficients
// are kept locally so nothing ever queries a solver's matrix back.
struct BlockRow {
  std::vector<HighsInt> index;
  std::vector<double> value;
  double lo = -kHighsInf;
  double up = kHighsInf;
  // Facet metadata: family 1/2 = classic McCormick OE1/OE2, 3/4 =
  // compl-substituted C1/C2; -1 for lin_sd.  link = position in
  // tmpl.links.
  int family = -1;
  HighsInt link = -1;
};

// The presolve-end derivation: the assembled (unsolved) block and the
// pure-family regime corners.  All corner rows read  a'x >= rhs.
struct SdAggDerivation {
  struct Corner {
    int family;
    std::vector<HighsInt> inds;
    std::vector<double> vals;
    double rhs;
  };
  std::vector<Corner> corners;
  std::vector<BlockRow> block;
  HighsInt ncol0 = 0, nrow0 = 0, nl = 0;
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

// The closed-form vacuity gate at a point x of the base space: the block
// admits x iff  base(x) + sum_p min_k OE_pk(x) >= lin_sd's lower bound --
// then the extended formulation (EF: plain LP + z-block) has the same
// optimum as the plain LP at x's objective, the aggregation is provably
// vacuous, and no EF LP need ever be solved.  Returns the margin
// (>= -tol: vacuous); `scale` returns the activity scale for the
// caller's tolerance.
double sdGateMargin(const std::vector<BlockRow>& block, HighsInt ncol0,
                    HighsInt nl, const std::vector<double>& x,
                    double& scale) {
  double lin_act = 0.0, lin_lo = 0.0;
  std::vector<double> min_oe(nl, kHighsInf);
  for (const auto& r : block) {
    if (r.link < 0) {
      lin_lo = r.lo;
      for (size_t k = 0; k < r.index.size(); ++k)
        if (r.index[k] < ncol0) lin_act += r.value[k] * x[r.index[k]];
      continue;
    }
    double oe = r.up;
    for (size_t k = 0; k < r.index.size(); ++k)
      if (r.index[k] < ncol0) oe -= r.value[k] * x[r.index[k]];
    min_oe[r.link] = std::min(min_oe[r.link], oe);
  }
  double gate_val = lin_act;
  scale = std::max(1.0, std::abs(lin_act));
  for (HighsInt p = 0; p < nl; ++p) {
    if (min_oe[p] >= kHighsInf) return -kHighsInf;  // defensive
    gate_val += min_oe[p];
    scale = std::max(scale, std::abs(min_oe[p]));
  }
  return gate_val - lin_lo;
}

// Dual-aggregate the block rows (EF rows [nrow_base, ...)) into one
// globally valid row over the base columns.  Every z is free and
// zero-cost, so dual feasibility prices it out exactly; a residual z
// coefficient kills the row.  Returns false on residual/inf-side/empty.
//
// box_lower/box_upper are the base model's column bounds: the emitted row is
// delivered as a PERMANENT `>= rhs` model row, so a tiny coefficient may only
// be dropped against a compensating rhs weakening over that box (see the
// highsSafeDropTinyCoefficientsOverBox contract).  max_drop_shift caps how
// much weakening is accepted; beyond it the coefficient is kept.
bool sdAggregateBlock(const std::vector<BlockRow>& block, HighsInt ncol0,
                      HighsInt nl, HighsInt nrow_base,
                      const std::vector<double>& rdual,
                      const std::vector<double>& box_lower,
                      const std::vector<double>& box_upper,
                      double max_drop_shift, std::vector<HighsInt>& inds,
                      std::vector<double>& vals, double& rhs) {
  std::vector<double> agg(ncol0 + nl, 0.0);
  rhs = 0.0;
  for (size_t r = 0; r < block.size(); ++r) {
    const double y = rdual[nrow_base + r];
    if (std::abs(y) <= 1e-12) continue;
    const double side = y > 0 ? block[r].lo : block[r].up;
    if (std::abs(side) >= kHighsInf) return false;
    rhs += y * side;
    for (size_t k = 0; k < block[r].index.size(); ++k)
      agg[block[r].index[k]] += y * block[r].value[k];
  }
  double scale = std::abs(rhs);
  for (HighsInt c = 0; c < ncol0; ++c)
    scale = std::max(scale, std::abs(agg[c]));
  for (HighsInt c = ncol0; c < ncol0 + nl; ++c)
    if (std::abs(agg[c]) > 1e-7 * std::max(1.0, scale)) {
      std::printf("[sd-root-agg] z coefficients did not cancel (residual "
                  "%g); no aggregated row\n",
                  agg[c]);
      return false;
    }
  inds.clear();
  vals.clear();
  for (HighsInt c = 0; c < ncol0; ++c)
    if (agg[c] != 0.0) {
      inds.push_back(c);
      vals.push_back(agg[c]);
    }
  // Tiny coefficients may NOT simply be discarded here: the row is
  // `sum_c agg[c]*x_c >= rhs`, so dropping a term without weakening rhs by
  // that term's box MAXIMUM tightens the row, and this row is appended to the
  // model permanently.  The base space contains free lambda columns, where no
  // finite compensation exists and the coefficient has to survive.
  highsSafeDropTinyCoefficientsOverBox(inds, vals, rhs, HighsCutSense::kGe,
                                       box_lower, box_upper, 1e-11,
                                       max_drop_shift);
  return !inds.empty();
}

// Assemble the z-block and the regime corners from the presolved-space
// template -- NO LP is solved here.  Returns false when the coverage gate
// fails (a link without a classic facet leaves its z unbounded above and
// makes lin_sd vacuous for EVERY link).
bool deriveSdBlockAndCorners(const HighsLp& base,
                             const HighsLp::HighsSdTemplate& tmpl,
                             double max_drop_shift, SdAggDerivation& out) {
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
    double ul, uh;
    if (!lk.u_form_index.empty()) {
      // Multi-column affine recovery: u = u_form'w + u_shift (u_col is the
      // -1 sentinel).  Interval of the form over the live boxes.
      formInterval(lk.u_form_index, lk.u_form_value, base.col_lower_,
                   base.col_upper_, ul, uh);
      if (ul > -kHighsInf) ul += h;
      if (uh < kHighsInf) uh += h;
    } else {
      const double wl = base.col_lower_[lk.u_col];
      const double wu = base.col_upper_[lk.u_col];
      ul = s > 0 ? (wl <= -kHighsInf ? -kHighsInf : s * wl + h)
                 : (wu >= kHighsInf ? -kHighsInf : s * wu + h);
      uh = s > 0 ? (wu >= kHighsInf ? kHighsInf : s * wu + h)
                 : (wl <= -kHighsInf ? kHighsInf : s * wl + h);
    }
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

  // ---- coverage gate (the mode-1 rule, post-presolve). ----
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

  // ---- assemble the block rows.  z column of link p is column ncol0+p. --
  std::vector<BlockRow>& block = out.block;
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
  // The w-space coefficients of  c * u  for link lk (the constant part
  // c * u_shift is handled at the call sites): single-column recovery adds
  // c * u_scale on u_col, a multi-column u-form adds c * coef per entry.
  auto addUTerm = [](std::map<HighsInt, double>& G,
                     const HighsLp::HighsSdLink& lk, double c) {
    if (lk.u_form_index.empty()) {
      G[lk.u_col] += c * lk.u_scale;
    } else {
      for (size_t k = 0; k < lk.u_form_index.size(); ++k)
        G[lk.u_form_index[k]] += c * lk.u_form_value[k];
    }
  };
  HighsInt nfac[5] = {0, 0, 0, 0, 0};
  for (HighsInt p = 0; p < nl; ++p) {
    const HighsLp::HighsSdLink& lk = tmpl.links[p];
    const double h = lk.u_shift;
    const double g = lk.expr_shift;
    // OE1:  z <= Eu*u + Ul*expr - Ul*Eu   (family 1)
    if (e_hi[p] < kHighsInf && u_lo[p] > -kHighsInf) {
      const double Eu = e_hi[p], Ul = u_lo[p];
      std::map<HighsInt, double> G;
      addUTerm(G, lk, -Eu);
      for (size_t k = 0; k < lk.expr_index.size(); ++k)
        G[lk.expr_index[k]] += -Ul * lk.expr_value[k];
      emitFacet(p, 1, G, -Ul * Eu + Eu * h + Ul * g);
      ++nfac[1];
    }
    // OE2:  z <= Uh*expr + El*u - Uh*El   (family 2)
    if (u_hi[p] < kHighsInf && e_lo[p] > -kHighsInf) {
      const double Uh = u_hi[p], El = e_lo[p];
      std::map<HighsInt, double> G;
      addUTerm(G, lk, -El);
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
        addUTerm(G, lk, -(b - Vl));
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
      addUTerm(G, lk, -(b - Vh));
      for (size_t k = 0; k < lk.expr2_index.size(); ++k)
        G[lk.expr2_index[k]] += Uh * lk.expr2_value[k];
      emitFacet(p, 4, G, Uh * Vh + (b - Vh) * h - Uh * g2);
      ++nfac[4];
    }
  }

  // ---- regime corners (HBS_SD_AGGREGATE_CORNERS, default on): one PURE
  // row per facet family,  base + sum_p OE_{f,p} >= 0.  Substituting any
  // valid upper estimate for z_p keeps the row valid; a family missing on
  // even one link leaves that z unbounded and the row vacuous, so it is
  // emitted only under full coverage.  Pure box arithmetic, no duals. ----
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
        if (t.second != 0.0) {
          cr.inds.push_back(t.first);
          cr.vals.push_back(t.second);
        }
      cr.rhs = crhs;
      // Same contract as sdAggregateBlock: the corner is a permanent
      // `>= cr.rhs` model row, so a tiny coefficient costs a compensating rhs
      // weakening over the column box, and an unbounded column keeps its
      // coefficient.  Compensating AFTER cr.rhs is set, not before.
      highsSafeDropTinyCoefficientsOverBox(cr.inds, cr.vals, cr.rhs,
                                           HighsCutSense::kGe, base.col_lower_,
                                           base.col_upper_, 1e-11,
                                           max_drop_shift);
      if (cr.inds.empty()) continue;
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

// ---------------------------------------------------------------------------
// NONZERO CENSUS (HBS_SD_NNZ_CENSUS=1, read-only, print-only)
//
// Where do the delivered row's nonzeros LIVE?  The row is
//   base'w - sum_p sum_k alpha_pk G_pk'w >= rhs
// (sd_node_aggregate.md section 9), so its support is the UNION of
//   - the base form's support, itself the disjoint union of  d'y (group 0),
//     -b'lambda (group 1) and the bound-multiplier block (group 2), and
//   - per link p:  the lambda column(s) of p, plus supp(C_p) for the
//     classic McCormick facets and supp(D_p) for the compl-substituted ones.
// The per-link expr supports OVERLAP across links (they are rows of the same
// C / D matrices), so the union is far smaller than the sum -- which is
// exactly what decides whether per-link surgery can sparsify anything.
// Prints one `[sd-nnz]` line per instance plus per-row support lines.
// Design + measurements: bilevel/docs/sd_row_sparsification.md.
// ---------------------------------------------------------------------------
void sdNnzCensus(const HighsLp::HighsSdTemplate& tmpl, const SdAggDerivation& d,
                 const std::vector<HighsInt>* agg_inds) {
  const HighsInt nl = d.nl;
  std::set<HighsInt> U, E, V, B;
  HighsInt u_sum = 0, e_sum = 0, v_sum = 0;
  std::vector<HighsInt> e_each, v_each;
  for (HighsInt p = 0; p < nl; ++p) {
    const HighsLp::HighsSdLink& lk = tmpl.links[p];
    if (lk.u_form_index.empty()) {
      if (lk.u_col >= 0) {
        U.insert(lk.u_col);
        ++u_sum;
      }
    } else {
      for (HighsInt c : lk.u_form_index) U.insert(c);
      u_sum += (HighsInt)lk.u_form_index.size();
    }
    for (HighsInt c : lk.expr_index) E.insert(c);
    e_sum += (HighsInt)lk.expr_index.size();
    e_each.push_back((HighsInt)lk.expr_index.size());
    for (HighsInt c : lk.expr2_index) V.insert(c);
    v_sum += (HighsInt)lk.expr2_index.size();
    v_each.push_back((HighsInt)lk.expr2_index.size());
  }
  for (HighsInt c : tmpl.base_index) B.insert(c);
  auto med = [](std::vector<HighsInt> v) {
    if (v.empty()) return 0;
    std::sort(v.begin(), v.end());
    return (int)v[v.size() / 2];
  };
  // Facet census per family.
  HighsInt nfac[5] = {0, 0, 0, 0, 0};
  for (const BlockRow& r : d.block)
    if (r.family >= 1 && r.family <= 4) ++nfac[r.family];
  // Base-group images (presolved space), and how they sit inside U/E/V.
  HighsInt g_nnz[3] = {-1, -1, -1};
  HighsInt dy_in_V = -1, dy_in_E = -1, dy_outside = -1;
  const bool have_groups = tmpl.census_base_group_support.size() == 3;
  if (have_groups) {
    for (int g = 0; g < 3; ++g)
      g_nnz[g] = (HighsInt)tmpl.census_base_group_support[g].size();
    dy_in_V = dy_in_E = dy_outside = 0;
    for (HighsInt c : tmpl.census_base_group_support[0]) {
      const bool inv = V.count(c) != 0;
      const bool ine = E.count(c) != 0;
      if (inv) ++dy_in_V;
      if (ine) ++dy_in_E;
      if (!inv && !ine) ++dy_outside;
    }
  }
  // Structural support of ANY member of the family: base union every armed
  // facet's G support.  This is the floor no alpha-selection can go below.
  std::set<HighsInt> floor_set = B;
  for (const BlockRow& r : d.block) {
    if (r.family < 1) continue;
    for (HighsInt c : r.index)
      if (c < d.ncol0) floor_set.insert(c);
  }
  std::printf(
      "[sd-nnz] ncol0=%d nrow0=%d nl=%d facets=%d/%d/%d/%d "
      "base_nnz=%d base_dy=%d base_lam=%d base_bnd=%d "
      "dy_in_D=%d dy_in_C=%d dy_elsewhere=%d "
      "u_union=%d u_sum=%d expr_union=%d expr_sum=%d expr_med=%d "
      "expr2_union=%d expr2_sum=%d expr2_med=%d "
      "floor_nnz=%d agg_nnz=%d ncorners=%d\n",
      (int)d.ncol0, (int)d.nrow0, (int)nl, (int)nfac[1], (int)nfac[2],
      (int)nfac[3], (int)nfac[4], (int)B.size(), (int)g_nnz[0], (int)g_nnz[1],
      (int)g_nnz[2], (int)dy_in_V, (int)dy_in_E, (int)dy_outside,
      (int)U.size(), (int)u_sum, (int)E.size(), (int)e_sum, med(e_each),
      (int)V.size(), (int)v_sum, med(v_each), (int)floor_set.size(),
      agg_inds ? (int)agg_inds->size() : -1, (int)d.corners.size());
  // Per-delivered-row attribution of the support to the four blocks.
  auto attribute = [&](const char* what, int fam,
                       const std::vector<HighsInt>& inds) {
    HighsInt on_u = 0, on_e = 0, on_v = 0, other = 0;
    for (HighsInt c : inds) {
      if (U.count(c))
        ++on_u;
      else if (E.count(c))
        ++on_e;
      else if (V.count(c))
        ++on_v;
      else
        ++other;
    }
    std::printf("[sd-nnz-row] %s fam=%d nnz=%d on_lambda=%d on_C=%d on_D=%d "
                "on_neither=%d\n",
                what, fam, (int)inds.size(), (int)on_u, (int)on_e, (int)on_v,
                (int)other);
  };
  if (agg_inds) attribute("agg", 0, *agg_inds);
  for (const auto& cr : d.corners) attribute("corner", cr.family, cr.inds);
}

// ---------------------------------------------------------------------------
// LEVER-C SCREEN (HBS_SD_CONSTIFY_SCREEN=1, read-only, print-only)
//
// A link's facet set may be replaced by a single CONSTANT upper estimate of
// z_p -- `z_p <= max_box OE_p` -- which is valid by the same principle the
// whole family rests on (any valid upper estimate of z_p keeps lin_sd
// valid) and contributes ZERO nonzeros to the delivered row.  The screen
// measures the resulting trade-off directly, with no delivery and no tree
// perturbation:
//   * per link, the point gap  min_k boxmax(OE_pk) - min_k OE_pk(x*)  at the
//     plain-LP optimum x*: links with gap ~ 0 carry nonzeros but no strength;
//   * for K links constant-ified in ASCENDING gap order, the EF objective
//     (the root bound the family delivers -- the only thing that matters,
//     since the row's whole value is that it reproduces it exactly) and the
//     resulting aggregated row's nonzero count.
// Bound AND nnz on the same axis, one extra EF LP per K.
// ---------------------------------------------------------------------------
void sdConstifyScreen(const HighsLp& plp, const SdAggDerivation& d,
                      const HighsLp& plainlp,
                      const std::vector<double>& xstar, HighsInt agg_nnz0) {
  const HighsInt nl = d.nl, ncol0 = d.ncol0;
  if (nl <= 0 || (HighsInt)xstar.size() < ncol0) return;
  // Per-link: min over facets of OE at x*, and min over facets of the
  // facet's box maximum.  OE_pk(w) = R_pk - G_pk'w, so its box max is
  // R_pk - min_box G_pk'w.
  std::vector<double> oe_at(nl, kHighsInf), oe_box(nl, kHighsInf);
  for (const BlockRow& r : d.block) {
    if (r.link < 0) continue;
    double at = r.up, glo = 0.0;
    bool inf_lo = false;
    for (size_t k = 0; k < r.index.size(); ++k) {
      const HighsInt c = r.index[k];
      if (c >= ncol0) continue;  // the z entry
      const double a = r.value[k];
      at -= a * xstar[c];
      const double l = plp.col_lower_[c], u = plp.col_upper_[c];
      const double contrib = a > 0 ? (l <= -kHighsInf ? -kHighsInf : a * l)
                                   : (u >= kHighsInf ? -kHighsInf : a * u);
      if (contrib <= -kHighsInf)
        inf_lo = true;
      else
        glo += contrib;
    }
    oe_at[r.link] = std::min(oe_at[r.link], at);
    oe_box[r.link] =
        std::min(oe_box[r.link], inf_lo ? kHighsInf : r.up - glo);
  }
  std::vector<std::pair<double, HighsInt>> gap;
  HighsInt n_unboundable = 0, n_freegap = 0;
  double gap_sum = 0.0;
  for (HighsInt p = 0; p < nl; ++p) {
    if (oe_box[p] >= kHighsInf) {
      ++n_unboundable;  // no finite constant exists: never constant-ifiable
      continue;
    }
    const double g = oe_box[p] - oe_at[p];
    gap.emplace_back(g, p);
    gap_sum += g;
    if (g <= 1e-7 * std::max(1.0, std::abs(oe_at[p]))) ++n_freegap;
  }
  std::sort(gap.begin(), gap.end());
  const double gmed = gap.empty() ? 0.0 : gap[gap.size() / 2].first;
  std::printf("[sd-constify] nl=%d constifiable=%d unboundable=%d "
              "zero_gap=%d gap_med=%.6g gap_sum=%.6g\n",
              (int)nl, (int)gap.size(), (int)n_unboundable, (int)n_freegap,
              gmed, gap_sum);
  // The bound/nnz curve.  Each K solves one EF over a block in which the
  // first K links (ascending gap) carry ONE constant facet instead of their
  // real ones.
  auto runK = [&](HighsInt K) {
    std::vector<uint8_t> consted(nl, 0);
    for (HighsInt i = 0; i < K && i < (HighsInt)gap.size(); ++i)
      consted[gap[i].second] = 1;
    std::vector<BlockRow> blk;
    blk.reserve(d.block.size());
    for (const BlockRow& r : d.block) {
      if (r.link >= 0 && consted[r.link]) continue;
      blk.push_back(r);
    }
    for (HighsInt p = 0; p < nl; ++p) {
      if (!consted[p]) continue;
      BlockRow r;
      r.index.push_back(ncol0 + p);
      r.value.push_back(1.0);
      r.up = oe_box[p];
      r.family = 9;
      r.link = p;
      blk.push_back(std::move(r));
    }
    Highs e;
    e.setOptionValue("output_flag", false);
    e.setOptionValue("threads", 1);
    e.setOptionValue("presolve", kHighsOnString);
    HighsLp lp2 = plainlp;
    if (e.passModel(std::move(lp2)) != HighsStatus::kOk) return;
    const std::vector<double> zeros(nl, 0.0);
    std::vector<double> lbs(nl, -kHighsInf), ubs(nl, kHighsInf);
    if (e.addCols(nl, zeros.data(), lbs.data(), ubs.data(), 0, nullptr,
                  nullptr, nullptr) != HighsStatus::kOk)
      return;
    for (const BlockRow& r : blk)
      if (e.addRow(r.lo, r.up, (HighsInt)r.index.size(), r.index.data(),
                   r.value.data()) != HighsStatus::kOk)
        return;
    if (e.run() != HighsStatus::kOk ||
        e.getModelStatus() != HighsModelStatus::kOptimal) {
      std::printf("[sd-constify] K=%d EF not optimal\n", (int)K);
      return;
    }
    std::vector<HighsInt> ai;
    std::vector<double> av;
    double arhs = 0.0;
    const bool ok = sdAggregateBlock(
        blk, ncol0, nl, d.nrow0, e.getSolution().row_dual, plainlp.col_lower_,
        plainlp.col_upper_, kHighsInf, ai, av, arhs);
    std::printf("[sd-constify] K=%d EFobj=%.10g agg_nnz=%d%s\n", (int)K,
                e.getInfo().objective_function_value,
                ok ? (int)ai.size() : -1, ok ? "" : " (no agg row)");
  };
  const HighsInt nc = (HighsInt)gap.size();
  std::printf("[sd-constify] baseline agg_nnz=%d\n", (int)agg_nnz0);
  runK(0);
  if (nc > 0) {
    runK(std::max<HighsInt>(1, nc / 4));
    runK(nc / 2);
    runK((3 * nc) / 4);
    runK(nc);
  }

  // ---- FAMILY-PURE screen (the lever-A/D question): restrict every link to
  // ONE facet family and read off the bound that member delivers and its
  // nonzero count.  With one facet per link the family has a single member,
  // so this IS the regime corner's bound -- measured, not asserted.  Answers
  // "is there a SPARSER member of the family that still holds the root
  // bound?" directly: bound and nnz on the same axis.
  for (int f = 1; f <= 4; ++f) {
    HighsInt have = 0;
    for (const BlockRow& r : d.block)
      if (r.family == f) ++have;
    if (have != nl) continue;  // coverage-gate rule: partial family is vacuous
    std::vector<BlockRow> blk;
    for (const BlockRow& r : d.block)
      if (r.family < 0 || r.family == f) blk.push_back(r);
    Highs e;
    e.setOptionValue("output_flag", false);
    e.setOptionValue("threads", 1);
    e.setOptionValue("presolve", kHighsOnString);
    HighsLp lp2 = plainlp;
    if (e.passModel(std::move(lp2)) != HighsStatus::kOk) continue;
    const std::vector<double> zeros(nl, 0.0);
    std::vector<double> lbs(nl, -kHighsInf), ubs(nl, kHighsInf);
    if (e.addCols(nl, zeros.data(), lbs.data(), ubs.data(), 0, nullptr,
                  nullptr, nullptr) != HighsStatus::kOk)
      continue;
    bool ok_rows = true;
    for (const BlockRow& r : blk)
      if (e.addRow(r.lo, r.up, (HighsInt)r.index.size(), r.index.data(),
                   r.value.data()) != HighsStatus::kOk) {
        ok_rows = false;
        break;
      }
    if (!ok_rows || e.run() != HighsStatus::kOk ||
        e.getModelStatus() != HighsModelStatus::kOptimal) {
      std::printf("[sd-family] fam=%d EF not optimal\n", f);
      continue;
    }
    std::vector<HighsInt> ai;
    std::vector<double> av;
    double arhs = 0.0;
    const bool ok = sdAggregateBlock(
        blk, ncol0, nl, d.nrow0, e.getSolution().row_dual, plainlp.col_lower_,
        plainlp.col_upper_, kHighsInf, ai, av, arhs);
    std::printf("[sd-family] fam=%d EFobj=%.10g agg_nnz=%d%s\n", f,
                e.getInfo().objective_function_value, ok ? (int)ai.size() : -1,
                ok ? "" : " (no agg row)");
  }
}

}  // namespace

HighsInt addSdRootAggregateModelRows(HighsMipSolverData& mipdata) {
  HighsMipSolver& mipsolver = mipdata.mipsolver;
  if (mipsolver.submip) return 0;
  if (envFrac("HBS_SD_AGGREGATE_ROWS", 1.0) == 0.0) return 0;
  if (mipdata.sd_root_agg_rows_done) return 0;
  const HighsLp::HighsSdTemplate& tmpl = mipsolver.model_->bilevel_.sd_template;
  if (!tmpl.aggregate_root) return 0;
  // Rows are appended to the presolved model IN PLACE, so this path needs
  // model_ to be the mutable presolve copy (okSetInput repoints it there;
  // orig_model_ is const).
  if (mipsolver.model_ != &mipdata.presolvedModel) return 0;

  // DEGENERATE-LINEAR case: every link vanished under presolve (lambda
  // fixed at 0) or folded into the base, so lin_sd IS the linear row
  // base(v) >= -base_const -- append it and be done: no block, no gate,
  // no corners (every facet family is empty without links).
  if (tmpl.links.empty()) {
    if (tmpl.base_index.empty()) return 0;
    // COPY the base before passModel: tmpl aliases presolvedModel.bilevel_,
    // which the move below guts (first version appended a 0-nonzero row).
    std::vector<HighsInt> bi(tmpl.base_index.begin(), tmpl.base_index.end());
    std::vector<double> bv(tmpl.base_value.begin(), tmpl.base_value.end());
    const double blo = -tmpl.base_const;
    Highs h;
    h.setOptionValue("output_flag", false);
    // Pass a COPY, not a move: a passModel failure must leave
    // presolvedModel intact (review finding M3).
    if (h.passModel(mipdata.presolvedModel) != HighsStatus::kOk) return 0;
    mipdata.sd_root_agg_rows_done = true;
    h.addRow(blo, kHighsInf, (HighsInt)bi.size(), bi.data(), bv.data());
    mipdata.presolvedModel = h.getLp();
    // Register the appended row with the CUMULATIVE postsolve stack: a
    // restart re-presolve translates rows through origRowIndex, which
    // presolve sized WITHOUT this row -- unregistered appends shift every
    // subsequent row's original-row attribution and read out of bounds
    // (review finding C2).  appendCutsToModel gives it the same
    // no-original-row bookkeeping as LP cuts rolled in by a restart.
    mipdata.postSolveStack.appendCutsToModel(1);
    // Same domain-rebuild rule as below: presolve already sized the
    // propagation state for the row count without this row.
    mipdata.setupDomainPropagation();
    std::printf("[sd-root-agg] appended 1 PERMANENT row: the degenerate "
                "LINEAR lin_sd (%d nonzeros, all links vanished)\n",
                (int)bi.size());
    if (envFrac("HBS_SD_NNZ_CENSUS", 0.0) != 0.0)
      std::printf("[sd-nnz] DEGENERATE ncol0=%d nl=0 base_nnz=%d\n",
                  (int)mipdata.presolvedModel.num_col_, (int)bi.size());
    return 1;
  }

  SdAggDerivation d;
  // Dropping a tiny coefficient from a delivered row costs an rhs weakening
  // over the column box; accept it only up to the model's own feasibility
  // tolerance, so a wide box keeps the coefficient rather than hollowing the
  // row out.
  const double drop_shift_cap = mipdata.feastol;
  if (!deriveSdBlockAndCorners(mipdata.presolvedModel, tmpl, drop_shift_cap, d))
    return 0;
  // A successful derivation is final for this solve.
  mipdata.sd_root_agg_rows_done = true;

  // Debug harness: stash the corners and DON'T append -- the solve runs
  // clean, and cleanup evaluates every stashed row at the final
  // presolved-space incumbent, printing true violations.
  if (envFrac("HBS_SD_ROOT_AGG_CHECK", 0.0) != 0.0) {
    for (const auto& cr : d.corners)
      mipdata.sd_rows_check_.push_back(
          {cr.inds, cr.vals, cr.rhs,
           "corner-fam-" + std::to_string(cr.family)});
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

  // HBS_SD_ROOT_GATE=1 (A/B arm): defer the gate to the root LP and
  // deliver the aggregated row as a protected CUT (addSdRootAggregateCuts).
  // Measured 1.65-3x tree inflation on interKP/OR vs rows delivery -- the
  // model-row vs pool-cut residual -- so the default is the hybrid below.
  const bool gate_at_root = envFrac("HBS_SD_ROOT_GATE", 0.0) != 0.0;

  // ---- hybrid (default): plain-LP PROBE + gate at its optimum. ----
  // Vacuity is by definition "the block cannot move the plain optimum",
  // so the gate is exact at the probe point.  Vacuous (252/434 measured,
  // including the heavy tail: opm2 167s, neos-933966 40+66s, tanglegram,
  // vpphard) -> corners only, the EF is NEVER solved.  Violated -> the
  // monolithic cold EF (its own presolve; measured strictly better than
  // any warm/split variant on the heavy instances), uncapped except -t,
  // and the aggregated row is delivered as a PERMANENT row.  The probe
  // basis seeds nothing: every firstrootbasis seed measured 4-10x tree
  // inflation family-wide on degenerate LPs.
  bool have_agg_row = false;
  std::vector<HighsInt> agg_inds;
  std::vector<double> agg_vals;
  double agg_rhs = 0.0;
  if (!gate_at_root) {
    const double t0 = mipsolver.timer_.read();
    const double tl = mipsolver.options_mip_->time_limit;
    Highs probe;
    probe.setOptionValue("output_flag", false);
    probe.setOptionValue("threads", 1);
    if (tl < kHighsInf) {
      const double remaining = tl - t0;
      if (remaining <= 0) return 0;
      probe.setOptionValue("time_limit", remaining);
    }
    HighsLp plainlp = mipdata.presolvedModel;
    plainlp.integrality_.clear();
    plainlp.bilevel_ = decltype(plainlp.bilevel_)();
    bool gate_violated = false;
    double margin = 0.0;
    if (probe.passModel(plainlp) == HighsStatus::kOk &&
        probe.run() == HighsStatus::kOk &&
        probe.getModelStatus() == HighsModelStatus::kOptimal) {
      double scale = 1.0;
      margin = sdGateMargin(d.block, d.ncol0, d.nl,
                            probe.getSolution().col_value, scale);
      gate_violated = margin < -1e-6 * scale;
      std::printf("[sd-root-agg] gate at plain optimum: margin %.6g -> %s "
                  "(probe %.2fs/%lld iters)\n",
                  margin, gate_violated ? "EF" : "VACUOUS, no EF",
                  mipsolver.timer_.read() - t0,
                  (long long)probe.getInfo().simplex_iteration_count);
    } else {
      std::printf("[sd-root-agg] plain probe not optimal (%s); corners "
                  "only\n",
                  probe.modelStatusToString(probe.getModelStatus()).c_str());
    }
    // Read-only lever-C screen (HBS_SD_CONSTIFY_SCREEN): needs the plain LP
    // and the probe point AFTER the EF has consumed `plainlp`, so copy them
    // here -- only under the knob, so the default path pays nothing.
    const bool constify_screen =
        envFrac("HBS_SD_CONSTIFY_SCREEN", 0.0) != 0.0 && gate_violated;
    HighsLp screen_lp;
    std::vector<double> screen_x;
    if (constify_screen) {
      screen_lp = plainlp;
      screen_x = probe.getSolution().col_value;
    }
    if (gate_violated) {
      const double ta = mipsolver.timer_.read();
      Highs ef;
      ef.setOptionValue("output_flag", false);
      ef.setOptionValue("presolve", kHighsOnString);
      ef.setOptionValue("threads", 1);
      if (tl < kHighsInf) {
        const double remaining = tl - ta;
        if (remaining <= 0) return 0;
        ef.setOptionValue("time_limit", remaining);
      }
      // The plain probe model is reused as the EF base; z columns + block
      // rows on top, solved cold with its own presolve.
      bool ef_ok = true;
      {
        HighsLp eflp = std::move(plainlp);
        if (ef.passModel(std::move(eflp)) != HighsStatus::kOk)
          ef_ok = false;
      }
      if (ef_ok) {
        const std::vector<double> zeros(d.nl, 0.0);
        std::vector<double> lbs(d.nl, -kHighsInf), ubs(d.nl, kHighsInf);
        ef_ok = ef.addCols(d.nl, zeros.data(), lbs.data(), ubs.data(), 0,
                           nullptr, nullptr, nullptr) == HighsStatus::kOk;
      }
      if (ef_ok)
        for (const BlockRow& r : d.block)
          if (ef.addRow(r.lo, r.up, (HighsInt)r.index.size(),
                        r.index.data(), r.value.data()) != HighsStatus::kOk) {
            ef_ok = false;
            break;
          }
      if (ef_ok && ef.run() == HighsStatus::kOk &&
          ef.getModelStatus() == HighsModelStatus::kOptimal) {
        have_agg_row = sdAggregateBlock(
            d.block, d.ncol0, d.nl, d.nrow0, ef.getSolution().row_dual,
            mipdata.presolvedModel.col_lower_,
            mipdata.presolvedModel.col_upper_, drop_shift_cap, agg_inds,
            agg_vals, agg_rhs);
        // DIAGNOSTIC (HBS_SD_NNZ_CENSUS): how much MIXING does the
        // dual-optimal alpha actually do?  alpha_pk = nu_pk / mu_0 lives on
        // the per-link simplex; a link with ONE active facet sits at a
        // vertex and contributes only that family's support, while a link
        // with several active facets forces the union of their supports
        // into the row.  This is the statistic that decides whether the
        // delivered row's support is FORCED or merely chosen.
        if (envFrac("HBS_SD_NNZ_CENSUS", 0.0) != 0.0) {
          const std::vector<double>& rd = ef.getSolution().row_dual;
          std::vector<HighsInt> act(d.nl, 0);
          HighsInt act_fam[5] = {0, 0, 0, 0, 0};
          for (size_t r = 0; r < d.block.size(); ++r) {
            if (d.block[r].link < 0) continue;
            if (std::abs(rd[d.nrow0 + r]) <= 1e-12) continue;
            ++act[d.block[r].link];
            if (d.block[r].family >= 1 && d.block[r].family <= 4)
              ++act_fam[d.block[r].family];
          }
          HighsInt hist[6] = {0, 0, 0, 0, 0, 0};
          for (HighsInt p = 0; p < d.nl; ++p)
            ++hist[std::min<HighsInt>(act[p], 5)];
          std::printf("[sd-active] nl=%d links_with_0/1/2/3/4+_active_facets="
                      "%d/%d/%d/%d/%d active_by_fam=%d/%d/%d/%d\n",
                      (int)d.nl, (int)hist[0], (int)hist[1], (int)hist[2],
                      (int)hist[3], (int)(hist[4] + hist[5]),
                      (int)act_fam[1], (int)act_fam[2], (int)act_fam[3],
                      (int)act_fam[4]);
        }
        std::printf("[sd-root-agg] EF solved cold in %.2fs, %lld simplex "
                    "iterations, EF LP %.6g; %s\n",
                    mipsolver.timer_.read() - ta,
                    (long long)ef.getInfo().simplex_iteration_count,
                    ef.getInfo().objective_function_value,
                    have_agg_row ? "aggregated row derived"
                                 : "no aggregated row");
      } else {
        std::printf("[sd-root-agg] EF LP not optimal (%s); corners only\n",
                    ef.modelStatusToString(ef.getModelStatus()).c_str());
      }
      if (constify_screen)
        sdConstifyScreen(mipdata.presolvedModel, d, screen_lp, screen_x,
                         have_agg_row ? (HighsInt)agg_inds.size() : -1);
    }
  }

  // Read-only nonzero census (HBS_SD_NNZ_CENSUS): print-only, changes
  // nothing about what is appended below.
  if (envFrac("HBS_SD_NNZ_CENSUS", 0.0) != 0.0)
    sdNnzCensus(tmpl, d, have_agg_row ? &agg_inds : nullptr);

  // Append the derived rows as PERMANENT model rows through a Highs
  // wrapper (setup-time only; keeps the HighsLp invariants without
  // hand-editing the matrix).
  HighsInt nnew = (have_agg_row ? 1 : 0) + (HighsInt)d.corners.size();
  if (nnew > 0) {
    Highs h;
    h.setOptionValue("output_flag", false);
    // Pass a COPY, not a move: a passModel failure must leave
    // presolvedModel intact -- model_ still points at it and the solve
    // continues (review finding M3).  One presolved-model copy, once per
    // solve, is noise.
    if (h.passModel(mipdata.presolvedModel) != HighsStatus::kOk)
      return 0;
    if (have_agg_row)
      h.addRow(agg_rhs, kHighsInf, (HighsInt)agg_inds.size(),
               agg_inds.data(), agg_vals.data());
    // HBS_SD_ROOT_AGG_ONLY_FAM: 0 (default) all families; 12 = classic
    // McCormick corners only; f = that family alone (isolation).
    const int only_fam = (int)envFrac("HBS_SD_ROOT_AGG_ONLY_FAM", 0.0);
    HighsInt appended_corners = 0;
    for (const auto& cr : d.corners) {
      if (only_fam == 12 && cr.family > 2) continue;
      if (only_fam != 0 && only_fam != 12 && cr.family != only_fam) continue;
      h.addRow(cr.rhs, kHighsInf, (HighsInt)cr.inds.size(), cr.inds.data(),
               cr.vals.data());
      ++appended_corners;
    }
    nnew = (have_agg_row ? 1 : 0) + appended_corners;
    mipdata.presolvedModel = h.getLp();
    // Register the appended rows with the CUMULATIVE postsolve stack so a
    // restart re-presolve keeps origRowIndex aligned (review finding C2;
    // same bookkeeping as LP cuts rolled in by a restart).
    if (nnew > 0) mipdata.postSolveStack.appendCutsToModel(nnew);
    // The domain, row-wise matrix and propagation coefficients were built
    // INSIDE presolve (HPresolve calls setupDomainPropagation before this
    // hook runs), sized for the row count WITHOUT these rows; runSetup
    // rebuilds the transpose but NOT the domain's per-row state, and the
    // mismatch fabricates propagation deductions (measured: a false
    // Infeasible on OR5x250).  Rebuild the whole propagation state.
    mipdata.setupDomainPropagation();
  }

  if (gate_at_root) {
    // Arm the root gate: the block is stashed unsolved.
    mipdata.sd_gate_.armed = true;
    mipdata.sd_gate_.done = false;
    mipdata.sd_gate_.ncol0 = d.ncol0;
    mipdata.sd_gate_.nl = d.nl;
    mipdata.sd_gate_.block.clear();
    mipdata.sd_gate_.block.reserve(d.block.size());
    for (BlockRow& r : d.block) {
      HighsMipSolverData::SdRootAggGate::Row gr;
      gr.index = std::move(r.index);
      gr.value = std::move(r.value);
      gr.lo = r.lo;
      gr.up = r.up;
      gr.link = r.link;
      mipdata.sd_gate_.block.push_back(std::move(gr));
    }
  }

  std::printf(
      "[sd-root-agg] %d link(s), %d facet(s): appended %d PERMANENT row(s) "
      "(%s EF-LP row, %d corner(s))%s\n",
      (int)d.nl, (int)(d.block.size() - 1), (int)nnew,
      have_agg_row ? "1" : "no", (int)d.corners.size(),
      gate_at_root ? ", root gate armed" : "");
  return nnew;
}

HighsInt addSdRootAggregateCuts(HighsMipSolverData& mipdata) {
  const HighsMipSolver& mipsolver = mipdata.mipsolver;
  if (mipsolver.submip) return 0;
  HighsMipSolverData::SdRootAggGate& gate = mipdata.sd_gate_;
  if (!gate.armed || gate.done) return 0;

  HighsLpRelaxation& lp = mipdata.getLp();
  const HighsLp& rlp = lp.getLp();
  // Restart or dimension drift disarms the gate: the stash is bound to the
  // presolved space it was built in.
  if (rlp.num_col_ != gate.ncol0) {
    gate.armed = false;
    return 0;
  }
  const std::vector<double>& x = lp.getSolution().col_value;
  if ((HighsInt)x.size() < gate.ncol0) return 0;

  // ---- the vacuity gate, closed form at the root optimum v*: the block
  // admits v* iff  base(v*) + sum_p min_k OE_pk(v*) >= lin_sd's lower
  // bound -- then the EF optimum EQUALS the root optimum, the
  // aggregation is provably vacuous, and no LP is ever solved for it. ----
  double lin_act = 0.0, lin_lo = 0.0;
  std::vector<double> min_oe(gate.nl, kHighsInf);
  double act_scale = 1.0;
  for (const auto& r : gate.block) {
    if (r.link < 0) {
      lin_lo = r.lo;
      for (size_t k = 0; k < r.index.size(); ++k)
        if (r.index[k] < gate.ncol0) lin_act += r.value[k] * x[r.index[k]];
      continue;
    }
    double oe = r.up;
    for (size_t k = 0; k < r.index.size(); ++k)
      if (r.index[k] < gate.ncol0) oe -= r.value[k] * x[r.index[k]];
    min_oe[r.link] = std::min(min_oe[r.link], oe);
  }
  double gate_val = lin_act;
  for (HighsInt p = 0; p < gate.nl; ++p) {
    if (min_oe[p] >= kHighsInf) {
      gate.done = true;  // defensive; coverage gate should prevent this
      return 0;
    }
    gate_val += min_oe[p];
    act_scale = std::max(act_scale, std::abs(min_oe[p]));
  }
  act_scale = std::max(act_scale, std::abs(lin_act));
  const double tol = 1e-6 * act_scale;
  const double margin = gate_val - lin_lo;
  if (margin >= -tol) {
    std::printf("[sd-root-agg] gate: block admits the root optimum (margin "
                "%.6g); aggregation provably vacuous, no EF solved\n",
                margin);
    gate.done = true;
    return 0;
  }

  // ---- gate violated: the block will move the root bound.  Solve the EF
  // NOW, warm from the root basis when it is usable, uncapped except by
  // -t.  (The warm-vs-cold certificate-identity experiment is concluded:
  // both derive the same bound on a different pivot path, see
  // docs/sd_aggregation.md; the former HBS_SD_AGGREGATE_WARM knob is
  // retired.) ----
  const double t0 = mipsolver.timer_.read();
  const double tl = mipsolver.options_mip_->time_limit;
  const HighsBasis root_basis = lp.getLpSolver().getBasis();
  const bool basis_ok = root_basis.valid &&
                        (HighsInt)root_basis.col_status.size() == rlp.num_col_ &&
                        (HighsInt)root_basis.row_status.size() == rlp.num_row_;
  Highs ef;
  ef.setOptionValue("output_flag", false);
  ef.setOptionValue("presolve", basis_ok ? kHighsOffString : kHighsOnString);
  ef.setOptionValue("threads", 1);
  if (tl < kHighsInf) {
    const double remaining = tl - t0;
    if (remaining <= 0) {
      gate.done = true;
      return 0;
    }
    ef.setOptionValue("time_limit", remaining);
  }
  {
    HighsLp eflp = rlp;
    eflp.integrality_.clear();
    eflp.bilevel_ = decltype(eflp.bilevel_)();
    if (ef.passModel(std::move(eflp)) != HighsStatus::kOk) return 0;
  }
  {
    const std::vector<double> zeros(gate.nl, 0.0);
    std::vector<double> lbs(gate.nl, -kHighsInf), ubs(gate.nl, kHighsInf);
    if (ef.addCols(gate.nl, zeros.data(), lbs.data(), ubs.data(), 0, nullptr,
                   nullptr, nullptr) != HighsStatus::kOk)
      return 0;
  }
  for (const auto& r : gate.block)
    if (ef.addRow(r.lo, r.up, (HighsInt)r.index.size(), r.index.data(),
                  r.value.data()) != HighsStatus::kOk)
      return 0;
  if (basis_ok) {
    HighsBasis b = root_basis;
    b.col_status.resize(gate.ncol0 + gate.nl, HighsBasisStatus::kZero);
    b.row_status.resize(rlp.num_row_ + (HighsInt)gate.block.size(),
                        HighsBasisStatus::kBasic);
    ef.setBasis(b, "HighsSdRootAggregate");
  }
  gate.done = true;
  if (ef.run() != HighsStatus::kOk ||
      ef.getModelStatus() != HighsModelStatus::kOptimal) {
    std::printf("[sd-root-agg] EF LP not optimal (%s); no aggregated cut\n",
                ef.modelStatusToString(ef.getModelStatus()).c_str());
    return 0;
  }

  // ---- dual aggregation of the BLOCK rows only: a nonnegative
  // combination of valid rows, taking each row's bound on the side its
  // multiplier sign makes valid.  Every z is free and zero-cost, so dual
  // feasibility prices it out exactly; a residual z coefficient (free
  // column, no box to charge it to) kills the row. ----
  const HighsInt nrow_lp = rlp.num_row_;
  const std::vector<double>& rdual = ef.getSolution().row_dual;
  std::vector<double> agg(gate.ncol0 + gate.nl, 0.0);
  double rhs = 0.0;
  for (size_t r = 0; r < gate.block.size(); ++r) {
    const double y = rdual[nrow_lp + r];
    if (std::abs(y) <= 1e-12) continue;
    const double side = y > 0 ? gate.block[r].lo : gate.block[r].up;
    if (std::abs(side) >= kHighsInf) return 0;
    rhs += y * side;
    for (size_t k = 0; k < gate.block[r].index.size(); ++k)
      agg[gate.block[r].index[k]] += y * gate.block[r].value[k];
  }
  double scale = std::abs(rhs);
  for (HighsInt c = 0; c < gate.ncol0; ++c)
    scale = std::max(scale, std::abs(agg[c]));
  for (HighsInt c = gate.ncol0; c < gate.ncol0 + gate.nl; ++c)
    if (std::abs(agg[c]) > 1e-7 * std::max(1.0, scale)) {
      std::printf("[sd-root-agg] z coefficients did not cancel (residual "
                  "%g); no aggregated cut\n",
                  agg[c]);
      return 0;
    }
  std::vector<HighsInt> inds;
  std::vector<double> vals;
  for (HighsInt c = 0; c < gate.ncol0; ++c)
    if (agg[c] != 0.0) {
      inds.push_back(c);
      vals.push_back(agg[c]);
    }
  // Same contract as sdAggregateBlock (this is its second copy, on the
  // HBS_SD_ROOT_GATE arm): the cut is `sum_c agg[c]*x_c >= rhs` and goes into
  // the GLOBAL pool, so a dropped tiny coefficient must be compensated over
  // the GLOBAL column box, and a free column keeps its coefficient.
  highsSafeDropTinyCoefficientsOverBox(
      inds, vals, rhs, HighsCutSense::kGe, mipdata.getDomain().col_lower_,
      mipdata.getDomain().col_upper_, 1e-11, mipdata.feastol);
  if (inds.empty()) {
    // Should not happen behind a violated gate; harmless if it does.
    std::printf("[sd-root-agg] vacuous despite violated gate (numerics); "
                "no aggregated cut\n");
    return 0;
  }

  if (std::getenv("HBS_SD_ROOT_AGG_DEBUG")) {
    double act = 0.0;
    for (size_t k = 0; k < inds.size(); ++k) act += vals[k] * x[inds[k]];
    std::printf("[sd-root-agg] debug: agg row activity %.6g vs rhs %.6g "
                "(violation %.6g), %d nnz\n",
                act, rhs, rhs - act, (int)inds.size());
  }

  // Deliver as a PROTECTED cut (see HighsCutPool::setProtected): exempt
  // from every aging path and force-selected when violated, since the
  // per-nonzero efficacy score and the parallelism filter structurally
  // discard dense bound carriers.  HBS_SD_AGGREGATE_PROTECT=0 opts out.
  const HighsInt cut = mipdata.getCutPool().addCut(
      mipsolver, inds.data(), vals.data(), (HighsInt)inds.size(), rhs,
      HighsCutSense::kGe,
      /*integral=*/false, /*propagate=*/true,
      /*extractCliques=*/false);
  if (envFrac("HBS_SD_AGGREGATE_PROTECT", 1.0) != 0.0)
    mipdata.getCutPool().setProtected(cut);

  std::printf(
      "[sd-root-agg] gate violated (margin %.6g): EF solved %s in %.2fs, "
      "%lld simplex iterations, EF LP %.6g; pooled 1 protected aggregated "
      "cut (%d nnz)\n",
      margin, basis_ok ? "warm" : "cold", mipsolver.timer_.read() - t0,
      (long long)ef.getInfo().simplex_iteration_count,
      ef.getInfo().objective_function_value, (int)inds.size());
  return 1;
}
