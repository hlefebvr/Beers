/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
#include "beers/mip/SdRootAggregate.h"

#include "beers/util/env_flag.hpp"
#include "beers/util/log_layout.hpp"
#include "beers/lp_iface/BeersObjectLp.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <set>
#include <type_traits>
#include <vector>

#include "Highs.h"
#include "mip/CutSafety.h"
#include "mip/HighsLpRelaxation.h"
#include "mip/CutSense.h"
#include "mip/HighsMipSolverData.h"

namespace beers {
namespace mip {

// The EF's block rows (BlockRow::index, HighsInt) go to the LP interface's
// addRows unconverted.
static_assert(std::is_same<LpIndex, HighsInt>::value,
              "SdRootAggregate passes HighsInt index arrays as LpIndex");

namespace {

// REPORTING.  Everything tagged [sd-root-agg] that is NOT behind a BEERS_*
// environment gate fires on the DEFAULT path -- the SD root block is
// unconditional -- so it must go through highsLogUser, not std::printf.  A
// printf from inside libbeers reaches stdout whatever the embedder set
// output_flag / log_to_console / log_stream / the user log callback to, and
// this is a library.  HighsLogType::kInfo carries no prefix, so the bytes on
// stdout are unchanged for the default output_flag=true runs that the
// benchmark tooling greps.  The BEERS_*-gated debug dumps deliberately stay on
// std::printf: they are opt-in and are wanted regardless of log settings.
//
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
  // The coverage gate's verdict: the first link without any facet, or -1.
  HighsInt uncovered_link = -1;
};

// Interval of the affine form val'x + shift over the current column boxes,
// rounded outward (BoxInterval): it encloses the form's exact range.
void formInterval(const std::vector<HighsInt>& idx,
                  const std::vector<HighsCDouble>& val,
                  const std::vector<double>& cl, const std::vector<double>& cu,
                  const HighsCDouble& shift, double& lo, double& hi) {
  BoxInterval box(shift);
  for (size_t k = 0; k < idx.size(); ++k)
    box.add(val[k], cl[idx[k]], cu[idx[k]]);
  lo = box.lower();
  hi = box.upper();
}

// Intersect a live (presolved-box) interval with the template's stored
// original-space interval; on a crossed (numerically empty) intersection
// keep the stored one -- the conservative pre-presolve information.  Both
// are rounded outward where they are built (formInterval here, the KKT
// reformulation's cix_box_bounds and the presolve remap for the stored
// ones), so each, and with it the intersection, encloses the form's exact
// range.
void intersectBox(double live_lo, double live_hi, double stored_lo,
                  double stored_hi, double& lo, double& hi) {
  lo = std::max(live_lo, stored_lo);
  hi = std::min(live_hi, stored_hi);
  if (lo > hi + 1e-9) {
    lo = stored_lo;
    hi = stored_hi;
  }
}

// The -V gate for every [sd-root-agg] detail line below.  The DEFAULT view
// keeps ONE row out of this whole mechanism -- what the extended formulation
// cost, what it yielded and what the solved model gained -- because that is
// the only part with a wall-clock price and a model consequence.
bool sdVerbose() { return beers::util::beers_verbose(); }

double envFrac(const char* name, double dflt) {
  // Shared parser: off-words mean 0.0 (the raw strtod fallback used to make
  // "BEERS_X=off" return the default, which for default-ON gates meant ON),
  // and a non-numeric typo warns and keeps the default.
  return beers::util::beers_env_double(name, dflt);
}

// The closed-form test at a point x of the base space: the block admits x
// iff  base(x) + sum_p min_k OE_pk(x) >= lin_sd's lower bound.  At the
// optimum x of an LP whose rows the block implies (the first root LP: the
// presolved model and the corner rows) the extended formulation (EF: the
// presolved model + z-block) then has the same optimum, so the aggregated
// row cannot add anything and no EF LP need ever be solved.  Returns the
// margin (>= -tol: no gain); `scale` returns the activity scale for the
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
// safeDropTinyCoefficientsOverBox contract).  max_drop_shift caps how
// much weakening is accepted; beyond it the coefficient is kept.
bool sdAggregateBlock(const HighsLogOptions& log_options,
                      const std::vector<BlockRow>& block, HighsInt ncol0,
                      HighsInt nl, HighsInt nrow_base,
                      const std::vector<double>& rdual,
                      const std::vector<double>& box_lower,
                      const std::vector<double>& box_upper,
                      double max_drop_shift, std::vector<HighsInt>& inds,
                      std::vector<double>& vals, double& rhs) {
  // The coefficients and sum_r y_r * side_r in double-double with exact
  // products; each coefficient is rounded once with its residual charged to
  // the side (below), and the side is rounded down once at the end: a double
  // sum over large sides loses the row's validity.
  std::vector<HighsCDouble> agg(ncol0 + nl, HighsCDouble(0.0));
  HighsCDouble exact_rhs = 0.0;
  for (size_t r = 0; r < block.size(); ++r) {
    const double y = rdual[nrow_base + r];
    if (std::abs(y) <= 1e-12) continue;
    const double side = y > 0 ? block[r].lo : block[r].up;
    if (std::abs(side) >= kHighsInf) return false;
    exact_rhs += HighsCDouble(y) * side;
    for (size_t k = 0; k < block[r].index.size(); ++k)
      agg[block[r].index[k]] += HighsCDouble(y) * block[r].value[k];
  }
  // The z-residual test is ABSOLUTE, deliberately: it must NOT scale with
  // the row's own magnitude.  z columns are FREE and ZERO-COST, so there is
  // no box to charge a residual coefficient against -- unlike the base
  // columns below, where safeDropTinyCoefficientsOverBox can pay for a
  // dropped term with a compensating rhs weakening.  ANY surviving z
  // coefficient invalidates the projected row, whatever the row scale, as
  // the comment above already said.  The former test was
  // `> 1e-7 * std::max(1.0, scale)` with `scale` the row's own magnitude;
  // measured over 159 curated instances that bar reached 1.9e-2, while the
  // largest residual ever observed was 1.1e-13.  So the loose test was
  // never actually admitting a bad row on this benchmark set -- but it was
  // seven orders of magnitude of unearned headroom on a soundness guard.
  for (HighsInt c = ncol0; c < ncol0 + nl; ++c)
    if (std::abs(double(agg[c])) > 1e-9) {
      if (sdVerbose())
        highsLogUser(log_options, HighsLogType::kInfo,
                   "[sd-root-agg] z coefficients did not cancel (residual "
                   "%g); no aggregated row\n",
                   double(agg[c]));
      return false;
    }
  // Each coefficient is rounded to a double a_c and the rounding residual
  // d_c = agg_c - a_c is paid for on the side: sum_c a_c x_c >= rhs -
  // sum_c max_box(d_c x_c), the maximum taken at the upper bound for d_c > 0
  // and at the lower bound for d_c < 0.  When that bound is infinite the
  // coefficient is rounded the other way, so the residual changes sign and
  // the other bound pays (roundCoefficientOverBox).  A column free on
  // both sides cannot pay: a coefficient on it that is not a double leaves
  // no valid row with double coefficients, so no row is built.
  inds.clear();
  vals.clear();
  for (HighsInt c = 0; c < ncol0; ++c) {
    double a = 0.0;
    if (!roundCoefficientOverBox(agg[c], box_lower[c], box_upper[c],
                                      CutSense::kGe, a, exact_rhs)) {
      if (sdVerbose())
        highsLogUser(log_options, HighsLogType::kInfo,
                     "[sd-root-agg] coefficient of free column %d is not a "
                     "double; no aggregated row\n",
                     (int)c);
      return false;
    }
    if (a != 0.0) {
      inds.push_back(c);
      vals.push_back(a);
    }
  }
  // Tiny coefficients may NOT simply be discarded here: the row is
  // `sum_c agg[c]*x_c >= rhs`, so dropping a term without weakening rhs by
  // that term's box MAXIMUM tightens the row, and this row is appended to the
  // model permanently.  The base space contains free lambda columns, where no
  // finite compensation exists and the coefficient has to survive.
  safeDropTinyCoefficientsOverBox(inds, vals, exact_rhs,
                                       CutSense::kGe, box_lower,
                                       box_upper, 1e-11, max_drop_shift);
  rhs = roundCutRhs(exact_rhs, CutSense::kGe);
  return !inds.empty();
}

// The coverage rule of one link: the block emits at least one facet for its
// z column.  Four families can: classic OE1/OE2 (need a C_p x box:
// have1/have2) and, when the link carries the compl-substituted form, C1/C2
// (need a D_p y box: have3/have4).  [ul, uh] is the u box, [el, eh] the expr
// box, [vl, vh] the expr2 box; gate_mix = false is the classic-only rule
// (BEERS_SD_GATE_MIX=0).  The root gate (deriveSdBlockAndCorners) and the
// stored-box policy (sdTemplateCoveredOnStoredBoxes) both apply it, on
// their own boxes; the two must agree for the block to be sound.
bool sdLinkCovered(double ul, double uh, double el, double eh, double vl,
                   double vh, bool has_compl_form, bool gate_mix) {
  const bool have1 = eh < kHighsInf && ul > -kHighsInf;
  const bool have2 = uh < kHighsInf && el > -kHighsInf;
  const bool have3 =
      gate_mix && has_compl_form && ul > -kHighsInf && vl > -kHighsInf;
  const bool have4 =
      gate_mix && has_compl_form && uh < kHighsInf && vh < kHighsInf;
  return have1 || have2 || have3 || have4;
}

// Per-link boxes: the presolved-space interval intersected with the
// template's stored original-space bounds, all in ORIGINAL u/expr values
// (u = u_scale*w[u_col] + u_shift, or u_form'w + u_shift; expr = f'w +
// expr_shift; v = expr2'w + expr2_shift).  v stays [-inf, inf] without the
// compl-substituted form.
void sdLinkBoxes(const HighsLp& base, const HighsLp::SdLink& lk,
                 double& u_lo, double& u_hi, double& e_lo, double& e_hi,
                 double& v_lo, double& v_hi) {
  BoxInterval ubox(lk.u_shift);
  if (!lk.u_form_index.empty()) {
    // Multi-column affine recovery: u = u_form'w + u_shift (u_col is the
    // -1 sentinel).  Interval of the form over the live boxes.
    for (size_t k = 0; k < lk.u_form_index.size(); ++k)
      ubox.add(lk.u_form_value[k], base.col_lower_[lk.u_form_index[k]],
               base.col_upper_[lk.u_form_index[k]]);
  } else {
    ubox.add(lk.u_scale, base.col_lower_[lk.u_col],
             base.col_upper_[lk.u_col]);
  }
  intersectBox(ubox.lower(), ubox.upper(), lk.u_lb, lk.u_ub, u_lo, u_hi);

  double fl, fh;
  formInterval(lk.expr_index, lk.expr_value, base.col_lower_,
               base.col_upper_, lk.expr_shift, fl, fh);
  intersectBox(fl, fh, lk.expr_lb, lk.expr_ub, e_lo, e_hi);

  v_lo = -kHighsInf;
  v_hi = kHighsInf;
  if (lk.has_compl_form) {
    double gl, gh;
    formInterval(lk.expr2_index, lk.expr2_value, base.col_lower_,
                 base.col_upper_, lk.expr2_shift, gl, gh);
    intersectBox(gl, gh, lk.expr2_lb, lk.expr2_ub, v_lo, v_hi);
  }
}

// CONSTANT-FACTOR FOLD, before anything reads the link list.
//
// z_p = u_p * expr_p.  When either factor's box (live presolved bounds
// intersected with the stored original-space box, sdLinkBoxes) is a single
// point, that factor IS the constant at every feasible point of the
// presolved model, so z_p is LINEAR and exact:
//     u_p in [c, c]     =>  z_p = c * expr_p = c*(expr'w + expr_shift)
//     expr_p in [e, e]  =>  z_p = e * u_p    = e*(u-form'w + u_shift)
// The term is MOVED into the base form -- the same arithmetic
// remapSdTemplate does for a lambda or expr that presolve REMOVED
// (links_folded / links_expr_folded) -- and the link is dropped.  This is
// not the forbidden term drop (an incomplete sum is not a valid
// inequality): nothing is estimated away, the sum is unchanged at every
// feasible point.  The SAME rule already ran at template construction on
// the stored boxes alone (KktReformulation::setup_sd_aggregate_root_template,
// original-space indices -- e.g. C1.e's and dead rows' [0, 0] lambdas never
// become links); here it catches what presolve collapsed since: a link
// whose live u or expr box became a point without the columns being
// removed.
// The compl-substituted data of a folded link goes with it (no z, so no
// facet of any family).  A constant v box is NOT folded: z = b*u - u*v
// holds only at complementary points -- fine for a facet, not for an exact
// replacement of z.
//
// Exact equality, no tolerance: a "nearly constant" factor keeps its
// (tight, valid) McCormick facets instead.  The live boxes are rounded
// outward (formInterval), so a point box [c, c] means the exact range of
// the factor's form is the double c itself and the fold's c is exact; a
// form whose exact constant value is not a double leaves a box one unit in
// the last place wide and keeps its facets.  Returns the number of links
// folded; `out` is filled only when that is > 0, with the base form merged
// through an accumulation map (zeros dropped).
HighsInt foldConstantSdLinks(const HighsLp& base,
                             const HighsLp::SdTemplate& tmpl,
                             HighsLp::SdTemplate& out) {
  std::vector<char> fold(tmpl.links.size(), 0);
  std::map<HighsInt, HighsCDouble> acc;
  HighsCDouble cst = 0.0;
  HighsInt nfold = 0;
  for (size_t p = 0; p < tmpl.links.size(); ++p) {
    const HighsLp::SdLink& lk = tmpl.links[p];
    double ul, uh, el, eh, vl, vh;
    sdLinkBoxes(base, lk, ul, uh, el, eh, vl, vh);
    if (ul == uh && ul > -kHighsInf && ul < kHighsInf) {
      const double c = ul;
      if (c != 0.0) {
        for (size_t k = 0; k < lk.expr_index.size(); ++k)
          acc[lk.expr_index[k]] += HighsCDouble(c) * lk.expr_value[k];
        cst += HighsCDouble(c) * lk.expr_shift;
      }
    } else if (el == eh && el > -kHighsInf && el < kHighsInf) {
      const double e = el;
      if (e != 0.0) {
        if (lk.u_form_index.empty()) {
          acc[lk.u_col] += HighsCDouble(e) * lk.u_scale;
        } else {
          for (size_t k = 0; k < lk.u_form_index.size(); ++k)
            acc[lk.u_form_index[k]] += HighsCDouble(e) * lk.u_form_value[k];
        }
        cst += HighsCDouble(e) * lk.u_shift;
      }
    } else {
      continue;
    }
    fold[p] = 1;
    ++nfold;
  }
  if (nfold == 0) return 0;
  for (size_t k = 0; k < tmpl.base_index.size(); ++k)
    acc[tmpl.base_index[k]] += tmpl.base_value[k];
  // lin_sd reads base'w + sum_p z_p >= -base_const: the side -base_const
  // pays for each coefficient's rounding over the column box, and
  // base_const rounds up.  A coefficient on a free column that is not a
  // double folds nothing: the links keep their facets.
  HighsCDouble side = -(cst + tmpl.base_const);
  std::vector<HighsInt> base_index;
  std::vector<double> base_value;
  for (const auto& t : acc) {
    double a = 0.0;
    if (!roundCoefficientOverBox(t.second, base.col_lower_[t.first],
                                      base.col_upper_[t.first],
                                      CutSense::kGe, a, side))
      return 0;
    if (a == 0.0) continue;
    base_index.push_back(t.first);
    base_value.push_back(a);
  }
  out = tmpl;
  out.links.clear();
  for (size_t p = 0; p < tmpl.links.size(); ++p)
    if (!fold[p]) out.links.push_back(tmpl.links[p]);
  out.base_index = std::move(base_index);
  out.base_value = std::move(base_value);
  out.base_const = -roundCutRhs(side, CutSense::kGe);
  return nfold;
}

// Assemble the z-block and the regime corners from the presolved-space
// template -- NO LP is solved here.  Returns false when the coverage gate
// fails (a link without a classic facet leaves its z unbounded above and
// makes lin_sd vacuous for EVERY link).
bool deriveSdBlockAndCorners(const HighsLp& base,
                             const HighsLp::SdTemplate& tmpl,
                             double max_drop_shift, bool corners,
                             SdAggDerivation& out) {
  const HighsInt nrow0 = base.num_row_;
  const HighsInt ncol0 = base.num_col_;
  const HighsInt nl = (HighsInt)tmpl.links.size();
  out.ncol0 = ncol0;
  out.nrow0 = nrow0;
  out.nl = nl;

  // ---- per-link boxes (sdLinkBoxes). ----
  std::vector<double> u_lo(nl), u_hi(nl), e_lo(nl), e_hi(nl);
  std::vector<double> v_lo(nl, -kHighsInf), v_hi(nl, kHighsInf);
  for (HighsInt p = 0; p < nl; ++p)
    sdLinkBoxes(base, tmpl.links[p], u_lo[p], u_hi[p], e_lo[p], e_hi[p],
                v_lo[p], v_hi[p]);

  // ---- coverage gate (post-presolve) -- the ONLY coverage gate. ----
  // A link is covered when the block below will emit at least one facet for
  // its z column; otherwise that z is unbounded above and lin_sd is vacuous
  // for EVERY link.  Four families are emitted -- classic OE1/OE2 (need a
  // C_p x box: have1/have2) and, when the link carries the compl-substituted
  // form, C1/C2 (need a D_p y box: have3/have4) -- and this mirrors, term
  // for term, their emission conditions below (C1's dominance suppression
  // only triggers when Ul==0 and e_hi<inf, i.e. when OE1 is emitted anyway,
  // so no accepted link is left without a facet).  The links reaching here
  // have already lost every constant-factor term (foldConstantSdLinks), so a
  // link whose factor is known exactly can no longer veto the block.  The
  // build-time gate that used to pre-screen this on ORIGINAL-space boxes is
  // deleted: it saw strictly less than this one.  BEERS_SD_GATE_MIX=0 reverts
  // to the classic-only coverage rule (an ablation; C1/C2 facets are still
  // emitted for the links the classic rule covers).
  const bool gate_mix =
      beers::util::beers_env_on("BEERS_SD_GATE_MIX", true);
  for (HighsInt p = 0; p < nl; ++p) {
    if (!sdLinkCovered(u_lo[p], u_hi[p], e_lo[p], e_hi[p], v_lo[p], v_hi[p],
                       tmpl.links[p].has_compl_form, gate_mix)) {
      out.uncovered_link = p;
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
  // Facet emitter:  z_p + G'w <= R,  G given as an accumulation map.  R is
  // a sum of bound products and G's entries are sums of products, both in
  // double-double; each coefficient is rounded with its residual paid on R
  // over the column box, and R is rounded up once.  A facet whose
  // coefficient on a free column is not a double is not emitted (dropping a
  // facet only weakens the block).
  auto emitFacet = [&](HighsInt p, int family,
                       const std::map<HighsInt, HighsCDouble>& G,
                       HighsCDouble R) {
    BlockRow r;
    r.index.push_back(ncol0 + p);
    r.value.push_back(1.0);
    for (const auto& t : G) {
      double a = 0.0;
      if (!roundCoefficientOverBox(t.second, base.col_lower_[t.first],
                                        base.col_upper_[t.first],
                                        CutSense::kLe, a, R))
        return false;
      if (a == 0.0) continue;
      r.index.push_back(t.first);
      r.value.push_back(a);
    }
    r.up = roundCutRhs(R, CutSense::kLe);
    r.family = family;
    r.link = p;
    block.push_back(std::move(r));
    return true;
  };
  // The w-space coefficients of  c * u  for link lk (the constant part
  // c * u_shift is handled at the call sites): single-column recovery adds
  // c * u_scale on u_col, a multi-column u-form adds c * coef per entry.
  auto addUTerm = [](std::map<HighsInt, HighsCDouble>& G,
                     const HighsLp::SdLink& lk, const HighsCDouble& c) {
    if (lk.u_form_index.empty()) {
      G[lk.u_col] += c * lk.u_scale;
    } else {
      for (size_t k = 0; k < lk.u_form_index.size(); ++k)
        G[lk.u_form_index[k]] += c * lk.u_form_value[k];
    }
  };
  HighsInt nfac[5] = {0, 0, 0, 0, 0};
  std::vector<HighsInt> link_facets(nl, 0);
  for (HighsInt p = 0; p < nl; ++p) {
    const HighsLp::SdLink& lk = tmpl.links[p];
    const double h = lk.u_shift;
    const HighsCDouble g = lk.expr_shift;
    // OE1:  z <= Eu*u + Ul*expr - Ul*Eu   (family 1)
    if (e_hi[p] < kHighsInf && u_lo[p] > -kHighsInf) {
      const double Eu = e_hi[p], Ul = u_lo[p];
      std::map<HighsInt, HighsCDouble> G;
      addUTerm(G, lk, HighsCDouble(-Eu));
      for (size_t k = 0; k < lk.expr_index.size(); ++k)
        G[lk.expr_index[k]] += HighsCDouble(-Ul) * lk.expr_value[k];
      if (emitFacet(p, 1, G,
                    HighsCDouble(-Ul) * Eu + HighsCDouble(Eu) * h +
                        HighsCDouble(Ul) * g)) {
        ++nfac[1];
        ++link_facets[p];
      }
    }
    // OE2:  z <= Uh*expr + El*u - Uh*El   (family 2)
    if (u_hi[p] < kHighsInf && e_lo[p] > -kHighsInf) {
      const double Uh = u_hi[p], El = e_lo[p];
      std::map<HighsInt, HighsCDouble> G;
      addUTerm(G, lk, HighsCDouble(-El));
      for (size_t k = 0; k < lk.expr_index.size(); ++k)
        G[lk.expr_index[k]] += HighsCDouble(-Uh) * lk.expr_value[k];
      if (emitFacet(p, 2, G,
                    HighsCDouble(-Uh) * El + HighsCDouble(Uh) * g +
                        HighsCDouble(El) * h)) {
        ++nfac[2];
        ++link_facets[p];
      }
    }
    if (!lk.has_compl_form) continue;
    const double b = lk.compl_b;
    const HighsCDouble g2 = lk.expr2_shift;
    // C1:  z <= (b - Vl)*u - Ul*v + Ul*Vl   (family 3), with the mode-1
    // dominance merge: at Ul == 0 it collapses to z <= (b - Vl)*u, which
    // the OE1 coefficient Eu implies whenever (b - Vl) >= Eu (u >= 0).  The
    // slope b - Vl is exact in double-double; it enters the u coefficients
    // and the side unrounded.
    if (u_lo[p] > -kHighsInf && v_lo[p] > -kHighsInf) {
      const double Ul = u_lo[p], Vl = v_lo[p];
      const HighsCDouble slope = HighsCDouble(b) - Vl;
      const bool dominated =
          Ul == 0.0 && e_hi[p] < kHighsInf && slope >= e_hi[p];
      if (!dominated) {
        std::map<HighsInt, HighsCDouble> G;
        addUTerm(G, lk, -slope);
        for (size_t k = 0; k < lk.expr2_index.size(); ++k)
          G[lk.expr2_index[k]] += HighsCDouble(Ul) * lk.expr2_value[k];
        if (emitFacet(p, 3, G,
                      HighsCDouble(Ul) * Vl + slope * h -
                          HighsCDouble(Ul) * g2)) {
          ++nfac[3];
          ++link_facets[p];
        }
      }
    }
    // C2:  z <= (b - Vh)*u - Uh*v + Uh*Vh   (family 4)
    if (u_hi[p] < kHighsInf && v_hi[p] < kHighsInf) {
      const double Uh = u_hi[p], Vh = v_hi[p];
      const HighsCDouble slope = HighsCDouble(b) - Vh;
      std::map<HighsInt, HighsCDouble> G;
      addUTerm(G, lk, -slope);
      for (size_t k = 0; k < lk.expr2_index.size(); ++k)
        G[lk.expr2_index[k]] += HighsCDouble(Uh) * lk.expr2_value[k];
      if (emitFacet(p, 4, G,
                    HighsCDouble(Uh) * Vh + slope * h -
                        HighsCDouble(Uh) * g2)) {
        ++nfac[4];
        ++link_facets[p];
      }
    }
  }
  // A link whose every facet had a coefficient no bound could pay for is
  // uncovered after all: its z is unbounded above, as at the coverage gate.
  for (HighsInt p = 0; p < nl; ++p)
    if (link_facets[p] == 0) {
      out.uncovered_link = p;
      return false;
    }

  // ---- regime corners (bilevel_sd_root_corners, default on): one PURE
  // row per facet family,  base + sum_p OE_{f,p} >= 0.  Substituting any
  // valid upper estimate for z_p keeps the row valid; a family missing on
  // even one link leaves that z unbounded and the row vacuous, so it is
  // emitted only under full coverage.  Pure box arithmetic, no duals. ----
  if (corners) {
    for (int fam = 1; fam <= 4; ++fam) {
      if (nfac[fam] != nl) continue;
      std::map<HighsInt, HighsCDouble> acc;
      for (size_t k = 0; k < tmpl.base_index.size(); ++k)
        acc[tmpl.base_index[k]] += tmpl.base_value[k];
      HighsCDouble crhs = -tmpl.base_const;
      for (const BlockRow& r : block) {
        if (r.family != fam) continue;
        crhs -= r.up;
        for (size_t k = 0; k < r.index.size(); ++k) {
          if (r.index[k] >= ncol0) continue;  // the z entry itself
          acc[r.index[k]] -= r.value[k];
        }
      }
      // The coefficient sums are exact in double-double; each is rounded
      // with its residual paid on the side over the column box, and a
      // corner whose coefficient on a free column is not a double is not
      // emitted.
      SdAggDerivation::Corner cr;
      cr.family = fam;
      bool payable = true;
      for (const auto& t : acc) {
        double a = 0.0;
        if (!roundCoefficientOverBox(t.second, base.col_lower_[t.first],
                                          base.col_upper_[t.first],
                                          CutSense::kGe, a, crhs)) {
          payable = false;
          break;
        }
        if (a != 0.0) {
          cr.inds.push_back(t.first);
          cr.vals.push_back(a);
        }
      }
      if (!payable) continue;
      // Same contract as sdAggregateBlock: the corner is a permanent
      // `>= cr.rhs` model row, so a tiny coefficient costs a compensating rhs
      // weakening over the column box, and an unbounded column keeps its
      // coefficient.  The side is rounded down once, after the drop.
      safeDropTinyCoefficientsOverBox(cr.inds, cr.vals, crhs,
                                           CutSense::kGe, base.col_lower_,
                                           base.col_upper_, 1e-11,
                                           max_drop_shift);
      cr.rhs = roundCutRhs(crhs, CutSense::kGe);
      if (cr.inds.empty()) continue;
      const double dbg_level = envFrac("BEERS_SD_ROOT_AGG_DEBUG", 0.0);
      if (dbg_level != 0.0) {
        const size_t cap = dbg_level >= 2.0 ? cr.inds.size() : 12;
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
// DELIVERY GUARD: every index of a row about to be appended must address a
// column of the model it is appended TO.
//
// WHY THIS EXISTS AND WHY IT IS *NOT* REDUNDANT WITH addRow's OWN CHECK.
// Every row assembled here is indexed in PRESOLVED column space, because the
// template it is built from was pushed through the postsolve map by
// remapSdTemplate.  If any path ever hands us a template that was NOT
// remapped, its indices are still in ORIGINAL KKT column space, and then
// exactly two things can happen:
//
//   (a) max(index) >= presolved num_col_.  addRow rejects the row, returns
//       kError and adds nothing.  Survivable ONLY if the caller checks the
//       return -- which is the other half of this fix.
//
//   (b) max(index) <  presolved num_col_, i.e. presolve happened to remove
//       few enough columns that the stale original indices are still in
//       range.  addRow's validation is a pure RANGE test, so it sees nothing
//       wrong and SUCCEEDS -- attaching the base coefficients to entirely
//       unrelated presolved columns.  The result is a permanent, invalid
//       model row: a silently wrong optimum or a false Infeasible, with no
//       error anywhere.
//
// Case (b) is why a future reader must not "simplify" this away as duplicated
// work.  addRow cannot distinguish a correct row from a stale-index row, and
// neither can anything downstream -- this is the last point in the pipeline
// where the distinction is still cheap to enforce.  We cannot verify the
// indices are the RIGHT columns (nothing here knows the intended mapping), but
// we can refuse the one shape that is certainly wrong, and we make the same
// refusal loud so the underlying remap gap gets fixed rather than absorbed.
bool sdRootAggIndicesDeliverable(const HighsLogOptions& log_options,
                                 const HighsLp& lp,
                                 const std::vector<HighsInt>& inds,
                                 const char* what) {
  const HighsInt ncol = lp.num_col_;
  for (size_t k = 0; k < inds.size(); ++k) {
    if (inds[k] >= 0 && inds[k] < ncol) continue;
    highsLogUser(log_options, HighsLogType::kWarning,
                 "[sd-root-agg] REFUSED to append %s: index %d of %d is "
                 "outside the presolved column space [0, %d) -- the template "
                 "was not mapped into presolved space, so its coefficients "
                 "would land on the WRONG columns.  No row appended.\n",
                 what, (int)inds[k], (int)inds.size(), (int)ncol);
    return false;
  }
  return true;
}

}  // namespace

bool sdTemplateCoveredOnStoredBoxes(const HighsLp::SdTemplate& tmpl) {
  const bool gate_mix =
      beers::util::beers_env_on("BEERS_SD_GATE_MIX", true);
  for (const HighsLp::SdLink& lk : tmpl.links) {
    const double ul = lk.u_lb, uh = lk.u_ub;
    const double el = lk.expr_lb, eh = lk.expr_ub;
    // Constant factor: the root folds it (foldConstantSdLinks).
    if (ul == uh && ul > -kHighsInf && ul < kHighsInf) continue;
    if (el == eh && el > -kHighsInf && el < kHighsInf) continue;
    if (!sdLinkCovered(ul, uh, el, eh, lk.expr2_lb, lk.expr2_ub,
                       lk.has_compl_form, gate_mix))
      return false;
  }
  return true;
}

bool sdSingleFacetProjection(
    const std::vector<HighsInt>& base_index,
    const std::vector<double>& base_value, double base_const,
    const std::vector<std::vector<HighsInt>>& facet_index,
    const std::vector<std::vector<double>>& facet_value,
    const std::vector<double>& facet_up, const std::vector<double>& box_lower,
    const std::vector<double>& box_upper, std::vector<HighsInt>& inds,
    std::vector<double>& vals, double& rhs) {
  std::map<HighsInt, HighsCDouble> acc;
  for (size_t k = 0; k < base_index.size(); ++k)
    acc[base_index[k]] += base_value[k];
  HighsCDouble exact_rhs = -base_const;
  for (size_t p = 0; p < facet_up.size(); ++p) {
    exact_rhs -= facet_up[p];
    for (size_t k = 0; k < facet_index[p].size(); ++k)
      acc[facet_index[p][k]] -= facet_value[p][k];
  }
  inds.clear();
  vals.clear();
  for (const auto& t : acc) {
    double a = 0.0;
    if (!roundCoefficientOverBox(t.second, box_lower[t.first],
                                      box_upper[t.first], CutSense::kGe,
                                      a, exact_rhs)) {
      inds.clear();
      vals.clear();
      return false;
    }
    if (a != 0.0) {
      inds.push_back(t.first);
      vals.push_back(a);
    }
  }
  rhs = roundCutRhs(exact_rhs, CutSense::kGe);
  return true;
}

bool sdAggregateExtendedFormulationRow(
    const HighsLogOptions& log_options,
    const std::vector<std::vector<HighsInt>>& row_index,
    const std::vector<std::vector<double>>& row_value,
    const std::vector<double>& row_lower, const std::vector<double>& row_upper,
    HighsInt ncol0, HighsInt nl, HighsInt nrow_base,
    const std::vector<double>& row_duals, const std::vector<double>& box_lower,
    const std::vector<double>& box_upper, double max_drop_shift,
    std::vector<HighsInt>& inds, std::vector<double>& vals, double& rhs) {
  std::vector<BlockRow> block(row_index.size());
  for (size_t r = 0; r < block.size(); ++r) {
    block[r].index = row_index[r];
    block[r].value = row_value[r];
    block[r].lo = row_lower[r];
    block[r].up = row_upper[r];
  }
  return sdAggregateBlock(log_options, block, ncol0, nl, nrow_base, row_duals,
                          box_lower, box_upper, max_drop_shift, inds, vals,
                          rhs);
}

LpSolveResult sdBlockLpRaceAnswer(BeersObjectLp& lp,
                                  const HighsLpRelaxation::RaceOutcome& race,
                                  const char* what, double time_left,
                                  const HighsLogOptions& log_options,
                                  bool verbose, bool clean_resolve_only,
                                  bool& errored, bool& lane_installed) {
  LpSolveResult answer = race.dual_result;
  lane_installed = false;
  if (race.winner <= 0) return answer;
  // A dual that reached its optimum after a lane had won (it stops only
  // where it polls the flag) leaves the LP optimal already: its answer
  // stands, and the lane's basis is not installed and re-solved.
  if (race.dual_result.call_status != LpReturn::kError &&
      race.dual_result.status == LpStatus::kOptimal) {
    if (verbose)
      highsLogUser(log_options, HighsLogType::kInfo,
                   "[root-race] %s: lane %s won, but the dual reached its "
                   "optimum first on its own object; its answer stands\n",
                   what, race.lane_name.c_str());
    return answer;
  }
  LpSolveRequest warm_request;
  if (time_left < kHighsInf) warm_request.time_limit = time_left;
  LpSolveResult warm_result;
  lane_installed = true;
  LpReturn resolve_return = LpReturn::kError;
  if (lp.setBasis(race.lane_basis) != LpReturn::kError)
    resolve_return = lp.solve(warm_request, warm_result);
  if (resolve_return == LpReturn::kOk ||
      (resolve_return == LpReturn::kWarning && !clean_resolve_only)) {
    // The dual's discarded iterations, the winner's own pivots and the warm
    // re-solve are the simplex work behind this LP, and the dual's work and
    // the re-solve's are the work done on this thread (for the first LP,
    // they are credited to the root with its basis, the yardstick of the
    // root heuristics' budgets).  A lane's work ran on another thread and
    // stays out, as in the main root's race.  The re-solve is a simplex
    // solve on the caller's object, so its basis, values and duals are
    // those of a simplex optimum of that object.
    const LpCount lane_pivots =
        race.lane_method == LpMethod::kBarrier
            ? race.lane_result.crossover_iterations +
                  race.lane_finish_iterations
            : race.lane_result.simplex_iterations;
    warm_result.simplex_iterations =
        std::max<LpCount>(0, race.dual_result.simplex_iterations) +
        std::max<LpCount>(0, lane_pivots) +
        std::max<LpCount>(0, warm_result.simplex_iterations);
    warm_result.work =
        std::max(0.0, race.dual_result.work) + std::max(0.0, warm_result.work);
    answer = warm_result;
  } else {
    errored = true;
  }
  if (verbose)
    highsLogUser(log_options, HighsLogType::kInfo,
                 "[root-race] %s: winner %s installed: warm re-solve %s\n",
                 what, race.lane_name.c_str(), lpStatusToString(answer.status));
  return answer;
}

// Rebuilds the global domain for a model with appended rows and registers
// the cut pool and the conflict pool on it again, as presolve does for the
// domain it leaves behind (HPresolve::run).  setupDomainPropagation replaces
// the global domain, and the assignment destroys the old domain's pool
// propagators; without the registration the tree would run without cut and
// conflict propagation for the rest of the solve.
static void rebuildGlobalDomainWithPools(HighsMipSolverData& mipdata) {
  mipdata.setupDomainPropagation();
  mipdata.getDomain().addCutpool(mipdata.getCutPool());
  mipdata.getDomain().addConflictPool(mipdata.getConflictPool());
}

// Adopts the wrapper's model, with the rows just appended, as the presolved
// model.  Highs::addRow stores the matrix row-wise when the new rows carry
// more nonzeros than the matrix held before (HighsSparseMatrix::addRows), which
// happens when presolve has reduced the model to a few nonzeros.  Every reader
// of the presolved model (the row-wise transpose of setupDomainPropagation, the
// LP relaxation, the cut and conflict pools) takes the matrix to be
// column-wise: read as column starts, row starts address past the index
// array or give a different matrix.
// Append the permanent row lo <= a x to `h`.  addRow drops every
// coefficient at or below the solver's small_matrix_value without touching
// the side, which is not valid for a `>=` row in general; the derivation's
// own drop (safeDropTinyCoefficientsOverBox at 1e-11) keeps a
// coefficient it cannot pay for over the column's box.  So the delivery
// applies the same box-paid drop at the delivery threshold first: a tiny
// coefficient on a bounded column is dropped with its cost paid into the
// side (within max_shift), and a row that still holds one is refused.  What
// reaches addRow then has no tiny coefficient, addRow adds it as given, and
// the row count must grow by one.  (Before, addRow dropped a 4.4e-16
// coefficient on lb02104 and returned kWarning; the row landed while the
// caller counted it as refused, and the next restart's presolve sized the
// postsolve row map below the model and threw.)
static bool sdRootDeliverRow(Highs& h, double lo, std::vector<HighsInt> inds,
                             std::vector<double> vals,
                             const std::vector<double>& col_lower,
                             const std::vector<double>& col_upper,
                             double max_shift) {
  const double tiny = h.getOptions().small_matrix_value;
  HighsCDouble rhs = lo;
  safeDropTinyCoefficientsOverBox(inds, vals, rhs, CutSense::kGe,
                                       col_lower, col_upper, tiny, max_shift);
  for (double a : vals)
    if (std::abs(a) <= tiny) return false;
  if (inds.empty()) return false;
  const double side = roundCutRhs(rhs, CutSense::kGe);
  const HighsInt before = h.getNumRow();
  const HighsStatus st =
      h.addRow(side, kHighsInf, (HighsInt)inds.size(), inds.data(), vals.data());
  assert(st == HighsStatus::kOk);
  (void)st;
  return h.getNumRow() == before + 1;
}

static void adoptModelWithAppendedRows(HighsMipSolverData& mipdata,
                                       const Highs& h) {
  mipdata.presolvedModel = h.getLp();
  mipdata.presolvedModel.ensureColwise();
}

HighsInt addSdRootAggregateModelRows(HighsMipSolverData& mipdata) {
  HighsMipSolver& mipsolver = mipdata.mipsolver;
  const HighsLogOptions& log_options = mipsolver.options_mip_->log_options;
  if (mipsolver.submip) return 0;
  if (!mipsolver.options_mip_->bilevel_sd_root_block) return 0;
  if (mipdata.sd_root_.sd_root_agg_rows_done) return 0;
  const HighsLp::SdTemplate& tmpl0 =
      mipsolver.model_->bilevel_.sd_template;
  if (!tmpl0.aggregate_root) return 0;
  // Rows are appended to the presolved model IN PLACE, so this path needs
  // model_ to be the mutable presolve copy (okSetInput repoints it there;
  // orig_model_ is const).
  if (mipsolver.model_ != &mipdata.presolvedModel) return 0;

  // Constant-factor links are linear: fold them into the base form before
  // anything reads the link list (foldConstantSdLinks).  Everything below --
  // the degenerate-linear test, the coverage gate, the block and its z
  // layout, the corners, the first LP's test margin, the EF -- reads the
  // folded template `tmpl`, never tmpl0.  A local copy only when something
  // folded; the solving model's template itself is left as remapped.
  HighsLp::SdTemplate folded_tmpl;
  const HighsInt n_folded =
      foldConstantSdLinks(mipdata.presolvedModel, tmpl0, folded_tmpl);
  const HighsLp::SdTemplate& tmpl = n_folded > 0 ? folded_tmpl : tmpl0;

  // -V census of the lambda boxes the block is built over: how many links
  // reach the root with a finite u upper / lower corner (live presolved box
  // intersected with the stored one).  Diagnostic only.
  if (sdVerbose() && !tmpl.links.empty()) {
    HighsInt n_uhi = 0, n_ulo = 0;
    for (const HighsLp::SdLink& lk : tmpl.links) {
      double ul, uh, el, eh, vl, vh;
      sdLinkBoxes(mipdata.presolvedModel, lk, ul, uh, el, eh, vl, vh);
      if (uh < kHighsInf) ++n_uhi;
      if (ul > -kHighsInf) ++n_ulo;
    }
    highsLogUser(log_options, HighsLogType::kInfo,
                 "[sd-root-agg] lambda boxes at the root: %d of %d links "
                 "with a finite u upper corner, %d with a finite lower\n",
                 (int)n_uhi, (int)tmpl.links.size(), (int)n_ulo);
  }

  // THE root verdict row of the Single-level Reformulation block, printed
  // exactly once per derivation on every outcome (default view, not -V):
  // how many links reached the root, how many folded, the verdict, and the
  // wall cost of the remap, the first LP and the EF.  Reporting only;
  // nothing reads these timings.
  const double report_start = mipsolver.timer_.read();
  double first_lp_secs = -1.0;
  double ef_secs = 0.0;
  bool ef_solved = false;
  auto reportRoot = [&](const std::string& verdict) {
    char head[160];
    std::snprintf(head, sizeof(head), "%d link%s after remap",
                  (int)tmpl0.links.size(),
                  tmpl0.links.size() == 1 ? "" : "s");
    std::string v = head;
    if (n_folded > 0)
      v += " (" + std::to_string((long long)n_folded) +
           " folded: constant factor)";
    v += ": " + verdict;
    char cost[160];
    int n = std::snprintf(cost, sizeof(cost), " [remap %.2fs",
                          mipdata.counters_.sd_remap_secs);
    if (first_lp_secs >= 0.0 && n > 0 && n < (int)sizeof(cost))
      n += std::snprintf(cost + n, sizeof(cost) - n, ", first LP %.2fs",
                         first_lp_secs);
    if ((ef_solved || ef_secs > 0.0) && n > 0 && n < (int)sizeof(cost))
      n += std::snprintf(cost + n, sizeof(cost) - n, ", EF %.2fs", ef_secs);
    if (beers::util::beers_verbose()) {
      v += cost;
      v += "]";
    }
    v += beers::util::log_paren(beers::util::log_secs(
        mipdata.counters_.sd_remap_secs + mipsolver.timer_.read() - report_start));
    highsLogUser(log_options, HighsLogType::kInfo, "%s",
                 beers::util::log_row("SD root block", v).c_str());
  };

  // DEGENERATE-LINEAR case: every link vanished under presolve (lambda
  // fixed at 0) or folded into the base, so lin_sd IS the linear row
  // base(v) >= -base_const -- append it and be done: no block, no gate,
  // no corners (every facet family is empty without links).
  if (tmpl.links.empty()) {
    if (tmpl.base_index.empty()) {
      reportRoot("no bilinear term and an empty base form, nothing to "
                 "append");
      return 0;
    }
    // COPY the base before passModel: tmpl aliases presolvedModel.bilevel_,
    // which the move below guts (first version appended a 0-nonzero row).
    std::vector<HighsInt> bi(tmpl.base_index.begin(), tmpl.base_index.end());
    std::vector<double> bv(tmpl.base_value.begin(), tmpl.base_value.end());
    const double blo = -tmpl.base_const;
    // Guard BEFORE any Highs object is built: a stale (unmapped) template is
    // a bug upstream, not a condition to recover from, so refuse cheaply and
    // say so.  See sdRootAggIndicesDeliverable for why addRow's own range
    // check is not a substitute.
    if (!sdRootAggIndicesDeliverable(log_options, mipdata.presolvedModel, bi,
                                     "the degenerate LINEAR lin_sd")) {
      reportRoot("linear SD row REFUSED (unmapped indices)");
      return 0;
    }
    Highs h;
    h.setOptionValue("output_flag", false);
    // Pass a COPY, not a move: a passModel failure must leave
    // presolvedModel intact (review finding M3).
    if (h.passModel(mipdata.presolvedModel) != HighsStatus::kOk) {
      reportRoot("linear SD row not appended (passModel failed)");
      return 0;
    }
    // CHECK THE RETURN.  This used to be ignored, with
    // sd_root_agg_rows_done set BEFORE the call -- so a rejected addRow left
    // the solver believing a row had been delivered: the latch was set, the
    // postsolve stack was told to account for a row that does not exist, and
    // the log reported a successful append.  A failed append must be a
    // complete no-op instead, so the same-shaped M3 rule as passModel above
    // applies: presolvedModel is only overwritten on success.
    // sdRootDeliverRow: a tiny coefficient is paid over its box or the row
    // is refused, so what addRow receives it adds as given.
    if (!sdRootDeliverRow(h, blo, bi, bv, mipdata.presolvedModel.col_lower_,
                          mipdata.presolvedModel.col_upper_, mipdata.feastol)) {
      highsLogUser(log_options, HighsLogType::kWarning,
                   "[sd-root-agg] REFUSED to append the degenerate LINEAR "
                   "lin_sd: addRow rejected the row (%d nonzeros) against the "
                   "presolved model (%d columns).  No row appended, nothing "
                   "registered with the postsolve stack.\n",
                   (int)bi.size(), (int)mipdata.presolvedModel.num_col_);
      reportRoot("linear SD row REFUSED by addRow");
      return 0;
    }
    // Only NOW is the delivery real: latch the one-shot, adopt the model.
    mipdata.sd_root_.sd_root_agg_rows_done = true;
    adoptModelWithAppendedRows(mipdata, h);
    // Keep a stable postsolve index for the appended model row across restarts.
    mipdata.postSolveStack.appendRowsToModel(1);
    // Same domain-rebuild rule as below: presolve already sized the
    // propagation state for the row count without this row.
    rebuildGlobalDomainWithPools(mipdata);
    if (sdVerbose())
      highsLogUser(log_options, HighsLogType::kInfo,
                 "[sd-root-agg] appended 1 PERMANENT row: the degenerate "
                 "LINEAR lin_sd (%d nonzeros, all links vanished)\n",
                 (int)bi.size());
    reportRoot("linear, 1 row appended (" +
               std::to_string((long long)bi.size()) + " nonzeros)");
    return 1;
  }

  SdAggDerivation d;
  // Dropping a tiny coefficient from a delivered row costs an rhs weakening
  // over the column box; accept it only up to the model's own feasibility
  // tolerance, so a wide box keeps the coefficient rather than hollowing the
  // row out.
  const double drop_shift_cap = mipdata.feastol;
  if (!deriveSdBlockAndCorners(mipdata.presolvedModel, tmpl, drop_shift_cap,
                               mipsolver.options_mip_->bilevel_sd_root_corners,
                               d)) {
    reportRoot("skipped: link " + std::to_string((long long)d.uncovered_link) +
               " has no overestimator in presolved space, so the SD row "
               "would be vacuous for every link");
    return 0;
  }
  // A successful derivation is final for this solve.
  mipdata.sd_root_.sd_root_agg_rows_done = true;

  // ---- One facet per link: the corner IS the projection. ----
  //
  // With a single facet  z_p <= R_p - G_p(v)  per link the extended
  // formulation
  //     { plain(v),  base(v) + sum_p z_p >= lo,  z_p <= R_p - G_p(v) }
  // projects onto v EXACTLY (Fourier-Motzkin on the free z_p, whose only
  // other occurrence is the +1 in lin_sd) as the single inequality
  //     base(v) + sum_p (R_p - G_p(v)) >= lo,
  // which is verbatim the family corner assembled above -- the corner
  // builder subtracts exactly R_p from the rhs and G_p from the row for
  // every facet of the covering family, and the coverage gate nfac[f]==nl
  // can hold for at most one family once the total facet count equals nl.
  // The aggregated row could only be a positive multiple of that corner,
  // so there is nothing for the test below to decide: the corner is
  // appended once and the root LP is solved directly.
  //
  // The same projection holds when the single surviving facets belong to
  // DIFFERENT families: then no corner exists (a corner needs its family
  // on every link), and the projection row is built here in closed form
  // -- it is the row the EF would aggregate to -- and appended in the
  // corner's place.  No LP is solved for it at any model size.  It stands
  // in for the aggregated row, so bilevel_sd_root_ef=off (corners only)
  // does not build it.
  const bool one_facet_per_link =
      d.nl >= 1 && (HighsInt)(d.block.size() - 1) == d.nl;
  // Built here only when no corner covers the links: mixed families, or
  // bilevel_sd_root_corners=off.
  bool projection_built = false;
  if (one_facet_per_link && d.corners.empty() &&
      mipsolver.options_mip_->bilevel_sd_root_ef) {
    std::vector<std::vector<HighsInt>> facet_index;
    std::vector<std::vector<double>> facet_value;
    std::vector<double> facet_up;
    for (const BlockRow& r : d.block) {
      if (r.link < 0) continue;
      facet_index.emplace_back();
      facet_value.emplace_back();
      for (size_t k = 0; k < r.index.size(); ++k)
        if (r.index[k] < d.ncol0) {
          facet_index.back().push_back(r.index[k]);
          facet_value.back().push_back(r.value[k]);
        }
      facet_up.push_back(r.up);
    }
    SdAggDerivation::Corner row;
    row.family = 0;
    const bool payable = sdSingleFacetProjection(
        tmpl.base_index, tmpl.base_value, tmpl.base_const, facet_index,
        facet_value, facet_up, mipdata.presolvedModel.col_lower_,
        mipdata.presolvedModel.col_upper_, row.inds, row.vals, row.rhs);
    // The same permanent-row contract as the corners: a dropped tiny
    // coefficient is paid for by an rhs weakening over the column box.  The
    // projection's side is rounded down already; it moves here only by a
    // drop, which is rounded down again.
    HighsCDouble row_rhs = row.rhs;
    safeDropTinyCoefficientsOverBox(
        row.inds, row.vals, row_rhs, CutSense::kGe,
        mipdata.presolvedModel.col_lower_, mipdata.presolvedModel.col_upper_,
        1e-11, drop_shift_cap);
    row.rhs = roundCutRhs(row_rhs, CutSense::kGe);
    if (payable && !row.inds.empty()) {
      d.corners.push_back(std::move(row));
      projection_built = true;
    }
  }
  if (one_facet_per_link && sdVerbose())
    highsLogUser(log_options, HighsLogType::kInfo,
                 "[sd-root-agg] one facet per link (%d links): the "
                 "projection row is %s, no LP here\n",
                 (int)d.nl,
                 projection_built   ? "built in closed form"
                 : d.corners.empty() ? "not built (no corner covers the links)"
                                     : "the corner");

  // Every corner must address the presolved columns before it enters any
  // LP; a refused corner is left out of the first LP and of the model
  // alike, so the two keep the same rows.
  {
    std::vector<SdAggDerivation::Corner> deliverable;
    for (auto& cr : d.corners)
      if (sdRootAggIndicesDeliverable(log_options, mipdata.presolvedModel,
                                      cr.inds, "an SD corner row"))
        deliverable.push_back(std::move(cr));
    d.corners = std::move(deliverable);
  }

  // ---- The order: corners, first LP, test, (EF, aggregated row). ----
  //
  // 1. The corner rows are box arithmetic and valid without any LP, so
  //    the first LP of the root is the presolved model WITH them; no LP is
  //    ever solved without the corners.
  // 2. At its optimum x the closed-form test (sdGateMargin) asks whether
  //    the aggregated row could add anything.  The z-block implies every
  //    corner, so the EF optimum is at least this LP's optimum; if x
  //    satisfies the block, the two are equal and the aggregated row adds
  //    nothing beyond the corners.  The EF is then never solved.
  // 3. Otherwise the EF is solved: the presolved model (without the
  //    corners: implied by the block, they only steer the EF to a worse
  //    certificate) plus one free zero-cost z column per link and the block
  //    rows, cold, with its own presolve, uncapped except -t.  Its row
  //    duals give the aggregated row.
  // 4. The root LP starts from the first LP's basis
  //    (seedRootLpFromFirstLp).  Without an aggregated row it is the first
  //    LP itself; with one, that row is appended after the corners and
  //    enters basic, and the dual simplex re-solves across it.
  bool have_agg_row = false;
  // bilevel_sd_root_ef=off: corners only.  Neither the first LP nor the
  // EF is solved here, so there is no aggregated row, no test, no root
  // seed and no first-LP heuristic seed.
  const bool ef_enabled = mipsolver.options_mip_->bilevel_sd_root_ef;
  // The verdict, reported as the block row once the appended-row count is
  // known (ef_solved / ef_secs / first_lp_secs are declared with
  // reportRoot).
  std::string verdict;
  if (!ef_enabled)
    verdict = "EF off (bilevel_sd_root_ef=off), corners only";
  else if (one_facet_per_link)
    verdict = projection_built
                  ? "one facet per link, projection row built"
                  : "one facet per link, the corner is the projection";
  // The first LP's basis, kept until the model rows are known.
  bool first_lp_basis_kept = false;
  mipdata.sd_root_.sd_seed_root_lp = false;
  mipdata.sd_root_.sd_first_lp_basis = HighsBasis();
  mipdata.sd_root_.sd_first_lp_iters = 0;
  mipdata.sd_root_.sd_first_lp_ticks = 0.0;
  std::vector<HighsInt> agg_inds;
  std::vector<double> agg_vals;
  double agg_rhs = 0.0;
  if (!one_facet_per_link && ef_enabled) {
    const double t0 = mipsolver.timer_.read();
    const double tl = mipsolver.options_mip_->time_limit;
    // Solved the way the root LP is solved (the relaxation's simplex
    // settings), not with a solver's defaults: on opm2-z10-s4 the default
    // solve took 62 s for an LP the root then solved in 19 s.  The neutral
    // part (log off, the MIP's seed and feasibility tolerances) goes to
    // every LP; the simplex tuning is HiGHS set-up.  Serial on the
    // calling thread: a pinned threads=1 made this solve fail on every
    // -j >= 2 run -- no EF row, a weaker root bound (interKP-500-100-4-3:
    // 2415 vs 4212) and a 5x larger tree.
    // With the cold route on (bilevel_node_lp_cold_solves), both LPs of
    // this block are routed LPs and their one solve carries the cold hint:
    // the engine answers it behind the LP presolve.
    const bool cold_route = mipsolver.options_mip_->bilevel_node_lp_cold_solves;
    std::unique_ptr<BeersObjectLp> first(new BeersObjectLp());
    first->setWorkAccount(&mipdata.counters_.solve_work.sd_root);
    if (cold_route)
      first->setUpRouted(*mipsolver.options_mip_);
    else
      first->selectSimplexSolver(*mipsolver.options_mip_);
    LpSettings first_settings =
        HighsLpRelaxation::relaxationSettings(*mipsolver.options_mip_);
    first_settings.threads = LpThreads::kSerial;
    HighsLpRelaxation::applyRelaxationTuning(first->highs(),
                                             *mipsolver.options_mip_);
    if (first->configure(first_settings) == LpReturn::kError) first.reset();
    LpSolveRequest first_request;
    if (cold_route && first && first->routesHints(kLpHintColdStart))
      first_request.hints = kLpHintColdStart;
    if (tl < kHighsInf) {
      const double remaining = tl - t0;
      if (remaining <= 0) {
        reportRoot("time limit reached before the first LP");
        return 0;
      }
    }
    // The presolved model without integrality or bilevel data; it is the
    // EF's base too, so the corners go onto the LP object, not this copy.
    HighsLp plainlp = mipdata.presolvedModel;
    plainlp.integrality_.clear();
    plainlp.bilevel_ = decltype(plainlp.bilevel_)();
    bool gate_violated = false;
    double margin = 0.0;
    LpSolveResult first_result;
    bool first_errored = !first || first->loadLp(plainlp) != LpReturn::kOk;
    if (!first_errored && !d.corners.empty()) {
      std::vector<double> row_lo, row_up, row_value;
      std::vector<LpIndex> row_start, row_index;
      for (const auto& cr : d.corners) {
        row_lo.push_back(cr.rhs);
        row_up.push_back(kHighsInf);
        row_start.push_back((LpIndex)row_index.size());
        row_index.insert(row_index.end(), cr.inds.begin(), cr.inds.end());
        row_value.insert(row_value.end(), cr.vals.begin(), cr.vals.end());
      }
      first_errored =
          first->addRows((LpIndex)d.corners.size(), row_lo.data(),
                         row_up.data(), (LpIndex)row_index.size(),
                         row_start.data(), row_index.data(),
                         row_value.data()) != LpReturn::kOk;
    }
    // The time left now, after the model copy and load.
    if (tl < kHighsInf)
      first_request.time_limit = std::max(0.0, tl - mipsolver.timer_.read());
    if (!first_errored &&
        HighsLpRelaxation::blockLpRaceEligible(
            mipsolver, first->highs().getLp(), "first LP")) {
      // The first LP is the root's only solve without a basis: at two or
      // more threads it is raced like the main root LP (the same lanes,
      // grace and size limit, docs/root_lp_racing.md).  The lanes solve a
      // copy; a winning lane's basis is installed on the first LP and
      // re-solved warm, so its optimum, basis and duals read as after a
      // plain solve.
      const HighsLpRelaxation::RaceOutcome race = HighsLpRelaxation::raceLp(
          *mipsolver.options_mip_, mipsolver.timer_,
          HighsLpRelaxation::rootRaceFinishHints(mipsolver),
          first->highs().getLp(), first_settings, kHighsInf,
          [&](const std::atomic<bool>* stop) {
            LpSolveRequest request = first_request;
            request.interrupt = stop;
            LpSolveResult result;
            if (first->solve(request, result) == LpReturn::kError)
              result.call_status = LpReturn::kError;
            return result;
          },
          "first LP", "dual simplex");
      mipdata.counters_.solve_work.root_race += race.lane_work;
      bool first_lane_installed = false;
      first_result = sdBlockLpRaceAnswer(
          *first, race, "first LP",
          tl < kHighsInf ? std::max(0.0, tl - mipsolver.timer_.read())
                         : kHighsInf,
          log_options, beers::util::beers_verbose(),
          /*clean_resolve_only=*/false, first_errored, first_lane_installed);
      first_errored =
          first_errored || first_result.call_status == LpReturn::kError;
    } else {
      first_errored =
          first_errored ||
          first->solve(first_request, first_result) == LpReturn::kError;
    }
    first_lp_secs = mipsolver.timer_.read() - t0;
    if (!first_errored && first_result.status == LpStatus::kOptimal) {
      double scale = 1.0;
      margin = sdGateMargin(d.block, d.ncol0, d.nl, first->colValues(), scale);
      gate_violated = margin < -1e-6 * scale;
      // Keep the basis; whether it seeds the root LP is decided once the
      // model rows are known (below).  The MIP keeps it as a HighsBasis
      // (the restart code edits it in HiGHS's index space); the conversion
      // works for any LP.
      if (first->highs().basisValid()) {
        LpBasis basis;
        first->getBasis(basis);
        BeersObjectLp::toHighsBasis(basis, mipdata.sd_root_.sd_first_lp_basis);
        // A valid HiGHS basis is always "useful"; the neutral basis has no
        // such flag (as HighsLpRelaxation::getBasis).
        mipdata.sd_root_.sd_first_lp_basis.useful = mipdata.sd_root_.sd_first_lp_basis.valid;
        mipdata.sd_root_.sd_first_lp_iters =
            (HighsInt)first_result.simplex_iterations;
        // The first LP's work in LP work units: the same unit as the main
        // LP's effort(), which firstlp_ticks_ reads.
        mipdata.sd_root_.sd_first_lp_ticks = first_result.work;
        first_lp_basis_kept = mipdata.sd_root_.sd_first_lp_basis.valid;
      }
      verdict = gate_violated
                    ? ""
                    : "no gain over the corners at the first LP optimum, no EF";
      if (sdVerbose())
        highsLogUser(log_options, HighsLogType::kInfo,
                     "[sd-root-agg] test at the first LP optimum: margin "
                     "%.6g -> %s (first LP %.2fs/%lld iters, %d corner "
                     "rows)\n",
                     margin, gate_violated ? "EF" : "no gain, no EF",
                     mipsolver.timer_.read() - t0,
                     (long long)first_result.simplex_iterations,
                     (int)d.corners.size());
    } else if (first_errored) {
      // Never expected, and it silently costs the EF row and the root
      // seed (it did, at every -j >= 2, while the solve ran with
      // threads=1), so it is part of the default-view verdict.
      verdict = "first LP solve failed, corners only";
    } else {
      verdict = std::string("first LP not optimal (") +
                lpStatusToString(first_result.status) + "), corners only";
      if (sdVerbose())
        highsLogUser(log_options, HighsLogType::kInfo,
                     "[sd-root-agg] first LP not optimal (%s); corners "
                     "only\n",
                     lpStatusToString(first_result.status));
    }
    if (gate_violated) {
      const double ta = mipsolver.timer_.read();
      // The extended formulation: solved cold with its own presolve, serial
      // on the calling thread; every other setting is the LP's default.
      std::unique_ptr<BeersObjectLp> ef(new BeersObjectLp());
      ef->setWorkAccount(&mipdata.counters_.solve_work.sd_root);
      if (cold_route)
        ef->setUpRouted(*mipsolver.options_mip_);
      else
        ef->selectSimplexSolver(*mipsolver.options_mip_);
      LpSettings ef_settings;
      ef_settings.output = LpToggle::kOff;
      ef_settings.presolve = LpToggle::kOn;
      ef_settings.threads = LpThreads::kSerial;
      bool ef_ok = ef && ef->configure(ef_settings) != LpReturn::kError;
      LpSolveRequest ef_request;
      if (cold_route && ef && ef->routesHints(kLpHintColdStart))
        ef_request.hints = kLpHintColdStart;
      if (tl < kHighsInf && tl - ta <= 0) {
        mipdata.sd_root_.sd_first_lp_basis = HighsBasis();
        reportRoot("time limit reached before the EF");
        return 0;
      }
      // The presolved model is the EF base; z columns + block rows on top.
      if (ef_ok)
        ef_ok = ef->loadLp(std::move(plainlp)) == LpReturn::kOk;
      if (ef_ok) {
        const std::vector<double> zeros(d.nl, 0.0);
        const std::vector<double> lbs(d.nl, -kHighsInf), ubs(d.nl, kHighsInf);
        // no nonzeros: the z columns enter A through the block rows
        const std::vector<HighsInt> starts(d.nl, 0);
        ef_ok = ef->addCols((HighsInt)d.nl, zeros.data(), lbs.data(),
                            ubs.data(), 0, starts.data(), nullptr,
                            nullptr) == LpReturn::kOk;
      }
      if (ef_ok) {
        // One call for the whole block: appended one by one, the 6,625 rows
        // of neos-933966_0_100 took 1.9 s, in one call 0.004 s.
        std::vector<double> row_lo, row_up, row_value;
        std::vector<LpIndex> row_start, row_index;
        row_lo.reserve(d.block.size());
        row_up.reserve(d.block.size());
        row_start.reserve(d.block.size());
        for (const BlockRow& r : d.block) {
          row_lo.push_back(r.lo);
          row_up.push_back(r.up);
          row_start.push_back((LpIndex)row_index.size());
          row_index.insert(row_index.end(), r.index.begin(), r.index.end());
          row_value.insert(row_value.end(), r.value.begin(), r.value.end());
        }
        ef_ok = ef->addRows((LpIndex)d.block.size(), row_lo.data(),
                            row_up.data(), (LpIndex)row_index.size(),
                            row_start.data(), row_index.data(),
                            row_value.data()) == LpReturn::kOk;
      }
      // The time left now: loading the model and appending the z columns
      // and block rows above is not part of the solve's allowance.
      if (tl < kHighsInf)
        ef_request.time_limit = std::max(0.0, tl - mipsolver.timer_.read());
      LpSolveResult ef_result;
      bool ef_errored = !ef_ok;
      bool ef_lane_won = false;
      // The first LP's race, if any, has returned and joined its lanes.  At
      // two or more threads the EF is raced the same way (the shared gate,
      // lanes, grace and size limit): the lanes solve a copy; a winning
      // lane's basis is installed on the EF's own object and re-solved warm
      // there, so the duals aggregated below are those of a simplex optimum
      // on that object.  A different optimal basis gives different duals:
      // the aggregated row can differ between runs at two or more threads,
      // as everything downstream of a race.
      if (!ef_errored && HighsLpRelaxation::blockLpRaceEligible(
                             mipsolver, ef->highs().getLp(), "EF")) {
        const HighsLpRelaxation::RaceOutcome race = HighsLpRelaxation::raceLp(
            *mipsolver.options_mip_, mipsolver.timer_,
            HighsLpRelaxation::rootRaceFinishHints(mipsolver),
            ef->highs().getLp(), ef_settings, kHighsInf,
            [&](const std::atomic<bool>* stop) {
              LpSolveRequest request = ef_request;
              request.interrupt = stop;
              LpSolveResult result;
              // As without a race, only a clean call counts as solved.
              if (ef->solve(request, result) != LpReturn::kOk)
                result.call_status = LpReturn::kError;
              return result;
            },
            "EF", "dual simplex");
        mipdata.counters_.solve_work.root_race += race.lane_work;
        ef_result = sdBlockLpRaceAnswer(
            *ef, race, "EF",
            tl < kHighsInf ? std::max(0.0, tl - mipsolver.timer_.read())
                           : kHighsInf,
            log_options, beers::util::beers_verbose(),
            // As for the dual, only a clean re-solve counts as solved.
            /*clean_resolve_only=*/true, ef_errored, ef_lane_won);
        ef_errored =
            ef_errored || ef_result.call_status == LpReturn::kError;
      } else if (!ef_errored) {
        ef_errored = ef->solve(ef_request, ef_result) != LpReturn::kOk;
      }
      if (!ef_errored && ef_result.status == LpStatus::kOptimal) {
        have_agg_row = sdAggregateBlock(
            log_options, d.block, d.ncol0, d.nl, d.nrow0, ef->rowDuals(),
            mipdata.presolvedModel.col_lower_,
            mipdata.presolvedModel.col_upper_, drop_shift_cap, agg_inds,
            agg_vals, agg_rhs);
        ef_secs = mipsolver.timer_.read() - ta;
        ef_solved = true;
        if (sdVerbose())
          highsLogUser(log_options, HighsLogType::kInfo,
                       "[sd-root-agg] EF %s: %lld simplex iterations, "
                       "EF LP %.6g\n",
                       ef_lane_won ? "solve from the winning lane's basis"
                                   : "cold solve",
                       (long long)ef_result.simplex_iterations,
                       ef_result.objective);
        // The second root-heuristic seed: the optimum of the plain LP, the
        // presolved model without the corner rows and the aggregated row.
        // Those rows move the root LP onto a face of the strong-duality
        // relaxation whose vertices are fractional leader decisions, and
        // which of its optimal vertices the root LP returns depends on the
        // pivot path; greedy's completion and the PADM warm start read that
        // vertex.  The plain LP keeps none of those rows, so its optimum
        // does not depend on how the root LP was solved, and the root
        // heuristics run a second pass from it (greedy, then PADM; the
        // better objective is kept).  Only where an aggregated row is
        // appended: without one the root LP is the first LP and there is
        // no second pass.  Solved the way the first LP is solved.
        // bilevel_plain_optimum_seed=off: no second seed.
        //
        // Cold, not from the first LP's basis: a start from that basis would
        // tie the returned vertex to the first LP's pivot path, which is what
        // this seed is meant not to depend on.  The solve's limits are checked
        // first (checkLimits: time, user interrupt, memory); a solve that
        // has reached one skips the seed and stops after presolve with that
        // status.
        if (have_agg_row &&
            mipsolver.options_mip_->bilevel_plain_optimum_seed &&
            !mipdata.checkLimits()) {
          const double tp = mipsolver.timer_.read();
          std::unique_ptr<BeersObjectLp> plain(new BeersObjectLp());
          plain->setWorkAccount(&mipdata.counters_.solve_work.sd_root);
          if (cold_route)
            plain->setUpRouted(*mipsolver.options_mip_);
          else
            plain->selectSimplexSolver(*mipsolver.options_mip_);
          HighsLpRelaxation::applyRelaxationTuning(plain->highs(),
                                                   *mipsolver.options_mip_);
          LpSolveRequest plain_request;
          if (cold_route && plain->routesHints(kLpHintColdStart))
            plain_request.hints = kLpHintColdStart;
          HighsLp plain_model = mipdata.presolvedModel;
          plain_model.integrality_.clear();
          plain_model.bilevel_ = decltype(plain_model.bilevel_)();
          bool plain_ok =
              plain->configure(first_settings) != LpReturn::kError &&
              plain->loadLp(std::move(plain_model)) == LpReturn::kOk;
          if (tl < kHighsInf)
            plain_request.time_limit =
                std::max(0.0, tl - mipsolver.timer_.read());
          LpSolveResult plain_result;
          plain_ok = plain_ok &&
                     plain->solve(plain_request, plain_result) !=
                         LpReturn::kError &&
                     plain_result.status == LpStatus::kOptimal;
          if (plain_ok) mipdata.sd_root_.sd_plain_lp_sol = plain->colValues();
          if (sdVerbose())
            highsLogUser(log_options, HighsLogType::kInfo,
                         "[sd-root-agg] plain LP (second root seed): %s, "
                         "%lld simplex iterations, %.2fs\n",
                         plain_ok ? "optimal"
                                  : lpStatusToString(plain_result.status),
                         (long long)plain_result.simplex_iterations,
                         mipsolver.timer_.read() - tp);
        }
      } else {
        ef_secs = mipsolver.timer_.read() - ta;
        verdict = std::string("EF not solved to optimality (") +
                  lpStatusToString(ef_result.status) + "), no aggregated row";
      }
    }
  }

  // Append the derived rows as PERMANENT model rows through a Highs
  // wrapper (setup-time only; keeps the HighsLp invariants without
  // hand-editing the matrix): the corners first, exactly where the first LP
  // had them, then the aggregated row.  The root LP starts from the first
  // LP's basis, with the aggregated row basic.
  HighsInt nnew = (have_agg_row ? 1 : 0) + (HighsInt)d.corners.size();
  HighsInt appended_corners = 0;
  // The closed-form projection row travels with the corners (family 0)
  // but is reported as what it is.
  HighsInt appended_projection = 0;
  if (nnew > 0) {
    Highs h;
    h.setOptionValue("output_flag", false);
    // Pass a COPY, not a move: a passModel failure must leave
    // presolvedModel intact -- model_ still points at it and the solve
    // continues (review finding M3).  One presolved-model copy, once per
    // solve, is noise.
    if (h.passModel(mipdata.presolvedModel) != HighsStatus::kOk) {
      mipdata.sd_root_.sd_first_lp_basis = HighsBasis();
      reportRoot(verdict + "; rows not appended (passModel failed)");
      return 0;
    }
    // Same delivery guard and same return check as the degenerate path.  The
    // rows here are derived from the presolved model directly, so a stale
    // index is not expected -- but `nnew` is what gets handed to
    // appendRowsToModel, and counting an append that addRow rejected would
    // desynchronise origRowIndex for every subsequent row (the very review
    // finding C2 hazard the registration below exists to avoid).  So count
    // only what actually landed, and never count a row we refused.  The
    // corners were checked for deliverable indices before the first LP.
    for (const auto& cr : d.corners) {
      if (!sdRootDeliverRow(h, cr.rhs, cr.inds, cr.vals,
                            mipdata.presolvedModel.col_lower_,
                            mipdata.presolvedModel.col_upper_,
                            drop_shift_cap)) {
        highsLogUser(log_options, HighsLogType::kWarning,
                     "[sd-root-agg] REFUSED an SD corner row (family %d, %d "
                     "nonzeros): a coefficient below the delivery threshold "
                     "cannot be paid for over its column's box; not "
                     "counted.\n",
                     (int)cr.family, (int)cr.inds.size());
        continue;
      }
      ++appended_corners;
      if (cr.family == 0) ++appended_projection;
    }
    HighsInt appended_agg = 0;
    if (have_agg_row &&
        sdRootAggIndicesDeliverable(log_options, mipdata.presolvedModel,
                                    agg_inds, "the aggregated EF-LP row") &&
        sdRootDeliverRow(h, agg_rhs, agg_inds, agg_vals,
                         mipdata.presolvedModel.col_lower_,
                         mipdata.presolvedModel.col_upper_, drop_shift_cap))
      appended_agg = 1;
    have_agg_row = appended_agg != 0;
    nnew = appended_agg + appended_corners;
    // Adopt the model only if something actually landed.  With every append
    // refused, h.getLp() is just a copy of what we already have, and both the
    // stack registration and the propagation rebuild below would be pure
    // churn on an unchanged model -- "a failed append is a complete no-op"
    // is easier to reason about than "a failed append is a no-op except for
    // the parts that are idempotent".
    if (nnew > 0) {
      adoptModelWithAppendedRows(mipdata, h);
      // Keep stable postsolve indices for the appended model rows.
      mipdata.postSolveStack.appendRowsToModel(nnew);
      // The domain, row-wise matrix and propagation coefficients were built
      // INSIDE presolve (HPresolve calls setupDomainPropagation before this
      // hook runs), sized for the row count WITHOUT these rows; runSetup
      // rebuilds the transpose but NOT the domain's per-row state, and the
      // mismatch fabricates propagation deductions (measured: a false
      // Infeasible on OR5x250).  Rebuild the whole propagation state.
      rebuildGlobalDomainWithPools(mipdata);
    }
  }
  // The root seed: the root LP is the first LP (presolved model + the same
  // corners), plus the aggregated row when one was appended.  The first LP's
  // basis, with that row basic, is dual feasible for it, so the root solve
  // is a dual simplex re-solve across the row (a few pivots at most without
  // one).  A corner the model refused would make the two LPs differ, so then
  // nothing seeds.
  mipdata.sd_root_.sd_seed_root_lp = first_lp_basis_kept &&
                            appended_corners == (HighsInt)d.corners.size();
  if (!mipdata.sd_root_.sd_seed_root_lp) {
    mipdata.sd_root_.sd_first_lp_basis = HighsBasis();
    mipdata.sd_root_.sd_first_lp_iters = 0;
    mipdata.sd_root_.sd_first_lp_ticks = 0.0;
  }
  // The verdict row.  nnew is the aggregate (at most one) PLUS the regime
  // corner rows, which are a different object -- corners come from box
  // arithmetic on the links and are valid whether or not the EF yielded an
  // aggregate -- so the two are counted separately.
  {
    const int corners =
        (int)nnew - (have_agg_row ? 1 : 0) - (int)appended_projection;
    if (ef_solved)
      verdict = have_agg_row ? "EF: aggregated row derived"
                             : "EF: no aggregated row";
    char v[96];
    if (appended_projection)
      std::snprintf(v, sizeof(v), "; 1 projection row appended");
    else if (corners)
      std::snprintf(v, sizeof(v), "; %d corner row%s appended", corners,
                    corners == 1 ? "" : "s");
    else
      std::snprintf(v, sizeof(v), "; no corner rows appended");
    reportRoot(verdict + v);
  }
  if (sdVerbose())
  highsLogUser(
      log_options, HighsLogType::kInfo,
      "[sd-root-agg] %d link(s), %d facet(s): appended %d PERMANENT row(s) "
      "(%s EF-LP row, %d corner(s), %d projection row(s))\n",
      (int)d.nl, (int)(d.block.size() - 1), (int)nnew,
      have_agg_row ? "1" : "no",
      (int)d.corners.size() - (int)appended_projection,
      (int)appended_projection);
  return nnew;
}

}  // namespace mip
}  // namespace beers
