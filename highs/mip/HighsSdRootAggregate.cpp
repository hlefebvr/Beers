/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
#include "mip/HighsSdRootAggregate.h"

#include "bilevel/data/env_flag.hpp"
#include "bilevel/data/log_layout.hpp"
#include "lp_iface/HighsLpBackend.h"
#include "lp_iface/LpSolverInterface.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <limits>
#include <set>
#include <type_traits>
#include <vector>

#include "Highs.h"
#include "mip/HighsCutSafety.h"
#include "mip/HighsLpRelaxation.h"
#include "mip/HighsCutSense.h"
#include "mip/HighsMipSolverData.h"

// The EF's block rows (BlockRow::index, HighsInt) go to the LP interface's
// addRows unconverted.
static_assert(std::is_same<LpIndex, HighsInt>::value,
              "HighsSdRootAggregate passes HighsInt index arrays as LpIndex");

bool sdRootAggExactScaleRow(double small, double large, double infinity,
                           std::vector<double>& values, double& rhs,
                           int& exponent) {
  exponent = 0;
  if (!std::numeric_limits<double>::is_iec559 || !std::isfinite(small) ||
      small < 0 || !std::isfinite(large) || !(large > small) ||
      !std::isfinite(infinity) || infinity <= 0 || !std::isfinite(rhs) ||
      !(std::abs(rhs) < infinity))
    return false;
  double smallest = std::numeric_limits<double>::infinity();
  for (double a : values) {
    if (!std::isfinite(a)) return false;
    if (a != 0) smallest = std::min(smallest, std::abs(a));
  }
  int power = 0;
  if (smallest <= small && small > 0) {
    power = std::max(0, std::ilogb(small) - std::ilogb(smallest));
    while (std::scalbn(smallest, power) <= small) ++power;
  }
  // Multiplication by 2^power is exact only if no information is lost.
  // Checking the inverse also covers subnormals and implementation limits.
  std::vector<double> scaled;
  scaled.reserve(values.size());
  for (double a : values) {
    const double b = std::scalbn(a, power);
    if (!std::isfinite(b) || !(std::abs(b) < large) ||
        (a != 0 && !(std::abs(b) > small)) ||
        std::scalbn(b, -power) != a)
      return false;
    scaled.push_back(b);
  }
  const double side = std::scalbn(rhs, power);
  if (!std::isfinite(side) || !(std::abs(side) < infinity) ||
      std::scalbn(side, -power) != rhs)
    return false;
  values.swap(scaled);
  rhs = side;
  exponent = power;
  return true;
}

namespace {

HighsStatus appendSdRow(Highs& h, double rhs,
                        const std::vector<HighsInt>& indices,
                        const std::vector<double>& values,
                        const HighsLogOptions& log_options) {
  if (!highs::bilevel::util::hbs_env_on("HBS_SD_ROOT_AGG_EXACT_SCALE", false))
    return h.addRow(rhs, kHighsInf, (HighsInt)indices.size(), indices.data(),
                    values.data());
  double small = 0, large = 0, infinity = 0;
  if (h.getOptionValue("small_matrix_value", small) != HighsStatus::kOk ||
      h.getOptionValue("large_matrix_value", large) != HighsStatus::kOk ||
      h.getOptionValue("infinite_bound", infinity) != HighsStatus::kOk)
    return HighsStatus::kError;
  auto scaled = values;
  int exponent = 0;
  if (!sdRootAggExactScaleRow(small, large, infinity, scaled, rhs, exponent))
    return HighsStatus::kError;
  if (exponent > 0)
    highsLogUser(log_options, HighsLogType::kInfo,
                 "[sd-root-agg] exact delivery scaling: exponent=%d nnz=%d\n",
                 exponent, (int)indices.size());
  const HighsInt row = h.getNumRow();
  const auto status = h.addRow(rhs, kHighsInf, (HighsInt)indices.size(),
                               indices.data(), scaled.data());
  if (status != HighsStatus::kOk || h.getNumRow() != row + 1) return HighsStatus::kError;
  // Check the stored row as well as the API status. The caller discards
  // this entire model copy if the backend changed any prepared coefficient.
  HighsInt rows = 0, nnz = 0, start = 0;
  double lower = 0, upper = 0;
  if (h.getRows(row, row, rows, &lower, &upper, nnz, nullptr, nullptr, nullptr) !=
          HighsStatus::kOk || rows != 1 || nnz != (HighsInt)indices.size() ||
      lower != rhs || upper != kHighsInf)
    return HighsStatus::kError;
  std::vector<HighsInt> stored_indices(nnz);
  std::vector<double> stored_values(nnz);
  if (h.getRows(row, row, rows, &lower, &upper, nnz, &start,
                 stored_indices.data(), stored_values.data()) != HighsStatus::kOk)
    return HighsStatus::kError;
  return stored_indices == indices && stored_values == scaled ?
      HighsStatus::kOk : HighsStatus::kError;
}

// REPORTING.  Everything tagged [sd-root-agg] that is NOT behind an HBS_*
// environment gate fires on the DEFAULT path -- the SD root block is
// unconditional -- so it must go through highsLogUser, not std::printf.  A
// printf from inside libhighs reaches stdout whatever the embedder set
// output_flag / log_to_console / log_stream / the user log callback to, and
// this is a library.  HighsLogType::kInfo carries no prefix, so the bytes on
// stdout are unchanged for the default output_flag=true runs that the
// benchmark tooling greps.  The HBS_*-gated debug dumps deliberately stay on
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

// The -V gate for every [sd-root-agg] detail line below.  The DEFAULT view
// keeps ONE row out of this whole mechanism -- what the extended formulation
// cost, what it yielded and what the solved model gained -- because that is
// the only part with a wall-clock price and a model consequence.
bool sdVerbose() { return highs::bilevel::util::hbs_verbose(); }

double envFrac(const char* name, double dflt) {
  // Shared parser: off-words mean 0.0 (the raw strtod fallback used to make
  // "HBS_X=off" return the default, which for default-ON gates meant ON),
  // and a non-numeric typo warns and keeps the default.
  return highs::bilevel::util::hbs_env_double(name, dflt);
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
bool sdAggregateBlock(const HighsLogOptions& log_options,
                      const std::vector<BlockRow>& block, HighsInt ncol0,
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
  // The z-residual test is ABSOLUTE, deliberately: it must NOT scale with
  // the row's own magnitude.  z columns are FREE and ZERO-COST, so there is
  // no box to charge a residual coefficient against -- unlike the base
  // columns below, where highsSafeDropTinyCoefficientsOverBox can pay for a
  // dropped term with a compensating rhs weakening.  ANY surviving z
  // coefficient invalidates the projected row, whatever the row scale, as
  // the comment above already said.  The former test was
  // `> 1e-7 * std::max(1.0, scale)` with `scale` the row's own magnitude;
  // measured over 159 curated instances that bar reached 1.9e-2, while the
  // largest residual ever observed was 1.1e-13.  So the loose test was
  // never actually admitting a bad row on this benchmark set -- but it was
  // seven orders of magnitude of unearned headroom on a soundness guard.
  for (HighsInt c = ncol0; c < ncol0 + nl; ++c)
    if (std::abs(agg[c]) > 1e-9) {
      if (sdVerbose())
        highsLogUser(log_options, HighsLogType::kInfo,
                   "[sd-root-agg] z coefficients did not cancel (residual "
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

// Per-link boxes: the presolved-space interval intersected with the
// template's stored original-space bounds, all in ORIGINAL u/expr values
// (u = u_scale*w[u_col] + u_shift, or u_form'w + u_shift; expr = f'w +
// expr_shift; v = expr2'w + expr2_shift).  v stays [-inf, inf] without the
// compl-substituted form.
void sdLinkBoxes(const HighsLp& base, const HighsLp::HighsSdLink& lk,
                 double& u_lo, double& u_hi, double& e_lo, double& e_hi,
                 double& v_lo, double& v_hi) {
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
  intersectBox(ul, uh, lk.u_lb, lk.u_ub, u_lo, u_hi);

  double fl, fh;
  formInterval(lk.expr_index, lk.expr_value, base.col_lower_,
               base.col_upper_, fl, fh);
  if (fl > -kHighsInf) fl += lk.expr_shift;
  if (fh < kHighsInf) fh += lk.expr_shift;
  intersectBox(fl, fh, lk.expr_lb, lk.expr_ub, e_lo, e_hi);

  v_lo = -kHighsInf;
  v_hi = kHighsInf;
  if (lk.has_compl_form) {
    double gl, gh;
    formInterval(lk.expr2_index, lk.expr2_value, base.col_lower_,
                 base.col_upper_, gl, gh);
    if (gl > -kHighsInf) gl += lk.expr2_shift;
    if (gh < kHighsInf) gh += lk.expr2_shift;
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
// (tight, valid) McCormick facets instead.  Returns the number of links
// folded; `out` is filled only when that is > 0, with the base form merged
// through an accumulation map (zeros dropped).
HighsInt foldConstantSdLinks(const HighsLp& base,
                             const HighsLp::HighsSdTemplate& tmpl,
                             HighsLp::HighsSdTemplate& out) {
  std::vector<char> fold(tmpl.links.size(), 0);
  std::map<HighsInt, double> acc;
  double cst = 0.0;
  HighsInt nfold = 0;
  for (size_t p = 0; p < tmpl.links.size(); ++p) {
    const HighsLp::HighsSdLink& lk = tmpl.links[p];
    double ul, uh, el, eh, vl, vh;
    sdLinkBoxes(base, lk, ul, uh, el, eh, vl, vh);
    if (ul == uh && ul > -kHighsInf && ul < kHighsInf) {
      const double c = ul;
      if (c != 0.0) {
        for (size_t k = 0; k < lk.expr_index.size(); ++k)
          acc[lk.expr_index[k]] += c * lk.expr_value[k];
        cst += c * lk.expr_shift;
      }
    } else if (el == eh && el > -kHighsInf && el < kHighsInf) {
      const double e = el;
      if (e != 0.0) {
        if (lk.u_form_index.empty()) {
          acc[lk.u_col] += e * lk.u_scale;
        } else {
          for (size_t k = 0; k < lk.u_form_index.size(); ++k)
            acc[lk.u_form_index[k]] += e * lk.u_form_value[k];
        }
        cst += e * lk.u_shift;
      }
    } else {
      continue;
    }
    fold[p] = 1;
    ++nfold;
  }
  if (nfold == 0) return 0;
  out = tmpl;
  out.links.clear();
  for (size_t p = 0; p < tmpl.links.size(); ++p)
    if (!fold[p]) out.links.push_back(tmpl.links[p]);
  for (size_t k = 0; k < tmpl.base_index.size(); ++k)
    acc[tmpl.base_index[k]] += tmpl.base_value[k];
  out.base_index.clear();
  out.base_value.clear();
  for (const auto& t : acc) {
    if (t.second == 0.0) continue;
    out.base_index.push_back(t.first);
    out.base_value.push_back(t.second);
  }
  out.base_const = tmpl.base_const + cst;
  return nfold;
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
  // deleted: it saw strictly less than this one.  HBS_SD_GATE_MIX=0 reverts
  // to the classic-only coverage rule (an ablation; C1/C2 facets are still
  // emitted for the links the classic rule covers).
  const bool gate_mix =
      highs::bilevel::util::hbs_env_on("HBS_SD_GATE_MIX", true);
  for (HighsInt p = 0; p < nl; ++p) {
    const HighsLp::HighsSdLink& lk = tmpl.links[p];
    const bool have1 = e_hi[p] < kHighsInf && u_lo[p] > -kHighsInf;
    const bool have2 = u_hi[p] < kHighsInf && e_lo[p] > -kHighsInf;
    const bool have3 = gate_mix && lk.has_compl_form &&
                       u_lo[p] > -kHighsInf && v_lo[p] > -kHighsInf;
    const bool have4 = gate_mix && lk.has_compl_form &&
                       u_hi[p] < kHighsInf && v_hi[p] < kHighsInf;
    if (!have1 && !have2 && !have3 && !have4) {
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
      const double dbg_level = envFrac("HBS_SD_ROOT_AGG_DEBUG", 0.0);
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

bool sdTemplateCoveredOnStoredBoxes(const HighsLp::HighsSdTemplate& tmpl) {
  const bool gate_mix =
      highs::bilevel::util::hbs_env_on("HBS_SD_GATE_MIX", true);
  for (const HighsLp::HighsSdLink& lk : tmpl.links) {
    const double ul = lk.u_lb, uh = lk.u_ub;
    const double el = lk.expr_lb, eh = lk.expr_ub;
    // Constant factor: the root folds it (foldConstantSdLinks).
    if (ul == uh && ul > -kHighsInf && ul < kHighsInf) continue;
    if (el == eh && el > -kHighsInf && el < kHighsInf) continue;
    const bool have1 = eh < kHighsInf && ul > -kHighsInf;
    const bool have2 = uh < kHighsInf && el > -kHighsInf;
    const bool have3 = gate_mix && lk.has_compl_form && ul > -kHighsInf &&
                       lk.expr2_lb > -kHighsInf;
    const bool have4 = gate_mix && lk.has_compl_form && uh < kHighsInf &&
                       lk.expr2_ub < kHighsInf;
    if (!have1 && !have2 && !have3 && !have4) return false;
  }
  return true;
}

HighsInt addSdRootAggregateModelRows(HighsMipSolverData& mipdata) {
  HighsMipSolver& mipsolver = mipdata.mipsolver;
  const HighsLogOptions& log_options = mipsolver.options_mip_->log_options;
  if (mipsolver.submip) return 0;
  if (envFrac("HBS_SD_AGGREGATE_ROWS", 1.0) == 0.0) return 0;
  if (mipdata.sd_root_agg_rows_done) return 0;
  const HighsLp::HighsSdTemplate& tmpl0 =
      mipsolver.model_->bilevel_.sd_template;
  if (!tmpl0.aggregate_root) return 0;
  // Rows are appended to the presolved model IN PLACE, so this path needs
  // model_ to be the mutable presolve copy (okSetInput repoints it there;
  // orig_model_ is const).
  if (mipsolver.model_ != &mipdata.presolvedModel) return 0;

  // Constant-factor links are linear: fold them into the base form before
  // anything reads the link list (foldConstantSdLinks).  Everything below --
  // the degenerate-linear test, the coverage gate, the block and its z
  // layout, the corners, the probe's vacuity margin, the EF -- reads the
  // folded template `tmpl`, never tmpl0.  A local copy only when something
  // folded; the solving model's template itself is left as remapped.
  HighsLp::HighsSdTemplate folded_tmpl;
  const HighsInt n_folded =
      foldConstantSdLinks(mipdata.presolvedModel, tmpl0, folded_tmpl);
  const HighsLp::HighsSdTemplate& tmpl = n_folded > 0 ? folded_tmpl : tmpl0;

  // -V census of the lambda boxes the block is built over: how many links
  // reach the root with a finite u upper / lower corner (live presolved box
  // intersected with the stored one).  Diagnostic only.
  if (sdVerbose() && !tmpl.links.empty()) {
    HighsInt n_uhi = 0, n_ulo = 0;
    for (const HighsLp::HighsSdLink& lk : tmpl.links) {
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
  // wall cost of the remap, the plain probe and the EF.  Reporting only;
  // nothing reads these timings.
  double probe_secs = -1.0;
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
                          mipdata.sd_remap_secs);
    if (probe_secs >= 0.0 && n > 0 && n < (int)sizeof(cost))
      n += std::snprintf(cost + n, sizeof(cost) - n, ", probe %.2fs",
                         probe_secs);
    if ((ef_solved || ef_secs > 0.0) && n > 0 && n < (int)sizeof(cost))
      n += std::snprintf(cost + n, sizeof(cost) - n, ", EF %.2fs", ef_secs);
    v += cost;
    v += "]";
    highsLogUser(log_options, HighsLogType::kInfo, "%s",
                 highs::bilevel::util::log_row("SD root block", v).c_str());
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
    const HighsInt rows_before = h.getNumRow();
    if (appendSdRow(h, blo, bi, bv, log_options) !=
            HighsStatus::kOk ||
        h.getNumRow() != rows_before + 1) {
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
    mipdata.sd_root_agg_rows_done = true;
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
                               d)) {
    reportRoot("skipped: link " + std::to_string((long long)d.uncovered_link) +
               " has no overestimator in presolved space, so the SD row "
               "would be vacuous for every link");
    return 0;
  }
  // A successful derivation is final for this solve.
  mipdata.sd_root_agg_rows_done = true;

  // ---- CLOSED-FORM SHORTCUT: one facet per link makes the probe and the
  // aux LP provably redundant with a row that is already being appended.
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
  // It is also verbatim the expression sdGateMargin() evaluates, so:
  //   * the probe LP only re-discovers whether a row that is already in
  //     the model is violated at the plain optimum -- the root LP settles
  //     that for free;
  //   * the aux LP's dual aggregation can only return a POSITIVE MULTIPLE
  //     of that same inequality (dual feasibility of the free zero-cost
  //     z_p forces mu_p == y0 per link), i.e. a duplicate row.
  // Neither can change the delivered projection, so both are skipped.
  // 103 of the 243 curated derivations land here.
  //
  // SIZE GUARD (HBS_SD_ONEFACET_MIN_NNZ, presolved nonzeros).  The row
  // CONTENT is redundant on every one-facet instance, but on the 55 where
  // the aux LP does return a row we deliver that positive multiple as a
  // SECOND model row, and a duplicated halfspace is not behaviourally
  // inert: it perturbs row scaling and branching exactly like the
  // model-row-vs-cut channel effect measured elsewhere.  Measured on the
  // one-facet A/B: tick-identical (1.000) wherever the row SET is
  // unchanged, but geomean 1.099 (0.87-1.46) where the duplicate is
  // dropped -- and those are all tiny models (<= 2579 presolved
  // nonzeros: general*, plusBCP*) where the two LPs cost 0.00 s anyway.
  // So skip only where the skip actually buys time.  The test is a model
  // count, evaluated BEFORE either LP, and fully deterministic (no wall
  // clock, cf. the padm-root wall-race regression).
  const bool one_facet_per_link =
      d.nl >= 1 && (HighsInt)(d.block.size() - 1) == d.nl &&
      d.corners.size() == 1;
  const HighsInt presolved_nnz =
      (HighsInt)mipdata.presolvedModel.a_matrix_.value_.size();
  const bool closed_form_projection =
      one_facet_per_link &&
      presolved_nnz >= (HighsInt)envFrac("HBS_SD_ONEFACET_MIN_NNZ", 10000.0) &&
      envFrac("HBS_SD_ONEFACET_SHORTCUT", 1.0) != 0.0;
  if (one_facet_per_link && sdVerbose())
    highsLogUser(
        log_options, HighsLogType::kInfo,
        "[sd-root-agg] one facet per link (%d links, %d presolved nnz): "
        "corner IS the exact projection, probe and aux LP %s\n",
        (int)d.nl, (int)presolved_nnz,
        closed_form_projection ? "skipped" : "kept (below size guard)");

  // ---- hybrid (default): plain-LP PROBE + gate at its optimum. ----
  // Vacuity is by definition "the block cannot move the plain optimum",
  // so the gate is exact at the probe point.  Vacuous (252/434 measured,
  // including the heavy tail: opm2 167s, neos-933966 40+66s, tanglegram,
  // vpphard) -> corners only, the EF is NEVER solved.  Violated -> the
  // monolithic cold EF (its own presolve; measured strictly better than
  // any warm/split variant on the heavy instances), uncapped except -t,
  // and the aggregated row is delivered as a PERMANENT row.  In the EF case
  // the probe basis seeds nothing: every firstrootbasis seed measured 4-10x
  // tree inflation family-wide on degenerate LPs.  Only a VACUOUS gate seeds
  // the first root LP with it (seedRootLpFromVacuousProbe).
  bool have_agg_row = false;
  // HBS_SD_AGGREGATE_EF=0: corners only.  Neither the plain probe nor the
  // EF is solved, so there is no aggregated row, no vacuity verdict, no
  // probe-basis seed and no plain-optimum heuristic seed (HBS_SD_DUAL_SEED).
  const bool ef_enabled = envFrac("HBS_SD_AGGREGATE_EF", 1.0) != 0.0;
  // The verdict, reported as the block row once the appended-row count is
  // known (ef_solved / ef_secs / probe_secs are declared with reportRoot).
  std::string verdict;
  if (closed_form_projection)
    verdict = "one facet per link, probe and EF skipped";
  else if (!ef_enabled)
    verdict = "EF off (HBS_SD_AGGREGATE_EF=0), corners only";
  std::vector<HighsInt> agg_inds;
  std::vector<double> agg_vals;
  double agg_rhs = 0.0;
  if (!closed_form_projection && ef_enabled) {
    const double t0 = mipsolver.timer_.read();
    const double tl = mipsolver.options_mip_->time_limit;
    // Solved the way the root LP is solved (the relaxation's simplex
    // settings), not with a solver's defaults: on opm2-z10-s4 the default
    // probe took 62 s for an LP the root then solved in 19 s.  The neutral
    // part (log off, the MIP's seed and feasibility tolerances) goes to
    // every backend; the simplex tuning is HiGHS set-up.  Serial on the
    // calling thread: a pinned threads=1 made this probe fail on every
    // -j >= 2 run -- no EF row, a weaker root bound (interKP-500-100-4-3:
    // 2415 vs 4212) and a 5x larger tree.
    std::unique_ptr<LpSolverInterface> probe =
        createLpSolver(lpBackendFromOptions(*mipsolver.options_mip_));
    LpSettings probe_settings =
        HighsLpRelaxation::relaxationSettings(*mipsolver.options_mip_);
    probe_settings.threads = LpThreads::kSerial;
    if (probe) {
      if (HighsLpBackend* backend = HighsLpBackend::from(probe.get()))
        HighsLpRelaxation::applyRelaxationTuning(*backend,
                                                 *mipsolver.options_mip_);
      if (probe->configure(probe_settings) == LpReturn::kError) probe.reset();
    }
    LpSolveRequest probe_request;
    if (tl < kHighsInf) {
      const double remaining = tl - t0;
      if (remaining <= 0) {
        reportRoot("time limit reached before the plain probe");
        return 0;
      }
      probe_request.time_limit = remaining;
    }
    HighsLp plainlp = mipdata.presolvedModel;
    plainlp.integrality_.clear();
    plainlp.bilevel_ = decltype(plainlp.bilevel_)();
    bool gate_violated = false;
    double margin = 0.0;
    LpSolveResult probe_result;
    const bool probe_errored =
        !probe ||
        HighsLpBackend::loadHighsLpInto(*probe, plainlp) != LpReturn::kOk ||
        probe->solve(probe_request, probe_result) == LpReturn::kError;
    probe_secs = mipsolver.timer_.read() - t0;
    if (!probe_errored && probe_result.status == LpStatus::kOptimal) {
      double scale = 1.0;
      margin = sdGateMargin(d.block, d.ncol0, d.nl, probe->colValues(), scale);
      gate_violated = margin < -1e-6 * scale;
      // Keep the plain optimum as a SECOND root-heuristic seed
      // (HBS_SD_DUAL_SEED, default on; =0 opts out).  The rows appended
      // below move the root LP to a different vertex, and greedy's
      // completion and the PADM warm start both read whatever vertex the
      // root LP lands on -- measured to cost the root incumbent on 21 of
      // 26 interKP instances (padm-root = the optimum with the old static
      // z-block, 1-28% above it with the aggregated rows).  Free: this LP
      // is solved for the vacuity gate regardless, and the point is only
      // ever an ADDITIONAL candidate seed -- delivery of the rows, the
      // root bound and the tree are untouched.
      if (envFrac("HBS_SD_DUAL_SEED", 1.0) != 0.0)
        mipdata.sd_plain_rootlpsol = probe->colValues();
      // Vacuous gate: keep the probe's basis to seed the first root LP
      // (HighsMipSolverData::seedRootLpFromVacuousProbe).  The MIP keeps it
      // as a HighsBasis (the restart code edits it in HiGHS's index space);
      // the conversion works for any backend.
      mipdata.sd_gate_vacuous = !gate_violated && probe->basisValid();
      if (mipdata.sd_gate_vacuous) {
        LpBasis basis;
        probe->getBasis(basis);
        mipdata.sd_probe_basis = HighsBasis();
        HighsLpBackend::toHighsBasis(basis, mipdata.sd_probe_basis);
        // A valid HiGHS basis is always "useful"; the neutral basis has no
        // such flag (as HighsLpRelaxation::getBasis).
        mipdata.sd_probe_basis.useful = mipdata.sd_probe_basis.valid;
        mipdata.sd_probe_iters = (HighsInt)probe_result.simplex_iterations;
        // The probe's work in LP work units: the same unit as the main
        // LP's effort(), which firstlp_ticks_ reads.
        mipdata.sd_probe_ticks = probe_result.work;
      } else {
        mipdata.sd_probe_basis = HighsBasis();
        mipdata.sd_probe_iters = 0;
        mipdata.sd_probe_ticks = 0.0;
      }
      verdict = gate_violated ? "" : "vacuous at the plain optimum, no EF";
      if (sdVerbose())
        highsLogUser(log_options, HighsLogType::kInfo,
                   "[sd-root-agg] gate at plain optimum: margin %.6g -> %s "
                   "(probe %.2fs/%lld iters)\n",
                   margin, gate_violated ? "EF" : "VACUOUS, no EF",
                   mipsolver.timer_.read() - t0,
                   (long long)probe_result.simplex_iterations);
    } else if (probe_errored) {
      // Never expected, and it silently costs the EF row and the dual seed
      // (it did, at every -j >= 2, while the probe ran with threads=1), so
      // it is part of the default-view verdict.
      verdict = "plain probe solve failed, corners only";
    } else {
      verdict = std::string("plain probe not optimal (") +
                lpStatusToString(probe_result.status) + "), corners only";
      if (sdVerbose())
        highsLogUser(log_options, HighsLogType::kInfo,
                   "[sd-root-agg] plain probe not optimal (%s); corners "
                   "only\n",
                   lpStatusToString(probe_result.status));
    }
    if (gate_violated) {
      const double ta = mipsolver.timer_.read();
      // The extended formulation: solved cold with its own presolve, serial
      // on the calling thread; every other setting is the backend's default.
      std::unique_ptr<LpSolverInterface> ef =
          createLpSolver(lpBackendFromOptions(*mipsolver.options_mip_));
      LpSettings ef_settings;
      ef_settings.output = LpToggle::kOff;
      ef_settings.presolve = LpToggle::kOn;
      ef_settings.threads = LpThreads::kSerial;
      bool ef_ok = ef && ef->configure(ef_settings) != LpReturn::kError;
      LpSolveRequest ef_request;
      if (tl < kHighsInf) {
        const double remaining = tl - ta;
        if (remaining <= 0) {
          reportRoot("time limit reached before the EF");
          return 0;
        }
        ef_request.time_limit = remaining;
      }
      // The plain probe model is reused as the EF base; z columns + block
      // rows on top.
      if (ef_ok)
        ef_ok = HighsLpBackend::loadHighsLpInto(*ef, std::move(plainlp)) ==
                LpReturn::kOk;
      if (ef_ok) {
        const std::vector<double> zeros(d.nl, 0.0);
        const std::vector<double> lbs(d.nl, -kHighsInf), ubs(d.nl, kHighsInf);
        // no nonzeros: the z columns enter A through the block rows
        const std::vector<LpIndex> starts(d.nl, 0);
        ef_ok = ef->addCols((LpIndex)d.nl, zeros.data(), lbs.data(),
                            ubs.data(), 0, starts.data(), nullptr,
                            nullptr) == LpReturn::kOk;
      }
      if (ef_ok) {
        const LpIndex row_start = 0;
        for (const BlockRow& r : d.block)
          if (ef->addRows(1, &r.lo, &r.up, (LpIndex)r.index.size(), &row_start,
                          r.index.data(), r.value.data()) != LpReturn::kOk) {
            ef_ok = false;
            break;
          }
      }
      LpSolveResult ef_result;
      if (ef_ok && ef->solve(ef_request, ef_result) == LpReturn::kOk &&
          ef_result.status == LpStatus::kOptimal) {
        have_agg_row = sdAggregateBlock(
            log_options, d.block, d.ncol0, d.nl, d.nrow0, ef->rowDuals(),
            mipdata.presolvedModel.col_lower_,
            mipdata.presolvedModel.col_upper_, drop_shift_cap, agg_inds,
            agg_vals, agg_rhs);
        ef_secs = mipsolver.timer_.read() - ta;
        ef_solved = true;
        if (sdVerbose())
          highsLogUser(log_options, HighsLogType::kInfo,
                       "[sd-root-agg] EF cold solve: %lld simplex iterations, "
                       "EF LP %.6g\n",
                       (long long)ef_result.simplex_iterations,
                       ef_result.objective);
      } else {
        ef_secs = mipsolver.timer_.read() - ta;
        verdict = std::string("EF not solved to optimality (") +
                  lpStatusToString(ef_result.status) + "), no aggregated row";
      }
    }
  }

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
    if (h.passModel(mipdata.presolvedModel) != HighsStatus::kOk) {
      reportRoot(verdict + "; rows not appended (passModel failed)");
      return 0;
    }
    // Delivery is transactional over this copy. addRow may return kWarning
    // AFTER appending a row whose small coefficients have been discarded.
    // That is not a certified weakening: a dropped coefficient on a free
    // dual column cannot be paid for by any finite RHS shift. Continuing to
    // append other rows and then adopting h would silently install that
    // truncated row while omitting it from the postsolve row count. Refuse
    // the entire copy on any non-kOk status or unexpected row-count change;
    // only a fully accepted batch reaches the model/postsolve/domain commit.
    HighsInt appended_agg = 0;
    if (have_agg_row &&
        sdRootAggIndicesDeliverable(log_options, mipdata.presolvedModel,
                                    agg_inds, "the aggregated EF-LP row")) {
      const HighsInt rows_before = h.getNumRow();
      if (appendSdRow(h, agg_rhs, agg_inds, agg_vals, log_options) != HighsStatus::kOk ||
          h.getNumRow() != rows_before + 1) {
        reportRoot("SD row batch REFUSED: aggregate append changed or rejected "
                   "the certified row; temporary model discarded");
        return 0;
      }
      appended_agg = 1;
    }
    // HBS_SD_ROOT_AGG_ONLY_FAM: 0 (default) all families; 12 = classic
    // McCormick corners only; f = that family alone (isolation).
    const int only_fam = (int)envFrac("HBS_SD_ROOT_AGG_ONLY_FAM", 0.0);
    HighsInt appended_corners = 0;
    for (const auto& cr : d.corners) {
      if (only_fam == 12 && cr.family > 2) continue;
      if (only_fam != 0 && only_fam != 12 && cr.family != only_fam) continue;
      if (!sdRootAggIndicesDeliverable(log_options, mipdata.presolvedModel,
                                       cr.inds, "an SD corner row"))
        continue;
      const HighsInt rows_before = h.getNumRow();
      if (appendSdRow(h, cr.rhs, cr.inds, cr.vals, log_options) != HighsStatus::kOk ||
          h.getNumRow() != rows_before + 1) {
        highsLogUser(log_options, HighsLogType::kWarning,
                     "[sd-root-agg] REFUSED an SD corner row (family %d, %d "
                     "nonzeros): addRow changed or rejected it; the entire "
                     "temporary model is discarded.\n",
                     (int)cr.family, (int)cr.inds.size());
        reportRoot("SD row batch REFUSED by corner append; temporary model "
                   "discarded");
        return 0;
      }
      ++appended_corners;
    }
    have_agg_row = appended_agg != 0;
    nnew = appended_agg + appended_corners;
    if (h.getNumRow() != mipdata.presolvedModel.num_row_ + nnew) {
      reportRoot("SD row batch REFUSED: actual and registered row counts "
                 "differ; temporary model discarded");
      return 0;
    }
    // Adopt the model only if something actually landed.  With every append
    // refused, h.getLp() is just a copy of what we already have, and both the
    // stack registration and the propagation rebuild below would be pure
    // churn on an unchanged model -- "a failed append is a complete no-op"
    // is easier to reason about than "a failed append is a no-op except for
    // the parts that are idempotent".
    if (nnew > 0) {
      mipdata.presolvedModel = h.getLp();
      // Register the appended rows with the CUMULATIVE postsolve stack so a
      // restart re-presolve keeps origRowIndex aligned (review finding C2;
      // same bookkeeping as LP cuts rolled in by a restart).
      mipdata.postSolveStack.appendCutsToModel(nnew);
      // The domain, row-wise matrix and propagation coefficients were built
      // INSIDE presolve (HPresolve calls setupDomainPropagation before this
      // hook runs), sized for the row count WITHOUT these rows; runSetup
      // rebuilds the transpose but NOT the domain's per-row state, and the
      // mismatch fabricates propagation deductions (measured: a false
      // Infeasible on OR5x250).  Rebuild the whole propagation state.
      mipdata.setupDomainPropagation();
    }
  }

  // The verdict row.  nnew is the aggregate (at most one) PLUS the regime
  // corner rows, which are a different object -- corners come from box
  // arithmetic on the links and are valid whether or not the EF yielded an
  // aggregate -- so the two are counted separately.
  {
    const int corners = (int)nnew - (have_agg_row ? 1 : 0);
    if (ef_solved)
      verdict = have_agg_row ? "EF: aggregated row derived"
                             : "EF: no aggregated row";
    char v[96];
    if (corners)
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
      "(%s EF-LP row, %d corner(s))\n",
      (int)d.nl, (int)(d.block.size() - 1), (int)nnew,
      have_agg_row ? "1" : "no", (int)d.corners.size());
  return nnew;
}
