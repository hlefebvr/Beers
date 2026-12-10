/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/**@file beers/mip/SdRootAggregate.h
 * @brief One-shot root aggregation of the strong-duality z-block, derived
 * in PRESOLVED space (the -R default; the former mode switch is retired,
 * on/off is bilevel_sd_root_block).
 *
 * The bilevel wrapper installs the mapped SD template as pure bookkeeping
 * (SdTemplate::aggregate_root); remapSdTemplate pushes it through the
 * affine postsolve map.  At the MIP root, AFTER the first root LP solve,
 * this routine rebuilds the block the pre-presolve mode-1 path would have
 * built -- one free zero-cost z column per link, the lin_sd row
 * base'v + sum z >= 0, and the OE1/OE2/C1/C2 overestimator facets -- but
 * over the PRESOLVED columns, on a side copy of the presolved model.
 * Model + z-block together form the EXTENDED FORMULATION (EF) of the
 * strong-duality condition; its block-row duals are aggregated into a
 * single globally valid inequality (every z is priced out exactly by dual
 * feasibility) and appended, together with the pure-family regime-corner
 * rows, as PERMANENT MODEL ROWS.  Cut-pool delivery of the same rows was
 * measured at 1.65-3x tree inflation on interKP/OR and is gone.
 *
 * Against mode 1 this pays presolve and the root-scale LP once instead of
 * twice; the certificate differs (derived on the presolved model), which
 * is the measured trade.  Design + measurements: beers/docs/sd_aggregation.md.
 */
#ifndef BEERS_MIP_SD_ROOT_AGGREGATE_H_
#define BEERS_MIP_SD_ROOT_AGGREGATE_H_

#include "lp_data/HighsLp.h"
#include "util/HighsInt.h"
#include "mip/HighsLpRelaxation.h"
#include "beers/lp_iface/BeersObjectLp.h"

struct HighsMipSolverData;

namespace beers {
namespace mip {

/// Is every link of `tmpl` covered on its STORED (original-space) boxes
/// alone -- a constant factor, or a box admitting one of the four facet
/// families: the root coverage gate's rule (BEERS_SD_GATE_MIX included)
/// evaluated before presolve has tightened anything?
///
/// A PROTECTION POLICY, not a gate: the template is always installed and
/// always judged at the root on the tighter presolved boxes.  This decides
/// only the two COST-side effects a live template has before the root has
/// spoken -- HPresolve's mappability veto (ensureSdTplVetoIndex), which
/// forgoes reductions to keep the template remappable, and the extra root
/// separation rounds (HighsMipSolverData's hasSdTemplate) -- and the
/// decision has to be made before presolve, where stored-box coverage is
/// the only estimate there is.  Paying both effects unconditionally was
/// measured to cost real solves (atlanta-ip_0_100 and
/// nursesched-sprint02_0_100: Optimal -> time limit at -t 60).  An
/// unprotected template still reaches the root whenever presolve leaves it
/// mappable (6 of the 45 such espresso templates got a root block).
bool sdTemplateCoveredOnStoredBoxes(const HighsLp::SdTemplate& tmpl);

/// The single inequality the strong-duality extended formulation projects
/// onto when every link keeps exactly one facet  z_p + G_p'w <= up_p
/// (Fourier-Motzkin on the free z_p, whose only other occurrence is the +1
/// of lin_sd  base'w + sum_p z_p >= -base_const):
///     base'w - sum_p G_p'w >= -base_const - sum_p up_p.
/// facet_index / facet_value hold G_p over the base columns only.  Entries
/// that cancel exactly are dropped; nothing else is (the caller applies the
/// permanent-row tiny-coefficient rule).  The coefficient sums are exact in
/// double-double; each is rounded with its residual paid on the side over the
/// box [box_lower, box_upper] (highsRoundCoefficientOverBox) and the side is
/// rounded down once.  Returns false, with no row, when a coefficient on a
/// column free on both sides is not a double.
bool sdSingleFacetProjection(
    const std::vector<HighsInt>& base_index,
    const std::vector<double>& base_value, double base_const,
    const std::vector<std::vector<HighsInt>>& facet_index,
    const std::vector<std::vector<double>>& facet_value,
    const std::vector<double>& facet_up, const std::vector<double>& box_lower,
    const std::vector<double>& box_upper, std::vector<HighsInt>& inds,
    std::vector<double>& vals, double& rhs);

/// One of the strong-duality block's LPs (the first LP, the extended
/// formulation; `what` in the -V trace) after its race
/// (HighsLpRelaxation::raceLp on `lp`): the dual's answer, unless a lane
/// won before the dual reached its optimum; then the lane's basis is
/// installed on `lp` and re-solved warm (within `time_left`), and the
/// answer carries the dual's and the re-solve's work and the iterations of
/// the dual, the lane and the re-solve.  `errored` is set when the install
/// or the re-solve fails; with `clean_resolve_only` a re-solve that ends
/// with a warning counts as failed too.  `lane_installed` tells whether the
/// lane's basis was installed (false: the dual's answer stands).
LpSolveResult sdBlockLpRaceAnswer(BeersObjectLp& lp,
                                  const HighsLpRelaxation::RaceOutcome& race,
                                  const char* what, double time_left,
                                  const HighsLogOptions& log_options,
                                  bool verbose, bool clean_resolve_only,
                                  bool& errored, bool& lane_installed);

/// The aggregated row of an extended formulation from its row duals, as the
/// block derives it: the block rows (index/value over the base columns
/// [0, ncol0) and the z columns [ncol0, ncol0 + nl), sides) start at row
/// nrow_base of the formulation; the z coefficients must cancel.
/// max_drop_shift caps the right-hand-side weakening that pays for a dropped
/// tiny coefficient (the block passes the MIP feasibility tolerance).
/// Returns false when no row results.
bool sdAggregateExtendedFormulationRow(
    const HighsLogOptions& log_options,
    const std::vector<std::vector<HighsInt>>& row_index,
    const std::vector<std::vector<double>>& row_value,
    const std::vector<double>& row_lower, const std::vector<double>& row_upper,
    HighsInt ncol0, HighsInt nl, HighsInt nrow_base,
    const std::vector<double>& row_duals, const std::vector<double>& box_lower,
    const std::vector<double>& box_upper, double max_drop_shift,
    std::vector<HighsInt>& inds, std::vector<double>& vals, double& rhs);

/// PRESOLVE-END stage (bilevel_sd_root_block, default 1), the only stage,
/// in this order: derive the corner rows (box arithmetic, no LP), solve the
/// first root LP with them, test at its optimum whether the aggregated row
/// could add anything, and only if so solve the extended formulation and
/// derive the aggregated row.  The corners and the aggregated row are
/// appended to presolvedModel as PERMANENT MODEL ROWS.  Cut-pool delivery
/// of the same content measured 1.8-2.3x tree inflation for the corners
/// and 1.65-3x on interKP/OR for the aggregate, so there is no cut path.
/// The root LP starts from the first LP's basis: without an aggregated
/// row it is the first LP itself, with one it is a warm re-solve across
/// that row.  Returns the number of rows appended.
HighsInt addSdRootAggregateModelRows(HighsMipSolverData& mipdata);

}  // namespace mip
}  // namespace beers

#endif
