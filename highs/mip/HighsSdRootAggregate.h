/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/**@file mip/HighsSdRootAggregate.h
 * @brief One-shot root aggregation of the strong-duality z-block, derived
 * in PRESOLVED space (the -R default; the HBS_SD_AGGREGATE mode knob is retired).
 *
 * The bilevel wrapper installs the mapped SD template as pure bookkeeping
 * (HighsSdTemplate::aggregate_root); remapSdTemplate pushes it through the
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
 * is the measured trade.  Design + measurements: bilevel/docs/sd_aggregation.md.
 */
#ifndef MIP_HIGHS_SD_ROOT_AGGREGATE_H_
#define MIP_HIGHS_SD_ROOT_AGGREGATE_H_

#include "lp_data/HighsLp.h"
#include "util/HighsInt.h"

struct HighsMipSolverData;

/// Is every link of `tmpl` covered on its STORED (original-space) boxes
/// alone -- a constant factor, or a box admitting one of the four facet
/// families: the root coverage gate's rule (HBS_SD_GATE_MIX included)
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
bool sdTemplateCoveredOnStoredBoxes(const HighsLp::HighsSdTemplate& tmpl);

/// PRESOLVE-END stage (HBS_SD_AGGREGATE_ROWS, default 1), the only stage:
/// assemble the z-block from the mapped template, probe the plain
/// presolved LP and evaluate the vacuity gate at its optimum (vacuous on
/// 252/434 measured -- the EF is then never solved), and append the
/// dual-aggregated EF row plus the pure-family regime corners to
/// presolvedModel as PERMANENT MODEL ROWS.  Cut-pool delivery of the same
/// content measured 1.8-2.3x tree inflation for the corners and 1.65-3x
/// on interKP/OR for the aggregate, so there is no cut path any more.
/// Nothing seeds any basis: every externally-set firstrootbasis measured
/// 4-10x tree inflation family-wide on degenerate LPs (xuLarge), plain-LP
/// vertex included -- the root's own presolve+crash is the vertex
/// selector.  Returns the number of rows appended.
HighsInt addSdRootAggregateModelRows(HighsMipSolverData& mipdata);

/// Prepare an exactly equivalent positive power-of-two multiple of a >= row
/// when small coefficients would otherwise be dropped by addRow. Changes
/// neither argument on refusal. Every nonzero coefficient must survive and
/// round-trip exactly; finite sides must stay below the backend thresholds.
bool sdRootAggExactScaleRow(double small_matrix_value, double large_matrix_value,
                           double infinite_bound, std::vector<double>& values,
                           double& rhs, int& exponent);

#endif
