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
/// NOT a gate on the template, which is always installed and always judged
/// at the root on the tighter presolved boxes.  It decides only the two
/// COST-side effects a live template has before the root has spoken:
/// HPresolve's mappability veto (ensureSdTplVetoIndex), which forgoes
/// reductions to keep the template remappable, and the extra root
/// separation rounds (HighsMipSolverData's hasSdTemplate).  A template that
/// fails here almost always fails at the root too, and paying both effects
/// for it was measured to cost real solves (atlanta-ip_0_100 and
/// nursesched-sprint02_0_100: Optimal -> time limit at -t 60).  When it
/// fails, presolve runs as on a template-free model and the root still gets
/// its chance if the template happens to survive the remap.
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

#endif
