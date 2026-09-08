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

#include "util/HighsInt.h"

struct HighsMipSolverData;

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
