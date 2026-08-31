/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/**@file mip/HighsSdRootAggregate.h
 * @brief One-shot root aggregation of the strong-duality z-block, derived
 * in PRESOLVED space (HBS_SD_AGGREGATE=2).
 *
 * The bilevel wrapper installs the mapped SD template as pure bookkeeping
 * (HighsSdTemplate::aggregate_root); remapSdTemplate pushes it through the
 * affine postsolve map.  At the MIP root, AFTER the first root LP solve,
 * this routine rebuilds the block the pre-presolve mode-1 path would have
 * built -- one free zero-cost z column per link, the lin_sd row
 * base'v + sum z >= 0, and the OE1/OE2/C1/C2 overestimator facets -- but
 * over the PRESOLVED columns, on a side copy of the root LP, warm-started
 * from the root basis.  The block-row duals are then aggregated into a
 * single globally valid inequality (every z is priced out exactly by dual
 * feasibility) and pooled as a kGe cut, together with the pure-family
 * regime-corner rows.  Nothing is protected from cut aging (first shot).
 *
 * Against mode 1 this pays presolve and the root-scale LP once instead of
 * twice; the certificate differs (derived on the presolved model), which
 * is the measured trade.  Design + measurements: bilevel/docs/sd_aggregation.md.
 */
#ifndef MIP_HIGHS_SD_ROOT_AGGREGATE_H_
#define MIP_HIGHS_SD_ROOT_AGGREGATE_H_

#include "util/HighsInt.h"

struct HighsMipSolverData;

/// Derive and pool the root SD aggregation cuts.  Self-gates: no-op unless
/// the solving model carries an aggregate_root SD template, the solver is
/// not a submip, and the root LP basis is valid.  Safe to call once per
/// root pass (evaluateRootNode), including after restarts -- the template
/// is recomposed by restart presolve and the pool dedups repeated cuts.
///
/// Returns the number of cuts pooled.  The CALLER must then flush them
/// into the root LP (the separateLpCutsAfterRestart + addCuts + resolve
/// pattern): the pool's own separation scores efficacy per nonzero and
/// filters parallel cuts, which discards exactly the dense bound-carrying
/// aggregate this routine exists to produce.
HighsInt addSdRootAggregateCuts(HighsMipSolverData& mipdata);

/// Permanent-row delivery (HBS_SD_AGGREGATE_ROWS, default 1): derive at
/// the END OF PRESOLVE -- aux LP solved cold on the presolved model, before
/// any MIP structure exists -- and append the aggregated row + corners to
/// presolvedModel as ordinary model rows.  Motivation: with pool-cut
/// delivery the trees stay 1.8-2.3x inflated even with content identical
/// to mode 1's rows and aging fully disabled; only the model-row vs cut
/// treatment in the tree differs.  Also seeds firstrootbasis (alien) from
/// the aux optimal basis so the first root LP is a warm cleanup -- the
/// root-scale LP is paid ONCE, in the aux solve.  Sets
/// sd_root_agg_rows_done, which addSdRootAggregateCuts respects.  Returns
/// the number of rows appended.
HighsInt addSdRootAggregateModelRows(HighsMipSolverData& mipdata);

#endif
