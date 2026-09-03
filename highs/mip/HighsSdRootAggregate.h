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
 * over the PRESOLVED columns, on a side copy of the root LP, warm-started
 * from the root basis.  Root LP + z-block together form the EXTENDED
 * FORMULATION (EF) of the strong-duality condition; its block-row duals
 * are aggregated into a single globally valid inequality (every z is
 * priced out exactly by dual feasibility) and pooled as a kGe cut,
 * together with the pure-family regime-corner rows.  Nothing is protected
 * from cut aging (first shot).
 *
 * Against mode 1 this pays presolve and the root-scale LP once instead of
 * twice; the certificate differs (derived on the presolved model), which
 * is the measured trade.  Design + measurements: bilevel/docs/sd_aggregation.md.
 */
#ifndef MIP_HIGHS_SD_ROOT_AGGREGATE_H_
#define MIP_HIGHS_SD_ROOT_AGGREGATE_H_

#include "util/HighsInt.h"

struct HighsMipSolverData;

/// ROOT-GATE stage: called in evaluateRootNode after the root LP solve.
/// Evaluates the closed-form vacuity gate at the root optimum v* --
/// base(v*) + sum_p min_k OE_pk(v*) >= lin_sd's bound proves the block
/// cannot move this root LP (252/434 measured) and no LP is ever solved
/// for it.  Only on a violated gate is the EF (root LP + stashed block)
/// solved, warm from the root basis -- the sound direction: the block
/// face flows away from the tree, never into it -- and the dual-
/// aggregated row pooled as a PROTECTED cut.  Returns the number of cuts
/// pooled; the CALLER must then flush them into the root LP (the
/// separateLpCutsAfterRestart + addCuts + resolve pattern): the pool's
/// own separation scores efficacy per nonzero and filters parallel cuts,
/// which discards exactly this dense bound carrier.
HighsInt addSdRootAggregateCuts(HighsMipSolverData& mipdata);

/// PRESOLVE-END stage (HBS_SD_AGGREGATE_ROWS, default 1): assemble the
/// z-block from the mapped template -- NO LP is solved -- append the
/// pure-family regime corners to presolvedModel as permanent model rows
/// (pool-cut delivery measured 1.8-2.3x tree inflation for corners), and
/// arm the root gate with the unsolved block (sd_gate_).  Nothing seeds
/// any basis: every externally-set firstrootbasis measured 4-10x tree
/// inflation family-wide on degenerate LPs (xuLarge), plain-LP vertex
/// included -- the root's own presolve+crash is the vertex selector.
/// Returns the number of corner rows appended.
HighsInt addSdRootAggregateModelRows(HighsMipSolverData& mipdata);

#endif
