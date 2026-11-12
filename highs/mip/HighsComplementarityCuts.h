/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file mip/HighsComplementarityCuts.h
 * @brief Balas (1971) intersection cuts for complementarity pairs.
 *
 * For LP-LP bilevel problems solved via KKT reformulation, the model has
 * column-based complementarity pairs (s_i, λ_i) requiring s_i * λ_i = 0
 * and row-based pairs (row_i, λ_i) requiring the residual of inequality
 * row_i to be complementary to λ_i.  When the LP relaxation has both pair
 * members > 0 at an optimal vertex x*, the intersection cut is the
 * supporting hyperplane of
 *   Q = {s_i > 0 AND λ_i > 0}
 * at the LP vertex (with s_i the row residual for row pairs).  Any
 * bilevel-feasible solution (with s_i=0 or λ_i=0) satisfies the cut.  No
 * integrality is needed; validity comes from the complementarity
 * disjunction alone.
 */

#ifndef MIP_HIGHS_COMPLEMENTARITY_CUTS_H_
#define MIP_HIGHS_COMPLEMENTARITY_CUTS_H_

#include <cstdint>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "mip/HighsCutSense.h"
#include "mip/HighsSeparator.h"

class HighsComplementarityCuts : public HighsSeparator {
  // Adaptive kill-switch for node-cut globalization: during the probing
  // window would-be-pooled cuts are BUFFERED here, not pooled -- nothing
  // may enter the pool until the margin-death regime is known.  The regime
  // decision is AGGREGATED across workers in HighsMipSolverData
  // (globalize_attempts_/_margin_dead_/_phase_); the buffer stays
  // per-worker and flushes or discards once the shared phase is decided.
  // (rationale + incidents: docs/intersection_cuts.md)
  std::vector<std::vector<HighsInt>> gbuf_inds_;
  std::vector<std::vector<double>> gbuf_vals_;
  std::vector<double> gbuf_rhs_;
  // Family tag for the buffered cuts: the buffer carries BOTH bound-product
  // cuts and the globally valid companions of intersection cuts, and the
  // split counters below must not merge them when the buffer drains.
  std::vector<uint8_t> gbuf_is_bpc_;

  // --- Cut-family split (see HighsSeparator::cutBreakdown) --------------
  // getNumCutsFound() is a pool delta over the whole separator, so it sums
  // two families with different controls.  These count the actual sinks:
  //   ic_root_pooled_  intersection cuts accepted by the pool at the root
  //   ic_global_       globally valid companions of node intersection cuts
  //                    that were accepted by the pool
  //   bpc_emitted_     bound-product cuts that passed every filter and were
  //                    handed to a sink (the pre-buffer count)
  //   bpc_pooled_      ... that the pool actually accepted (the buffer may
  //                    discard them, and the pool rejects duplicates)
  int64_t ic_root_pooled_ = 0;
  // R12 dense-cut budget (see the .cpp, denseCutRule): entries of the dense
  // intersection cuts this separator has pooled, and the dense cuts it
  // refused for the budget.
  int64_t dense_nnz_pooled_ = 0;
  int64_t dense_refused_ = 0;
  int64_t ic_global_ = 0;
  int64_t bpc_emitted_ = 0;
  int64_t bpc_pooled_ = 0;
  // Bound-product cuts s/s_ub + l/l_ub <= 1 (see .cpp): the (s_ub, l_ub)
  // last emitted per pair, keyed by (is_row, id, col_l); a pair is re-emitted
  // only when one of its bounds improved meaningfully since.  col_l is part
  // of the key because one y column can carry TWO bound-aware pairs (its
  // lb-pair and its ub-pair, distinct dual columns): keyed on (is_row, id)
  // alone they share a throttle slot, and at the root -- where both residual
  // ubs equal ub - lb -- the second pair's cut was routinely suppressed.
  std::map<std::tuple<bool, HighsInt, HighsInt>, std::pair<double, double>>
      bpc_last_;

  // Per-call dense scratch, persisted across separateLpSolution calls so the
  // heap capacity is reused instead of reallocated every call.  Safe because
  // the separator object is per-worker: each HighsMipWorker owns its own
  // HighsSeparation, which owns its separator instances -- no sharing.  Each
  // buffer is assign()ed to the required size (and initial value) at the
  // start of the code that uses it; no state is carried between calls.
  std::vector<HighsInt> col_to_basis_row_, row_to_basis_row_;
  std::vector<int8_t> gcol_side_, grow_side_;
  std::vector<double> gcol_bound_, grow_bound_;
  std::vector<double> tableau_row_s_, tableau_row_l_;
  std::vector<double> bi_row_s_, bi_row_l_;
  std::vector<double> cut_coeff_, row_inv_t_;

  // Add-time efficacy floor for NODE cuts (HBS_CUT_MINSCORE=1).  Node cuts
  // are selected before HighsCutPool sees anything, so they never pass the
  // pool's relative, self-calibrating strength filter -- the node path used
  // to accept anything merely violated (viol > feastol).  These two members
  // are the direct analogue of HighsCutPool's bestObservedScore /
  // minScoreFactor: minScore = factor * best-ever-seen score, with the same
  // ratcheting that keeps between n/20 and n candidates per round.  Scope is
  // per separator object = per HighsMipWorker, exactly as for the pool
  // (which is also per worker), so no synchronisation is needed and the
  // sequence is deterministic within a worker.
  double node_best_score_ = 0.0;
  double node_min_score_factor_ = -1.0;  // <0: not yet initialised from env

  // Per-call context shared by the extracted phases of separateLpSolution,
  // one built cut variant and one node-cut candidate; all defined in the .cpp.
  struct SepCtx;
  struct BuiltCut;
  struct Candidate;

  // Upper bound on the residual of a row pair via interval arithmetic (see
  // the definition for the exact contract).
  double rowResidualUpperBound(const SepCtx& ctx, HighsInt row, double s_sign,
                               double bound_val, bool global) const;
  // Globalization pool plumbing: immediate pool add, the phase-aware sink,
  // the probing-window buffer drain, and the regime decision (see the
  // class-head comment and the .cpp file header).
  void addGlobalCutToPool(SepCtx& ctx, std::vector<HighsInt>& inds,
                          std::vector<double>& vals, double rhs, bool is_bpc);
  void poolGlobalCut(SepCtx& ctx, std::vector<HighsInt> inds,
                     std::vector<double> vals, double rhs, HighsCutSense sense,
                     bool is_bpc);
  void drainGlobalBuffer(bool pool, SepCtx& ctx);
  void decideGlobalizePhase(SepCtx& ctx);
  // One-shot HIGHS_COMPL_ANALYTICS report on the tilt-strengthening potential
  // of the registered pairs (no effect on the cuts produced).
  void reportComplAnalytics(const SepCtx& ctx) const;
  // Evaluate phase: fill ctx.violated from the column and row pairs whose
  // two sides are both positive at the current LP solution.
  void collectViolatedPairs(SepCtx& ctx);
  // The bound-product-cut emission pass over the violated-pair list.
  void emitBoundProductCuts(SepCtx& ctx);
  // Side-code / apex-shift tables for the shifted-apex globalization.
  void buildGlobalizationTables(SepCtx& ctx);
  // One cut build for a given tilt configuration and validity scope.
  bool buildCutForPair(SepCtx& ctx, double alpha, double beta, double v_s,
                       double v_l, double s_sign, bool global, BuiltCut& out);
  // Debug-solution validity report for one built cut of ctx.violated[vi]
  // (diagnostic only; never changes the cut).
  void debugCheckCut(const SepCtx& ctx, size_t vi, const BuiltCut& c,
                     const char* tag) const;
  // The globally valid shifted-apex companion of ctx.violated[vi].
  bool buildGlobalApexVariant(SepCtx& ctx, size_t vi, BuiltCut& gcut);
  // Refine phase: one pass over the violated pairs building the local cut
  // variants and their globally valid shifted-apex companions.  Root cuts are
  // pooled here; node cuts come back as candidates for selectNodeCuts.
  void buildCutCandidates(SepCtx& ctx, bool globalize,
                          std::vector<Candidate>& candidates,
                          HighsInt& cutsAdded);
  // Assemble phase: score, floor, budget and orthogonality selection over the
  // node-cut candidates, pooling the global variant of each accepted one.
  void selectNodeCuts(SepCtx& ctx, std::vector<Candidate>& candidates,
                      HighsInt node_depth, HighsInt effective_limit,
                      HighsInt& cutsAdded);

 public:
  void separateLpSolution(HighsLpRelaxation& lpRelaxation,
                          HighsLpAggregator& lpAggregator,
                          HighsTransformedLp& transLp,
                          HighsCutPool& cutpool) override;

  std::vector<std::pair<std::string, int64_t>> cutBreakdown() const override;

  void resetStats() override {
    HighsSeparator::resetStats();
    ic_root_pooled_ = 0;
    dense_refused_ = 0;
    ic_global_ = 0;
    bpc_emitted_ = 0;
    bpc_pooled_ = 0;
  }

  HighsComplementarityCuts(const HighsMipSolver& mipsolver)
      : HighsSeparator(mipsolver, "Separation: Complementarity") {}
};

#endif
