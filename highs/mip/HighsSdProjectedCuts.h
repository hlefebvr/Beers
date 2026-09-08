/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file mip/HighsSdProjectedCuts.h
 * @brief z-free lazy separation of a strong-duality projected cut.
 *
 * Given a template (HighsLp::bilevel_.sd_template) for the valid inequality
 *   base'v + sum_i u_i * (expr_i . x)  >=  0,
 * this separator linearizes the bilinear terms WITHOUT auxiliary z columns:
 * at the current LP point it picks, per link, the pointwise-tighter of the
 * two McCormick overestimators of u_i*(expr_i.x) (from the live u bound and
 * a valid expr bound) and assembles the single linear cut
 *   base + sum_i OE_i  >=  0.
 * The cut is valid for ANY per-link selection (each OE dominates its term),
 * so re-selecting per point is always sound; the separator adds it only
 * when violated.  No z columns, no lin_sd row, no product links enter the
 * model, so presolve is untouched and the separator self-gates -- on
 * instances where the inequality is slack nothing is added.
 *
 * Validity class: the separator runs at the ROOT only, so its bounds always
 * come from the global domain (separation on mipdata.domain) and every cut
 * it emits is globally/optimality-valid and pooled.
 */

#ifndef MIP_HIGHS_SD_PROJECTED_CUTS_H_
#define MIP_HIGHS_SD_PROJECTED_CUTS_H_

#include <cstdint>
#include <vector>

#include "mip/HighsSeparator.h"

const std::string kSdProjectedSepaString = "Separation: SD projected";

class HighsSdProjectedCuts : public HighsSeparator {
  // Per-call dense scratch for the cut coefficient accumulation, persisted
  // across calls so the heap capacity is reused (the separator object is
  // per-worker; same pattern as HighsComplementarityCuts::cut_coeff_).
  // Reset by assign() at the start of each channel's assembly phase.
  std::vector<double> cut_coeff_;
  std::vector<uint8_t> cut_touch_mark_;
  std::vector<HighsInt> cut_touched_;
  // Reusable buffers for the OBBT push-back sink: HighsCutPool::addCut
  // reorders its input arrays in place, so the (const-ref) caller data is
  // copied here first instead of into fresh per-push vectors.
  std::vector<HighsInt> push_inds_;
  std::vector<double> push_vals_;

  // Per-call context shared by the extracted phases of separateLpSolution;
  // defined in the .cpp.
  struct SepCtx;

  // (a) Provisional-root verdict / retraction of last call's pending cuts,
  // plus the strike latches (see the .cpp comments).  Returns false when
  // this call must not separate.
  bool provisionalVerdictPhase(SepCtx& ctx);
  // (b) Node/pool/dry-out admission: node separation gate, pool soft limit
  // and the dry-out counter.  Returns false when this call must not
  // separate.
  bool admissionPhase(SepCtx& ctx);
  // (c) One channel's evaluate / refine / assemble pass.  Returns false to
  // abort the remaining channels (invalid template data for this model --
  // the old whole-function early return).
  bool separateChannel(SepCtx& ctx, int channel);

 public:
  void separateLpSolution(HighsLpRelaxation& lpRelaxation,
                          HighsLpAggregator& lpAggregator,
                          HighsTransformedLp& transLp,
                          HighsCutPool& cutpool) override;

  HighsSdProjectedCuts(const HighsMipSolver& mipsolver)
      : HighsSeparator(mipsolver, kSdProjectedSepaString) {}
};

#endif
