/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Members of HighsMipSolverData written for Beers: the SD/EF finalization
// of the presolved root model and the root LP seeded from the first LP's
// basis.  The forked beers/forked/mip/HighsMipSolverData.cpp keeps the
// upstream members.
#include "beers/util/env_flag.hpp"
#include "beers/mip/SdRootAggregate.h"
#include "mip/HighsMipSolverData.h"

using namespace beers::mip;

// SD/EF finalization phase (see the header comment): the explicit tail of
// runMipPresolve, so the pipeline reads presolve -> SD/EF finalization ->
// root.
void HighsMipSolverData::finalizeRootModel() {
  // Root SD aggregation, permanent-row delivery (the -R default, with
  // bilevel_sd_root_block=on): derive on the freshly presolved model and
  // append the rows BEFORE runSetup builds any row-indexed structure, so
  // they are ordinary model rows everywhere (node LPs, propagation,
  // conflicts).  Self-gates on the aggregate_root template and fires once
  // per solve (sd_root_agg_rows_done); the root cut-path delivery in
  // evaluateRootNode is the fallback when this did not run.
  if (mipsolver.modelstatus_ == HighsModelStatus::kNotset)
    addSdRootAggregateModelRows(*this);
}

bool HighsMipSolverData::seedRootLpFromFirstLp() {
  // The SD root block already solved this LP (docs/sd_architecture.md);
  // measured: opm2's first root LP 12.5 s -> 0.09 s (docs/root_lp_racing.md).
  if (!sd_root_.sd_seed_root_lp || !sd_root_.sd_first_lp_basis.valid) return false;
  sd_root_.sd_seed_root_lp = false;  // one shot
  const HighsInt num_col = mipsolver.numCol();
  const HighsInt num_row = mipsolver.numRow();
  if ((HighsInt)sd_root_.sd_first_lp_basis.col_status.size() != num_col ||
      (HighsInt)sd_root_.sd_first_lp_basis.row_status.size() > num_row) {
    sd_root_.sd_first_lp_basis = HighsBasis();
    sd_root_.sd_first_lp_iters = 0;
    sd_root_.sd_first_lp_ticks = 0.0;
    return false;
  }
  const HighsInt first_rows = (HighsInt)sd_root_.sd_first_lp_basis.row_status.size();
  HighsBasis basis = sd_root_.sd_first_lp_basis;
  sd_root_.sd_first_lp_basis = HighsBasis();
  // Rows appended after the first LP (the aggregated strong-duality row)
  // are basic: the basis stays dual feasible and the dual simplex re-solves
  // across them.
  basis.row_status.resize(num_row, HighsBasisStatus::kBasic);
  basis.valid = true;
  basis.alien = true;
  basis.useful = true;
  getLp().setBasis(basis);
  getLp().setRootSeedLaterRows(num_row - first_rows);
  // The first LP did this root's cold solve; count it for the root LP.
  getLp().creditRootWork(sd_root_.sd_first_lp_iters);
  sd_root_.sd_first_lp_iters = 0;
  // ... and its ticks to firstlp_ticks_, the root primal stack's yardstick
  // for the root LP's cost (issue #46).
  sd_root_.root_seed_ticks_ += sd_root_.sd_first_lp_ticks;
  sd_root_.sd_first_lp_ticks = 0.0;
  if (beers::util::beers_verbose())
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "[sd-root-agg] root LP seeded with the first LP's basis "
                 "(%d later rows basic)\n",
                 (int)(num_row - first_rows));
  return true;
}
