/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Node-relaxation interface of the Beers solver                      */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#include "beers/node/cut_handover.h"

#include <cstdint>
#include <vector>

#include "beers/node/node_relaxation.h"
#include "mip/HighsCutPool.h"
#include "mip/HighsMipSolverData.h"
#include "mip/HighsMipWorker.h"

namespace beers {

namespace {

// The lower-level dual columns: the dual members of the column and row
// pairs, and the float set of the lambda clean-up when it is built (it
// closes the pair duals over the dual rows, so it also holds the free duals
// of equality rows, which no pair names).
std::vector<uint8_t> dualColumnMask(const HighsMipSolverData& mipdata) {
  const HighsLp& model = *mipdata.mipsolver.model_;
  std::vector<uint8_t> mask(model.num_col_, 0);
  auto mark = [&](HighsInt col) {
    if (col >= 0 && col < model.num_col_) mask[col] = 1;
  };
  for (const auto& p : model.bilevel_.pairs) mark(p.second);
  for (const auto& p : model.bilevel_.row_pairs) mark(p.second);
  if (mipdata.lambda_cleanup_.built)
    for (HighsInt col : mipdata.lambda_cleanup_.float_cols) mark(col);
  return mask;
}

// Keeps the rows of `cuts` without an entry on a masked column, releases the
// pool reference of every other row; returns the number released.
HighsInt dropRowsOnColumns(HighsCutSet& cuts, const std::vector<uint8_t>& mask,
                           std::deque<HighsCutPool>& cutpools,
                           bool thread_safe) {
  const HighsInt numcuts = cuts.numCuts();
  HighsInt kept = 0, released = 0;
  HighsInt nnz = 0;
  for (HighsInt i = 0; i != numcuts; ++i) {
    bool on_mask = false;
    for (HighsInt k = cuts.ARstart_[i]; k != cuts.ARstart_[i + 1]; ++k)
      if (mask[cuts.ARindex_[k]]) {
        on_mask = true;
        break;
      }
    if (on_mask) {
      cutpools[cuts.cutpools[i]].lpCutRemoved(cuts.cutindices[i], thread_safe);
      ++released;
      continue;
    }
    const HighsInt start = cuts.ARstart_[i];
    const HighsInt end = cuts.ARstart_[i + 1];
    cuts.cutindices[kept] = cuts.cutindices[i];
    cuts.cutpools[kept] = cuts.cutpools[i];
    cuts.lower_[kept] = cuts.lower_[i];
    cuts.upper_[kept] = cuts.upper_[i];
    cuts.ARstart_[kept] = nnz;
    for (HighsInt k = start; k != end; ++k, ++nnz) {
      cuts.ARindex_[nnz] = cuts.ARindex_[k];
      cuts.ARvalue_[nnz] = cuts.ARvalue_[k];
    }
    ++kept;
  }
  cuts.cutindices.resize(kept);
  cuts.cutpools.resize(kept);
  cuts.lower_.resize(kept);
  cuts.upper_.resize(kept);
  cuts.ARstart_.resize(kept + 1);
  cuts.ARstart_[kept] = nnz;
  cuts.ARindex_.resize(nnz);
  cuts.ARvalue_.resize(nnz);
  return released;
}

}  // namespace

void separateCutsForRelaxation(HighsMipWorker& worker, HighsDomain& localdom,
                               NodeRelaxation& relaxation) {
  HighsMipSolverData& mipdata = *worker.getMipSolver().mipdata_;
  const NodeSolveOutcome& outcome = relaxation.lastOutcome();
  const CutRowSupport support = relaxation.cutRowSupport();
  if (support != CutRowSupport::kNone && solved(outcome.status) &&
      outcome.point != nullptr) {
    ++mipdata.node_pool_separations_;
    HighsCutSet cuts;
    worker.getCutPool().separate(*outcome.point, localdom, cuts,
                                 mipdata.feastol, mipdata.cutpools);
    if (&worker.getCutPool() != &mipdata.getCutPool())
      mipdata.getCutPool().separate(*outcome.point, localdom, cuts,
                                    mipdata.feastol, mipdata.cutpools, true);
    if (support == CutRowSupport::kWithoutDualColumns && !cuts.empty())
      mipdata.node_refused_cut_rows_ +=
          dropRowsOnColumns(cuts, dualColumnMask(mipdata), mipdata.cutpools,
                            mipdata.parallelLockActive());
    if (!cuts.empty()) relaxation.acceptCuts(cuts);
  }
  worker.getCutPool().performAging();
}

}  // namespace beers
