/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Node-relaxation interface of the Beers solver                      */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file node/default_node_relaxation.h
 * @brief The default node relaxation: the worker's joint LP.
 *
 * Does not own its HighsLpRelaxation: a tree worker's is mipdata->lps[k], a
 * heuristic dive's is the dive's own copy, the all-fixed recovery's is a
 * fresh LP of the node.  The destructor never touches it, so the LP may be
 * destroyed first.
 *
 * Owns the search's lambda clean-up worker (bilevel_dual_cleanup): the
 * persistent clean-up LP whose canonical duals rank the pair branching
 * candidates.  One per instance, created with it.
 */
#ifndef BEERS_NODE_DEFAULT_NODE_RELAXATION_H_
#define BEERS_NODE_DEFAULT_NODE_RELAXATION_H_

#include "beers/mip/HighsLambdaCleanup.h"
#include "beers/node/node_relaxation.h"

namespace beers {

class DefaultNodeRelaxation : public NodeRelaxation {
 public:
  explicit DefaultNodeRelaxation(HighsLpRelaxation& lp);

  const char* name() const override;

  void syncDomain(HighsDomain& localdom) override;
  void resetToGlobalDomain(const HighsDomain& globaldom) override;
  void setCutoff(double cutoff) override;

  const NodeSolveOutcome& evaluate(const NodeSolveRequest& request) override;
  const NodeSolveOutcome& lastOutcome() const override { return outcome_; }
  NodeStartHandle commitSolve() override;

  void setStart(const NodeStartHandle& start, bool only_if_consistent) override;
  void restoreStart() override;
  void refreshStartAfterSeparation() override;

  void setIterationLimit(HighsInt limit) override;
  const std::vector<double>* reducedCosts() const override;
  double degeneracyFactor(const HighsDomain& localdom) const override;
  void reduceDomainWithDuals(const DualReductionContext& context) override;
  void boundConflict(const ConflictContext& context) override;
  void infeasibilityConflict(const ConflictContext& context) override;
  std::unique_ptr<TrialSession> openTrials() override;

  CutRowSupport cutRowSupport() const override { return CutRowSupport::kAll; }
  void acceptCuts(HighsCutSet& cuts) override;

  BranchingDuals branchingDuals(const BranchingDualRequest& request) override;
  bool overlayBranchingDuals(std::vector<double>& point) override;
  void noteBranchingSelection(bool ranking_changed_pick) override;

  double cumulativeWork() const override;
  double averageSolveIterations() const override;

  std::unique_ptr<NodeRelaxation> clone(
      const NodeRelaxationSetup& setup) const override;

  HighsLpRelaxation* jointLp() override { return lp_; }

  HighsLpRelaxation& lp() { return *lp_; }
  // The basis behind a start handle of this class, or nullptr for an empty
  // handle or one of another implementation.
  static const LpBasis* startBasis(const NodeStartHandle& start);
  HighsLambdaCleanupWorker& cleanupWorker() { return cleanup_; }

 private:
  friend class DefaultTrialSession;
  HighsLpRelaxation* lp_;
  NodeSolveOutcome outcome_;
  // The node point while a trial session is open (DefaultTrialSession): if
  // the session's restoring re-solve leaves the LP without the node's
  // values (a declined solve, bilevel_simplex_solver=beers-lp; the engine
  // state behind the point may be released with it), the outcome's point
  // shows this copy, so it stays valid and unchanged.
  std::vector<double> trial_point_;
  // Proof buffers of the conflicts.
  std::vector<HighsInt> inds_;
  std::vector<double> vals_;
  HighsLambdaCleanupWorker cleanup_;
  // The clean-up's canonical duals by flat pair index, from the last
  // branchingDuals call (its float columns' values stay in the worker:
  // HighsLambdaCleanup::cleanedFloat).
  std::vector<double> cleaned_dual_;
};

}  // namespace beers

#endif
