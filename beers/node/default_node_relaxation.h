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
 */
#ifndef BEERS_NODE_DEFAULT_NODE_RELAXATION_H_
#define BEERS_NODE_DEFAULT_NODE_RELAXATION_H_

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

  double cumulativeWork() const override;

  HighsLpRelaxation* jointLp() override { return lp_; }

  HighsLpRelaxation& lp() { return *lp_; }

 private:
  HighsLpRelaxation* lp_;
  NodeSolveOutcome outcome_;
};

}  // namespace beers

#endif
