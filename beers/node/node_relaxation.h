/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Node-relaxation interface of the Beers solver                      */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file node/node_relaxation.h
 * @brief The seam between the tree search and whatever computes the
 * relaxation of a tree node.
 *
 * One instance per HighsSearch.  The root node (root LP, root cuts, root
 * probing, root heuristics) does not go through this interface.
 */
#ifndef BEERS_NODE_NODE_RELAXATION_H_
#define BEERS_NODE_NODE_RELAXATION_H_

class HighsLpRelaxation;

namespace beers {

class NodeRelaxation {
 public:
  virtual ~NodeRelaxation() = default;

  // The name the implementation is registered under.
  virtual const char* name() const = 0;

  // The joint LP over (x, y, lambda, slacks) and the cut rows when the
  // implementation solves it at every node, else nullptr.
  virtual HighsLpRelaxation* jointLp() { return nullptr; }
};

}  // namespace beers

#endif
