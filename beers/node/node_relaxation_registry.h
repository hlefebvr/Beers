/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Node-relaxation interface of the Beers solver                      */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file node/node_relaxation_registry.h
 * @brief The registered node relaxations and the one the options select.
 *
 * The option bilevel_node_relaxation names the implementation; "default"
 * is the joint LP (DefaultNodeRelaxation) and cannot be replaced.
 */
#ifndef BEERS_NODE_NODE_RELAXATION_REGISTRY_H_
#define BEERS_NODE_NODE_RELAXATION_REGISTRY_H_

#include <memory>
#include <string>
#include <vector>

#include "beers/node/node_relaxation.h"

namespace beers {

// Builds an instance from a new root: the master's first tree search after
// the root, and again after every restart.  It is called only there, after
// the root (or the restarted root) has been solved, never earlier: the
// master worker starts with the default relaxation, and the workers of the
// parallel tree clone the master's instance.
using NodeRelaxationFactory =
    std::unique_ptr<NodeRelaxation> (*)(const NodeRelaxationSetup& setup);

// Registers `factory` under `name`; false (and nothing registered) for an
// empty name, "default" or a name already taken.  Thread-safe; register
// before the solve that should use it.
bool registerNodeRelaxation(const std::string& name,
                            const std::string& description,
                            NodeRelaxationFactory factory);

// The registered names, "default" first.
std::vector<std::string> registeredNodeRelaxations();

// The instance the options select for the worker of `setup`: the default
// for a sub-MIP, for a model without complementarity pairs, and (with one
// warning per process) for a name nobody registered.  The tree driver calls
// it at a new root (HighsMipWorker::resetSearch(kNewRoot)).
std::unique_ptr<NodeRelaxation> createNodeRelaxation(
    const NodeRelaxationSetup& setup);

}  // namespace beers

#endif
