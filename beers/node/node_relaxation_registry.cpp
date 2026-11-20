/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Node-relaxation interface of the Beers solver                      */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#include "beers/node/node_relaxation_registry.h"

#include <map>
#include <mutex>
#include <utility>

#include "beers/node/default_node_relaxation.h"
#include "io/HighsIO.h"
#include "mip/HighsMipSolver.h"
#include "mip/HighsMipSolverData.h"
#include "mip/HighsMipWorker.h"

namespace beers {

namespace {

const char* const kDefaultName = "default";

struct Registry {
  std::mutex mutex;
  std::map<std::string, std::pair<std::string, NodeRelaxationFactory>> entries;
};

Registry& registry() {
  static Registry r;
  return r;
}

}  // namespace

bool registerNodeRelaxation(const std::string& name,
                            const std::string& description,
                            NodeRelaxationFactory factory) {
  if (name.empty() || name == kDefaultName || factory == nullptr)
    return false;
  Registry& r = registry();
  std::lock_guard<std::mutex> lock(r.mutex);
  return r.entries.emplace(name, std::make_pair(description, factory)).second;
}

std::vector<std::string> registeredNodeRelaxations() {
  std::vector<std::string> names{kDefaultName};
  Registry& r = registry();
  std::lock_guard<std::mutex> lock(r.mutex);
  for (const auto& e : r.entries) names.push_back(e.first);
  return names;
}

std::unique_ptr<NodeRelaxation> createNodeRelaxation(
    const NodeRelaxationSetup& setup) {
  const HighsMipSolver& mipsolver = setup.worker.getMipSolver();
  const std::string& name = mipsolver.options_mip_->bilevel_node_relaxation;
  const bool pairs = !mipsolver.model_->bilevel_.pairs.empty() ||
                     !mipsolver.model_->bilevel_.row_pairs.empty();
  if (name != kDefaultName && !mipsolver.submip && pairs) {
    NodeRelaxationFactory factory = nullptr;
    {
      Registry& r = registry();
      std::lock_guard<std::mutex> lock(r.mutex);
      auto it = r.entries.find(name);
      if (it != r.entries.end()) factory = it->second.second;
    }
    if (factory) {
      std::unique_ptr<NodeRelaxation> relaxation = factory(setup);
      if (relaxation) return relaxation;
    }
    // Once per process: an instance is built per worker and per restart.
    static std::once_flag warned;
    std::call_once(warned, [&] {
      highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kWarning,
                   "Node relaxation \"%s\" is not registered (or its factory "
                   "built no instance); "
                   "using \"default\"\n",
                   name.c_str());
    });
  }
  return std::unique_ptr<NodeRelaxation>(
      new DefaultNodeRelaxation(*setup.joint_lp));
}

}  // namespace beers
