// -----------------------------------------------------------------------------
/// @file
/// @brief Opt-in root response-policy cuts for genuine gated packing followers.
// -----------------------------------------------------------------------------
#ifndef HIGHS_BILEVEL_PACKING_STRATEGY_CUTS_H
#define HIGHS_BILEVEL_PACKING_STRATEGY_CUTS_H

#include <string>
#include <set>
#include <utility>
#include <vector>

#include "Highs.h"
#include <bilevel/data/instance_data.h>

namespace highs::bilevel::core::packing_strategy_cuts {

struct PackingRow {
  std::vector<std::pair<int, double>> entries;  // local follower indices
  double rhs = 0.;
};

struct PackingStructure {
  bool ok = false;
  std::string reason;
  int num_primal = 0;
  std::vector<int> follower_col;
  std::vector<int> partner_col;  // -1 denotes an ungated item
  std::vector<double> profit;
  std::vector<double> policy_upper;  // safe feasible baseline bounds
  std::vector<double> selected_upper;  // safe original-coordinate upper bounds
  std::vector<double> cap_follower;
  std::vector<double> cap_rhs;
  std::vector<char> precedence_cap;
  std::vector<PackingRow> resources;
};

struct PackingCut {
  // Ordinary inequality value' z >= rhs, in original primal columns.
  bool valid = false;
  std::vector<int> index;
  std::vector<double> value;
  double rhs = 0.;
  int first = -1, second = -1;  // precedence pair, otherwise -1
  int resource = -1;  // aggregate receiver is first; resource row is local
  double violation(const std::vector<double>& point) const;
};

// raw must be the genuine pre-bilevel-presolve instance: comparison responses
// must not inherit selected-point optimality reductions or leader constraints.
PackingStructure detect(const util::InstanceData& raw);
bool repair_policy(const PackingStructure& structure, std::vector<double>& q);
PackingCut policy_cut(const PackingStructure& structure,
                      const std::vector<double>& q);
std::vector<PackingCut> precedence_cuts(const PackingStructure& structure,
                                      const std::vector<double>& point,
                                      int max_cuts = 32,
                                      const std::set<std::pair<int, int>>* excluded = nullptr);
std::vector<PackingCut> aggregate_cuts(const PackingStructure& structure,
                                     const std::vector<double>& point,
                                     int max_cuts = 32,
                                     const std::set<std::pair<int, int>>* excluded = nullptr);

// Gates default OFF: HBS_PACKING_STRATEGY_CUTS, HBS_PACKING_PRECEDENCE,
// and HBS_PACKING_AGGREGATE.
// The closure copies target's continuous KKT LP; hpr is only a layout check.
int add_root_cuts(Highs& target, Highs& hpr, const util::InstanceData& raw,
                  double time_cap, int threads, double wall_cap = kHighsInf);

}  // namespace highs::bilevel::core::packing_strategy_cuts
#endif
