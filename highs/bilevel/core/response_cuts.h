// -----------------------------------------------------------------------------
// Root primal cuts from positive-part follower improving responses.
// Stored follower convention: maximize dl*y, Cx+Dy<=b.  Certificates use
// genuine follower rows and InstanceData variable boxes only: no leader rows,
// no dual upper bounds, and no node-local restrictions.
// -----------------------------------------------------------------------------
#ifndef HIGHS_BILEVEL_CORE_RESPONSE_CUTS_H_
#define HIGHS_BILEVEL_CORE_RESPONSE_CUTS_H_

#include <string>
#include <vector>

#include <bilevel/data/instance_data.h>
#include "lp_iface/LpSolverTypes.h"

class Highs;

namespace highs { namespace bilevel { namespace core { namespace response_cuts {

struct Settings {
  int max_rounds = 8;
  int max_blockers = 8;
  int max_direction_trials = 8;
  int max_certificate_variables = 250000;
  double min_violation = 1e-7;
};

struct Cut {
  bool valid = false;
  std::vector<int> indices;
  std::vector<double> values;
  double rhs = 0.0;  // sum(values*z[indices]) <= rhs
  std::vector<int> blockers;
  double certificate_residual = 0.0;
  double violation = 0.0;
  std::string reason;
};

struct Stats {
  bool enabled = false;
  int rounds = 0;
  int attempts = 0;
  int follower_solves = 0;
  int certificate_solves = 0;
  int added = 0;
  int rejected = 0;
  double bound_before = 0.0;
  double bound_after = 0.0;
  double work = 0.0;
  double seconds = 0.0;
  std::string last_refusal;
};

// data MUST be a raw pre-bilevel-presolve snapshot: candidate-only/selected-
// optimum bound pins are not genuine bounds on alternative follower moves.
// Testable separator. point is original [x,y], direction contains follower
// coordinates only. Positive direction scaling is immaterial. All positive
// D_i*r blockers (including genuine bounds and equality sides) are retained;
// ill-conditioned/tiny blockers cause refusal, never support truncation.
Cut separate_direction(const util::InstanceData& data,
                       const std::vector<double>& point,
                       const std::vector<double>& direction,
                       LpBackendKind backend,
                       const Settings& settings = Settings(),
                       double work_limit = kLpInf,
                       double wall_limit = kLpInf, Stats* stats = nullptr);

// Opt-in (HBS_RESPONSE_CUTS, default off). data is the RAW pre-presolve
// snapshot, whereas hpr may use the reduced candidate model's bounds/rows.
// hpr is an original-primal layout guard. Candidate points are generated
// from the continuous relaxation of the FULL target KKT model; its extra
// columns remain in the closure LP, but never enter the Farkas domain.
// Append ordinary rows after pair registration/configure and
// before MIP presolve; existing original indices never change.
Stats add_root_cuts(Highs& target, Highs& hpr,
                    const util::InstanceData& data, double time_cap,
                    int threads, double wall_cap = kLpInf,
                    const Settings& settings = Settings());

}}}}  // namespace highs::bilevel::core::response_cuts
#endif
