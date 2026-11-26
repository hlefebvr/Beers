// -----------------------------------------------------------------------------
/// @file
/// @brief  Out-of-line bodies for aux_lp.h: the auxiliary-LP preset and the
///         shared edits and reads of an LP on its solver object.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <beers/data/aux_lp.h>

#include <algorithm>
#include <iostream>
#include <mutex>
#include <unordered_set>
#include <string>
#include <utility>

#include "beers/lp_iface/BeersObjectLp.h"
#include "beers/lp_iface/HighsLpBackend.h"

#include <beers/data/default_exception.hpp>

namespace beers
{
  namespace util
  {
void
aux_lp_threads(LpSettings& settings, int threads)
    {
      if (threads == 1)
        {
          settings.threads = LpThreads::kSerial;
          settings.num_threads = 0;
        }
      else
        {
          settings.threads = LpThreads::kFixed;
          settings.num_threads = threads;
        }
    }

LpSettings
aux_lp_settings(int threads, bool presolve_off, bool output)
    {
      LpSettings settings;
      settings.output = output ? LpToggle::kOn : LpToggle::kOff;
      if (presolve_off) settings.presolve = LpToggle::kOff;
      aux_lp_threads(settings, threads);
      return settings;
    }

// Named, not anonymous: the library is a unity build.
namespace aux_lp_detail
{
// The preset of make_aux_lp on a new LP (either engine): console logging
// follows output_flag, and its effort() counts the scans, presolve,
// postsolve and loads too, so the work budgets every auxiliary LP is
// clamped by see them.
inline std::unique_ptr<BeersObjectLp>
aux_lp_configure(std::unique_ptr<BeersObjectLp> lp, const LpSettings& settings)
    {
      lp->setWorkClock(BeersLpWorkClock::kAuxiliary);
      lp->setOption("log_to_console", settings.output == LpToggle::kOn);
      if (lp->configure(settings) == LpReturn::kError) lp.reset();
      return lp;
    }
} // namespace aux_lp_detail

std::unique_ptr<BeersObjectLp>
make_aux_lp(const LpSettings& settings)
    {
      // No routed hint: the plain LP.
      return aux_lp_detail::aux_lp_configure(
          std::unique_ptr<BeersObjectLp>(new BeersObjectLp()), settings);
    }

// Named, not anonymous: the library is a unity build.
namespace aux_lp_detail
{
// The control that routes an LP of `owner` (with
// bilevel_simplex_solver=beers-lp).
inline bool
aux_lp_owner_routed(const ::beers::core::FeatureControlFields& controls,
                    AuxLpOwner owner)
    {
      if (!::beers::core::beers_lp_selected(controls)) return false;
      switch (owner)
        {
        case AuxLpOwner::kDvs:
        case AuxLpOwner::kCompletion:
        case AuxLpOwner::kPolish:
          return controls.bilevel_node_lp_heuristic_lps;
        case AuxLpOwner::kStrategyCuts:
          return controls.bilevel_node_lp_strategy_cut_lps;
        case AuxLpOwner::kFollowerCheck:
          return controls.bilevel_node_lp_follower_check;
        case AuxLpOwner::kUserDuals:
          return controls.bilevel_node_lp_user_duals;
        }
      return false;
    }

// The tally class of an LP of `owner`.
inline LpRouteClass
aux_lp_owner_class(AuxLpOwner owner)
    {
      switch (owner)
        {
        case AuxLpOwner::kDvs: return LpRouteClass::kDvs;
        case AuxLpOwner::kCompletion: return LpRouteClass::kCompletion;
        case AuxLpOwner::kPolish: return LpRouteClass::kPolish;
        case AuxLpOwner::kStrategyCuts: return LpRouteClass::kStrategyCuts;
        case AuxLpOwner::kFollowerCheck: return LpRouteClass::kFollowerCheck;
        case AuxLpOwner::kUserDuals: return LpRouteClass::kUserDuals;
        }
      return LpRouteClass::kDvs;
    }
} // namespace aux_lp_detail

std::unique_ptr<BeersObjectLp>
make_aux_lp(const LpSettings& settings,
            const ::beers::core::FeatureControlFields& controls,
            AuxLpOwner owner)
    {
      if (!aux_lp_detail::aux_lp_owner_routed(controls, owner))
        {
          std::unique_ptr<BeersObjectLp> lp = make_aux_lp(settings);
          if (lp) lp->selectSimplexSolver(controls);
          return lp;
        }
      std::unique_ptr<BeersObjectLp> lp(new BeersObjectLp());
      lp->takeEngineRoutes();
      lp = aux_lp_detail::aux_lp_configure(std::move(lp), settings);
      if (!lp) return lp;
      lp->selectSimplexSolver(controls);
      lp->setAuxiliaryRoutes(aux_lp_detail::aux_lp_owner_class(owner));
      return lp;
    }

std::unique_ptr<BeersObjectLp>
make_owned_lp(const ::beers::core::FeatureControlFields& controls,
              AuxLpOwner owner)
    {
      std::unique_ptr<BeersObjectLp> lp(new BeersObjectLp());
      set_up_owned_lp(*lp, controls, owner);
      return lp;
    }

void
set_up_owned_lp(BeersObjectLp& lp,
                const ::beers::core::FeatureControlFields& controls,
                AuxLpOwner owner)
    {
      if (aux_lp_detail::aux_lp_owner_routed(controls, owner))
        lp.takeEngineRoutes();
      lp.setAuxiliaryRoutes(aux_lp_detail::aux_lp_owner_class(owner));
      lp.selectSimplexSolver(controls);
    }

std::unique_ptr<BeersObjectLp>
make_aux_lp(const LpSettings& settings, const Highs& host, AuxLpOwner owner)
    {
      return make_aux_lp(settings, host.getOptions(), owner);
    }

uint32_t
aux_lp_hints(const BeersObjectLp& lp)
    {
      return lp.routesHints(kLpHintAuxiliary) ? uint32_t(kLpHintAuxiliary)
                                              : uint32_t(kLpHintNone);
    }

std::unique_ptr<LpSolverInterface>
make_lp_from(const Highs& source, HighsLpWork work)
    {
      return make_lp_from(source, source.getLp(), work);
    }

std::unique_ptr<LpSolverInterface>
make_lp_from(const Highs& source, const HighsLp& model, HighsLpWork work)
    {
      // A PADM block (the block clock) with bilevel_simplex_solver=beers-lp
      // and the PADM-block control on in the block's options (the host
      // hands its simplex solver controls to the block's solver object):
      // the instance takes the
      // engine's routes, and every solve of it carries aux_lp_hints.
      const HighsOptions& options = source.getOptions();
      const bool routed = work == HighsLpWork::kBlock &&
                          ::beers::core::beers_lp_selected(options) &&
                          options.bilevel_node_lp_padm_blocks;
      std::unique_ptr<LpSolverInterface> lp = createLpSolver(
          routed ? LpNodeEngine::kBeersLp : LpNodeEngine::kNone);
      HighsLpBackend* backend = HighsLpBackend::from(lp.get());
      if (!backend) return nullptr;
      if (HighsLpBackend* routed = HighsLpBackend::from(lp.get()))
        if (routed->routeClass().lanes != kBeersSimplexLaneNone)
          {
            // The node route alone: these LPs carry no cleanup hint.
            routed->enableCleanupLane(false);
            routed->setAuxiliaryClass(LpRouteClass::kPadmBlock);
          }
      // Everything the solver object was configured with (output, threads,
      // method, tolerances), so the LP solves as that object would have.
      if (backend->passHighsOptions(source.getOptions()) == HighsStatus::kError)
        return nullptr;
      backend->setWorkAccounting(work);
      if (backend->loadHighsLp(model) == LpReturn::kError)
        return nullptr;
      return lp;
    }

LpReturn
aux_lp_load(BeersObjectLp& lp, const HighsLp& model)
    {
      return lp.loadLp(model);
    }

LpReturn
aux_lp_load(BeersObjectLp& lp, HighsLp&& model)
    {
      return lp.loadLp(std::move(model));
    }

// Named, not anonymous: the library is a unity build.
namespace aux_lp_detail
{
inline void
aux_lp_check(LpReturn status, const char* where)
    {
      if (status == LpReturn::kError)
        throw DefaultException(std::string("AUX_LP::") + where,
                               "the LP backend returned an error status");
    }

inline void
aux_lp_sense_to_bounds(char sense, double rhs, double& lb, double& ub)
    {
      if      (sense == '<') { lb = -kLpInf; ub = rhs;    }
      else if (sense == '>') { lb = rhs;     ub = kLpInf; }
      else                   { lb = rhs;     ub = rhs;    }
    }
} // namespace aux_lp_detail

using aux_lp_detail::aux_lp_check;
using aux_lp_detail::aux_lp_sense_to_bounds;

void
aux_lp_add_var(BeersObjectLp& lp, double lb, double ub, double obj)
    {
      const HighsInt start = 0;
      aux_lp_check(lp.addCols(1, &obj, &lb, &ub, 0, &start, nullptr, nullptr),
                   "addVar");
    }

void
aux_lp_add_vars(BeersObjectLp& lp, int num, const std::vector<double>& lbs,
                const std::vector<double>& ubs)
    {
      const std::vector<double> costs(num, 0.0);
      const std::vector<HighsInt> starts(num, 0);
      aux_lp_check(lp.addCols(num, costs.data(), lbs.data(), ubs.data(), 0,
                              starts.data(), nullptr, nullptr),
                   "addVars");
    }

void
aux_lp_add_constr(BeersObjectLp& lp, int numnz, const int* idx,
                  const double* val, char sense, double rhs)
    {
      double lb, ub;
      aux_lp_sense_to_bounds(sense, rhs, lb, ub);
      const HighsInt start = 0;
      aux_lp_check(lp.addRows(1, &lb, &ub, numnz, &start, idx, val),
                   "addConstr");
    }

void
aux_lp_add_constrs(BeersObjectLp& lp, int num, int numnz,
                   const std::vector<int>& starts, const std::vector<int>& idx,
                   const std::vector<double>& val,
                   const std::vector<char>& senses,
                   const std::vector<double>& rhs)
    {
      std::vector<double> lbs(num), ubs(num);
      for (int i = 0; i < num; ++i)
        aux_lp_sense_to_bounds(senses[i], rhs[i], lbs[i], ubs[i]);
      aux_lp_check(lp.addRows(num, lbs.data(), ubs.data(), numnz,
                              starts.data(), idx.data(), val.data()),
                   "addConstrs");
    }

void
aux_lp_set_lb(BeersObjectLp& lp, int col, double value)
    {
      const double upper = lp.highs().getLp().col_upper_[col];
      aux_lp_check(BeersObjectLp::lpReturn(
                       lp.highs().changeColsBounds(1, &col, &value, &upper)),
                   "LB set");
    }

void
aux_lp_set_ub(BeersObjectLp& lp, int col, double value)
    {
      const double lower = lp.highs().getLp().col_lower_[col];
      aux_lp_check(BeersObjectLp::lpReturn(
                       lp.highs().changeColsBounds(1, &col, &lower, &value)),
                   "UB set");
    }

char
aux_lp_constr_sense(const BeersObjectLp& lp, int row)
    {
      const double lo = lp.highs().getLp().row_lower_[row];
      const double hi = lp.highs().getLp().row_upper_[row];
      const bool lo_inf = lo <= -kLpInf / 2;
      const bool hi_inf = hi >=  kLpInf / 2;
      // A free row has no (sense, rhs) representation (hgs_constr_sense).
      if (lo_inf && hi_inf)
        throw DefaultException("AUX_LP::constr_sense",
                               "free row " + std::to_string(row) +
                                 " has no sense/rhs representation");
      if (lo_inf)   return '<';
      if (hi_inf)   return '>';
      if (lo == hi) return '=';
      return '<';
    }

void
aux_lp_set_rhs(BeersObjectLp& lp, int row, double rhs)
    {
      const char sense = aux_lp_constr_sense(lp, row);
      double lb, ub;
      aux_lp_sense_to_bounds(sense, rhs, lb, ub);
      aux_lp_check(BeersObjectLp::lpReturn(
                       lp.highs().changeRowsBounds(1, &row, &lb, &ub)),
                   "RHS set");
    }

void
aux_lp_set_costs(BeersObjectLp& lp, const std::vector<double>& cost)
    {
      HighsInt num_col = lp.highs().getNumCol();
      if (HighsInt(cost.size()) < num_col) num_col = HighsInt(cost.size());
      if (num_col == 0) return;
      aux_lp_check(BeersObjectLp::lpReturn(
                       lp.highs().changeColsCost(0, num_col - 1, cost.data())),
                   "ObjCoeffs set");
    }

void
aux_lp_set_cost(BeersObjectLp& lp, int col, double cost)
    {
      aux_lp_check(BeersObjectLp::lpReturn(
                       lp.highs().changeColsCost(1, &col, &cost)),
                   "ObjCoeff set");
    }

double
aux_lp_x(const BeersObjectLp& lp, int col)
    {
      const std::vector<double>& x = lp.colValues();
      if (col >= int(x.size()))
        throw DefaultException("AUX_LP", "X: index out of range");
      return x[col];
    }

MIPSolverExitCode
aux_lp_exit_code(const BeersObjectLp& lp, const LpSolveResult& result,
                 const char* site)
    {
      if (result.status == LpStatus::kError)
        {
          // Once per instance (by address; the reports are diagnostics, and
          // an instance freed and replaced at the same address would only
          // lose a repeat).
          static std::mutex mutex;
          static std::unordered_set<const BeersObjectLp*> reported;
          bool first;
          {
            std::lock_guard<std::mutex> lock(mutex);
            first = reported.insert(&lp).second;
          }
          if (first)
            std::cerr << "[aux-lp] " << site << ": LP solve failed (backend "
                      << lpBackendName(LpBackendKind::kDefault) << ", native status "
                      << result.native_status << "); treated as not optimal\n";
        }
      switch (result.status)
        {
        case LpStatus::kNotSolved:              return MIPSolverExitCode::LOADED;
        case LpStatus::kOptimal:                return MIPSolverExitCode::OPTIMAL;
        case LpStatus::kInfeasible:             return MIPSolverExitCode::INFEASIBLE;
        case LpStatus::kUnboundedOrInfeasible:  return MIPSolverExitCode::INFEASIBLE_OR_UNBOUNDED;
        case LpStatus::kUnbounded:              return MIPSolverExitCode::UNBOUNDED;
        case LpStatus::kObjectiveCutoff:        return MIPSolverExitCode::USER_OBJ_LIMIT;
        case LpStatus::kIterationLimit:         return MIPSolverExitCode::ITERATION_LIMIT;
        case LpStatus::kTimeLimit:              return MIPSolverExitCode::TIME_LIMIT;
        // the old tick clamp's kInterrupt mapped to TIME_LIMIT too: a budget
        // stop in work units instead of wall seconds
        case LpStatus::kWorkLimit:              return MIPSolverExitCode::TIME_LIMIT;
        case LpStatus::kInterrupted:            return MIPSolverExitCode::TIME_LIMIT;
        case LpStatus::kUnknown:                return MIPSolverExitCode::SUBOPTIMAL;
        case LpStatus::kError:                  return MIPSolverExitCode::NUMERIC;
        }
      return MIPSolverExitCode::NUMERIC;
    }

// The same on an LpSolverInterface (the PADM block LPs).
uint32_t
aux_lp_hints(const LpSolverInterface& lp)
    {
      return lp.routesHints(kLpHintAuxiliary) ? uint32_t(kLpHintAuxiliary)
                                              : uint32_t(kLpHintNone);
    }

void
aux_lp_add_constr(LpSolverInterface& lp, int numnz, const int* idx,
                  const double* val, char sense, double rhs)
    {
      double lb, ub;
      aux_lp_sense_to_bounds(sense, rhs, lb, ub);
      const LpIndex start = 0;
      aux_lp_check(lp.addRows(1, &lb, &ub, numnz, &start, idx, val),
                   "addConstr");
    }

void
aux_lp_set_lb(LpSolverInterface& lp, int col, double value)
    {
      const double upper = lp.colUpperData()[col];
      aux_lp_check(lp.changeColBounds(1, &col, &value, &upper), "LB set");
    }

void
aux_lp_set_ub(LpSolverInterface& lp, int col, double value)
    {
      const double lower = lp.colLowerData()[col];
      aux_lp_check(lp.changeColBounds(1, &col, &lower, &value), "UB set");
    }

char
aux_lp_constr_sense(const LpSolverInterface& lp, int row)
    {
      const double lo = lp.rowLowerData()[row];
      const double hi = lp.rowUpperData()[row];
      const bool lo_inf = lo <= -kLpInf / 2;
      const bool hi_inf = hi >=  kLpInf / 2;
      // A free row has no (sense, rhs) representation (hgs_constr_sense).
      if (lo_inf && hi_inf)
        throw DefaultException("AUX_LP::constr_sense",
                               "free row " + std::to_string(row) +
                                 " has no sense/rhs representation");
      if (lo_inf)   return '<';
      if (hi_inf)   return '>';
      if (lo == hi) return '=';
      return '<';
    }

void
aux_lp_set_rhs(LpSolverInterface& lp, int row, double rhs)
    {
      const char sense = aux_lp_constr_sense(lp, row);
      double lb, ub;
      aux_lp_sense_to_bounds(sense, rhs, lb, ub);
      aux_lp_check(lp.changeRowBounds(1, &row, &lb, &ub), "RHS set");
    }

void
aux_lp_set_costs(LpSolverInterface& lp, const std::vector<double>& cost)
    {
      LpIndex num_col = lp.numCols();
      if (LpIndex(cost.size()) < num_col) num_col = LpIndex(cost.size());
      if (num_col == 0) return;
      aux_lp_check(lp.changeColCostsRange(0, num_col - 1, cost.data()),
                   "ObjCoeffs set");
    }

MIPSolverExitCode
aux_lp_exit_code(const LpSolverInterface& lp, const LpSolveResult& result,
                 const char* site)
    {
      if (result.status == LpStatus::kError)
        {
          // Once per instance (by address; the reports are diagnostics, and
          // an instance freed and replaced at the same address would only
          // lose a repeat).
          static std::mutex mutex;
          static std::unordered_set<const LpSolverInterface*> reported;
          bool first;
          {
            std::lock_guard<std::mutex> lock(mutex);
            first = reported.insert(&lp).second;
          }
          if (first)
            std::cerr << "[aux-lp] " << site << ": LP solve failed (backend "
                      << lpBackendName(lp.kind()) << ", native status "
                      << result.native_status << "); treated as not optimal\n";
        }
      switch (result.status)
        {
        case LpStatus::kNotSolved:              return MIPSolverExitCode::LOADED;
        case LpStatus::kOptimal:                return MIPSolverExitCode::OPTIMAL;
        case LpStatus::kInfeasible:             return MIPSolverExitCode::INFEASIBLE;
        case LpStatus::kUnboundedOrInfeasible:  return MIPSolverExitCode::INFEASIBLE_OR_UNBOUNDED;
        case LpStatus::kUnbounded:              return MIPSolverExitCode::UNBOUNDED;
        case LpStatus::kObjectiveCutoff:        return MIPSolverExitCode::USER_OBJ_LIMIT;
        case LpStatus::kIterationLimit:         return MIPSolverExitCode::ITERATION_LIMIT;
        case LpStatus::kTimeLimit:              return MIPSolverExitCode::TIME_LIMIT;
        // the old tick clamp's kInterrupt mapped to TIME_LIMIT too: a budget
        // stop in work units instead of wall seconds
        case LpStatus::kWorkLimit:              return MIPSolverExitCode::TIME_LIMIT;
        case LpStatus::kInterrupted:            return MIPSolverExitCode::TIME_LIMIT;
        case LpStatus::kUnknown:                return MIPSolverExitCode::SUBOPTIMAL;
        case LpStatus::kError:                  return MIPSolverExitCode::NUMERIC;
        }
      return MIPSolverExitCode::NUMERIC;
    }

double
AuxLpLifetimeBudget::limit() const
    {
      if (!(budget_ < kLpInf)) return kLpInf;
      return std::max(0.0, budget_ - used_);
    }
  } // namespace util
} // namespace beers
