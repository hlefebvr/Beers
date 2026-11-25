// -----------------------------------------------------------------------------
/// @file
/// @brief  Out-of-line bodies for PadmBlock (see padm_block.h).
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <beers/padm/padm_block.h>

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <limits>

#include "beers/lp_iface/HighsLpBackend.h"
#include "beers/lp_iface/LpRouteTally.h"
#include "lp_data/HighsLpUtils.h"

#include <beers/data/aux_lp.h>
#include <beers/data/default_exception.hpp>
#include <beers/data/pbc.hpp>
#include <beers/data/solver_parameters.hpp>

namespace beers
{
  namespace padm_heuristic
  {
// Named, not anonymous: the library is a unity build.
namespace padm_block_detail
{
// BEERS_PADM_SUBSOLVE_TRACE, read once per process.
inline bool
subsolve_trace()
{
  static const bool on = std::getenv("BEERS_PADM_SUBSOLVE_TRACE") != nullptr;
  return on;
}

// The thread policy of a block LP whose solver object was given `threads`:
// a serial block runs serially on whatever thread solves it (the swap
// hgs_optimize makes for a solver object), any other count is the solver's
// own setting.
inline void
thread_policy(LpSettings& settings, int threads)
{
  settings.threads = threads == 1 ? LpThreads::kSerial : LpThreads::kInherit;
  settings.num_threads = 0;
}

// The MIP start of a MIP block, completed on the block's LP route.  The
// block's solver object completes an infeasible start whose discrete values
// are all integral by an LP over the continuous columns with the discrete
// ones fixed (Highs::completeSolutionFromDiscreteAssignment).  With
// bilevel_simplex_solver=beers-lp and bilevel_node_lp_padm_blocks on in the
// block's options
// that LP is solved here, as an LP-interface instance of the block (the
// engine composite, tally class `padm block`), and the solver object gets
// the completed point, which it accepts without an LP of its own; an LP
// without an optimum gives no start, as the solver object's completion
// does.  Any other start is returned unchanged: a feasible one, one with
// fractional discrete values (completed by a MIP), one without continuous
// columns (discarded), and every start with the controls off.
inline std::vector<double>
complete_mip_start(const Highs& m, const std::vector<double>& start,
                   double time_limit, const std::atomic<bool>* stop)
{
  const HighsOptions& options = m.getOptions();
  const HighsLp& lp = m.getLp();
  if (!::beers::core::beers_lp_selected(options)
      || !options.bilevel_node_lp_padm_blocks
      || start.empty() || HighsInt(start.size()) != lp.num_col_
      || HighsInt(lp.integrality_.size()) != lp.num_col_)
    return start;
  HighsSolution point;
  point.col_value = start;
  point.value_valid = true;
  if (point.hasUndefined()) return start;
  if (calculateRowValuesQuad(lp, point) != HighsStatus::kOk) return start;
  bool valid = false, integral = false, feasible = false;
  if (assessLpPrimalSolution("", options, lp, point, valid, integral, feasible)
        == HighsStatus::kError
      || !valid || feasible)
    return start;
  HighsLp fixed = lp;
  HighsInt num_continuous = 0;
  for (HighsInt j = 0; j < lp.num_col_; ++j)
    {
      if (lp.integrality_[j] == HighsVarType::kContinuous)
        {
          ++num_continuous;
          continue;
        }
      double col_infeasibility = 0, integer_infeasibility = 0;
      assessColPrimalSolution(options, start[j], lp.col_lower_[j],
                              lp.col_upper_[j], lp.integrality_[j],
                              col_infeasibility, integer_infeasibility);
      if (integer_infeasibility > options.mip_feasibility_tolerance)
        return start;
      fixed.col_lower_[j] = start[j];
      fixed.col_upper_[j] = start[j];
    }
  if (num_continuous == 0) return start;
  fixed.integrality_.clear();
  std::unique_ptr<LpSolverInterface> completion =
    ::beers::util::make_lp_from(m, fixed, HighsLpWork::kBlock);
  if (!completion) return start;
  LpSettings settings;
  settings.output = LpToggle::kOff;
  HighsInt threads = 0;
  m.getOptionValue("threads", threads);
  thread_policy(settings, int(threads));
  if (completion->configure(settings) == LpReturn::kError) return start;
  LpSolveRequest request;
  request.time_limit = time_limit;
  request.interrupt = stop;
  request.hints = ::beers::util::aux_lp_hints(*completion);
  LpSolveResult result;
  if (completion->solve(request, result) == LpReturn::kError
      || result.status != LpStatus::kOptimal)
    return std::vector<double>();
  const std::vector<double>& x = completion->colValues();
  if (HighsInt(x.size()) != lp.num_col_) return std::vector<double>();
  return x;
}
} // namespace padm_block_detail

PadmBlock::PadmBlock()
{
  ::beers::util::hgs_init(model_);
}

PadmBlock::~PadmBlock() {}

Highs&
PadmBlock::model()
{
  require(!lp_);
  return model_;
}

const Highs&
PadmBlock::model() const
{
  require(!lp_);
  return model_;
}

bool
PadmBlock::lp_eligible() const
{
  return !mip_ && !quadratic_ && !model_.getLp().isMip()
    && model_.getModel().hessian_.dim_ == 0;
}

void
PadmBlock::to_lp_interface()
{
  // The solver object's options and its LP, the block work accounting.
  lp_ = ::beers::util::make_lp_from(model_, HighsLpWork::kBlock);
  if (!lp_)
    throw ::beers::util::DefaultException(
      "PadmBlock::to_lp_interface", "the LP backend refused the block");
  HighsInt threads = 0;
  model_.getOptionValue("threads", threads);
  lp_settings_ = LpSettings();
  padm_block_detail::thread_policy(lp_settings_, int(threads));
  if (primal_simplex_) lp_settings_.method = LpMethod::kPrimalSimplex;
  if (lp_->configure(lp_settings_) == LpReturn::kError)
    throw ::beers::util::DefaultException(
      "PadmBlock::to_lp_interface", "the LP backend refused the settings");
  // The options stay with the solver object (set-up calls write them
  // there too); the model lives in the LP instance from here on.
  model_.clearModel();
}

void
PadmBlock::impose_integrality(const std::vector<Index>& cols)
{
  // Before the block's first solve only: the host imposes integrality on a
  // freshly built problem, and a continuous block, once on the LP
  // interface, never moves back to its solver object.
  require(cols.empty() || !lp_);
  // batched: the per-column setter is O(num_col) inside the solver
  if (!lp_)
    ::beers::util::hgs_vtype_set(model_, cols, ::beers::util::hgs_integer());
  mip_ = mip_ || !cols.empty();
}

PadmBlock::Index
PadmBlock::num_vars() const
{
  return lp_ ? Index(lp_->numCols()) : ::beers::util::hgs_num_vars(model_);
}

PadmBlock::Index
PadmBlock::num_constrs() const
{
  return lp_ ? Index(lp_->numRows()) : ::beers::util::hgs_num_constrs(model_);
}

PadmBlock::Real
PadmBlock::lb(Index col) const
{
  return lp_ ? lp_->colLowerData()[col] : ::beers::util::hgs_lb(model_, col);
}

PadmBlock::Real
PadmBlock::ub(Index col) const
{
  return lp_ ? lp_->colUpperData()[col] : ::beers::util::hgs_ub(model_, col);
}

void
PadmBlock::set_lb(Index col, Real value)
{
  if (lp_) ::beers::util::aux_lp_set_lb(*lp_, col, value);
  else ::beers::util::hgs_lb(model_, col, value);
}

void
PadmBlock::set_ub(Index col, Real value)
{
  if (lp_) ::beers::util::aux_lp_set_ub(*lp_, col, value);
  else ::beers::util::hgs_ub(model_, col, value);
}

void
PadmBlock::set_bounds(Index col, Real lower, Real upper)
{
  if (lp_)
    {
      if (lp_->changeColBounds(1, &col, &lower, &upper) == LpReturn::kError)
        throw ::beers::util::DefaultException(
          "PadmBlock::set_bounds", "the LP backend returned an error status");
    }
  else
    ::beers::util::hgs_check(
      model_.changeColBounds(HighsInt(col), lower, upper), "set_bounds");
}

void
PadmBlock::set_costs(const RealVector& costs)
{
  if (lp_) ::beers::util::aux_lp_set_costs(*lp_, costs);
  else ::beers::util::hgs_obj_coeffs(model_, costs);
}

void
PadmBlock::add_constr(const std::vector<Index>& idxs, const RealVector& coeffs,
                      char sense, Real rhs, const std::string& name)
{
  if (lp_)
    ::beers::util::aux_lp_add_constr(*lp_, int(coeffs.size()), idxs.data(),
                                     coeffs.data(), sense, rhs);
  else
    ::beers::util::hgs_add_constr(model_, int(coeffs.size()), idxs, coeffs,
                                  sense, rhs, name);
}

void
PadmBlock::set_rhs(Index row, Real rhs)
{
  if (lp_) ::beers::util::aux_lp_set_rhs(*lp_, row, rhs);
  else ::beers::util::hgs_rhs(model_, row, rhs);
}

void
PadmBlock::pass_hessian(
  const std::map<std::pair<HighsInt, HighsInt>, double>& hess)
{
  require(!lp_);
  ::beers::util::hgs_pass_hessian_from_map(model_, hess);
}

void
PadmBlock::remove_qobj()
{
  require(!lp_);
  ::beers::util::hgs_remove_qobj(model_);
}

void
PadmBlock::set_threads(int threads)
{
  ::beers::util::hgs_param(model_, util::SolverIntParam::NUM_THREADS, threads,
                           false);
  if (!lp_) return;
  if (HighsLpBackend* backend = HighsLpBackend::from(lp_.get()))
    backend->setHighsOptionValue("threads", HighsInt(threads));
  padm_block_detail::thread_policy(lp_settings_, threads);
  lp_->configure(lp_settings_);
}

void
PadmBlock::set_output(bool output)
{
  ::beers::util::hgs_param(model_, util::SolverIntParam::OUTPUT_FLAG,
                           output ? 1 : 0, false);
  if (!lp_) return;
  lp_settings_.output = output ? LpToggle::kOn : LpToggle::kOff;
  lp_->configure(lp_settings_);
  if (HighsLpBackend* backend = HighsLpBackend::from(lp_.get()))
    backend->setHighsOptionValue("log_to_console", output);
}

bool
PadmBlock::set_control(const std::string& name, const std::string& value)
{
  const bool ok = model_.setOptionValue(name, value) == HighsStatus::kOk;
  if (ok && lp_)
    if (HighsLpBackend* backend = HighsLpBackend::from(lp_.get()))
      backend->setHighsOptionValue(name, value);
  return ok;
}

void
PadmBlock::use_primal_simplex()
{
  ::beers::util::hgs_param(model_, util::SolverIntParam::LP_METHOD, 1, false);
  primal_simplex_ = true;
  if (!lp_) return;
  lp_settings_.method = LpMethod::kPrimalSimplex;
  lp_->configure(lp_settings_);
}

MIPSolverExitCode
PadmBlock::solve(Real time_limit, double tick_clamp,
                 const std::atomic<bool>* stop, const TraceTag& tag)
{
  if (!lp_ && lp_eligible()) to_lp_interface();
  return lp_ ? solve_lp(time_limit, tick_clamp, stop, tag)
             : solve_model(time_limit, tick_clamp, stop, tag);
}

MIPSolverExitCode
PadmBlock::solve_model(Real time_limit, double tick_clamp,
                       const std::atomic<bool>* stop, const TraceTag& tag)
{
  Highs& m = model_;
  // The solver reads time_limit against the model's CUMULATIVE run clock
  // (determinism.md, #27), and this model persists across solves and
  // node-PADM runs: a bare per-solve limit refuses every solve once the
  // solves so far add up to it.  Offset it to mean this solve.
  ::beers::util::hgs_param(m, util::SolverRealParam::TIME_LIMIT,
                           Real(m.getRunTime()) + Real(time_limit), false);
  // tick clamp: LP and QP solves only -- a MIP block solves its node LPs on
  // internal solver instances whose ticks the outer counter never sees, so
  // the clamp could not fire there anyway
  const bool clamp = (tick_clamp > 0.0 || stop) && !mip_;
  const bool tracing = padm_block_detail::subsolve_trace();
  seen_ = ClampObservation();
  if (clamp)
    {
      // tick_clamp <= 0: no tick cap, only the stop flag.  THIS solve's
      // work is its work since the arm, as trace() reports it.
      const double ticks0 = HighsLpBackend::blockWorkOf(m);
      const double stop_tick = tick_clamp > 0.0
        ? ticks0 + tick_clamp
        : std::numeric_limits<double>::infinity();
      Highs* mp = &m;
      // the last callback's iterations and work, for the trace line only
      PadmBlock* seen = tracing ? this : nullptr;
      // The presolve is counted work, so the clamp bounds it too (it runs
      // before the first callback): the whole clamp, in presolve units.
      if (tick_clamp > 0.0)
        m.setPresolveWorkLimit(tick_clamp
                               / HighsLpBackend::kPolicyTicksPerPresolveWork);
      m.setCallback(
        [mp, stop_tick, ticks0, stop, seen](int, const std::string&,
                                            const HighsCallbackOutput* data_out,
                                            HighsCallbackInput* data_in, void*)
        {
          const double work = HighsLpBackend::blockWorkOf(*mp);
          if (seen)
            seen->observe(
              data_out
                ? double(std::max<HighsInt>(0, data_out->simplex_iteration_count))
                : 0.0,
              work - ticks0);
          if (work > stop_tick
              || (stop && stop->load(std::memory_order_relaxed)))
            data_in->user_interrupt = true;
        },
        nullptr);
      m.startCallback(kCallbackSimplexInterrupt);
    }
  // stop only; the (inert) callback stays installed so repeated arm/disarm
  // cycles are cheap and never leave a dangling activation
  const auto disarm = [&m]()
  {
    m.stopCallback(kCallbackSimplexInterrupt);
    m.setPresolveWorkLimit(kHighsInf);
  };
  Counters start;
  if (tracing) start = counters();
  const double work0 = HighsLpBackend::blockWorkOf(m);
  const auto wall0 = std::chrono::steady_clock::now();
  try
    {
      // the route tally's block rows (diagnostics): the LPs inside a MIP
      // block solve pass the routes of the block's own solver
      LpRouteBlockScope tally_scope;
      // A MIP block (imposed certified integrality) has no basis or tree
      // to re-solve warm from, so the previous iterate seeds it as a MIP
      // start.  An infeasible seed (e.g. cut off by a new objective cut)
      // is silently discarded by the solver, never accepted.
      ::beers::util::hgs_optimize(
        m, mip_ ? padm_block_detail::complete_mip_start(m, mip_start_,
                                                        time_limit, stop)
                : RealVector());
    }
  catch (...)
    {
      if (clamp) disarm();
      throw;
    }
  lpRouteTallyBlockSolve(
    m.getLp().isMip(),
    std::max<HighsInt>(0, m.getInfo().simplex_iteration_count),
    std::chrono::duration<double>(
      std::chrono::steady_clock::now() - wall0).count());
  if (clamp) disarm();
  clamp_hit_ = clamp && tick_clamp > 0.0
    && !(stop && stop->load(std::memory_order_relaxed))
    && m.getModelStatus() == HighsModelStatus::kInterrupt;
  // LP and QP only: a MIP block's work is invisible here (see clamp)
  if (tracing && !mip_)
    trace(tag, start, work0, time_limit, int(m.getModelStatus()),
          double(std::max<HighsInt>(0, m.getInfo().simplex_iteration_count)),
          std::chrono::duration<double>(
            std::chrono::steady_clock::now() - wall0).count(),
          clamp, tick_clamp);
  // NUMERIC, not a throw: an unmappable sub-solve status must not unwind
  // past the caller's give-up handler and take a standing incumbent with
  // it.  NUMERIC both stops the ADM loop (DefaultTerminator) and keeps the
  // incumbent-restoring tail.
  const MIPSolverExitCode code =
    ::beers::util::hgs_status_or(m, MIPSolverExitCode::NUMERIC);
  if (mip_ && code == MIPSolverExitCode::OPTIMAL)
    mip_start_ = m.getSolution().col_value;
  return code;
}

MIPSolverExitCode
PadmBlock::solve_lp(Real time_limit, double tick_clamp,
                    const std::atomic<bool>* stop, const TraceTag& tag)
{
  LpSolveRequest request;
  // Per solve: the backend offsets it by its own run clock.
  request.time_limit = time_limit;
  // The tick clamp is this solve's work limit (the backend prices a block
  // solve's work as work() reports it, and bounds the LP presolve by the
  // same limit); the stop flag is the request's interrupt.
  const bool clamp = tick_clamp > 0.0 || stop;
  if (tick_clamp > 0.0) request.work_limit = tick_clamp;
  request.interrupt = stop;
  // The engine composite answers the request where the block is routed.
  request.hints = ::beers::util::aux_lp_hints(*lp_);

  const bool tracing = padm_block_detail::subsolve_trace();
  seen_ = ClampObservation();
  clamp_hit_ = false;
  Counters start;
  if (tracing) start = counters();
  const double work0 = lp_->effort();
  // The stop callback's readings, for the trace line only.
  struct ChainScope
  {
    HighsLpBackend* backend = nullptr;
    ~ChainScope() { if (backend) backend->setCallbackChain(nullptr, nullptr); }
  } chain;
  // (Not on a routed block: a callback chain keeps every solve on the
  // standard solver.  The trace then prints no readings.)
  if (tracing && clamp && request.hints == kLpHintNone)
    if (HighsLpBackend* backend = HighsLpBackend::from(lp_.get()))
      {
        PadmBlock* self = this;
        backend->setCallbackChain(
          [self, work0](int type, const std::string&,
                        const HighsCallbackOutput* data_out,
                        HighsCallbackInput*, void*)
          {
            if (type != kCallbackSimplexInterrupt) return;
            self->observe(
              data_out
                ? double(std::max<HighsInt>(0, data_out->simplex_iteration_count))
                : 0.0,
              self->lp_->effort() - work0);
          },
          nullptr);
        chain.backend = backend;
      }
  const auto wall0 = std::chrono::steady_clock::now();
  LpSolveResult result;
  lp_->solve(request, result);
  const double wall_secs = std::chrono::duration<double>(
    std::chrono::steady_clock::now() - wall0).count();
  // A failed solver call throws, as it does out of a solver-object solve
  // (hgs_optimize): the solver's own solve-error verdict alone is an
  // outcome (NUMERIC), traced like any other.
  const bool solve_error = result.call_status == LpReturn::kError
    && result.native_status == int(HighsModelStatus::kSolveError);
  if (result.call_status == LpReturn::kError && !solve_error)
    throw ::beers::util::DefaultException(
      "PadmBlock::solve", "the LP backend returned an error status");
  if (!solve_error)
    lpRouteTallyBlockSolve(
      false, std::max<LpCount>(0, result.simplex_iterations), wall_secs);
  // Only the request's own callback interrupts a block solve, and a stop
  // request is not a clamp hit: what is left is the work stop.
  clamp_hit_ = tick_clamp > 0.0
    && !(stop && stop->load(std::memory_order_relaxed))
    && result.native_status == int(HighsModelStatus::kInterrupt);
  if (tracing)
    {
      // A failed call reports no iteration count; the solver still holds
      // the solve's own.
      LpSolveResult state;
      if (solve_error) lp_->currentSolveState(state);
      const LpSolveResult& counted = solve_error ? state : result;
      trace(tag, start, work0, time_limit, result.native_status,
            double(std::max<LpCount>(0, counted.simplex_iterations)),
            wall_secs, clamp, tick_clamp, result.max_step_work);
    }
  if (solve_error) return MIPSolverExitCode::NUMERIC;
  // The statuses the solver-object mapping (hgs_status_or) takes apart from
  // the interface's: a memory stop, a solution limit, an objective target,
  // the solver's own interrupt and an LP without columns.
  switch (HighsModelStatus(result.native_status))
    {
    case HighsModelStatus::kMemoryStop:
      return MIPSolverExitCode::MEMORY_STOP;
    case HighsModelStatus::kSolutionLimit:
      return MIPSolverExitCode::SOLUTION_LIMIT;
    case HighsModelStatus::kObjectiveTarget:
      return MIPSolverExitCode::USER_OBJ_LIMIT;
    case HighsModelStatus::kHighsInterrupt:
    case HighsModelStatus::kModelEmpty:
      return MIPSolverExitCode::NUMERIC;
    default:
      break;
    }
  return ::beers::util::aux_lp_exit_code(*lp_, result, "PADM block");
}

const PadmBlock::RealVector&
PadmBlock::solution() const
{
  return lp_ ? lp_->colValues() : model_.getSolution().col_value;
}

PadmBlock::Real
PadmBlock::objective_value() const
{
  return lp_ ? lp_->objectiveValue() : ::beers::util::hgs_obj_val(model_);
}

PadmBlock::Real
PadmBlock::max_primal_infeasibility() const
{
  if (!lp_) return Real(model_.getInfo().max_primal_infeasibility);
  LpSolveResult state;
  lp_->currentSolveState(state);
  return state.max_primal_infeasibility;
}

double
PadmBlock::work() const
{
  return lp_ ? lp_->effort() : HighsLpBackend::blockWorkOf(model_);
}

void
PadmBlock::get_basis(LpBasis& basis) const
{
  if (lp_) lp_->getBasis(basis);
  else HighsLpBackend::fromHighsBasis(model_.getBasis(), basis);
}

bool
PadmBlock::set_basis(LpBasis basis)
{
  const Index nrow = num_constrs();
  if (!basis.valid || Index(basis.col_status.size()) != num_vars()
      || Index(basis.row_status.size()) > nrow)
    return false;
  basis.row_status.resize(nrow, LpBasisStatus::kBasic);
  if (lp_) return lp_->setBasis(basis) == LpReturn::kOk;
  HighsBasis native;
  HighsLpBackend::toHighsBasis(basis, native);
  return model_.setBasis(native) == HighsStatus::kOk;
}

std::string
PadmBlock::solver_name() const
{
  return ::beers::util::hgs_version(model_);
}

PadmBlock::Counters
PadmBlock::counters() const
{
  if (!lp_) return HighsLpBackend::nativeWorkOf(model_);
  const HighsLpBackend* backend = HighsLpBackend::from(lp_.get());
  return backend ? backend->nativeWork() : Counters();
}

void
PadmBlock::observe(double iterations, double work_since_start)
{
  seen_.iterations = iterations;
  // largest increment between two readings (the first from 0)
  seen_.max_step = std::max(seen_.max_step,
                            work_since_start - std::max(seen_.work, 0.0));
  seen_.work = work_since_start;
}

void
PadmBlock::trace(const TraceTag& tag, const Counters& start, double work0,
                 double time_limit, int native_status, double iterations,
                 double wall_secs, bool clamped, double tick_clamp,
                 double engine_max_step) const
{
  // BEERS_PADM_SUBSOLVE_TRACE: one line per LP or QP block solve.  A
  // solve's work is update ticks + build ticks / 64 + scan entries x 0.25
  // + presolve units x 26 + postsolve units x 0.73 (the block work of the
  // LP backend) plus, on a routed block, the engine's charge; it is the
  // measure work() and the clamp both use.  update, build (already / 64),
  // scan, presolve and postsolve (raw units) and the engine's charge are
  // printed apart; engine_max_step is the largest charge of one engine
  // iteration (0 when no engine answered).  (A per-iteration pricing floor in place of the scan term was
  // measured and dropped: docs/measured_negatives.md.)
  const Counters now = counters();
  // What the standard solver's counters account for, and the rest: the
  // charge of the engine on a routed block (0 on any other).
  const double solve_work = work() - work0;
  const double standard_work =
    (now.update - start.update)
    + (now.build - start.build) / HighsLpBackend::kBuildTicksPerPolicyTick
    + (now.scan - start.scan) * HighsLpBackend::kPolicyTicksPerScanEntry
    + (now.presolve - start.presolve)
        * HighsLpBackend::kPolicyTicksPerPresolveWork
    + (now.postsolve - start.postsolve)
        * HighsLpBackend::kPolicyTicksPerPostsolveWork;
  const long long nz = lp_ ? (long long)lp_->numNonzeros()
                           : (long long)model_.getLp().a_matrix_.numNz();
  std::fprintf(stderr,
      "[padm-sub] %s m=%d n=%d nz=%lld status=%d it=%.17g "
      "update=%.17g build=%.17g scan=%.17g presolve=%.17g "
      "postsolve=%.17g engine=%.17g work=%.17g clamp=%.17g "
      "cb_it=%.17g cb_work=%.17g cb_max_step=%.17g engine_max_step=%.17g "
      "time_limit=%.17g "
      "run_time0=%.17g "
      "wall=%.17g inst=%p total=%.17g\n", tag.block,
      int(num_constrs()), int(num_vars()), nz, native_status, iterations,
      now.update - start.update,
      (now.build - start.build) / HighsLpBackend::kBuildTicksPerPolicyTick,
      now.scan - start.scan,
      now.presolve - start.presolve,
      now.postsolve - start.postsolve,
      solve_work - standard_work, solve_work, clamped ? tick_clamp : 0.0,
      clamped ? seen_.iterations : -1.0,
      clamped ? seen_.work : -1.0,
      clamped ? seen_.max_step : -1.0, engine_max_step, time_limit, start.run_time,
      wall_secs, tag.owner, tag.other_work + work());
}

  } // namespace padm_heuristic
} // namespace beers
