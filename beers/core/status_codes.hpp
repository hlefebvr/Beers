// -----------------------------------------------------------------------------
/// @file
/// @brief  Status codes for the HiGHS standalone LP-LP bilevel solver.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef BEERS_STATUS_CODES_CCT
#define BEERS_STATUS_CODES_CCT 1

namespace beers
{
  namespace core
  {
    enum class StatusCode : int
    {
      INPROGRESS           = 0,
      OPTIMAL              = 1,
      SUBOPTIMAL           = 2,
      INFEASIBLE           = 3,
      TIME_LIMIT           = 6,
      NUMERIC              = 7,
      MEMORY_LIMIT         = 8,
      // A HiGHS search limit stopped the solve: mip_max_nodes,
      // mip_max_leaves, mip_max_improving_sols or mip_max_stall_nodes
      // (all reported as kSolutionLimit).  Incumbent and bound are valid,
      // as for TIME_LIMIT.  4 and 5 are left free: they were the retired
      // INFEASIBLE_OR_UNBOUNDED and UNBOUNDED (the second came back as 12,
      // with the narrower meaning given there).
      SOLUTION_LIMIT       = 9,
      // The HiGHS option objective_target stopped the solve at an incumbent
      // at least as good as the target (kObjectiveTarget).  Incumbent and
      // bound are valid, as for SOLUTION_LIMIT.
      OBJECTIVE_TARGET     = 10,
      // The relaxation (complementarity and integrality relaxed) is
      // unbounded: HiGHS found a ray, or decided an unbounded-or-infeasible
      // verdict as unbounded by solving the relaxation once more without
      // presolve.
      // A ray of the relaxation does not decide the bilevel problem: it may
      // be unbounded, have a finite optimum or be infeasible.  Dual bound
      // -inf; an incumbent is kept if the solve found one.
      UNBOUNDED_RELAXATION = 11,
      // The problem itself is proven unbounded: a model that solves as a
      // plain LP (lower level resolved by presolve, no integer columns), on
      // which HiGHS found a ray from a feasible point (kUnbounded).  That LP
      // is the whole problem, so its ray decides it.  Dual bound -inf; no
      // incumbent point is returned (incumbent inf).  Every model that
      // still solves as a MIP reports UNBOUNDED_RELAXATION instead.
      UNBOUNDED            = 12
    };
  } // namespace core
} // namespace beers

#endif // BEERS_STATUS_CODES_CCT
