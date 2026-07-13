// -----------------------------------------------------------------------------
/// @file
/// @brief  Options for the HiGHS standalone LP-LP bilevel solver.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef HIGHS_BILEVEL_OPTIONS_CCT
#define HIGHS_BILEVEL_OPTIONS_CCT 1

#include <chrono>
#include <string>
#include <iostream>
#include <iomanip>

namespace bilevel_solver
{
  namespace highs_bilevel
  {
    template<typename T_Real, typename T_Count>
    class Options
    {
    public:
      using Real  = T_Real;
      using Count = T_Count;

      Options()
        : M_time_limit(3600.0)
        , M_compl_tolerance(1e-6)
        , M_feasibility_tolerance(1e-7)
        , M_add_initial_vis(false)
        , M_initial_lambda_bounds(false)
        , M_first_mccormick_only(false)
        , M_threads(1)
        , M_branching_rule(0)
        , M_verbose(false)
        , M_complementarity_cuts(true)
        , M_complementarity_root_cuts(false)
        , M_complementarity_node_cuts(true)
        , M_padm_mode(3)
        , M_padm_penalty(0.0)
        , M_padm_time_limit(0.0)
        , M_padm_max_iteration(200)
        , M_padm_ipm_init(false)
        , M_padm_seed_primal(true)
        , M_padm_local_improve(0)
        , M_padm_node_freq(50)
        , M_padm_node_min_depth(0)
        , M_padm_node_pattern(false)
      {}

      // setters (fluent)
      Options& time_limit(Real v)            { M_time_limit = v;              return *this; }
      Options& compl_tolerance(Real v)       { M_compl_tolerance = v;         return *this; }
      Options& feasibility_tolerance(Real v) { M_feasibility_tolerance = v;   return *this; }
      Options& add_initial_vis(bool v)       { M_add_initial_vis = v;         return *this; }
      Options& initial_lambda_bounds(bool v) { M_initial_lambda_bounds = v;   return *this; }
      Options& first_mccormick_only(bool v)  { M_first_mccormick_only = v;    return *this; }
      Options& threads(Count v)              { M_threads = v;                 return *this; }
      Options& branching_rule(int v)              { M_branching_rule = v;              return *this; }
      Options& verbose(bool v)                          { M_verbose = v;                          return *this; }
      Options& complementarity_cuts(bool v)       { M_complementarity_cuts = v;        return *this; }
      Options& complementarity_root_cuts(bool v)  { M_complementarity_root_cuts = v;   return *this; }
      Options& complementarity_node_cuts(bool v)  { M_complementarity_node_cuts = v;   return *this; }
      Options& padm_mode(int v)                   { M_padm_mode = v;                   return *this; }
      Options& padm_penalty(Real v)               { M_padm_penalty = v;                return *this; }
      Options& padm_time_limit(Real v)            { M_padm_time_limit = v;             return *this; }
      Options& padm_max_iteration(Count v)        { M_padm_max_iteration = v;          return *this; }
      Options& padm_ipm_init(bool v)              { M_padm_ipm_init = v;               return *this; }
      Options& padm_seed_primal(bool v)           { M_padm_seed_primal = v;            return *this; }
      Options& padm_local_improve(int v)          { M_padm_local_improve = v;          return *this; }
      Options& padm_node_freq(int v)              { M_padm_node_freq = v;              return *this; }
      Options& padm_node_min_depth(int v)         { M_padm_node_min_depth = v;         return *this; }
      Options& padm_node_pattern(bool v)          { M_padm_node_pattern = v;           return *this; }

      // getters
      Real  time_limit()            const { return M_time_limit; }
      Real  compl_tolerance()       const { return M_compl_tolerance; }
      Real  feasibility_tolerance() const { return M_feasibility_tolerance; }
      bool  add_initial_vis()       const { return M_add_initial_vis; }
      bool  initial_lambda_bounds() const { return M_initial_lambda_bounds; }
      bool  first_mccormick_only()  const { return M_first_mccormick_only; }
      Count threads()               const { return M_threads; }
      int   branching_rule()               const { return M_branching_rule; }
      bool  verbose()                            const { return M_verbose; }
      bool  complementarity_cuts()         const { return M_complementarity_cuts; }
      bool  complementarity_root_cuts()    const { return M_complementarity_root_cuts; }
      bool  complementarity_node_cuts()    const { return M_complementarity_node_cuts; }
      int   padm_mode()                    const { return M_padm_mode; }
      Real  padm_penalty()                 const { return M_padm_penalty; }
      Real  padm_time_limit()              const { return M_padm_time_limit; }
      Count padm_max_iteration()           const { return M_padm_max_iteration; }
      bool  padm_ipm_init()                const { return M_padm_ipm_init; }
      bool  padm_seed_primal()             const { return M_padm_seed_primal; }
      int   padm_local_improve()           const { return M_padm_local_improve; }
      int   padm_node_freq()               const { return M_padm_node_freq; }
      int   padm_node_min_depth()          const { return M_padm_node_min_depth; }
      bool  padm_node_pattern()            const { return M_padm_node_pattern; }

      void print_options() const
      {
        const char sep = ' ';
        const int  w   = 30;
        std::cout << std::left
                  << std::setw(w) << std::setfill(sep) << "Time limit:"
                  << M_time_limit << "s\n"
                  << std::setw(w) << std::setfill(sep) << "Compl. tolerance:"
                  << M_compl_tolerance << "\n"
                  << std::setw(w) << std::setfill(sep) << "Add initial VIs:"
                  << (M_add_initial_vis ? "yes" : "no") << "\n"
                  << std::setw(w) << std::setfill(sep) << "Threads:"
                  << M_threads << "\n";
      }

    private:
      Real  M_time_limit;
      Real  M_compl_tolerance;
      Real  M_feasibility_tolerance;
      bool  M_add_initial_vis;
      bool  M_initial_lambda_bounds;
      bool  M_first_mccormick_only;
      Count M_threads;
      int   M_branching_rule;
      bool  M_verbose;
      bool  M_complementarity_cuts;
      bool  M_complementarity_root_cuts;
      bool  M_complementarity_node_cuts;
      /// PADM root heuristic: 0 = off, 1 = stop at first feasible point,
      /// 2 = run to a partial minimum, 3 = objective-cut improvement rounds
      /// (default: the rounds re-solve off warm bases, so 16-40 iterations
      /// cost the same ~2s as mode 2's 3 and land within a fraction of a
      /// percent of the optimum; falls back to mode-2 behaviour when the
      /// upper-level objective is not linear)
      int   M_padm_mode;
      Real  M_padm_penalty;        //< Initial penalty (0 = scale-aware default)
      Real  M_padm_time_limit;     //< Seconds for the PADM run (0 = 10% of B&B limit)
      Count M_padm_max_iteration;  //< ADM iteration cap for the PADM run
      bool  M_padm_ipm_init;       //< Barrier for each PADM model's first solve
      bool  M_padm_seed_primal;    //< Seed root (x,y) and open with the 2nd problem,
                                   //  as standalone PADM does (default); false seeds
                                   //  the root duals and opens with the 1st
      int   M_padm_local_improve;  //< Improvement locality: 0 = plain objective cut,
                                   //  1 = box trust region, 2 = incumbent pattern fixing
      int   M_padm_node_freq;      //< Node-level PADM every K-th open node (0 = root only)
      int   M_padm_node_min_depth; //< Nodes shallower than this neither fire nor count
      bool  M_padm_node_pattern;   //< Node runs fix the node point's pattern
    };

  } // namespace highs_bilevel
} // namespace bilevel_solver

#endif // HIGHS_BILEVEL_OPTIONS_CCT
