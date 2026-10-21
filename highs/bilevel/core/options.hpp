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
#include <utility>
#include <vector>

namespace highs::bilevel
{
  namespace core
  {
    class Options
    {
    public:
      using Real  = double;
      using Count = int;

      Options()
        : time_limit_(3600.0)
        , threads_(1)
        , check_follower_unboundedness_(true)
        , follower_unboundedness_time_limit_(1.0)
        , branching_rule_(0)
        , verbose_(false)
        , complementarity_cuts_(true)
        , complementarity_root_cuts_(true)   // default -C root (2026-09-09)
        , complementarity_node_cuts_(false)  // certified 352>351 + faster
        , padm_mode_(3)
        , padm_penalty_(0.0)
        , padm_time_limit_(0.0)
        , padm_max_iteration_(200)
        , padm_ipm_init_(false)
        , padm_seed_primal_(true)
        , padm_node_freq_(50)
        , padm_node_min_depth_(0)
        , presolve_("choose")
        , parallel_tree_(false)
        , random_seed_(0)
        , preset_()
        , builtin_root_heuristics_(true)
        , lp_backend_()
        , memory_limit_gb_(0.0)
      {}

      // setters (fluent)
      Options& check_follower_unboundedness(bool v) { check_follower_unboundedness_ = v; return *this; }
      Options& follower_unboundedness_time_limit(Real v) { follower_unboundedness_time_limit_ = v; return *this; }
      Options& time_limit(Real v)            { time_limit_ = v;              return *this; }
      // Deterministic cap, in GB, on the estimated open-node storage (0 = none;
      // the live available-memory check stays on either way).
      Options& memory_limit_gb(Real v)       { memory_limit_gb_ = v;         return *this; }
      Options& threads(Count v)              { threads_ = v;                 return *this; }
      Options& branching_rule(int v)              { branching_rule_ = v;              return *this; }
      Options& verbose(bool v)                          { verbose_ = v;                          return *this; }
      Options& complementarity_cuts(bool v)       { complementarity_cuts_ = v;        return *this; }
      Options& complementarity_root_cuts(bool v)  { complementarity_root_cuts_ = v;   return *this; }
      Options& complementarity_node_cuts(bool v)  { complementarity_node_cuts_ = v;   return *this; }
      Options& padm_mode(int v)                   { padm_mode_ = v;                   return *this; }
      Options& padm_penalty(Real v)               { padm_penalty_ = v;                return *this; }
      /// Seconds for the PADM run.  0 is the SENTINEL "10% of the B&B limit"
      /// (see KktHeuristics::padm_compute_root's time_cap), not "no time" --
      /// pass a positive value to pin the cap.  Sub-second values are honest
      /// here: the PADM-side setter this feeds takes Real, so 0.5 means half
      /// a second rather than truncating to the sentinel.
      Options& padm_time_limit(Real v)            { padm_time_limit_ = v;             return *this; }
      Options& padm_max_iteration(Count v)        { padm_max_iteration_ = v;          return *this; }
      Options& padm_ipm_init(bool v)              { padm_ipm_init_ = v;               return *this; }
      Options& padm_seed_primal(bool v)           { padm_seed_primal_ = v;            return *this; }
      Options& padm_node_freq(int v)              { padm_node_freq_ = v;              return *this; }
      Options& padm_node_min_depth(int v)         { padm_node_min_depth_ = v;         return *this; }
      Options& presolve(const std::string& v)     { presolve_ = v;                    return *this; }
      Options& parallel_tree(bool v)              { parallel_tree_ = v;               return *this; }
      Options& random_seed(int v)                 { random_seed_ = v;                 return *this; }
      Options& preset(const std::string& v)       { preset_ = v;                      return *this; }
      /// false switches every BUILT-IN bilevel ROOT heuristic off: the root
      /// pass engines (completion + polish, DVS root-LP, PADM root, the
      /// alternate-seed pass, the PADM lanes, DVS seeded), the sepa-round
      /// completion lane, the end-of-root re-run, DVS no-point, and the
      /// MIP side's complementarity RINS and root lambda overlay.  Node
      /// PADM / node rounding, upstream HiGHS heuristics and user heuristics
      /// (HiGHSBilevelSolver::add_heuristic) are unaffected.  CLI:
      /// --no-builtin-root-heur.
      Options& builtin_root_heuristics(bool v)    { builtin_root_heuristics_ = v;     return *this; }
      /// LP backend of every LP on the solver-neutral LP interface: "highs"
      /// or "cplex" (a CPLEX build only); "" leaves the HiGHS option
      /// lp_backend at its default ("highs").  CLI: --lp-backend.
      Options& lp_backend(const std::string& v)   { lp_backend_ = v;                  return *this; }
      Options& add_highs_option(const std::string& name, const std::string& value)
      { highs_options_.emplace_back(name, value);                             return *this; }

      // getters
      bool check_follower_unboundedness() const { return check_follower_unboundedness_; }
      Real follower_unboundedness_time_limit() const { return follower_unboundedness_time_limit_; }
      Real  time_limit()            const { return time_limit_; }
      Real  memory_limit_gb()       const { return memory_limit_gb_; }
      Count threads()               const { return threads_; }
      int   branching_rule()               const { return branching_rule_; }
      bool  verbose()                            const { return verbose_; }
      bool  complementarity_cuts()         const { return complementarity_cuts_; }
      bool  complementarity_root_cuts()    const { return complementarity_root_cuts_; }
      bool  complementarity_node_cuts()    const { return complementarity_node_cuts_; }
      int   padm_mode()                    const { return padm_mode_; }
      Real  padm_penalty()                 const { return padm_penalty_; }
      Real  padm_time_limit()              const { return padm_time_limit_; }
      Count padm_max_iteration()           const { return padm_max_iteration_; }
      bool  padm_ipm_init()                const { return padm_ipm_init_; }
      bool  padm_seed_primal()             const { return padm_seed_primal_; }
      int   padm_node_freq()               const { return padm_node_freq_; }
      int   padm_node_min_depth()          const { return padm_node_min_depth_; }
      const std::string& presolve()        const { return presolve_; }
      bool  parallel_tree()                const { return parallel_tree_; }
      int   random_seed()                  const { return random_seed_; }
      const std::string& preset()          const { return preset_; }
      bool  builtin_root_heuristics()      const { return builtin_root_heuristics_; }
      const std::string& lp_backend()      const { return lp_backend_; }
      const std::vector<std::pair<std::string, std::string>>& highs_options() const
      { return highs_options_; }

      // (The run configuration is now printed by the solver's grouped
      // print_config_banner(); the old flat print_options() dump is gone.)

    private:
      Real  time_limit_;
      Count threads_;
      bool check_follower_unboundedness_;  //< Original-follower recession LP, default on
      Real follower_unboundedness_time_limit_;  //< Whole check cap, seconds (0 skips)
      int   branching_rule_;
      bool  verbose_;
      bool  complementarity_cuts_;
      bool  complementarity_root_cuts_;
      bool  complementarity_node_cuts_;
      /// PADM root heuristic: 0 = off, 1 = stop at first feasible point,
      /// 2 = run to a partial minimum, 3 = objective-cut improvement rounds
      /// (default: the rounds re-solve off warm bases, so 16-40 iterations
      /// cost the same ~2s as mode 2's 3 and land within a fraction of a
      /// percent of the optimum; falls back to mode-2 behaviour when the
      /// upper-level objective is not linear)
      int   padm_mode_;
      Real  padm_penalty_;        //< Initial penalty (0 = scale-aware default)
      Real  padm_time_limit_;     //< Seconds for the PADM run (0 = 10% of B&B limit)
      Count padm_max_iteration_;  //< ADM iteration cap for the PADM run
      bool  padm_ipm_init_;       //< Barrier for each PADM model's first solve
      bool  padm_seed_primal_;    //< Seed root (x,y) and open with the 2nd problem,
                                   //  as standalone PADM does (default); false seeds
                                   //  the root duals and opens with the 1st
      int   padm_node_freq_;      //< Node-level PADM every K-th open node (0 = root only)
      int   padm_node_min_depth_; //< Nodes shallower than this neither fire nor count
      /// HiGHS presolve string for the MAIN KKT model ("choose" = HiGHS
      /// default). "off" is the supported route to original-column-space
      /// debugging (HIGHS_COMPL_CUT_CHECK_SOL, presolve A/B) -- the
      /// HBS_PRESOLVE env knob this replaces was culled 2026-09-11.
      std::string presolve_;
      /// Parallel TREE search (HiGHS option `parallel=on`).  OFF by default:
      /// -j alone parallelises only the root heuristics and the root probe.
      /// The HiGHS worker machinery needs `parallel == "on"` in addition to
      /// `threads >= 2` (HighsMipSolver::getMaxNumWorkers), and nothing in
      /// the driver set that after the HBS_HIGHS_OPTS passthrough was culled
      /// (af3c2e732, 2026-09-11) -- so the tree code was unreachable.
      bool  parallel_tree_;
      /// HiGHS `random_seed` for the main KKT model (0 = HiGHS default).
      /// Seeds the simplex tie-breaking, i.e. which vertex of the degenerate
      /// optimal face the node LP lands on; that is the whole seed-to-seed
      /// tree variance on pair models (docs: pair-branching noise floor).
      int   random_seed_;
      /// Name of the --preset the run was started with ("" = none).  The
      /// preset's knobs reach the solver through the environment; this is
      /// carried only so the banner can name it.
      std::string preset_;
      /// See builtin_root_heuristics(bool).
      bool  builtin_root_heuristics_;
      /// See lp_backend(const std::string&).
      std::string lp_backend_;
      Real  memory_limit_gb_;     //< GB cap on open-node storage estimate (0 = none)
      /// Raw HiGHS options for the main KKT model (--highs-option name=value,
      /// repeatable), applied LAST in configure() so they override every
      /// driver-set value.  A measurement/experiment passthrough, not a
      /// tuning surface: it replaces the culled HBS_HIGHS_OPTS env hook with
      /// a documented CLI route (e.g. mip_search_simulate_concurrency=true
      /// runs the parallel round structure serially).
      std::vector<std::pair<std::string, std::string>> highs_options_;
    };

  } // namespace core
} // namespace highs::bilevel

#endif // HIGHS_BILEVEL_OPTIONS_CCT
