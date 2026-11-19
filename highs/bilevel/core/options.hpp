// -----------------------------------------------------------------------------
/// @file
/// @brief  Options for the HiGHS standalone LP-LP bilevel solver.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef HIGHS_BILEVEL_OPTIONS_CCT
#define HIGHS_BILEVEL_OPTIONS_CCT 1

#include <chrono>
#include <cstddef>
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
        , padm_seed_primal_(true)
        , padm_node_freq_(50)
        , presolve_("choose")
        , parallel_tree_(false)
        , random_seed_(0)
        , preset_()
        , memory_limit_gb_(0.0)
      {}

      // setters (fluent)
      /// Shorthand for the option bilevel_follower_unboundedness_check
      /// (appended to the option list; CLI --[no-]check-follower-unboundedness).
      Options& check_follower_unboundedness(bool v)
      { return add_highs_option("bilevel_follower_unboundedness_check", v ? "on" : "off"); }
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
      Options& padm_seed_primal(bool v)           { padm_seed_primal_ = v;            return *this; }
      Options& padm_node_freq(int v)              { padm_node_freq_ = v;              return *this; }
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
      /// (HiGHSBilevelSolver::add_heuristic) are unaffected.  Shorthand for
      /// the option bilevel_root_heuristics (appended to the option list);
      /// CLI: --no-builtin-root-heur.
      Options& builtin_root_heuristics(bool v)
      { return add_highs_option("bilevel_root_heuristics", v ? "on" : "off"); }
      /// One `name=value` HiGHS option setting (a feature control such as
      /// bilevel_lambda_probing, or any stock option), appended to the
      /// ordered list: a later setting of the same name wins.
      Options& add_highs_option(const std::string& name, const std::string& value)
      { highs_options_.emplace_back(name, value);
        highs_option_from_preset_.push_back(0);                               return *this; }
      /// The same, for a setting that comes from the --preset (the banner
      /// names its source).  The app places these in front of the explicit
      /// settings.
      Options& add_preset_option(const std::string& name, const std::string& value)
      { highs_options_.emplace_back(name, value);
        highs_option_from_preset_.push_back(1);                               return *this; }

      // getters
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
      bool  padm_seed_primal()             const { return padm_seed_primal_; }
      int   padm_node_freq()               const { return padm_node_freq_; }
      const std::string& presolve()        const { return presolve_; }
      bool  parallel_tree()                const { return parallel_tree_; }
      int   random_seed()                  const { return random_seed_; }
      const std::string& preset()          const { return preset_; }
      const std::vector<std::pair<std::string, std::string>>& highs_options() const
      { return highs_options_; }
      /// Whether entry `i` of highs_options() came from the preset.
      bool highs_option_from_preset(std::size_t i) const
      { return highs_option_from_preset_[i] != 0; }

      // (The run configuration is now printed by the solver's grouped
      // print_config_banner(); the old flat print_options() dump is gone.)

    private:
      Real  time_limit_;
      Count threads_;
      Real follower_unboundedness_time_limit_;  //< Whole check cap, seconds (0 skips)
      int   branching_rule_;
      bool  verbose_;
      bool  complementarity_cuts_;
      bool  complementarity_root_cuts_;
      bool  complementarity_node_cuts_;
      /// PADM root heuristic's stopping mode (the heuristic itself is the
      /// option bilevel_padm_root): 1 = stop at first feasible point,
      /// 2 = run to a partial minimum, 3 = objective-cut improvement rounds
      /// (default: the rounds re-solve off warm bases, so 16-40 iterations
      /// cost the same ~2s as mode 2's 3 and land within a fraction of a
      /// percent of the optimum; falls back to mode-2 behaviour when the
      /// upper-level objective is not linear)
      int   padm_mode_;
      Real  padm_penalty_;        //< Initial penalty (0 = scale-aware default)
      Real  padm_time_limit_;     //< Seconds for the PADM run (0 = 10% of B&B limit)
      Count padm_max_iteration_;  //< ADM iteration cap for the PADM run
      bool  padm_seed_primal_;    //< Seed root (x,y) and open with the 2nd problem,
                                   //  as standalone PADM does (default); false seeds
                                   //  the root duals and opens with the 1st
      int   padm_node_freq_;      //< Node-level PADM every K-th open node (K >= 1; the
                                   //  switch is the option bilevel_padm_node)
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
      /// Name of the --preset the run was started with ("" = none), with
      /// the names it overrode.  The preset's option settings are entries
      /// of highs_options_ and its remaining knobs reach the solver through
      /// the environment; this is carried only so the banner can name it.
      std::string preset_;
      Real  memory_limit_gb_;     //< GB cap on open-node storage estimate (0 = none)
      /// HiGHS options for the main KKT model, in order (-o / --option /
      /// --highs-option name=value, --options-file, the preset's settings in
      /// front), applied LAST in configure() so they override every
      /// driver-set value.  The feature controls (feature_controls.h) are
      /// set here; any other option is a measurement passthrough, not a
      /// tuning surface (e.g. mip_search_simulate_concurrency=true runs the
      /// parallel round structure serially).
      std::vector<std::pair<std::string, std::string>> highs_options_;
      std::vector<char> highs_option_from_preset_;  //< parallel to highs_options_
    };

  } // namespace core
} // namespace highs::bilevel

#endif // HIGHS_BILEVEL_OPTIONS_CCT
