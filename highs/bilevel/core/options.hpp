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

namespace highs::bilevel
{
  namespace core
  {
    template<typename T_Real, typename T_Count>
    class Options
    {
    public:
      using Real  = T_Real;
      using Count = T_Count;

      Options()
        : time_limit_(3600.0)
        , add_initial_vis_(false)
        , threads_(1)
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
      {}

      // setters (fluent)
      Options& time_limit(Real v)            { time_limit_ = v;              return *this; }
      Options& add_initial_vis(bool v)       { add_initial_vis_ = v;         return *this; }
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

      // getters
      Real  time_limit()            const { return time_limit_; }
      bool  add_initial_vis()       const { return add_initial_vis_; }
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

      // (The run configuration is now printed by the solver's grouped
      // print_config_banner(); the old flat print_options() dump is gone.)

    private:
      Real  time_limit_;
      bool  add_initial_vis_;
      Count threads_;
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
    };

  } // namespace core
} // namespace highs::bilevel

#endif // HIGHS_BILEVEL_OPTIONS_CCT
