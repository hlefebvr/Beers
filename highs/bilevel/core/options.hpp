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
        , compl_tolerance_(1e-6)
        , feasibility_tolerance_(1e-7)
        , add_initial_vis_(false)
        , initial_lambda_bounds_(false)
        , first_mccormick_only_(false)
        , threads_(1)
        , branching_rule_(0)
        , verbose_(false)
        , complementarity_cuts_(true)
        , complementarity_root_cuts_(false)
        , complementarity_node_cuts_(true)
        , padm_mode_(3)
        , padm_penalty_(0.0)
        , padm_time_limit_(0.0)
        , padm_max_iteration_(200)
        , padm_ipm_init_(false)
        , padm_seed_primal_(true)
        , padm_local_improve_(0)
        , padm_node_freq_(50)
        , padm_node_min_depth_(0)
        , padm_node_pattern_(false)
      {}

      // setters (fluent)
      Options& time_limit(Real v)            { time_limit_ = v;              return *this; }
      Options& compl_tolerance(Real v)       { compl_tolerance_ = v;         return *this; }
      Options& feasibility_tolerance(Real v) { feasibility_tolerance_ = v;   return *this; }
      Options& add_initial_vis(bool v)       { add_initial_vis_ = v;         return *this; }
      Options& initial_lambda_bounds(bool v) { initial_lambda_bounds_ = v;   return *this; }
      Options& first_mccormick_only(bool v)  { first_mccormick_only_ = v;    return *this; }
      Options& threads(Count v)              { threads_ = v;                 return *this; }
      Options& branching_rule(int v)              { branching_rule_ = v;              return *this; }
      Options& verbose(bool v)                          { verbose_ = v;                          return *this; }
      Options& complementarity_cuts(bool v)       { complementarity_cuts_ = v;        return *this; }
      Options& complementarity_root_cuts(bool v)  { complementarity_root_cuts_ = v;   return *this; }
      Options& complementarity_node_cuts(bool v)  { complementarity_node_cuts_ = v;   return *this; }
      Options& padm_mode(int v)                   { padm_mode_ = v;                   return *this; }
      Options& padm_penalty(Real v)               { padm_penalty_ = v;                return *this; }
      Options& padm_time_limit(Real v)            { padm_time_limit_ = v;             return *this; }
      Options& padm_max_iteration(Count v)        { padm_max_iteration_ = v;          return *this; }
      Options& padm_ipm_init(bool v)              { padm_ipm_init_ = v;               return *this; }
      Options& padm_seed_primal(bool v)           { padm_seed_primal_ = v;            return *this; }
      Options& padm_local_improve(int v)          { padm_local_improve_ = v;          return *this; }
      Options& padm_node_freq(int v)              { padm_node_freq_ = v;              return *this; }
      Options& padm_node_min_depth(int v)         { padm_node_min_depth_ = v;         return *this; }
      Options& padm_node_pattern(bool v)          { padm_node_pattern_ = v;           return *this; }

      // getters
      Real  time_limit()            const { return time_limit_; }
      Real  compl_tolerance()       const { return compl_tolerance_; }
      Real  feasibility_tolerance() const { return feasibility_tolerance_; }
      bool  add_initial_vis()       const { return add_initial_vis_; }
      bool  initial_lambda_bounds() const { return initial_lambda_bounds_; }
      bool  first_mccormick_only()  const { return first_mccormick_only_; }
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
      int   padm_local_improve()           const { return padm_local_improve_; }
      int   padm_node_freq()               const { return padm_node_freq_; }
      int   padm_node_min_depth()          const { return padm_node_min_depth_; }
      bool  padm_node_pattern()            const { return padm_node_pattern_; }

      void print_options() const
      {
        const char sep = ' ';
        const int  w   = 30;
        auto yn = [](bool v) { return v ? "yes" : "no"; };
        std::cout << std::left
                  << std::setw(w) << std::setfill(sep) << "Time limit:"
                  << time_limit_ << "s\n"
                  << std::setw(w) << std::setfill(sep) << "Add initial VIs:"
                  << yn(add_initial_vis_) << "\n"
                  << std::setw(w) << std::setfill(sep) << "Initial lambda bounds:"
                  << yn(initial_lambda_bounds_) << "\n"
                  << std::setw(w) << std::setfill(sep) << "First McCormick only:"
                  << yn(first_mccormick_only_) << "\n"
                  << std::setw(w) << std::setfill(sep) << "Threads:"
                  << threads_ << "\n"
                  << std::setw(w) << std::setfill(sep) << "Branching rule:"
                  << branching_rule_ << "\n"
                  << std::setw(w) << std::setfill(sep) << "Verbose:"
                  << yn(verbose_) << "\n"
                  << std::setw(w) << std::setfill(sep) << "Compl. cuts:"
                  << yn(complementarity_cuts_) << "\n"
                  << std::setw(w) << std::setfill(sep) << "Compl. root cuts:"
                  << yn(complementarity_root_cuts_) << "\n"
                  << std::setw(w) << std::setfill(sep) << "Compl. node cuts:"
                  << yn(complementarity_node_cuts_) << "\n"
                  << std::setw(w) << std::setfill(sep) << "PADM mode:"
                  << padm_mode_ << "\n"
                  << std::setw(w) << std::setfill(sep) << "PADM penalty:"
                  << padm_penalty_ << "\n"
                  << std::setw(w) << std::setfill(sep) << "PADM time limit:"
                  << padm_time_limit_ << "s\n"
                  << std::setw(w) << std::setfill(sep) << "PADM max iterations:"
                  << padm_max_iteration_ << "\n"
                  << std::setw(w) << std::setfill(sep) << "PADM IPM init:"
                  << yn(padm_ipm_init_) << "\n"
                  << std::setw(w) << std::setfill(sep) << "PADM seed primal:"
                  << yn(padm_seed_primal_) << "\n"
                  << std::setw(w) << std::setfill(sep) << "PADM local improve:"
                  << padm_local_improve_ << "\n"
                  << std::setw(w) << std::setfill(sep) << "PADM node freq:"
                  << padm_node_freq_ << "\n"
                  << std::setw(w) << std::setfill(sep) << "PADM node min depth:"
                  << padm_node_min_depth_ << "\n"
                  << std::setw(w) << std::setfill(sep) << "PADM node pattern:"
                  << yn(padm_node_pattern_) << "\n";
      }

    private:
      Real  time_limit_;
      Real  compl_tolerance_;
      Real  feasibility_tolerance_;
      bool  add_initial_vis_;
      bool  initial_lambda_bounds_;
      bool  first_mccormick_only_;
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
      int   padm_local_improve_;  //< Improvement locality: 0 = plain objective cut,
                                   //  1 = box trust region, 2 = incumbent pattern fixing
      int   padm_node_freq_;      //< Node-level PADM every K-th open node (0 = root only)
      int   padm_node_min_depth_; //< Nodes shallower than this neither fire nor count
      bool  padm_node_pattern_;   //< Node runs fix the node point's pattern
    };

  } // namespace core
} // namespace highs::bilevel

#endif // HIGHS_BILEVEL_OPTIONS_CCT
