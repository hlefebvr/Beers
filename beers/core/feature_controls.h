// -----------------------------------------------------------------------------
/// @file
/// @brief  The solver's feature controls: one on/off option (or bit mask,
///         or the name of a registered implementation, or one of a fixed
///         list of values) per feature,
///         registered as ordinary HiGHS options.
///
///         FeatureControlFields is a base of HighsOptionsStruct, so every
///         HighsOptions copy (sub-MIPs, saved options) carries the fields,
///         and a read site uses the stock form `options_mip_->bilevel_x`.
///         The table in feature_controls.cpp lists every control once: its
///         option record, the banner rows, the retired-environment check and
///         the documentation check (ctest beers_unit_feature_controls_docs)
///         are all derived from it.  The default of a control is the member
///         initializer below and nothing else.
///
///         Adding a control: one field here, one row in the table, one row
///         in the feature-control table of
///         beers/docs/solver_options.md.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef BEERS_CORE_FEATURE_CONTROLS_H
#define BEERS_CORE_FEATURE_CONTROLS_H 1

#include <string>
#include <utility>
#include <vector>

#include "util/HighsInt.h"

class OptionRecord;

namespace beers { namespace core {
  /// One field per control, named as its option.  Defaults are the member
  /// initializers.
  struct FeatureControlFields
  {
    // Bilevel presolve and model build (read before the KKT model exists).
    bool bilevel_presolve_upper_level = true;
    bool bilevel_presolve_lower_level = true;
    bool bilevel_ll_duality_fixing = true;
    bool bilevel_ll_dead_rows = true;
    bool bilevel_ll_elastic_chain = true;
    bool bilevel_ll_dominated_bounds = true;
    bool bilevel_ll_empty_d_rows = true;
    bool bilevel_follower_unboundedness_check = true;
    bool bilevel_derived_dual_bounds = true;
    bool bilevel_strategy_value_cuts = true;
    bool bilevel_sd_exact_row = true;
    bool bilevel_sd_capacity_bounds = true;
    bool bilevel_sd_capacity_reduction_guard = true;
    // Primal heuristics.
    bool bilevel_root_heuristics = true;
    bool bilevel_greedy = true;
    bool bilevel_rounding = true;
    bool bilevel_padm_root = true;
    bool bilevel_padm_node = true;
    bool bilevel_padm_lanes = true;
    bool bilevel_dvs_seeded = true;
    bool bilevel_dvs_root_lp = true;
    bool bilevel_dvs_no_point = true;
    bool bilevel_clns = true;
    bool bilevel_root_dual_overlay = true;
    bool bilevel_plain_optimum_seed = true;
    bool bilevel_user_solution_dual_repair = true;
    // Complementarity rules inside HiGHS presolve.
    bool bilevel_presolve_compl_tightening = true;
    bool bilevel_presolve_compl_redundancy = true;
    bool bilevel_presolve_compl_prescan = true;
    bool bilevel_presolve_compl_dual_fixing = true;
    bool bilevel_presolve_compl_probing = true;
    // MIP solver.
    bool bilevel_root_probing = true;
    bool bilevel_parallel_root_probe = true;
    bool bilevel_leverage_branching = true;
    bool bilevel_lambda_probing = true;
    HighsInt bilevel_compl_propagation = 5;
    HighsInt bilevel_reduced_cost_tightening = 3;
    bool bilevel_dual_cleanup = true;
    bool bilevel_pair_restarts = true;
    bool bilevel_mixed_pair_restarts = true;
    bool bilevel_root_lp_race = true;
    bool bilevel_parallel_tree = true;
    // Simplex solver: "beers-lp" (the Beers LP engine) or "highs" (the
    // built-in HiGHS simplex alone).
    std::string bilevel_simplex_solver = "beers-lp";
    bool bilevel_node_lp_cleanup_lane = true;
    bool bilevel_node_lp_face_lane = true;
    bool bilevel_node_lp_root_resolves = true;
    bool bilevel_node_lp_mip_trees = true;
    bool bilevel_node_lp_dives = true;
    bool bilevel_node_lp_cold_solves = true;
    bool bilevel_node_lp_heuristic_lps = true;
    bool bilevel_node_lp_padm_blocks = true;
    bool bilevel_node_lp_strategy_cut_lps = true;
    bool bilevel_node_lp_follower_check = true;
    bool bilevel_node_lp_user_duals = true;
    bool bilevel_node_lp_repair_lps = true;
    std::string bilevel_node_relaxation = "default";
    // Cuts.
    bool bilevel_compl_root_cuts = true;
    bool bilevel_compl_node_cuts = false;
    bool bilevel_cut_use_detector = true;
    bool bilevel_node_cut_globalization = true;
    bool bilevel_bound_product_cuts = true;
    // Strong duality root block.
    bool bilevel_sd_root_block = true;
    bool bilevel_sd_root_corners = true;
    bool bilevel_sd_root_ef = true;
  };

  /// The complementarity cut lanes the two cut controls select, as the
  /// separator reads them: any lane at all, the root lane, the node lane.
  /// Both controls off (-C none) switches separation off but keeps the root
  /// lane's flag set, so the root separation loop keeps its 25-round stall
  /// limit and its bound-stall exit exactly as -C none always had them.
  inline bool compl_cuts_enabled(const FeatureControlFields& f)
  { return f.bilevel_compl_root_cuts || f.bilevel_compl_node_cuts; }
  inline bool compl_root_cuts_lane(const FeatureControlFields& f)
  { return f.bilevel_compl_root_cuts || !f.bilevel_compl_node_cuts; }
  inline bool compl_node_cuts_lane(const FeatureControlFields& f)
  { return f.bilevel_compl_node_cuts; }

  /// True iff the run selects the Beers LP engine as its simplex solver
  /// (bilevel_simplex_solver=beers-lp).
  inline bool beers_lp_selected(const FeatureControlFields& f)
  { return f.bilevel_simplex_solver == "beers-lp"; }

  /// The default of bilevel_simplex_solver for the option sets created
  /// from now on in this process: the built-in default ("beers-lp")
  /// unless a test harness pins its whole process to another value before
  /// it creates any (the HiGHS check/ suite pins "highs" in
  /// check/TestMain.cpp, so that it tests the built-in simplex).  Not an
  /// option: no solver entry or environment sets it, and the documented
  /// default (feature_control_default) stays the built-in one.
  void set_simplex_solver_process_default(const std::string& value);

  enum class FeatureControlType
  {
    kBool,
    kMask,   //< HighsInt bit mask, 0 = off
    kString  //< a registered name; the default value is the built-in one
  };

  struct FeatureControl
  {
    const char* name;
    FeatureControlType type;
    bool FeatureControlFields::*bool_field;
    HighsInt FeatureControlFields::*mask_field;
    std::string FeatureControlFields::*string_field;
    HighsInt mask_max;        //< kMask only: the largest valid value
    const char* description;  //< option record text
    /// The environment variable(s) or flag(s) this control replaces,
    /// space-separated.  An environment name listed here is retired: setting
    /// it is an error that names this control (retired_environment_error).
    const char* replaces;
    /// Controls this one needs on (nonzero), space-separated: with one of
    /// them off it has no effect, and the banner says so.  A string control
    /// is named with the value it needs (`name=value`).
    const char* requires;
    /// A parallel control: it acts only when the run has more than one
    /// thread.  An explicit `on` in a single-threaded run is a usage error.
    bool parallel;
    /// kString only: the names the run can use (nullptr: any).  A value not
    /// among them falls back to the default, and the banner says so; for a
    /// `closed` control it is an options error instead.
    std::vector<std::string> (*known_values)();
    /// kString only: known_values is the complete list of values.
    bool closed;
  };

  /// Every control, in the order the options list them.
  const std::vector<FeatureControl>& feature_controls();

  /// The control called `name`, or nullptr.
  const FeatureControl* find_feature_control(const std::string& name);

  /// Pushes one option record per control onto `records`, bound to the
  /// fields of `fields` (HighsOptions::initRecords).
  void register_feature_control_records(std::vector<OptionRecord*>& records,
                                        FeatureControlFields& fields);

  /// The value of `control` in `fields`, as an option string ("on", "off",
  /// or the mask in decimal).
  std::string feature_control_value(const FeatureControlFields& fields,
                                    const FeatureControl& control);

  /// The default value of `control`, in the same form.
  std::string feature_control_default(const FeatureControl& control);

  /// The simplex solver controls of `fields` by option name, with their
  /// values as option strings: bilevel_simplex_solver and every on/off
  /// control that needs it.  A solver object the solve builds for a
  /// sub-problem takes them from its host, so the LPs inside it are routed
  /// as the host's.
  std::vector<std::pair<std::string, std::string>>
  simplex_solver_controls(const FeatureControlFields& fields);

  /// False iff `value` is not one of the values of the closed string
  /// control `control` (an options error); true for any other control.
  bool feature_control_value_allowed(const FeatureControl& control,
                                     const std::string& value);

  /// The values of a closed string control, for an error message:
  /// `"a" or "b"`.
  std::string feature_control_values_text(const FeatureControl& control);

  /// True iff every control has the same value in `a` and `b`.
  bool feature_controls_equal(const FeatureControlFields& a,
                              const FeatureControlFields& b);

  /// Why a control cannot act in this run (empty when applicable).
  std::string feature_control_inactive_reason(
      const FeatureControlFields& fields, const FeatureControl& control,
      int threads);

  /// The verbose banner's Features rows: every control that differs from its
  /// default with its source ((preset) when `from_preset(name)` says so,
  /// else (explicit)), "all defaults" when none does, then the controls
  /// that have no effect in this run, grouped by the reason.  `threads` is
  /// the run's effective thread count.
  std::vector<std::string> feature_control_banner_rows(
      const FeatureControlFields& fields, int threads,
      bool (*from_preset)(const std::string& name, const void* ctx),
      const void* ctx);

  /// A usage error for an explicit `on` of a parallel control in a run
  /// with one thread ("" if there is none).  `explicitly_on(name)` says
  /// whether the command line (not a preset) set the control on.
  std::string feature_control_usage_error(
      const FeatureControlFields& fields, int threads,
      bool (*explicitly_on)(const std::string& name, const void* ctx),
      const void* ctx);

  /// Environment variables that the solver no longer reads.  Empty when none
  /// is set; otherwise one line per variable that is set, naming its
  /// replacement option, or saying that it was removed and its value fixed,
  /// or, for any other name with an old prefix (renamed_environment_name),
  /// giving its BEERS_ spelling.  The run must stop: an old script that sets
  /// one would otherwise measure the defaults without noticing.
  std::string retired_environment_error();

  /// The environment variables removed without a replacement option (their
  /// value is fixed in the code), which retired_environment_error() refuses
  /// besides the ones in the controls' `replaces` lists.
  const std::vector<std::string>& removed_environment_names();

  /// The BEERS_ spelling of an old name of the solver's environment
  /// variables (one with an old prefix, or one of PADM's two old names),
  /// "" for any other name.
  std::string renamed_environment_name(const std::string& name);
}} // namespace beers::core

#endif // BEERS_CORE_FEATURE_CONTROLS_H
