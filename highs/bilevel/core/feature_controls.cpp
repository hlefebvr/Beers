// -----------------------------------------------------------------------------
/// @file
/// @brief  The feature-control table (see feature_controls.h) and the
///         functions derived from it.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <bilevel/core/feature_controls.h>

#include <cstdlib>

#include "lp_data/HighsOptions.h"

namespace highs::bilevel::core
{
  namespace
  {
    using F = FeatureControlFields;

    FeatureControl
    on_off(const char* name, bool F::*field, const char* description,
           const char* replaces)
    {
      return {name, FeatureControlType::kBool, field, nullptr, 0,
              description, replaces};
    }

    // Environment variables removed earlier without a replacement option:
    // their value is fixed in the code now.  They stay here so that a
    // script that still sets one stops instead of measuring the defaults.
    const char* const kRemovedEnvironment[] = {
      "HBS_UL_FBBT", "HBS_EQ_DEFER", "HBS_COMPL_ROWDIRTY", "HBS_FBBT_INFMARK",
      "HBS_LAMBDA_CLEANUP_RANK", "HBS_FACE_CANON", "HBS_CUT_ANCHOR_MINSHIFT",
      "HBS_CUT_MINSCORE_LOW", "HBS_SD_ONEFACET_SHORTCUT",
      "HBS_SD_ROOT_AGG_ONLY_FAM", "HBS_GREEDY_COUPLING_GATES_COMPLETION",
      "HBS_GREEDY_CUMULATIVE_CLOCK", "HBS_GREEDY_DOMBOUND_SHIFT", "HBS_PADM",
      "HBS_PADM_DUAL_BOUNDS", "HBS_HEUR_POOL_K", "HBS_HEUR_WALL_STOP",
      "HBS_ROOT_PRIMAL", "HBS_TREE_ASYNC", "HBS_PARALLEL_START_SECS",
      "HBS_PARALLEL_START_NODES", "HIGHS_COMPL_FBBT_BUDGET",
      "HBS_COMPL_PROBE_PAIRSAFE", "HBS_COMPL_PROBE_MAXFRUITLESS",
      "HIGHS_COMPL_PROBE_TIME", "HIGHS_COMPL_PROBE_MIN_FOLLOWUP",
      "HIGHS_COMPL_PROBE_STALL_FRAC", "HIGHS_COMPL_PROBE_STALL_MIN",
      "HIGHS_COMPL_PROBE_STALL_MAX", "HBS_PROBE_TAIL_MIN", "HBS_PROBE_CAPOUT",
      "HBS_PROBE_ITERLIMIT", "HBS_PROBE_PROPSWEEP", "HBS_PROBE_PROPSWEEP_WORK",
      "HIGHS_COMPL_PROP_DYN", "HBS_PROBE_REDCOST", "HBS_USERSOL_DUAL_REPAIR",
      "HBS_USERSOL_REPAIR_ITERS", "HBS_CUT_ROOT_LIMIT",
      "HBS_SEP_BOUND_STALL_K", "HIGHS_COMPL_DYN", "HIGHS_COMPL_TILT",
      "HIGHS_COMPL_TILT_L", "HBS_CUT_TILT_BESTOF", "HBS_CUT_MINSCORE",
      "HBS_CUT_MINSCORE_DEPTH", "HBS_CUT_MINSCORE_F0", "HIGHS_COMPL_CAND_MULT",
      "HIGHS_COMPL_PAR", "HIGHS_COMPL_GLOBALIZE_MINREL",
      "HIGHS_COMPL_GLOBALIZE_MAXDEAD", "HBS_SD_ONEFACET_MIN_NNZ",
      "HBS_R_COMPL_OES", "HBS_SD_VACUOUS_SEED", "HBS_SD_DUAL_SEED",
      "HBS_GREEDY_COUPLING_MAX", "HBS_GREEDY_FOLL_PRESOLVE", "HBS_FC_HPR_SEED",
      "HBS_ROUND_SECS", "HBS_ROUND_TRIES", "HBS_PADM_SEED",
      "HBS_PADM_LANES_MAX_NNZ", "HBS_PADM_PROBE_MAX", "HBS_PADM_NOPOINT_CAP",
      "HBS_DVS_EARLY_NOPOINT", "HBS_DVS_DRY", "HBS_DVS_SEEDED_DRY",
      "HBS_DVS_ROOTLP_DRY_MIN", "HBS_DVS_NOPOINT_TIME", "HBS_DVS_MAX_NNZ",
      "HBS_CLNS_NODES", "HBS_CLNS_TIME", "HBS_CLNS_LADDER",
      "HBS_REPAIR_PERSIST", "HBS_HEUR_SKIP_GAP", "HBS_HEUR_WALL_CLAMP",
      "HBS_NODE_HEUR_POOL_FRAC", "HBS_PAIR_RESTART_GAPFRAC",
      "HBS_PAIR_RESTART_MAX", "HBS_PAIR_RESTART_TREEWT",
      "HBS_ROOT_RACE_LANES", "HBS_ROOT_RACE_GRACE", "HBS_ROOT_RACE_MAX_NNZ",
      "HBS_TREE_ASYNC_MIN_OPEN", "HBS_TREE_ASYNC_HEARTBEAT", "HBS_PLUNGE",
      "HBS_TREE_WORKERS",
    };
  } // namespace

  const std::vector<FeatureControl>&
  feature_controls()
  {
    static const std::vector<FeatureControl> kControls = {
      on_off("bilevel_lambda_probing", &F::bilevel_lambda_probing,
             "Lambda-side node probing: at each node, probe the dual member "
             "of the most promising complementarity pairs and pin the side "
             "the probe refutes",
             "HBS_LAMBDA_PROBE"),
    };
    return kControls;
  }

  const FeatureControl*
  find_feature_control(const std::string& name)
  {
    for (const FeatureControl& c : feature_controls())
      if (name == c.name) return &c;
    return nullptr;
  }

  void
  register_feature_control_records(std::vector<OptionRecord*>& records,
                                   FeatureControlFields& fields)
  {
    static const FeatureControlFields kDefaults;
    const bool advanced = false;
    for (const FeatureControl& c : feature_controls())
      {
        if (c.type == FeatureControlType::kBool)
          records.push_back(new OptionRecordBool(
              c.name, c.description, advanced, &(fields.*c.bool_field),
              kDefaults.*c.bool_field));
        else
          records.push_back(new OptionRecordInt(
              c.name, c.description, advanced, &(fields.*c.mask_field),
              HighsInt{0}, kDefaults.*c.mask_field, c.mask_max));
      }
  }

  std::string
  feature_control_value(const FeatureControlFields& fields,
                        const FeatureControl& control)
  {
    if (control.type == FeatureControlType::kBool)
      return fields.*control.bool_field ? "on" : "off";
    return std::to_string((long long)(fields.*control.mask_field));
  }

  std::string
  feature_control_default(const FeatureControl& control)
  {
    static const FeatureControlFields kDefaults;
    return feature_control_value(kDefaults, control);
  }

  bool
  feature_controls_equal(const FeatureControlFields& a,
                         const FeatureControlFields& b)
  {
    for (const FeatureControl& c : feature_controls())
      if (feature_control_value(a, c) != feature_control_value(b, c))
        return false;
    return true;
  }

  std::string
  retired_environment_error()
  {
    std::string msg;
    for (const FeatureControl& c : feature_controls())
      {
        // `replaces` lists environment names and flags; only the former
        // can be set in the environment.
        const std::string list(c.replaces);
        std::size_t start = 0;
        while (start < list.size())
          {
            std::size_t end = list.find(' ', start);
            if (end == std::string::npos) end = list.size();
            const std::string name = list.substr(start, end - start);
            start = end + 1;
            if (name.empty() || name[0] == '-') continue;
            if (std::getenv(name.c_str()))
              msg += "Error: the environment variable " + name +
                     " is no longer read; use the solver option " + c.name +
                     " instead (-o " + c.name + "=<value>).\n";
          }
      }
    for (const char* name : kRemovedEnvironment)
      if (std::getenv(name))
        msg += std::string("Error: the environment variable ") + name +
               " was removed and its value is fixed in the code; unset it.\n";
    return msg;
  }
} // namespace highs::bilevel::core
