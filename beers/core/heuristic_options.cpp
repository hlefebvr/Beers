// -----------------------------------------------------------------------------
/// @file
/// @brief  HeuristicOptions::resolve (see heuristic_options.h).
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <beers/core/heuristic_options.h>

namespace beers::core
{
HeuristicOptions
HeuristicOptions::resolve(const PadmRootOptions& padm,
                          const FeatureControlFields& features,
                          const Highs& model)
      {
        HeuristicOptions o;
        o.padm_root = padm;
        o.features = features;
        model.getOptionValue("mip_feasibility_tolerance", o.feasibility_tol);
        model.getOptionValue("mip_rel_gap", o.rel_gap);
        model.getOptionValue("mip_abs_gap", o.abs_gap);
        double inf = kHighsInf;
        if (model.getOptionValue("infinite_bound", inf)
            != HighsStatus::kOk || !(inf > 0.0))
          inf = kHighsInf;
        o.value_limit = inf;
        return o;
      }

} // namespace beers::core
