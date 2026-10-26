#ifndef MIP_HIGHS_GLOBAL_CUT_MENU_H_
#define MIP_HIGHS_GLOBAL_CUT_MENU_H_

#include "lp_data/HighsGlobalCutMenu.h"
#include "mip/HighsSeparator.h"
namespace presolve { class HighsPostsolveStack; }

struct HighsMappedGlobalCutMenu {
  std::vector<HighsGlobalCutMenuRow> rows;
  HighsInt generation = -1;
  HighsInt original_rows = 0;
  HighsInt refused_rows = 0;
  HighsInt identity_columns = 0;
  HighsInt refused_columns = 0;
  std::string reason;
};
// Serial only: affine-map replay mutates the postsolve stack's stream cursor.
// Every nonzero column must be a strict untransformed identity survivor.
bool highsMapGlobalCutMenu(const HighsGlobalCutMenuRegistration& menu,
                           const HighsLp& original, const HighsLp& reduced,
                           presolve::HighsPostsolveStack& stack,
                           double tiny, double large, HighsInt generation,
                           HighsMappedGlobalCutMenu& mapped);

class HighsGlobalCutMenuSeparator : public HighsSeparator {
 public:
  explicit HighsGlobalCutMenuSeparator(const HighsMipSolver& mip)
      : HighsSeparator(mip, "Separation: Global conic menu") {}
  void separateLpSolution(HighsLpRelaxation& lp, HighsLpAggregator&,
                         HighsTransformedLp&, HighsCutPool& pool) override;
};
#endif
