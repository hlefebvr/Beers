#ifndef LP_DATA_HIGHS_GLOBAL_CUT_MENU_H_
#define LP_DATA_HIGHS_GLOBAL_CUT_MENU_H_

#include <memory>
#include <string>
#include <vector>
#include "lp_data/HighsLp.h"

// Caller-certified GLOBAL >= rows in the registration model's column space.
// This object is intentionally NOT stored in HighsLp or HighsOptions: a model
// copy/passModel, probe clone, and heuristic sub-MIP must not inherit it.
struct HighsGlobalCutMenuRow {
  std::vector<HighsInt> index;
  std::vector<double> value;
  double lower = 0.0;
  int family = 0;  // diagnostics only: 0 unit, 1 rank, 2 slack
};
struct HighsGlobalCutMenuRegistration {
  // Immutable proof-domain snapshot. Later appended rows/tighter bounds are
  // allowed; changed coefficients, removed rows/columns/pairs, relaxed
  // bounds or changed SD/capacity/floor premises refuse consumption.
  // The objective snapshot is conservatively preserved too, since a
  // generic row may depend on an objective-based annotated premise.
  HighsLp snapshot;
  std::vector<HighsGlobalCutMenuRow> rows;
};

bool highsMakeGlobalCutMenu(const HighsLp& lp,
                           const std::vector<HighsGlobalCutMenuRow>& rows,
                           std::shared_ptr<const HighsGlobalCutMenuRegistration>& result,
                           std::string& reason);
bool highsGlobalCutMenuSnapshotMatches(const HighsGlobalCutMenuRegistration& menu,
                                       const HighsLp& lp, std::string& reason);
#endif
