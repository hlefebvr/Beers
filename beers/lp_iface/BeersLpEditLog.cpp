// The engine edits of an edit log (see BeersLpEditLog.h)
// Available under the MIT License; see LICENSE.
#include "beers/lp_iface/BeersLpEditLog.h"

#include "beers/lp/DualSimplex.h"

void editsFromLog(const DirtySet& dirty, const bool with_costs,
                  const double* col_cost, beers::lp::Edits& edits) {
  for (LpIndex j : dirty.list(0))
    edits.cols.push_back(
        {j, edits.colLower[size_t(j)], edits.colUpper[size_t(j)]});
  for (LpIndex i : dirty.list(1))
    edits.rows.push_back(
        {i, edits.rowLower[size_t(i)], edits.rowUpper[size_t(i)]});
  if (!with_costs) return;
  for (LpIndex j : dirty.list(2))
    edits.costs.push_back({j, col_cost[size_t(j)]});
}
