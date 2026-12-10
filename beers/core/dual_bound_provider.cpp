// -----------------------------------------------------------------------------
/// @file
/// @brief  Out-of-line bodies for the dual-bound provider hierarchy (see
///         dual_bound_provider.h): the Reachability provider constructor and
///         M() override.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <beers/core/dual_bound_provider.h>

namespace beers
{
  namespace core
  {
ReachabilityBoundProvider::ReachabilityBoundProvider(const gated_network::Consensus& consensus)
        : ok_(consensus.ok)
      {
        if (ok_)
          {
            const std::vector<double> M = gated_network::reachability_bounds(consensus);
            // node v's bound applies to its cap row (S.node_cap_row[v]);
            // index M_by_row_ by the LL row index directly so callers can
            // look up M(row) without needing the node/Consensus mapping.
            int max_row = -1;
            for (int r : consensus.node_cap_row) max_row = std::max(max_row, r);
            M_by_row_.assign(max_row + 1, -1.0);
            for (std::size_t v = 0; v < consensus.node_cap_row.size(); ++v)
              {
                const int r = consensus.node_cap_row[v];
                if (r >= 0) M_by_row_[r] = M[v];
              }
          }
      }

double
ReachabilityBoundProvider::M(int ll_row) const
      {
        return (ll_row >= 0 &&
                ll_row < (int) M_by_row_.size() &&
                M_by_row_[ll_row] >= 0.0)
                   ? M_by_row_[ll_row]
                   : -1.0;  // no bound for this row (not a detected cap row)
      }

  } // namespace core
} // namespace beers
