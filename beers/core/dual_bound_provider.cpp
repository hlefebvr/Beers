// -----------------------------------------------------------------------------
/// @file
/// @brief  Out-of-line bodies for the dual-bound provider hierarchy (see
///         dual_bound_provider.h): the Reachability provider constructor and
///         M() override, and the select_reachability_provider factory.  The class declarations and UncertifiedProvider stay in
///         the header.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <bilevel/core/dual_bound_provider.h>

namespace highs::bilevel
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
ReachabilityBoundProvider::M(int linking_row_v) const
      {
        return (linking_row_v >= 0 &&
                linking_row_v < (int) M_by_row_.size() &&
                M_by_row_[linking_row_v] >= 0.0)
                   ? M_by_row_[linking_row_v]
                   : -1.0;  // no bound for this row (not a detected cap row)
      }

std::unique_ptr<DualBoundProvider>
select_reachability_provider(const gated_network::Consensus& consensus)
    {
      if (consensus.ok)
        return std::make_unique<ReachabilityBoundProvider>(consensus);
      return std::make_unique<UncertifiedProvider>();
    }

  } // namespace core
} // namespace highs::bilevel
