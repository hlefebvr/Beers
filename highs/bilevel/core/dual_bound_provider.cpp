// -----------------------------------------------------------------------------
/// @file
/// @brief  Out-of-line bodies for the dual-bound provider hierarchy (see
///         dual_bound_provider.h): the Reachability/Capacity provider
///         constructors and M() overrides, and the two select_*_provider
///         factories.  The class declarations and UncertifiedProvider stay in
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

CapacityBoundProvider::CapacityBoundProvider(const gated_network::Consensus& consensus,
                            double incumbent_Z)
        : ok_(consensus.ok && incumbent_Z >= 0.0 &&
              incumbent_Z < 1e30)
      {
        if (!ok_) return;

        // Lambda: the follower's own budget row rhs, already floored into
        // the Consensus by detect(). A non-positive value would make the
        // outdeg/Lambda ratio meaningless, so fall back to the reachability
        // bound alone in that case.
        const double Lambda =
          (consensus.budget > 0) ? double(consensus.budget) : 1.0;

        const std::vector<double> reach =
          gated_network::reachability_bounds(consensus);

        int max_row = -1;
        for (int r : consensus.node_cap_row) max_row = std::max(max_row, r);
        M_by_row_.assign(max_row + 1, -1.0);

        for (std::size_t v = 0; v < consensus.node_cap_row.size(); ++v)
          {
            const int r = consensus.node_cap_row[v];
            if (r < 0) continue;

            // outdeg(v): neighbours w reachable from v by an arc v -> w,
            // using the same head/tail convention as reachability_bounds().
            int outdeg = 0;
            for (const auto& nb : consensus.adj[v])
              {
                const int w = nb.first;
                const gated_network::Consensus::Edge& e =
                  consensus.edges[nb.second];
                const bool arc_into_w = (w == e.u) ? e.into_u : e.into_v;
                if (arc_into_w) ++outdeg;
              }

            const double w_v =
              (v < consensus.node_w.size()) ? consensus.node_w[v] : 1.0;
            const double cap =
              w_v + incumbent_Z * std::max(double(outdeg) / Lambda, 1.0);
            // Tighten-only against the reachability bound: keeping the min
            // never loosens anything.  NB "globally valid" would be the wrong
            // word for reachability -- gated_network_structure.hpp states it
            // as a bound "at SOME optimal dual solution, for every y in the
            // tree".  What separates the two is the CONDITION: reachability
            // holds at every leader assignment, the capacity bound only where
            // phi(y) <= Z.  (why that distinction is load-bearing for C1.d:
            // ll_presolve.hpp, apply_dominated)
            M_by_row_[r] = std::min(reach[v], cap);
          }
      }

double
CapacityBoundProvider::M(int linking_row_v) const
      {
        return (linking_row_v >= 0 &&
                linking_row_v < (int) M_by_row_.size() &&
                M_by_row_[linking_row_v] >= 0.0)
                   ? M_by_row_[linking_row_v]
                   : -1.0;
      }

std::unique_ptr<DualBoundProvider>
select_reachability_provider(const gated_network::Consensus& consensus)
    {
      if (consensus.ok)
        return std::make_unique<ReachabilityBoundProvider>(consensus);
      return std::make_unique<UncertifiedProvider>();
    }

std::unique_ptr<DualBoundProvider>
select_capacity_provider(const gated_network::Consensus& consensus,
                             double incumbent_Z)
    {
      if (!consensus.ok)
        return std::make_unique<UncertifiedProvider>();
      if (incumbent_Z >= 0.0 && incumbent_Z < 1e30)
        return std::make_unique<CapacityBoundProvider>(consensus, incumbent_Z);
      return std::make_unique<ReachabilityBoundProvider>(consensus);
    }

  } // namespace core
} // namespace highs::bilevel
