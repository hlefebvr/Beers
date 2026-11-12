// -----------------------------------------------------------------------------
/// @file
/// @brief  Generic dual-bound-provider interface for the strong-duality (SD)
///         bounding work: M(linking_row_v) -> a valid upper bound on the
///         dual multiplier h_v of that row, for every leader assignment in
///         the tree.
///
///         Family-specific computations (e.g. the gated-network structural
///         fingerprint's closed-form reachability bound) are implemented
///         behind this interface so the rest of the pipeline (the SD row in
///         kkt_reformulation.hpp) never names a specific family -- it only
///         asks
///         `provider->certified()` / `provider->M(v)`. Adding a new
///         structural family later means adding a new DualBoundProvider
///         implementation, not touching the consuming code. Names describe
///         the BOUNDING MECHANISM (reachability), never a specific benchmark
///         family.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef HIGHS_BILEVEL_DUAL_BOUND_PROVIDER_H
#define HIGHS_BILEVEL_DUAL_BOUND_PROVIDER_H 1

#include <memory>
#include <vector>

#include <bilevel/core/gated_network_structure.h>
#include <bilevel/data/instance_data.h>

namespace highs::bilevel
{
  namespace core
  {
    // -----------------------------------------------------------------------
    // Interface: M(linking_row_v) -> valid upper bound on h_v (the dual of
    // that linking/cap row), for every leader assignment in the branching
    // tree. certified() == false means no such bound is available for this
    // instance -- callers must never call M() in that case, and must never
    // prune or add a persistent row based on an uncertified bound (an
    // invalid M would cut off bilevel-feasible points silently).
    // -----------------------------------------------------------------------
    class DualBoundProvider
    {
    public:
      virtual ~DualBoundProvider() {}
      virtual bool certified() const = 0;
      virtual double M(int linking_row_v) const = 0;
    };

    // -------------------------------------------------------------------
    // Closed-form provider for the gated-network structural fingerprint
    // (gated_network::detect): M_v = |R(v)|, the size of the forward-
    // reachable set of node v over the directed arc graph -- see
    // gated_network::reachability_bounds for the closed-form computation
    // and its validity proof. Certified iff the strict fingerprint matched
    // (Consensus::ok). No LPs -- free once the fingerprint matches.
    // -------------------------------------------------------------------
    class ReachabilityBoundProvider : public DualBoundProvider
    {
    public:
      explicit ReachabilityBoundProvider(const gated_network::Consensus& consensus);

      bool certified() const override { return ok_; }

      double M(int linking_row_v) const override;

    private:
      bool ok_;
      std::vector<double> M_by_row_;   // per LL row index, -1 if not a cap row
    };

    // -------------------------------------------------------------------
    // Uncertified fallback for any instance not matching a recognized
    // structural fingerprint. certified() is always false; M() is never
    // meant to be called (callers gate on certified() first) and returns
    // a sentinel if misused. An unrecognized structure gets no persistent
    // SD row / no leader-branching-first / no dropped complementarity --
    // the existing machinery (complementarity branching, the -R root
    // aggregation) stays fully in charge.
    // -------------------------------------------------------------------
    class UncertifiedProvider : public DualBoundProvider
    {
    public:
      bool certified() const override { return false; }
      double M(int) const override { return -1.0; }
    };

    // Select the provider for the gated-network structural fingerprint:
    // the reachability provider if the strict fingerprint matches, else the
    // uncertified fallback. gated-network is currently the only family with
    // a valid bound; adding another means adding a DualBoundProvider
    // implementation plus a selector, not touching add_exact_sd_row().
    std::unique_ptr<DualBoundProvider>
    select_reachability_provider(const gated_network::Consensus& consensus);

    // The capacity bound h_v <= w_v + phi(y) max(outdeg(v) / Lambda, 1) is
    // OPTIMALITY-valid only; it is applied lazily from the real incumbent by
    // HighsSdCapBoundCuts (docs/sd_capacity_bound.md).  Its eager static
    // provider (HBS_SD_CAPBOUND=<Z>) was removed in R56.
  }  // namespace core
}  // namespace highs::bilevel

#endif  // HIGHS_BILEVEL_DUAL_BOUND_PROVIDER_H
