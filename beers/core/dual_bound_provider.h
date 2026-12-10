// -----------------------------------------------------------------------------
/// @file
/// @brief  Generic dual-bound-provider interface for the strong-duality (SD)
///         bounding work: M(ll_row) -> an upper bound on the dual
///         multiplier of that follower row.
///
///         Family-specific computations (e.g. the gated-network structural
///         fingerprint's closed-form reachability bound) are implemented
///         behind this interface so the rest of the pipeline (the exact
///         strong-duality rows, KktReformulation::enable_sd_exact_mode)
///         never names a specific family -- it only asks the oracle
///         (lambda_bound_oracle.hpp). Adding a new source means adding a
///         DualBoundProvider implementation and registering it
///         (KktReformulation::register_dual_bound_sources), not touching
///         the consuming code. Names describe the BOUNDING MECHANISM
///         (reachability), never a specific benchmark family.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef BEERS_DUAL_BOUND_PROVIDER_H
#define BEERS_DUAL_BOUND_PROVIDER_H 1

#include <memory>
#include <vector>

#include <beers/core/gated_network_structure.h>
#include <beers/data/instance_data.h>

namespace beers
{
  namespace core
  {
    // -----------------------------------------------------------------------
    // Interface: M(ll_row) -> an upper bound on the dual of that follower
    // row that SOME optimal follower dual meets at every leader point of
    // the source's scope (representative-valid, or stronger).  M() < 0
    // means "no bound for this row".  certified() == false means the source
    // has no bound for this instance at all -- callers must never use M()
    // then: an invalid M would cut off bilevel-feasible points silently.
    //
    // A source brings its OWN preconditions: certified() answers them, and
    // no consumer re-checks a source's structure.  The one precondition a
    // consumer has to supply is the scope:
    //   needs_binary_linking() == false: the bound is stated for every
    //     leader point of the box, so it may be committed to the dual
    //     column of any model (the closed form).
    //   needs_binary_linking() == true: the bound is stated and audited
    //     only for models whose linking leader columns are binary -- the
    //     class of the exact strong-duality rows.  The oracle hands it out
    //     only to a consumer that declares this (LambdaBoundOracle).
    // -----------------------------------------------------------------------
    class DualBoundProvider
    {
    public:
      virtual ~DualBoundProvider() {}
      virtual bool certified() const = 0;
      virtual double M(int ll_row) const = 0;
      virtual bool needs_binary_linking() const { return false; }
    };

    // -------------------------------------------------------------------
    // The reachability bound of the gated-network structural fingerprint
    // (gated_network::detect): M_v = W(R(v)), the weight of the forward-
    // reachable set of node v over the directed arc graph, on the capacity
    // row of v -- see gated_network::reachability_bounds for the closed-form
    // computation and docs/sd_capacity_bound.md ("The reachability bound is
    // a seed that survives C1.d") for the proof.  Certified iff the strict
    // fingerprint matched (Consensus::ok): the proof changes node columns
    // only, and a follower row outside the network holds no node column
    // (detect), so the network need not be the whole lower level.  No LPs.
    //
    // needs_binary_linking(): the bound is one of several representative
    // bounds on the same model, and their joint validity is proven for the
    // class of the exact strong-duality rows (#182).  Its use on a pair
    // model with a continuous leader is not audited.
    // -------------------------------------------------------------------
    class ReachabilityBoundProvider : public DualBoundProvider
    {
    public:
      explicit ReachabilityBoundProvider(const gated_network::Consensus& consensus);

      bool certified() const override { return ok_; }

      double M(int ll_row) const override;

      bool needs_binary_linking() const override { return true; }

    private:
      bool ok_;
      std::vector<double> M_by_row_;   // per LL row index, -1 if not a cap row
    };

    // The capacity bound h_v <= w_v + phi(y) max(outdeg(v) / Lambda, 1) is
    // OPTIMALITY-valid only; it is applied lazily from the real incumbent by
    // HighsSdCapBoundCuts (docs/sd_capacity_bound.md).
  }  // namespace core
}  // namespace beers

#endif  // BEERS_DUAL_BOUND_PROVIDER_H
