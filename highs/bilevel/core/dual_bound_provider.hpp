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
///         kkt_reformulation.hpp, the HBS_SD_CUT wiring into the lazy SD
///         separator) never names a specific family -- it only asks
///         `provider->certified()` / `provider->M(v)`. Adding a new
///         structural family later means adding a new DualBoundProvider
///         implementation, not touching the consuming code. Names describe
///         the BOUNDING MECHANISM (reachability), never a specific benchmark
///         family.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef HIGHS_BILEVEL_DUAL_BOUND_PROVIDER_CCT
#define HIGHS_BILEVEL_DUAL_BOUND_PROVIDER_CCT 1

#include <memory>
#include <vector>

#include <bilevel/core/gated_network_structure.hpp>
#include <bilevel/data/instance_data.hpp>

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
      explicit ReachabilityBoundProvider(const gated_network::Consensus& consensus)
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

      bool certified() const override { return ok_; }

      double M(int linking_row_v) const override
      {
        return (linking_row_v >= 0 &&
                linking_row_v < (int) M_by_row_.size() &&
                M_by_row_[linking_row_v] >= 0.0)
                   ? M_by_row_[linking_row_v]
                   : -1.0;  // no bound for this row (not a detected cap row)
      }

    private:
      bool ok_;
      std::vector<double> M_by_row_;   // per LL row index, -1 if not a cap row
    };

    // -------------------------------------------------------------------
    // Capacity-based bound, derived from the follower dual's FLOW structure
    // rather than from reachability. For every fixed leader assignment y
    // there is an optimal follower dual with
    //
    //     h_v <= w_v + phi(y) * max( outdeg(v) / Lambda , 1 )
    //
    // Derivation (four steps, each a one-line LP-duality fact):
    //   (i)   h_v and the a_v lower-bound dual occur only in a_v's
    //         stationarity row with opposite signs, so WLOG one of them is
    //         zero; when h_v > 0 that row gives h_v <= w_v + out_v (w_v is
    //         the FOLLOWER OBJECTIVE WEIGHT and the row's rhs -- hardcoding
    //         1 here under-estimates M_v whenever some w_v > 1, which cuts
    //         off bilevel-feasible points), where
    //         out_v is the total dual weight on arcs LEAVING v;
    //   (ii)  each leaving arc's dual q_vw is at most in_w, the dual weight
    //         entering w;
    //   (iii) w's own gate-column stationarity gives in_w <= p + t_w, with
    //         p the follower-budget-row dual and t_w the x_w <= 1 bound dual;
    //   (iv)  at optimality Lambda*p + sum_j t_j <= phi(y), and maximising
    //         outdeg(v)*p + sum over the out-neighbourhood of t under that
    //         budget yields phi(y)*max(outdeg(v)/Lambda, 1).
    //
    // WHY THIS MATTERS. The SD block is neutralisable at the root exactly
    // when the leader can buy off every McCormick term inside its budget:
    // concealing one unit of h_v costs 1/M_v of leader budget, so the whole
    // block is VACUOUS iff sum_v 1/M_v <= Phi. With M_v = W(R(v)) -- which
    // on these (symmetric) graphs is the whole connected component -- that
    // sum measures 2.000 against Phi = 3 on rndgraph-80_3-3-3_001: the
    // McCormick block contributes literally nothing, which is why the dual
    // bound there does not move even at 16k nodes. The capacity bound takes
    // the same sum to 5.414 > 3, so the root row bites.
    //
    // OPTIMALITY-VALID, NOT GLOBALLY VALID. phi(y) is not known while the
    // model is being built, so an incumbent objective Z is substituted. The
    // bound then holds at every y with phi(y) <= Z -- in particular at every
    // optimal y, since phi(y*) = OPT <= Z -- so at least one optimum is
    // retained, which is what the SD row needs. Assignments with phi(y) > Z
    // may be cut, and that is exactly the intent (they are worse than the
    // incumbent). Consequences the caller MUST respect:
    //   * pass a VALID upper bound on the optimum (a real incumbent value),
    //     never a heuristic guess that might undershoot;
    //   * when the incumbent improves, ADD a further, stronger McCormick row
    //     -- never mutate the row already installed, whose validity is tied
    //     to the Z it was built with.
    // Validated in check/bilevel/TestSdBound.cpp (HBS_SDTEST_CAPBOUND=1),
    // which asserts the cutoff-free per-sample form using each sample's own
    // phi; mutation-checked via HBS_SDTEST_CAPSCALE (0.9x already fails).
    // -------------------------------------------------------------------
    class CapacityBoundProvider : public DualBoundProvider
    {
    public:
      CapacityBoundProvider(const gated_network::Consensus& consensus,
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
            // Tighten-only against the reachability bound: that one is
            // globally valid, so keeping the min never loosens anything.
            M_by_row_[r] = std::min(reach[v], cap);
          }
      }

      bool certified() const override { return ok_; }

      double M(int linking_row_v) const override
      {
        return (linking_row_v >= 0 &&
                linking_row_v < (int) M_by_row_.size() &&
                M_by_row_[linking_row_v] >= 0.0)
                   ? M_by_row_[linking_row_v]
                   : -1.0;
      }

    private:
      bool ok_;
      std::vector<double> M_by_row_;
    };

    // -------------------------------------------------------------------
    // Uncertified fallback for any instance not matching a recognized
    // structural fingerprint. certified() is always false; M() is never
    // meant to be called (callers gate on certified() first) and returns
    // a sentinel if misused. An unrecognized structure gets no persistent
    // SD row / no leader-branching-first / no dropped complementarity --
    // the existing machinery (complementarity branching, the lazy SD
    // separator's own OBBT refinement) stays fully in charge.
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
    inline std::unique_ptr<DualBoundProvider>
    select_reachability_provider(const gated_network::Consensus& consensus)
    {
      if (consensus.ok)
        return std::make_unique<ReachabilityBoundProvider>(consensus);
      return std::make_unique<UncertifiedProvider>();
    }

    // Same selector, but preferring the capacity bound when a valid
    // incumbent objective is available (HBS_SD_CAPBOUND). Falls back to the
    // globally-valid reachability bound when no incumbent is known, so the
    // caller never has to special-case "no primal yet".
    inline std::unique_ptr<DualBoundProvider>
    select_capacity_provider(const gated_network::Consensus& consensus,
                             double incumbent_Z)
    {
      if (!consensus.ok)
        return std::make_unique<UncertifiedProvider>();
      if (incumbent_Z >= 0.0 && incumbent_Z < 1e30)
        return std::make_unique<CapacityBoundProvider>(consensus, incumbent_Z);
      return std::make_unique<ReachabilityBoundProvider>(consensus);
    }

  }  // namespace core
}  // namespace highs::bilevel

#endif  // HIGHS_BILEVEL_DUAL_BOUND_PROVIDER_CCT
