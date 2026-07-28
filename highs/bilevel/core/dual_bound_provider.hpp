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
///         the BOUNDING MECHANISM (reachability, LP-solved), never a
///         specific benchmark family.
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
            M_ = gated_network::reachability_bounds(consensus);
            // node v's bound applies to its cap row (S.node_cap_row[v]);
            // index M_by_row_ by the LL row index directly so callers can
            // look up M(row) without needing the node/Consensus mapping.
            int max_row = -1;
            for (int r : consensus.node_cap_row) max_row = std::max(max_row, r);
            M_by_row_.assign(max_row + 1, -1.0);
            for (std::size_t v = 0; v < consensus.node_cap_row.size(); ++v)
              {
                const int r = consensus.node_cap_row[v];
                if (r >= 0) M_by_row_[r] = M_[v];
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
      std::vector<int> M_;             // per node, from reachability_bounds
      std::vector<double> M_by_row_;   // per LL row index, -1 if not a cap row
    };

    // -------------------------------------------------------------------
    // Generic LP-solved provider: M_v obtained by solving max h_v over the
    // dual-feasibility polytope (one small LP per row), rather than a
    // family-specific closed form. Valid for ANY structural family -- no
    // assumption about graphs/cliques/knapsacks, only that the row's dual
    // multiplier is itself LP-bounded. The caller (KktReformulation, which
    // owns the LP-solving machinery) computes M_by_row eagerly and passes
    // it in; certified() is a single GLOBAL flag, true only if EVERY row
    // the caller attempted came back finite -- if even one row's LP is
    // unbounded, the caller passes ok=false rather than a partial map, so
    // this mode is all-or-nothing per instance, matching how
    // ReachabilityBoundProvider already behaves in practice (once its
    // Consensus::ok fires, every cap-row node gets a finite bound by
    // construction). Partial certification was considered and rejected:
    // dropping complementarity registration happens once, globally, for
    // the whole instance, so a node left without a floor contribution
    // would lose complementarity's pin on it with nothing to replace it --
    // worse than not entering this mode at all.
    // -------------------------------------------------------------------
    class LPBoundProvider : public DualBoundProvider
    {
    public:
      explicit LPBoundProvider(std::vector<double> M_by_row, bool ok)
        : ok_(ok), M_by_row_(std::move(M_by_row)) {}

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

    // Select the right provider for the gated-network structural
    // fingerprint alone: the reachability provider if the strict fingerprint
    // matches, else the uncertified fallback. Used directly by
    // KktReformulation wherever only the gated-network path applies (e.g.
    // HBS_SD_CUT's existing wiring); the full dispatch across ALL known
    // structural families (gated-network, then conflict-graph via a
    // generic LP-solved bound) lives in
    // KktReformulation::select_dual_bound_provider(), since the LP-solved
    // path needs the model-solving machinery (sep_dual_model_/
    // optimize_over) that only KktReformulation owns.
    inline std::unique_ptr<DualBoundProvider>
    select_reachability_provider(const gated_network::Consensus& consensus)
    {
      if (consensus.ok)
        return std::make_unique<ReachabilityBoundProvider>(consensus);
      return std::make_unique<UncertifiedProvider>();
    }

  }  // namespace core
}  // namespace highs::bilevel

#endif  // HIGHS_BILEVEL_DUAL_BOUND_PROVIDER_CCT
