// -----------------------------------------------------------------------------
/// @file
/// @brief  ONE place that answers "what is the tightest CERTIFIED upper bound
///         on lambda_r, valid over the whole branch-and-bound tree?".
///
///         Before this header the two derivations lived apart: the closed form
///         (lambda_bound_derivation.hpp) returned a bespoke `Result{bound[]}`
///         and was consumed by derive_and_apply_lambda_bounds(); the structural
///         providers (dual_bound_provider.hpp) spoke `DualBoundProvider` and
///         were consumed only inside enable_sd_exact_mode(). They establish a
///         bound by different means but DELIVER THE SAME CONTRACT -- "some
///         optimal follower dual satisfies lambda_r <= M for every leader
///         assignment in the box" -- so they belong behind one interface, and
///         combining them is just a min.
///
///         MANDATORY vs DISCRETIONARY. HBS_LAMBDA_DERIVED governs a genuine
///         two-sided trade (see highs/bilevel/docs/lambda_bound_tightening.md:
///         on the 434-instance paired study, bounds ON solved 304 vs OFF 309),
///         so it is DISCRETIONARY -- but only where live complementarity pairs
///         exist. Where the structural certificate chain fires, sd_exact
///         binarizes the leader and McCormicks lambda*x with M as the big-M
///         COEFFICIENT: a looser M there is strictly worse and has no harm
///         channel, because add_complementarity_slacks() returns early on
///         sd_exact_mode_ and leaves compl_pairs_ empty. So on those instances
///         the closed form is MANDATORY and the flag must not suppress it.
///         KktReformulation::sd_exact_gates_pass() implements that override.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef HIGHS_BILEVEL_LAMBDA_BOUND_ORACLE_CCT
#define HIGHS_BILEVEL_LAMBDA_BOUND_ORACLE_CCT 1

#include <memory>
#include <utility>
#include <vector>

#include <bilevel/core/dual_bound_provider.hpp>
#include <bilevel/core/lambda_bound_derivation.hpp>

namespace highs::bilevel
{
  namespace core
  {
    // -------------------------------------------------------------------
    // The closed form as a DualBoundProvider. certified() is true as soon
    // as the rule fired on at least one row; M(r) is -1 on every row it
    // declined, which is exactly the interface's "no bound for this row"
    // sentinel, so no caller needs to know which mechanism produced a
    // number. Keeps the full Result around so the census counters can feed
    // the build-time report line.
    // -------------------------------------------------------------------
    class ClosedFormLambdaProvider : public DualBoundProvider
    {
    public:
      explicit ClosedFormLambdaProvider(
          const lambda_bounds::InstanceData& data)
        : res_(lambda_bounds::derive(data))
      {}

      bool certified() const override { return res_.derived > 0; }

      double M(int ll_row) const override
      {
        return (ll_row >= 0 && ll_row < (int) res_.bound.size())
                   ? res_.bound[ll_row]
                   : -1.0;
      }

      const lambda_bounds::Result& result() const { return res_; }

    private:
      lambda_bounds::Result res_;
    };

    // -------------------------------------------------------------------
    // The single entry point. Sources are registered as they become
    // certified; ub() takes the min over every source that certifies a
    // bound for the row, and returns -1 ("no bound") when none does.
    //
    // TIGHTEN-ONLY BY CONSTRUCTION: the min over the sources is no looser
    // than any one of them, so a caller that only ever lowers a column ub
    // can never loosen anything.
    //
    // VALIDITY IS THE SOURCE'S CLAIM, NOT THIS CLASS'S. Do not read the
    // above as "every registered bound is globally valid over the tree" --
    // CapacityBoundProvider is documented OPTIMALITY-VALID, NOT GLOBALLY
    // VALID (dual_bound_provider.hpp), and it registers here whenever
    // HBS_SD_CAPBOUND is set. A consumer that needs a bound valid at every
    // bilevel-feasible point (not merely at some optimal one) must qualify
    // the sources itself; this class only combines what it is given.
    // Registration order is irrelevant (min is commutative), which is what
    // lets the closed form register during build_model() and a structural
    // provider register later inside enable_sd_exact_mode() without any
    // ordering contract between them.
    // -------------------------------------------------------------------
    class LambdaBoundOracle
    {
    public:
      void add(std::shared_ptr<const DualBoundProvider> p)
      {
        if (p && p->certified()) sources_.push_back(std::move(p));
      }

      // Tightest certified ub on lambda_ll_row, or -1 if no source has one.
      double ub(int ll_row) const
      {
        double best = -1.0;
        for (const auto& p : sources_)
          {
            const double m = p->M(ll_row);
            if (m < 0.0) continue;
            if (best < 0.0 || m < best) best = m;
          }
        return best;
      }

      bool empty() const { return sources_.empty(); }

    private:
      std::vector<std::shared_ptr<const DualBoundProvider>> sources_;
    };

  }  // namespace core
}  // namespace highs::bilevel

#endif  // HIGHS_BILEVEL_LAMBDA_BOUND_ORACLE_CCT
