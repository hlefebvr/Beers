// -----------------------------------------------------------------------------
/// @file
/// @brief  ONE place that answers "what is the tightest CERTIFIED upper bound
///         on lambda_r, valid over the whole branch-and-bound tree?".
///
///         The closed form (lambda_bound_derivation.hpp) and the structural
///         providers (dual_bound_provider.hpp) deliver the SAME CONTRACT --
///         "some optimal follower dual satisfies lambda_r <= M at every
///         leader point of the source's scope" -- so combining them is just
///         a min over the sources whose scope the consumer meets.
///
///         bilevel_derived_dual_bounds switches the closed form, for every
///         model alike: with it off the closed form is not registered, and
///         the exact strong-duality rows are built from the remaining boxes
///         or not at all.
///         (history + measurements: docs/lambda_bound_tightening.md)
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef BEERS_LAMBDA_BOUND_ORACLE_CCT
#define BEERS_LAMBDA_BOUND_ORACLE_CCT 1

#include <memory>
#include <utility>
#include <vector>

#include <beers/core/dual_bound_provider.h>
#include <beers/core/lambda_bound_derivation.h>

namespace beers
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
      // `col_eq_mark` (per GLOBAL primal column, optional) is
      // LLPresolve::eq_row_column_marks(): it lets the derivation tell a
      // column touched by an ORIGINAL equality from one touched only by a row
      // LL presolve flipped -- only the former has a genuinely free dual.
      // See lambda_bounds::derive().
      explicit ClosedFormLambdaProvider(
          const lambda_bounds::InstanceData& data,
          const std::vector<char>* col_eq_mark = nullptr)
        : res_(lambda_bounds::derive(data, col_eq_mark))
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
    // bound for the row AND whose scope the model meets, and returns -1
    // ("no bound") when none does.  Registration order is irrelevant (min
    // is commutative).
    //
    // SCOPE.  A source with needs_binary_linking() is consulted only after
    // assume_binary_linking(): the consumer states that the linking leader
    // columns of the model are binary.  The exact strong-duality builder
    // does that on a copy to evaluate its gate, and keeps the copy when the
    // rows are built, so every later reader sees the same boxes.
    //
    // TIGHTEN-ONLY BY CONSTRUCTION: the min over the sources is no looser
    // than any one of them.
    //
    // VALIDITY IS THE SOURCE'S CLAIM, NOT THIS CLASS'S: e.g. the reachability
    // bound holds at SOME optimal dual for every leader point
    // (gated_network_structure.hpp).  A consumer that needs a bound valid at
    // every bilevel-feasible point must qualify the sources itself; this
    // class only combines what it is given.
    //
    // THE MIN OF TWO REPRESENTATIVE SOURCES NEEDS A JOINT ARGUMENT: one
    // optimal dual must meet both.  The two registered today have one (the
    // reachability bound is the seed, the closed form only lowers duals
    // from it; #182, docs/sd_capacity_bound.md, "Joint validity of the
    // representative dual bounds").  A NEW source must bring its own joint
    // argument with every existing one before it is registered here.
    // -------------------------------------------------------------------
    class LambdaBoundOracle
    {
    public:
      void add(std::shared_ptr<const DualBoundProvider> p)
      {
        if (p && p->certified()) sources_.push_back(std::move(p));
      }

      void assume_binary_linking() { binary_linking_ = true; }

      // Tightest certified ub on lambda_ll_row, or -1 if no source has one.
      double ub(int ll_row) const
      {
        double best = -1.0;
        for (const auto& p : sources_)
          {
            if (p->needs_binary_linking() && !binary_linking_) continue;
            const double m = p->M(ll_row);
            if (m < 0.0) continue;
            if (best < 0.0 || m < best) best = m;
          }
        return best;
      }

    private:
      std::vector<std::shared_ptr<const DualBoundProvider>> sources_;
      bool binary_linking_ = false;
    };

  }  // namespace core
}  // namespace beers

#endif  // BEERS_LAMBDA_BOUND_ORACLE_CCT
