// -----------------------------------------------------------------------------
/// @file
/// @brief  The follower-dual FACTS TABLE: per lower-level dual column (lambda
///         per LL row, then mu_lb, then mu_ub -- the layout of
///         InstanceData::num_ll_duals / lb_dual_pos / ub_dual_pos), the box
///         the bilevel presolve has certified for it, which mechanism set the
///         upper bound, and how strong a claim that upper bound is.
///
///         WHY A TABLE AND NOT A MODEL MUTATION.  Everything recorded here is
///         a fact about the BILEVEL INSTANCE (the follower LP's structure),
///         derived before the reformulation exists: LL presolve's dual-side
///         zero pins (C1), the closed form (lambda_bound_derivation.h) and
///         the C1.d dominated-bound pins.  (The stationarity interval FBBT,
///         C3, used to be one more writer; it is a model presolve and now
///         lives in HPresolve::complementarityBoundTighten.)
///         ModelBuilder::dual_lower_level creates the dual columns WITH these
///         bounds, so the KKT model is never "built, then presolved" by the
///         front end -- presolving the reformulated model is HPresolve's job.
///
///         FILL ORDER is owned by KktReformulation::derive_dual_facts, which
///         states the two ordering invariants (everything before pair
///         registration; C1.d last among the witness-pinning writers).  Each
///         writer is ONE call there, so a source can be dropped (or moved
///         into HPresolve) by deleting one line.
///
///         Index space: LOCAL dual ids k in [0, data.num_ll_duals()), i.e.
///         offsets from first_dual_var_idx.  Bounds are stored exactly as
///         HiGHS stores them (hgs_infinity() for an absent bound), so the
///         model built from the table is bit-identical to the old
///         build-then-write sequence.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef HIGHS_BILEVEL_DUAL_COLUMN_FACTS_HPP
#define HIGHS_BILEVEL_DUAL_COLUMN_FACTS_HPP 1

#include <vector>

#include <bilevel/data/pbc.hpp>
#include <bilevel/data/highs_model_ops.h>
#include <bilevel/data/instance_data.h>

namespace highs::bilevel
{
  namespace util
  {

    struct DualColumnFacts
    {
      using Real  = double;
      using Index = int;

      // How strong a claim the committed UPPER bound is.  (Every lower bound
      // in the table is a sign constraint or a C1.e zero pin, both globally
      // valid, so the lower bound carries no class of its own.)
      //  kGlobal          holds at EVERY KKT dual of the follower (sign
      //                   constraints, C1 zero pins)
      //  kRepresentative  only "SOME optimal dual satisfies it" (the closed
      //                   form).  C1.d's dual shift must be shown to fit
      //                   inside such a bound (LLPresolve::apply_dominated).
      enum class Validity : char { kGlobal, kRepresentative };

      // Which writer set the current upper bound (the LAST one that
      // tightened it; a tie keeps the earlier writer, but see the validity
      // rule on mark_representative).
      enum class Source : char
      {
        kSign,           // the dual's sign constraint: nothing tightened it
        kDeadRow,        // C1.b dead row / C1.c elastic 0-pin
        kEmptyD,         // C1.e: D_p == 0, lambda := [0, 0] (lb too)
        kReleased,       // C1.b bound release: mu := 0
        kFixedOpposite,  // C1.a duality fixing: opposite-side mu := 0
        kClosedForm,     // lambda_bound_derivation.h, singleton rows
        kDominated,      // C1.d dominated bound: mu := 0
      };

      std::vector<Real>     lb, ub;
      std::vector<Validity> ub_validity;
      std::vector<Source>   ub_source;

      Index size() const { return (Index) ub.size(); }

      // The table before any presolve fact: the dual SIGN CONSTRAINTS of the
      // follower LP, read off data.constraint_sense AFTER LL presolve's sense
      // flips -- lambda_r >= 0 for a '<=' LL row, FREE for an '=' row, every
      // bound dual mu >= 0.  This is the one definition of the default dual
      // box; ModelBuilder's dual blocks (KKT and PADM-native) both read it.
      static DualColumnFacts
      sign_constraints(const InstanceData& data)
      {
        const Real  inf  = hgs_infinity();
        const Index n_ll = data.ll_num_primal_constraints;
        const Index n    = (Index) data.num_ll_duals();
        DualColumnFacts f;
        f.lb.assign(n, 0.0);
        f.ub.assign(n, inf);
        f.ub_validity.assign(n, Validity::kGlobal);
        f.ub_source.assign(n, Source::kSign);
        for (Index r = 0; r < n_ll; ++r)
          {
            const char sense =
              data.constraint_sense[data.ul_num_primal_constraints + r];
            if (sense == hgs_less_equal()) continue;
            ensure(sense == hgs_equal());
            f.lb[r] = -inf;
          }
        return f;
      }

      // Unconditional zero pin of the upper bound (the C1 / C1.d writers:
      // the certificate says the multiplier IS 0 at some/every KKT point,
      // so the value is 0 whatever was there before).
      void pin_ub_zero(Index k, Source s)
      {
        ub[k] = 0.0;
        ub_source[k] = s;
        ub_validity[k] = Validity::kGlobal;
      }

      // Tighten-only upper-bound commit; true when it tightened.
      bool tighten_ub(Index k, Real v, Source s, Validity c)
      {
        if (!(ub[k] > v)) return false;
        ub[k] = v;
        ub_source[k] = s;
        ub_validity[k] = c;
        return true;
      }

      // Downgrade the class of an upper bound that a representative-valid
      // source ATTAINS (or comes within its tolerance of) without strictly
      // beating it.  On a tie the conservative reading wins: the bound is
      // only as strong as the weakest claim that justifies its value, which
      // is what LLPresolve::witness_ub_representative_valid has always
      // decided for C1.d.  The source stays the earlier writer.
      void mark_representative(Index k)
      {
        ub_validity[k] = Validity::kRepresentative;
      }

      bool ub_representative(Index k) const
      {
        return k >= 0 && k < size() &&
               ub_validity[k] == Validity::kRepresentative;
      }
    };

  }  // namespace util
}  // namespace highs::bilevel

#endif  // HIGHS_BILEVEL_DUAL_COLUMN_FACTS_HPP
