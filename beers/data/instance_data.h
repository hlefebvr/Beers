// -----------------------------------------------------------------------------
/// @file
/// @brief  General instance data struct for a MIQP-QP bilevel problem.
///
/// @author  Martin Schmidt
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef UTIL_INSTANCE_DATA_H
#define UTIL_INSTANCE_DATA_H 1

// ----------------------------------------------------------------------------
// includes
// ----------------------------------------------------------------------------

#include <vector>

#include <beers/data/env_flag.hpp>
#include <beers/data/sparse_matrix.hpp>
#include <beers/data/sparse_vector.hpp>
#include <beers/data/variable_vector.hpp>
#include "beers/data/default_exception.hpp"

#include <string>
#include <sstream>
#include <iostream>
#include <set>
#include <map>
#include <cmath>
#include <cstdlib>

// ----------------------------------------------------------------------------
// class definitions
// ----------------------------------------------------------------------------

namespace beers
{
  namespace util
  {

    /// The refusal of a quadratic objective: Beers solves linear bilevel
    /// problems, and the instance loader and the PADM blocks stop with
    /// this message on quadratic data.
    constexpr const char* kQuadraticObjectiveRefusal =
      "the instance has a quadratic objective, and Beers solves linear "
      "bilevel problems only";

    /**
     * @brief  Instance data struct for MIQP-QP bilevel problems.
     *         It holds all data for problems of the form:
     *         min  0.5 x^T H_u x + c_u^T x + 0.5 y^T G_u y + d_u^T y
     *         s.t. Ax + By >= a
     *              min  0.5 x^T H_l x + c_l^T x + 0.5 y^T G_l y + d_l^T y
     *              s.t. Cx + Dy <= b
     *
     */
        class InstanceData
    {
      /** @name  Type definitions. */
      //@{
      using Real      = double;
      using Dimension = int;
      using Count     = int;
      using Index     = Dimension;

      using IndexVector = std::vector<Index>;
      using RealVector  = std::vector<Real>;
      using CharVector  = std::vector<char>;

      using SparseMatrix   = beers::util::SparseMatrix;
      using SparseVector   = beers::util::SparseVector;
      using VariableVector = beers::util::VariableVector;
      //@}

    public:

      /** @name:  Matrices, vectors and sizes, that are needed in any case. */
      //@{
      /// upper level objective
      SparseMatrix Hu;
      SparseVector cu;
      SparseMatrix Gu;
      SparseVector du;
      // Leader objective CONSTANT (HighsLp::offset_ of the .mps, already
      // multiplied by the leader's sense the same way cu/du are).  The MPS
      // objective row's RHS entry lands here; dropping it shifts the reported
      // optimum by exactly this value.  The follower has no constant: the .aux
      // file carries coefficients only.
      Real ul_obj_const = Real(0);
      /// upper level constraints
      SparseMatrix A;
      SparseMatrix B;
      SparseVector a;
      /// lower level objective
      SparseMatrix Hl;
      SparseVector cl;
      SparseMatrix Gl;
      SparseVector dl;
      /// The follower objective's sense in the instance file (+1 minimize,
      /// -1 maximize); dl is stored in MAXIMIZE convention, dl = -sense * c.
      int ll_obj_sense = 1;
      /// lower level constraints
      SparseMatrix C;
      SparseMatrix D;
      SparseVector b;
      /// other stuff regarding constraints and variables
      CharVector constraint_sense; //< this holds all constraint senses
      VariableVector primal_vars;  //< this holds variable bounds etc.
      /// some problem sizes
      //
      // NB: every scalar below carries an in-class initialiser -- this
      // class has no constructor and the loader fills a stack-allocated
      // instance partly by ACCUMULATION (`+= 1`), so an uninitialised
      // counter would be indeterminate.  (full story: docs/internal/misc.md)
      Dimension num_primal_vars = 0;
      Dimension ul_num_primal_vars = 0;
      Dimension ll_num_primal_vars = 0;
      Dimension num_primal_constraints = 0;
      Dimension ul_num_primal_constraints = 0;
      Dimension ll_num_primal_constraints = 0;
      /// some vectors for convenience to track bounds
      IndexVector linking_vars_idxs;
      IndexVector ll_var_with_lb_idxs;
      IndexVector ll_var_with_ub_idxs;
      /// some more characteristic values;
      Dimension ul_num_integer_vars = 0;
      Dimension ul_num_binary_vars = 0;
      Dimension ll_num_integer_vars = 0;
      Dimension ll_num_binary_vars = 0;
      //@}


      /** @name: Accessor functions for optional convenience sizes, vectors etc. */
      //@{
      Dimension ll_num_var_with_lb = 0;
      Dimension ll_num_var_with_ub = 0;
      Dimension num_linking_variables = 0;

      /// The lower-level DUAL-BLOCK LAYOUT, shared by every consumer (the
      /// KKT model's dual columns, PADM's 2nd model, greedy's dual
      /// packaging, ll_presolve's scratch vectors, solution splitting):
      ///
      ///   [ row duals lambda_r            (ll_num_primal_constraints)
      ///   | lb-bound duals mu_lb          (ll_var_with_lb_idxs order)
      ///   | ub-bound duals mu_ub          (ll_var_with_ub_idxs order) ]
      ///
      /// These accessors are the ONE place that layout is written down;
      /// they return BLOCK-RELATIVE positions (add the consumer's base,
      /// e.g. first_dual_var_idx, for absolute column indices).  `pos` is
      /// the position inside ll_var_with_lb_idxs / ll_var_with_ub_idxs,
      /// NOT a variable index.
      Dimension num_ll_duals() const
      {
        return ll_num_primal_constraints + ll_num_var_with_lb +
               ll_num_var_with_ub;
      }
      Dimension lb_dual_pos(Dimension pos) const
      {
        return ll_num_primal_constraints + pos;
      }
      Dimension ub_dual_pos(Dimension pos) const
      {
        return ll_num_primal_constraints + ll_num_var_with_lb + pos;
      }
      //@}


      /**
       *  @brief  Pre-solve structure report: leader<->follower coupling stats
       *          and an implied-binary interdiction detector.
       *
       *  With UL constraints A x + B y >= a and LL constraints C x + D y <= b
       *  (x = leader, y = follower), B = follower vars in UL constraints and
       *  C = leader vars in LL constraints -- the two coupling directions.
       *
       *  Implied-binary: under the zero-sum certificate conditions (B empty,
       *  C present, LL objective leader-free, du a positive multiple of dl)
       *  plus an integral leader polytope, the leader optimum sits at an
       *  integral vertex -- a continuous (-r lp-lp) leader is binary at
       *  optimum and the instance is a binary interdiction.
       *  (concavity derivation: docs/internal/misc.md)
       */
      /**
       *  @brief  Zero-sum ("implied-binary") interdiction certificate: leader
       *          enters the follower only via the RHS (C present, B empty),
       *          the LL objective has no leader term, and the leader
       *          objective on the follower (du) is a positive multiple of
       *          the follower objective (dl) -- see report_structure()'s
       *          docstring for the full derivation. Factored out of
       *          report_structure() (which only printed it) so it can also
       *          gate KktReformulation::enable_sd_exact_mode() (bilevel_sd_exact_row):
       *          dropping complementarity is only sound when the leader's
       *          own objective actually correlates with minimizing the
       *          follower's value, which is exactly this certificate --
       *          the inter-fire structural fingerprint alone (LL rows only)
       *          says nothing about the leader's objective and does not
       *          imply it.
       */
      struct ZeroSumCertificate
      {
        bool ul_pure_leader   = false;
        bool has_coupling     = false;
        bool ll_obj_no_leader = false;
        bool zero_sum         = false;
        bool ok               = false;  // AND of the four conditions above
        // The proportionality constant in du = ratio * dl, i.e.
        // leader objective = ratio * phi(y) on the follower columns. Only
        // meaningful when zero_sum; consumers that need to convert a LEADER
        // objective value back into a follower value phi must divide by it.
        Real ratio            = Real(0);
      };

      ZeroSumCertificate
      zero_sum_interdiction_certificate() const;

      // ul_relaxed / ll_relaxed: whether that level's integrality is dropped in
      // the single-level reformulation actually solved (LP-LP relaxes both;
      // MIP-LP keeps the upper level integer, relaxes the lower level).
      // budget_polytope_integral: whether the CALLER separately confirmed the
      // leader's own budget row has the box+cardinality shape needed for the
      // "leader optimum is at an integral vertex" claim below (this class
      // only checks the zero-sum/coupling condition -- see the comment on
      // that print for why the two are different and both required).
      void
      report_dimensions(bool ul_relaxed, bool ll_relaxed) const;

      void
      report_structure(bool ul_relaxed, bool ll_relaxed,
                        bool budget_polytope_integral = false) const;

    }; // class InstanceData

  } // namespace util
} // namespace beers
#endif // UTIL_INSTANCE_DATA_H

// Local Variables:
// mode:C++
// End:
