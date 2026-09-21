// -----------------------------------------------------------------------------
/// @file
/// @brief  General instance data struct for a MIQP-QP bilevel problem.
///
/// @author  Martin Schmidt
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef UTIL_INSTANCE_DATA_CCT
#define UTIL_INSTANCE_DATA_CCT 1

// ----------------------------------------------------------------------------
// includes
// ----------------------------------------------------------------------------

#include <vector>

#include <bilevel/data/env_flag.hpp>
#include <bilevel/data/log_layout.hpp>
#include <bilevel/data/sparse_matrix.hpp>
#include <bilevel/data/sparse_vector.hpp>
#include <bilevel/data/variable_vector.hpp>
#include "bilevel/data/default_exception.hpp"

#include <string>
#include <sstream>
#include <iomanip>
#include <iostream>
#include <set>
#include <map>
#include <cmath>
#include <cstdlib>

// ----------------------------------------------------------------------------
// class definitions
// ----------------------------------------------------------------------------

namespace highs::bilevel
{
  namespace util
  {

    /**
     * @brief  Instance data struct for MIQP-QP bilevel problems.
     *         It holds all data for problems of the form:
     *         min  0.5 x^T H_u x + c_u^T x + 0.5 y^T G_u y + d_u^T y
     *         s.t. Ax + By >= a
     *              min  0.5 x^T H_l x + c_l^T x + 0.5 y^T G_l y + d_l^T y
     *              s.t. Cx + Dy <= b
     *
     */
    template<typename T_Real, typename T_Dimension, typename T_Count>
    class InstanceData
    {
      /** @name  Type definitions. */
      //@{
      using Real      = T_Real;
      using Dimension = T_Dimension;
      using Count     = T_Count;
      using Index     = Dimension;

      using IndexVector = std::vector<Index>;
      using RealVector  = std::vector<Real>;
      using CharVector  = std::vector<char>;

      using SparseMatrix   = highs::bilevel::util::SparseMatrix<Real, Dimension, Count>;
      using SparseVector   = highs::bilevel::util::SparseVector<Real, Dimension, Count>;
      using VariableVector = highs::bilevel::util::VariableVector<Real, Dimension, Count>;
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
      // counter would be indeterminate.  (full story: docs/misc.md)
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
       *  (concavity derivation: docs/misc.md)
       */
      /**
       *  @brief  Zero-sum ("implied-binary") interdiction certificate: leader
       *          enters the follower only via the RHS (C present, B empty),
       *          the LL objective has no leader term, and the leader
       *          objective on the follower (du) is a positive multiple of
       *          the follower objective (dl) -- see report_structure()'s
       *          docstring for the full derivation. Factored out of
       *          report_structure() (which only printed it) so it can also
       *          gate KktReformulation::enable_sd_exact_mode() (HBS_SD_EXACT):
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
      zero_sum_interdiction_certificate() const
      {
        ZeroSumCertificate cert;
        // Quadratic objective blocks void everything below: "leader
        // objective = ratio * phi on the follower columns" is a claim
        // about LINEAR objectives, and the concave-vertex argument the
        // consumers build on it (enable_sd_exact_mode's dropped
        // complementarity, report_structure's integral-vertex line) needs
        // the leader objective linear in the leader vars. Before this
        // guard a QUADOBJ instance fired the certificate and then crashed
        // in the resulting MIQP solve -- safe only by accident. Component
        // flags deliberately stay false: a report showing all legs green
        // with ok=no would only mislead.
        if (Hu.num_nonzeros() != 0 || Gu.num_nonzeros() != 0 ||
            Hl.num_nonzeros() != 0 || Gl.num_nonzeros() != 0)
          return cert;
        std::set<Index> leadvars;
        for (Count p = 0; p < A.num_nonzeros(); ++p) leadvars.insert(A.col(p));
        for (Count p = 0; p < C.num_nonzeros(); ++p) leadvars.insert(C.col(p));

        cert.ul_pure_leader = (B.num_nonzeros() == 0);
        cert.has_coupling   = (C.num_nonzeros() > 0);
        cert.ll_obj_no_leader = true;
        for (Count p = 0; p < dl.num_nonzeros(); ++p)
          if (leadvars.count(dl.index(p))) { cert.ll_obj_no_leader = false; break; }

        // zero-sum: leader objective on follower (du) is a positive multiple
        // of the follower objective (dl); with the leader minimizing and
        // follower maximizing, this means the leader minimizes the
        // follower's value.
        std::map<Index, Real> dlmap;
        for (Count p = 0; p < dl.num_nonzeros(); ++p) dlmap[dl.index(p)] = dl.value(p);
        cert.zero_sum = (du.num_nonzeros() > 0);
        Real ratio = Real(0); bool have_ratio = false;
        for (Count p = 0; cert.zero_sum && p < du.num_nonzeros(); ++p)
          {
            auto it = dlmap.find(du.index(p));
            if (it == dlmap.end() || it->second == Real(0)) { cert.zero_sum = false; break; }
            const Real r = du.value(p) / it->second;
            if (!have_ratio) { ratio = r; have_ratio = true; }
            else if (std::fabs(r - ratio) > Real(1e-9)) { cert.zero_sum = false; }
          }
        if (cert.zero_sum && ratio <= Real(0)) cert.zero_sum = false;
        if (cert.zero_sum) cert.ratio = ratio;
        // Support must match in BOTH directions -- "du = ratio*dl" is a claim
        // about vectors. The loop above only checks that every du entry has a
        // proportional dl entry, so a follower variable the FOLLOWER weights
        // but the leader's objective omits would pass while breaking
        // proportionality outright (there the leader is indifferent to part
        // of what the follower maximizes, which is not a zero-sum game).
        // This matters more than when it only drove a printed line: the
        // certificate now gates enable_sd_exact_mode().
        if (cert.zero_sum)
          {
            std::set<Index> du_support;
            for (Count p = 0; p < du.num_nonzeros(); ++p)
              if (du.value(p) != Real(0)) du_support.insert(du.index(p));
            for (Count p = 0; p < dl.num_nonzeros(); ++p)
              if (dl.value(p) != Real(0) && !du_support.count(dl.index(p)))
                { cert.zero_sum = false; break; }
          }

        cert.ok = cert.ul_pure_leader && cert.has_coupling &&
                  cert.ll_obj_no_leader && cert.zero_sum;
        return cert;
      }

      // ul_relaxed / ll_relaxed: whether that level's integrality is dropped in
      // the single-level reformulation actually solved (LP-LP relaxes both;
      // MIP-LP keeps the upper level integer, relaxes the lower level).
      // budget_polytope_integral: whether the CALLER separately confirmed the
      // leader's own budget row has the box+cardinality shape needed for the
      // "leader optimum is at an integral vertex" claim below (this class
      // only checks the zero-sum/coupling condition -- see the comment on
      // that print for why the two are different and both required).
      // The load line AND the per-level dimensions, as one block: the read
      // time is a property of the instance the two lines below describe, so
      // it heads them instead of being a separate sentence that repeats the
      // same counts in prose.  Printed by the app right after the parse (a
      // long KKT build must not delay the load confirmation).
      void
      report_dimensions(double load_secs, bool ul_relaxed,
                        bool ll_relaxed) const
      {
        namespace lg = ::highs::bilevel::util;
        auto types = [](Dimension total, Dimension nint, Dimension nbin,
                        bool relaxed) {
          const Dimension i = relaxed ? Dimension(0) : nint;
          const Dimension b = relaxed ? Dimension(0) : nbin;
          const Dimension c = total - i - b;
          std::ostringstream oss;
          oss << c << " cont, " << i << " int, " << b << " bin";
          return oss.str();
        };
        auto level = [&](Dimension nvar, Dimension nint, Dimension nbin,
                         Dimension nrow, bool relaxed) {
          std::ostringstream oss;
          oss << nvar << " vars (" << types(nvar, nint, nbin, relaxed)
              << "), " << nrow << " rows";
          return oss.str();
        };
        std::cout << lg::log_title("Instance", load_secs)
                  << lg::log_row("Upper level",
                                 level(ul_num_primal_vars, ul_num_integer_vars,
                                       ul_num_binary_vars,
                                       ul_num_primal_constraints, ul_relaxed))
                  << lg::log_row("Lower level",
                                 level(ll_num_primal_vars, ll_num_integer_vars,
                                       ll_num_binary_vars,
                                       ll_num_primal_constraints, ll_relaxed))
                  << "\n";
      }

      void
      report_structure(bool budget_polytope_integral = false) const
      {
        // Diagnostic-only: coupling stats + the interdiction detector. The
        // dimensions moved to report_dimensions (printed at load time), so
        // this whole method is now -V material.
        if (!hbs_verbose()) return;

        std::set<Index> leadvars, folvars, B_llvars, B_ulrows, C_ulvars, C_llrows;
        for (Count p = 0; p < A.num_nonzeros(); ++p) leadvars.insert(A.col(p));
        for (Count p = 0; p < C.num_nonzeros(); ++p) leadvars.insert(C.col(p));
        for (Count p = 0; p < B.num_nonzeros(); ++p) folvars.insert(B.col(p));
        for (Count p = 0; p < D.num_nonzeros(); ++p) folvars.insert(D.col(p));
        for (Count p = 0; p < B.num_nonzeros(); ++p) { B_llvars.insert(B.col(p)); B_ulrows.insert(B.row(p)); }
        for (Count p = 0; p < C.num_nonzeros(); ++p) { C_ulvars.insert(C.col(p)); C_llrows.insert(C.row(p)); }

        std::cout << "[structure] LL-vars in UL-constraints: nnz=" << B.num_nonzeros()
                  << " distinct-LL-vars=" << (int) B_llvars.size()
                  << " UL-rows-touched=" << (int) B_ulrows.size() << "\n";
        std::cout << "[structure] UL-vars in LL-constraints: nnz=" << C.num_nonzeros()
                  << " distinct-UL-vars=" << (int) C_ulvars.size()
                  << " LL-rows-touched=" << (int) C_llrows.size() << "\n";

        // Pure-leader columns: leader vars that never appear in an LL row (not
        // in C). They are decoupled from the follower and are never
        // complementarity members, so ordinary dual reductions (dominated /
        // dual-fixing) are sound on them even under complementarity -- where
        // HiGHS currently disables those reductions wholesale. This counts the
        // eligible universe for a UL dual-fixing lever.
        Index pure_leader_in_rows = 0;
        for (Index v : leadvars)
          if (!C_ulvars.count(v)) ++pure_leader_in_rows;
        std::cout << "[structure] pure-leader cols (leader vars in A but not C): "
                  << (int) pure_leader_in_rows << " (of "
                  << (int) ul_num_primal_vars << " leader vars, "
                  << (int) C_ulvars.size() << " coupled into LL)\n";

        const ZeroSumCertificate cert = zero_sum_interdiction_certificate();
        std::cout << "[structure] zero-sum interdiction: " << (cert.ok ? "YES" : "no")
                  << "  (UL-pure-leader=" << (int) cert.ul_pure_leader
                  << " leader->follower-coupling=" << (int) cert.has_coupling
                  << " LLobj-no-leader=" << (int) cert.ll_obj_no_leader
                  << " zero-sum-obj=" << (int) cert.zero_sum << ")\n";
        // The integral-vertex claim additionally needs the leader's OWN
        // budget polytope (box + unit-coefficient cardinality row) to be
        // integral; weighted-knapsack budgets satisfy zero-sum yet have a
        // genuinely fractional leader optimum.  (details: docs/misc.md)
        if (cert.ok && budget_polytope_integral)
          std::cout << "[structure] -> leader optimum is at an integral vertex; "
                       "solvable as binary interdiction (-r mip-lp) not general LPCC\n";
        else if (cert.ok)
          std::cout << "[structure] -> zero-sum coupling holds but no recognized "
                       "unit-cardinality leader budget row was found; leader is "
                       "NOT guaranteed binary at the LP-LP relaxation optimum\n";
      }

    }; // class InstanceData

  } // namespace util
} // namespace highs::bilevel
#endif // UTIL_INSTANCE_DATA_CCT

// Local Variables:
// mode:C++
// End:
