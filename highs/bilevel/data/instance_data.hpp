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

#include <bilevel/data/sparse_matrix.hpp>
#include <bilevel/data/sparse_vector.hpp>
#include <bilevel/data/variable_vector.hpp>
#include "bilevel/data/default_exception.hpp"

#include <string>
#include <sstream>
#include <fstream>
#include <iostream>
#include <iomanip>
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

      using StrRealPair = std::pair<std::string, Real>;
      //@}

    public:

      /** @name:  Matrices, vectors and sizes, that are needed in any case. */
      //@{
      /// upper level objective
      SparseMatrix Hu;
      SparseVector cu;
      SparseMatrix Gu;
      SparseVector du;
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
      // NB: every scalar below carries an in-class initialiser.  This
      // class has no constructor, and InstanceLoader::result_ is a
      // stack-allocated InstanceData whose fields the loader fills
      // in-place -- several by ACCUMULATION (`+= 1`) rather than
      // assignment (see get_linking_vars_information).  Without these
      // initialisers those counters accumulate onto indeterminate stack
      // bytes, so their value depends on memory layout and therefore
      // varies between runs of the same binary.  That is not merely a
      // reproducibility problem: link_num_binary_vars feeds
      // KktReformulation::leader_binarization_certified(), which gates
      // the SD-exact reformulation, so a garbage value can silently
      // change which model gets built.
      Dimension num_primal_vars = 0;
      Dimension ul_num_primal_vars = 0;
      Dimension ll_num_primal_vars = 0;
      Dimension num_primal_constraints = 0;
      Dimension ul_num_primal_constraints = 0;
      Dimension ll_num_primal_constraints = 0;
      /// some vectors for convenience to track bounds
      IndexVector linking_vars_idxs;
      IndexVector ul_var_with_lb_idxs;
      IndexVector ul_var_with_ub_idxs;
      IndexVector ll_var_with_lb_idxs;
      IndexVector ll_var_with_ub_idxs;
      /// some more characteristic values;
      Dimension ul_num_integer_vars = 0;
      Dimension ul_num_binary_vars = 0;
      Dimension ll_num_integer_vars = 0;
      Dimension ll_num_binary_vars = 0;
      Dimension link_num_integer_vars = 0;
      Dimension link_num_binary_vars = 0;
      Real min_lb_linking_vars = Real(0);
      Real max_ub_linking_vars = Real(0);
      //@}


      /** @name: Accessor functions for optional convenience sizes, vectors etc. */
      //@{
      Dimension ul_num_var_with_lb = 0;
      Dimension ul_num_var_with_ub = 0;
      Dimension ll_num_var_with_lb = 0;
      Dimension ll_num_var_with_ub = 0;
      Dimension num_linking_variables = 0;
      Dimension ll_num_complementarities = 0;
      //@}


      /**
       *  @brief  Pre-solve structure report: leader<->follower coupling stats
       *          and an implied-binary interdiction detector.
       *
       *  With UL constraints A x + B y >= a and LL constraints C x + D y <= b
       *  (x = leader, y = follower), B = follower vars in UL constraints and
       *  C = leader vars in LL constraints -- the two coupling directions.
       *
       *  Implied-binary (mirror of classic implied-integer: there one detects
       *  integrality is redundant and RELAXES it; here a continuous leader is
       *  provably integral at optimum, so one could ADD integrality).  If the
       *  UL constraints hold no follower vars (B empty), the leader enters the
       *  follower only via the RHS (C present), the LL objective has no leader
       *  vars, and the leader objective on the follower (du) is a positive
       *  multiple of the follower objective (dl) [leader minimizes the follower
       *  value], then phi(x) = follower optimal value is concave in x and the
       *  leader minimizes it -> optimum at a leader-polytope vertex; with an
       *  integral leader polytope (box + cardinality) that vertex is integral.
       *  Hence a continuous (-r lp-lp) leader is binary at optimum and the
       *  instance is a binary interdiction, best solved as such (-r mip-lp /
       *  enumeration) rather than as a general LPCC.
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
      void
      report_structure(bool ul_relaxed, bool ll_relaxed,
                        bool budget_polytope_integral = false) const
      {
        // Compact per-level summary of the solved reformulation's dimensions
        // and variable types.
        auto types = [](Dimension total, Dimension nint, Dimension nbin,
                        bool relaxed) {
          const Dimension i = relaxed ? Dimension(0) : nint;
          const Dimension b = relaxed ? Dimension(0) : nbin;
          const Dimension c = total - i - b;
          std::ostringstream oss;
          oss << c << " cont, " << i << " int, " << b << " bin";
          return oss.str();
        };
        std::cout << "Bilevel structure\n"
                  << "  Upper level     " << ul_num_primal_vars << " vars ("
                  << types(ul_num_primal_vars, ul_num_integer_vars,
                           ul_num_binary_vars, ul_relaxed)
                  << "), " << ul_num_primal_constraints << " constraints\n"
                  << "  Lower level     " << ll_num_primal_vars << " vars ("
                  << types(ll_num_primal_vars, ll_num_integer_vars,
                           ll_num_binary_vars, ll_relaxed)
                  << "), " << ll_num_primal_constraints << " constraints\n\n";

        // Diagnostic-only: coupling stats + the interdiction detector. Kept out
        // of the default view; surfaces under -V (HBS_VERBOSE).
        if (!std::getenv("HBS_VERBOSE")) return;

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
        // "Leader optimum is at an integral vertex" additionally needs the
        // leader's OWN budget polytope (box + its cardinality row) to be
        // integral -- a box-and-cardinality unit-coefficient row (as the
        // gated_network detector requires), NOT just this
        // class's zero-sum/coupling check, which says nothing about the
        // budget row's shape. A weighted-knapsack-style budget (inter-kp,
        // assignment-interdiction, multidimensional-knapsack-interdiction)
        // also satisfies zero-sum but has a genuinely fractional LP-relaxed
        // leader optimum -- printing the integral-vertex claim there would
        // be false, not just imprecise. Confirmed empirically: an LP-LP
        // solve on those families gives a real fractional linking-var value
        // at the true (proven) optimum.
        if (cert.ok && budget_polytope_integral)
          std::cout << "[structure] -> leader optimum is at an integral vertex; "
                       "solvable as binary interdiction (-r mip-lp) not general LPCC\n";
        else if (cert.ok)
          std::cout << "[structure] -> zero-sum coupling holds but no recognized "
                       "unit-cardinality leader budget row was found; leader is "
                       "NOT guaranteed binary at the LP-LP relaxation optimum\n";
      }

      /**
       *  @brief  This method dumps relevant instance characteristics to a given json file.
       */
      void
      dump_characteristics(std::string json_path)
      {

	// set up vector with key-value tuples to write
	std::vector<StrRealPair> to_write{
	  std::make_pair("ulNumVariables", ul_num_primal_vars),
	    std::make_pair("ulNumIntVariables", ul_num_integer_vars),
	    std::make_pair("ulNumBinVariables", ul_num_binary_vars),
	    std::make_pair("llNumVariables", ll_num_primal_vars),
	    std::make_pair("llNumIntVariables", ll_num_integer_vars),
	    std::make_pair("llNumBinVariables", ll_num_binary_vars),
	    std::make_pair("llNumVariablesWithLB", ll_num_var_with_lb),
	    std::make_pair("llNumVariablesWithUB", ll_num_var_with_ub),
	    std::make_pair("linkNumVariables", num_linking_variables),
	    std::make_pair("linkNumIntVariables", link_num_integer_vars),
	    std::make_pair("linkNumBinVariables", link_num_binary_vars),
	    std::make_pair("linkVariablesMinLB", min_lb_linking_vars),
	    std::make_pair("linkVariablesMaxUB", max_ub_linking_vars),
	    std::make_pair("ulNumConstraints", ul_num_primal_constraints),
	    std::make_pair("llNumConstraints", ll_num_primal_constraints)
	    };

	// format tuples to json dict-like string and dump it
	std::string json_string = dump_data_to_json_dict(to_write);
	std::ofstream json_file(json_path.c_str());
	if (json_file.is_open())
	  {
	    json_file << json_string;
	  }
      }

      /**
       *  @brief  This method dumps relevant instance characteristics to a given json file.
       */
      void
      dump_matrices(std::string file_path)
      {
	Hu.write(file_path + "_hu.mat", 0);
	Gu.write(file_path + "_gu.mat", ul_num_primal_vars);
	Gl.write(file_path + "_gl.mat", ul_num_primal_vars);
      }

    private:

      /**
       *  @brief Dump vector of Str_Real_Pairs to a JSON-dict like string
       */
      std::string
      dump_data_to_json_dict(std::vector<StrRealPair>& data_vector)
      {
	std::ostringstream json_string;
	std::string one_indent = "  ";
	std::string separator  = ": ";

	typename std::vector<StrRealPair>::const_iterator it = data_vector.begin();

	json_string << "{\n" << one_indent
		    << dump_tuple(*it); // dump the first tuple

	// iterate over the rest
	for (++it; it != data_vector.end(); ++it)
	  {
	    json_string << ",\n" << one_indent
			<< dump_tuple(*it);
	  }
	// close json dict
	json_string << "\n}";

	return json_string.str();
      }


      /**
       *  @brief Dump tuples.
       */
      std::string
      dump_tuple(StrRealPair tuple)
      {
	std::ostringstream tuple_string;
	tuple_string << "\"" << tuple.first << "\"" << ": " << tuple.second;
	return tuple_string.str();
      }


    }; // class InstanceData

  } // namespace util
} // namespace highs::bilevel
#endif // UTIL_INSTANCE_DATA_CCT

// Local Variables:
// mode:C++
// End:
