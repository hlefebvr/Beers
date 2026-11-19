// -----------------------------------------------------------------------------
/// @file
/// @brief  Out-of-line bodies for the two non-trivial InstanceData members
///         (see instance_data.h): report_structure (the instance-structure
///         summary) and zero_sum_interdiction_certificate.  All data members
///         and the small dual-index accessors stay in the header.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <bilevel/data/instance_data.h>

#include <bilevel/data/log_layout.hpp>

namespace highs::bilevel
{
  namespace util
  {
InstanceData::ZeroSumCertificate
InstanceData::zero_sum_interdiction_certificate() const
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

// The per-level dimensions, as the rows of the Instance block (shape:
// bilevel/data/log_layout.hpp).  The app prints these right after the parse,
// so a long KKT build cannot delay the load confirmation; the block title and
// the source file are already on screen by then.
void
InstanceData::report_dimensions(bool ul_relaxed, bool ll_relaxed) const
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
        std::cout << lg::log_row("Upper level",
                                 level(ul_num_primal_vars, ul_num_integer_vars,
                                       ul_num_binary_vars,
                                       ul_num_primal_constraints, ul_relaxed))
                  << lg::log_row("Lower level",
                                 level(ll_num_primal_vars, ll_num_integer_vars,
                                       ll_num_binary_vars,
                                       ll_num_primal_constraints, ll_relaxed));
      }

void
InstanceData::report_structure(bool ul_relaxed, bool ll_relaxed,
                        bool budget_polytope_integral) const
      {
        // Diagnostic-only: coupling stats + the interdiction detector.  The
        // dimensions moved to report_dimensions (printed at load time), so
        // this whole method is now -V material.
        (void)ul_relaxed;
        (void)ll_relaxed;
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

  } // namespace util
} // namespace highs::bilevel
