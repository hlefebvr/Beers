// -----------------------------------------------------------------------------
/// @file
/// @brief  Default visitor for the HiGHS bilevel solver.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef HIGHS_BILEVEL_DEFAULT_VISITOR_CCT
#define HIGHS_BILEVEL_DEFAULT_VISITOR_CCT 1

#include <iostream>
#include <iomanip>
#include <sstream>
#include <limits>

#include <bilevel/core/basic_visitor.hpp>
#include <bilevel/core/status_codes.hpp>

namespace highs::bilevel
{
  namespace core
  {
    struct DefaultVisitor : SolverBasicVisitor
    {
      template<class T>
      void initialization_start(const T& solver)
      {
        std::cout << "\n"
                  << solver.algorithm_info() << "\n"
                  << solver.copyright()      << "\n\n";
      }

      template<class T>
      void initialization_end(const T& solver)
      {
        std::cout << "Complementarity pairs: "
                  << solver.problem().num_compl_pairs() << "\n\n";
      }

      template<class T>
      void optimization_end(const T& solver)
      {
        using Real = typename T::Real;
        constexpr Real inf = std::numeric_limits<Real>::infinity();

        const int prec = 6;
        std::string obj_str;
        std::string bound_str;

        Real obj   = solver.incumbent();
        Real bound = solver.best_bound();

        if (obj < inf)
          {
            std::ostringstream oss;
            oss << std::fixed << std::setprecision(prec) << obj;
            obj_str = oss.str();
          }
        else
          {
            obj_str = "inf";
          }

        {
          std::ostringstream oss;
          oss << std::fixed << std::setprecision(prec) << bound;
          bound_str = oss.str();
        }

        // Gap
        std::string gap_str = "--";
        if (obj < inf && std::isfinite(bound))
          {
            Real gap   = obj - bound;
            Real denom = std::max(Real(1.0), std::abs(obj));
            std::ostringstream oss;
            oss << std::fixed << std::setprecision(prec) << (gap / denom * 100.0);
            gap_str = oss.str();
          }

        std::cout << "\n"
                  << "Status:\t\t\t\t" << T::exit_msg(solver.status_code()) << "\n"
                  << "Objective:\t\t\t" << obj_str   << "\n"
                  << "Best Bound:\t\t\t" << bound_str << "\n"
                  << "Relative Gap:\t\t\t" << gap_str << "%\n"
                  << "Nodes Explored:\t\t\t" << solver.nodes_explored() << "\n"
                  << "Strategy Root Cuts:\t\t" << solver.strategy_root_cuts() << "\n"
                  << std::fixed << std::setprecision(4)
                  << "Total Elapsed Time:\t\t" << solver.total_time().count() << "s\n\n";
      }
    };

  } // namespace core
} // namespace highs::bilevel

#endif // HIGHS_BILEVEL_DEFAULT_VISITOR_CCT
