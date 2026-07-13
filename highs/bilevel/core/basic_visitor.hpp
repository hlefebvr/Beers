// -----------------------------------------------------------------------------
/// @file
/// @brief  Basic visitor for MIQP-QP bilevel solver
///
/// @author  Martin Schmidt
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef BASIC_VISITOR_CCT
#define BASIC_VISITOR_CCT 1

// ----------------------------------------------------------------------------
// includes
// ----------------------------------------------------------------------------

#include <iostream>

// ----------------------------------------------------------------------------
// class definitions
// ----------------------------------------------------------------------------

namespace highs::bilevel
{

  /**
   * @struct  Solver_Basic_Visitor.
   * @brief   Basic visitor for the MIQP-QP bilevel solver.
   */
  struct Solver_Basic_Visitor
  {
    // Initialization event points
    template<class T> void initialization_start(const T&) { }
    template<class T> void initialization_end(const T&)   { }

    // Iteration event points
    template<class T> void iteration_start() { }
    template<class T> void iteration_data(const T&)  { }
    template<class T> void iteration_end(const T&)   { }

    // commonly used methods
    std::string one_indent = "  ";
    std::string two_indent = "    ";

    template<class T>
    void
    general_model_stats(const T& solver)
    {
      const int num_ul_vars = solver.problem().instance_data().ul_num_primal_vars;
      const int num_ll_vars = solver.problem().instance_data().ll_num_primal_vars;
      const int num_primal_vars = solver.problem().instance_data().num_primal_vars;
      const int num_linking_vars = solver.problem().instance_data().num_linking_variables;
      // general bilevel model info
      std::cout << "Optimize a bilevel model with " << std::endl
		<< one_indent << num_primal_vars << " variables ( "
		<< num_ul_vars << " upper level, thereof "
		<< num_linking_vars << " linking variables, "
		<< num_ll_vars << " lower level ),"
		<< std::endl
		<< one_indent << solver.problem().instance_data().num_primal_constraints
		<< " constraints ( "
		<< solver.problem().instance_data().ul_num_primal_constraints << " upper level, "
		<< solver.problem().instance_data().ll_num_primal_constraints << " lower level ),"
		<< std::endl
		<< one_indent << solver.problem().instance_data().ll_num_complementarities
		<< " lower-level complementarity conditions (bounds and constraints),"
		<< std::endl
		<< one_indent << solver.problem().num_qnzs()
		<< " quadratic upper level objective terms."
		<< std::endl;
    }

    template<class T>
    void
    quadratic_objective_stats(const T& solver)
    {
      using Real = typename T::Real;
      const int Hu_nonzeros = solver.problem().instance_data().Hu.num_nonzeros();
      const int Gu_nonzeros = solver.problem().instance_data().Gu.num_nonzeros();
      const int Gl_nonzeros = solver.problem().instance_data().Gl.num_nonzeros();
      const int num_ul_vars = solver.problem().instance_data().ul_num_primal_vars;
      const int num_ll_vars = solver.problem().instance_data().ll_num_primal_vars;

      std::cout << "Matrix statistics:" << std::endl
		<< one_indent << "Hu: " << Hu_nonzeros
		<< " nonzeros; density "
		<< (Real(Hu_nonzeros) /
		    ((Real(num_ul_vars)*Real(num_ul_vars))) * 100)
		<< "%" << std::endl
		<< one_indent << "Gu: " << Gu_nonzeros
		<< " nonzeros; density "
		<< (Real(Gu_nonzeros) /
		    ((Real(num_ll_vars)*Real(num_ll_vars))) * 100)
		<< "%" << std::endl
		<< one_indent << "Gl: " << Gl_nonzeros
		<< " nonzeros; density: "
		<< (Real(Gl_nonzeros) /
		    ((Real(num_ll_vars)*Real(num_ll_vars))) * 100)
		<< "%" << std::endl;
    }

    template<class T>
    void
    linking_vars_stats(const T& solver)
    {
      // bound statistics
      std::cout << "Bound ranges:" << std::endl
		<< one_indent << "Linking variables: "
		<< "[" << solver.problem().instance_data().min_lb_linking_vars << ", "
		<< solver.problem().instance_data().max_ub_linking_vars << "]" << std::endl;
      std::cout << std::endl;
    }

  }; // struct Solver_Basic_Visitor

} // namespace highs::bilevel

#endif // BASIC_VISITOR_CCT

// Local Variables:
// mode:C++
// End:
