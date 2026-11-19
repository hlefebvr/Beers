// -----------------------------------------------------------------------------
/// @file
/// @brief  Model Builder Methods for MIQP-QP bilevel problem.
///
/// @author  Martin Schmidt
/// @author  Thomas Kleinert
/// @author  Fränk Plein
// -----------------------------------------------------------------------------

#ifndef UTIL_MODEL_BUILDER_H
#define UTIL_MODEL_BUILDER_H 1

// ----------------------------------------------------------------------------
// includes
// ----------------------------------------------------------------------------

#include <algorithm>  // std::min;
#include <functional>
#include <map>
#include <string>
#include <set>
#include <vector>

#include <bilevel/data/pbc.hpp>
#include <bilevel/data/dual_column_facts.hpp>
#include <bilevel/data/highs_model_ops.h>
#include <bilevel/data/instance_data.h>
#include <bilevel/data/sparse_matrix.hpp>
#include <bilevel/data/sparse_vector.hpp>
#include <bilevel/data/variable_vector.hpp>

// ----------------------------------------------------------------------------
// class definitions
// ----------------------------------------------------------------------------

namespace highs::bilevel
{
  namespace util
  {

    /**
     * @brief  Static model builder class.
     */
    class ModelBuilder
    {

    public:

      /** @name  Type definitions. */
      //@{
      using Self  = ModelBuilder;
      using Real      = double;
      using IntValue  = int;
      using Dimension = int;
      using Count     = int;
      using Index     = int;

      using RealVector   = std::vector<double>;
      using IndexVector  = std::vector<int>;
      using CountVector  = std::vector<int>;
      using CharVector   = std::vector<char>;
      using StringVector = std::vector<std::string>;

      using InstanceData   = highs::bilevel::util::InstanceData;
      using VariableVector = highs::bilevel::util::VariableVector;
      using SparseMatrix   = highs::bilevel::util::SparseMatrix;
      using SparseVector   = highs::bilevel::util::SparseVector;
      //@}

      /**
       *  @brief Delete empty constructor.
       */
      ModelBuilder() = delete;

      /**
       *  @brief Build HPR.
       *  @param  model   The Highs object to which the model is added.
       *  @param  data    The instance data.
       */
      void
      static
      hpr(Highs& model, const InstanceData& data);


      /**
       *  @brief Build primal lower level.
       *  @param  model   The Highs object to which the model is added.
       *  @param  data    The instance data.
       */
      void
      static
      lower_level(Highs& lower_level_model, const InstanceData& data); // lower_level


      /**
       *  @brief Build dual lower level.
       *
       *  The dual columns are CREATED with the boxes in `facts` (LOCAL dual
       *  ids, see dual_column_facts.hpp): the bilevel presolve's dual-side
       *  facts are baked in here, not written onto the model afterwards.
       *  The facts-less overload uses the plain sign constraints.
       *
       *  @param  model               The Highs object to which the model is added.
       *  @param  data                The instance data.
       *  @param  first_dual_var_idx  The first dual variable index.
       *  @param  facts               Per-dual-column bounds (size num_ll_duals).
       */
      void
      static
      dual_lower_level(Highs& model,
                       const InstanceData& data,
                       Index first_dual_var_idx,
                       const DualColumnFacts& facts);

      void
      static
      dual_lower_level(Highs& model,
                       const InstanceData& data,
                       Index first_dual_var_idx);


      /**
       *  @brief Build dual lower level without assuming y = -mu.
       *  @param  model               The Highs object to which the model is added.
       *  @param  data                The instance data.
       *  @param  first_dual_var_idx  The first dual variable index.
       */
      void
      static
      dual_lower_level_native(Highs& model,
                              InstanceData& data,
                              Index first_dual_var_idx);

    private:
      /**
       *  @brief  Add variables.
       *
       *  @param  model    The Highs model to which the constrains should be added
       *  @param  vars     The variable vector that contains lbs, ubs, types, and names
       */
      static
      void
      variables(Highs& model,
                  const VariableVector& vars); // variables(...)


      /**
       *  @brief  Add constraint of the form Ax + By <>= b.
       *
       *  @param  model             The Highs model to which the constrains should be added
       *  @param  x_mat             Sparse Matrix A belonging to the upper level variables
       *  @param  y_mat             Sparse Matrix B belonging to the lower level variables
       *  @param  rhs               Sparse Vector of right-hand side
       *  @param  global_constr_idx Global counter for internal bookkeeping
       *  @param  constraint_sense  Char Vector indicating constraint sense
       *  @param  name_pre          String that specifies the constraint name prefix
       */
      static
      void
      constraints(Highs& model,
		    const SparseMatrix& x_mat,
		    const SparseMatrix& y_mat,
		    const SparseVector& rhs,
		    const CharVector& constraint_sense,
		    std::string name_pre=""); // constraints(...)

      /**
       *  @brief  Build linear objective terms for two vectors.
       *          This sets all unset variables to zero.
       *  @param  model      The Highs model that is edited.
       *  @param  x_coeffs   Sparse Vector of indices and coeffs.
       *  @param  y_coeffs   Sparse Vector of indices and coeffs.
       */
      static
      void
      linear_objective(Highs& model,
                         const SparseVector& x_coeffs,
                         const SparseVector& y_coeffs); // linear_objective


      /**
       *  @brief  (Re-)Set quadratic objective.
       *  @param  model  The model that is edited.
       *  @param  x_mat  First sparse matrix that is added: 0.5 x * x_mat * x.
       *  @param  y_mat  Second sparse matrix that is added: 0.5 y * y_mat * y.
       */
      static
      void
      quadratic_objective(Highs& model,
                            const SparseMatrix& x_mat,
                            const SparseMatrix& y_mat);


      /**
       *  @brief  Build all lower level dual variables for primal lower level constraints
       *  @param  model  The model to which the variables are added to.
       *  @param  data   The primal model data
       */
      static
      void
      ll_dual_variables_for_primal_constraints(Highs& model,
                                                 const InstanceData& data,
                                                 const DualColumnFacts& facts); // ll_dual_variables_for_primal_constraints


      /**
       *  @brief  Build the lower level dual variables corresponding to primal variable bounds.
       *
       *  @param  model   The model to which the variables are added to.
       *  @param  data    The primal model data.
       */
      static
      void
      ll_dual_variables_for_primal_var_bounds(Highs& model,
                                                const InstanceData& data,
                                                const DualColumnFacts& facts); // ll_dual_variables_for_primal_var_bounds


      /**
       *  @brief Add dual variables mu needed in case the lower level is quadratic.
       *         Usually, the interpretation mu = -y holds.
       *         Mu variables occur in the dual constraint Gl*mu + D^T lambda = dl.
       *  @param model  The Highs c model to add the vars to.
       *  @param data   The primal instance data.
       */
      static
      void
      ll_dual_variables_for_quadratic_terms(Highs& model,
                                              InstanceData& data);


      /**
       *  @brief  Build dual constraints Gl*mu + D^T lambda = dl
       *          This assumes that we first added mu, then lambda, then lambda_bounds
       *  @param  model               The Highs C model.
       *  @param  data                The primal instance data.
       *  @param  first_dual_var_idx  The first dual variable index.
       */
      static
      void
      ll_dual_constraints(Highs& model,
                            InstanceData& data,
                            Index first_dual_var_idx); // ll_dual_constraints


      /**
       *  @brief  Build the lower level stationarity constraints Gl * y - D^T lambda = -dl.
       *  @param  model               The Highs C model.
       *  @param  data                The primal instance data.
       *  @param  first_dual_var_idx  The first dual variable index.
       */
      static
      void
      ll_stationarity_constraints(Highs& model,
                                    const InstanceData& data,
                                    Index first_dual_var_idx); // stationarity_constraints

    }; // class ModelBuilder

  } // namespace util
} // namespace highs::bilevel
#endif // UTIL_MODEL_BUILDER_H

// Local Variables:
// mode:C++
// End:
