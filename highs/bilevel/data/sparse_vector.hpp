// -----------------------------------------------------------------------------
/// @file
/// @brief  Sparse vector triplet class
///
/// @author  Martin Schmidt
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef UTIL_SPARSE_VECTOR_CCT
#define UTIL_SPARSE_VECTOR_CCT 1

// ----------------------------------------------------------------------------
// includes
// ----------------------------------------------------------------------------

#include <vector>

#include <bilevel/data/pbc.hpp>

// ----------------------------------------------------------------------------
// class definitions
// ----------------------------------------------------------------------------

namespace highs::bilevel
{
  namespace util
  {

    template<typename T_Real, typename T_Dimension, typename T_Count>
    class Sparse_Vector
    {
    public:

      /** @name  Type definitions. */
      //@{
      using Real      = T_Real;
      using Dimension = T_Dimension;
      using Count     = T_Count;
      using Index     = Dimension;

      using Index_Vector = std::vector<Index>;
      using Real_Vector  = std::vector<Real>;
      //@}

      /**
       *  @brief  Empty constructor.
       */
      Sparse_Vector() {}

      /**
       *  @brief  Set initial length and values.
       */
      Sparse_Vector(Count nnz, Real default_value)
      {
	M_indices.resize(nnz);
	M_values.resize(nnz, default_value);
      }


      /**
       *  @brief  Copy constructor.
       */
      Sparse_Vector(const Sparse_Vector& vec)
      {
	M_indices = vec.indices();
	M_values = vec.values();
      }

      Sparse_Vector& operator=(const Sparse_Vector&) = default;

      void
      add_entry(Index index, Real value)
      {
	M_indices.push_back(index);
	M_values.push_back(value);
      }

      void
      add_entry_with_tolerance(Index index, Real value, Real tol=1e-10)
      {
	if(value>tol || value<-tol)
	  {
	    add_entry(index,value);
	  }
      }

      void
      set_entry_at_pos(Index index, Real value, Count pos)
      {
	require(pos < num_nonzeros());
	M_indices[pos] = index;
	M_values[pos] = value;
      }

      void
      add_value_at_pos(Index index, Real value, Count pos)
      {
	require(pos < num_nonzeros());
	require(M_indices[pos] == index);
	M_values[pos] += value;
      }

      void
      offset_indices(const Index& offset)
      {
	for(Count pos=0; pos<num_nonzeros(); pos++)
	  {
	    M_indices[pos] += offset;
	  }
      }

      Count num_nonzeros() const { return Count(M_values.size()); }

      void
      resize(Count nnz)
      {
	M_indices.resize(nnz);
	M_values.resize(nnz);
      }

      void
      clear()
      {
	M_indices.clear();
	M_values.clear();
      }

      /** @name Getter methods. */
      //@{
      const Index_Vector& indices() const { return M_indices; }
      const Real_Vector&  values()  const { return M_values; }

      Index index(Count pos) const { require(pos < num_nonzeros()); return M_indices[pos]; }
      Real  value(Count pos) const { require(pos < num_nonzeros()); return M_values[pos]; }
      //@}

      /** @name Setter methods. */
      //@{
      // @todo TK shouldn't this be a setter method like void index(..., ...) ?
      void set_row(Count pos, Index idx) // @todo  TK  "set_" is not required
      {
	require(pos < num_nonzeros());
	M_indices[pos] = idx;
      }
      //@}


    private:

      /** @name  Vector data. */
      //@{
      Index_Vector M_indices; //< Vector of non-zero entries
      Real_Vector  M_values;  //< Vector of values
      //@}

    }; // class Sparse_Vector

  } // namespace util
} // namespace highs::bilevel
#endif // UTIL_SPARSE_VECTOR_CCT

// Local Variables:
// mode:C++
// End:
