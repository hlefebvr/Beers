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
	indices_.resize(nnz);
	values_.resize(nnz, default_value);
      }


      /**
       *  @brief  Copy constructor.
       */
      Sparse_Vector(const Sparse_Vector& vec)
      {
	indices_ = vec.indices();
	values_ = vec.values();
      }

      Sparse_Vector& operator=(const Sparse_Vector&) = default;

      void
      add_entry(Index index, Real value)
      {
	indices_.push_back(index);
	values_.push_back(value);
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
	indices_[pos] = index;
	values_[pos] = value;
      }

      void
      add_value_at_pos(Index index, Real value, Count pos)
      {
	require(pos < num_nonzeros());
	require(indices_[pos] == index);
	values_[pos] += value;
      }

      void
      offset_indices(const Index& offset)
      {
	for(Count pos=0; pos<num_nonzeros(); pos++)
	  {
	    indices_[pos] += offset;
	  }
      }

      Count num_nonzeros() const { return Count(values_.size()); }

      void
      resize(Count nnz)
      {
	indices_.resize(nnz);
	values_.resize(nnz);
      }

      void
      clear()
      {
	indices_.clear();
	values_.clear();
      }

      /** @name Getter methods. */
      //@{
      const Index_Vector& indices() const { return indices_; }
      const Real_Vector&  values()  const { return values_; }

      Index index(Count pos) const { require(pos < num_nonzeros()); return indices_[pos]; }
      Real  value(Count pos) const { require(pos < num_nonzeros()); return values_[pos]; }
      //@}

      /** @name Setter methods. */
      //@{
      // @todo TK shouldn't this be a setter method like void index(..., ...) ?
      void set_row(Count pos, Index idx) // @todo  TK  "set_" is not required
      {
	require(pos < num_nonzeros());
	indices_[pos] = idx;
      }
      //@}


    private:

      /** @name  Vector data. */
      //@{
      Index_Vector indices_; //< Vector of non-zero entries
      Real_Vector  values_;  //< Vector of values
      //@}

    }; // class Sparse_Vector

  } // namespace util
} // namespace highs::bilevel
#endif // UTIL_SPARSE_VECTOR_CCT

// Local Variables:
// mode:C++
// End:
