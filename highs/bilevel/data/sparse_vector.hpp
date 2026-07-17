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
    class SparseVector
    {
    public:

      /** @name  Type definitions. */
      //@{
      using Real      = T_Real;
      using Dimension = T_Dimension;
      using Count     = T_Count;
      using Index     = Dimension;

      using IndexVector = std::vector<Index>;
      using RealVector  = std::vector<Real>;
      //@}

      /**
       *  @brief  Empty constructor.
       */
      SparseVector() {}

      /**
       *  @brief  Set initial length and values.
       */
      SparseVector(Count nnz, Real default_value)
      {
	indices_.resize(nnz);
	values_.resize(nnz, default_value);
      }


      /**
       *  @brief  Copy constructor.
       */
      SparseVector(const SparseVector& vec)
      {
	indices_ = vec.indices();
	values_ = vec.values();
      }

      SparseVector& operator=(const SparseVector&) = default;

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
      const IndexVector& indices() const { return indices_; }
      const RealVector&  values()  const { return values_; }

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
      IndexVector indices_; //< Vector of non-zero entries
      RealVector  values_;  //< Vector of values
      //@}

    }; // class SparseVector

  } // namespace util
} // namespace highs::bilevel
#endif // UTIL_SPARSE_VECTOR_CCT

// Local Variables:
// mode:C++
// End:
