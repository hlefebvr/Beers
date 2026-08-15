// -----------------------------------------------------------------------------
/// @file
/// @brief  Sparse matrix triplet class
///
/// @author  Martin Schmidt
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef UTIL_SPARSE_MATRIX_CCT
#define UTIL_SPARSE_MATRIX_CCT 1

// ----------------------------------------------------------------------------
// includes
// ----------------------------------------------------------------------------

#include <set>
#include <unordered_set>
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
    class SparseMatrix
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
      SparseMatrix() {}

      /**
       *  @brief  Copy constructor.
       */
      SparseMatrix(const SparseMatrix& mat)
      {
	cols_ = mat.cols();
	rows_ = mat.rows();
	values_ = mat.values();
      }

      SparseMatrix& operator=(const SparseMatrix&) = default;

      void
      add_entry(Index col, Index row, Real value)
      {
	cols_.push_back(col);
	rows_.push_back(row);
	values_.push_back(value);

	invariant(cols_.size() == rows_.size());
	invariant(rows_.size() == values_.size());
      }

      void
      resize(Count nnz)
      {
	cols_.resize(nnz);
	rows_.resize(nnz);
	values_.resize(nnz);
      }

      Count
      num_nonzeros() const
      {
	ensure(cols_.size() == rows_.size());
	ensure(rows_.size() == values_.size());
	return Count(values_.size());
      }

      /** @name Getter methods. */
      //@{
      const IndexVector& cols()   const { return cols_; }
      const IndexVector& rows()   const { return rows_; }
      const RealVector&  values() const { return values_; }

      Index col(Count pos)   const { require(pos < num_nonzeros()); return cols_[pos]; }
      Index row(Count pos)   const { require(pos < num_nonzeros()); return rows_[pos]; }
      Real  value(Count pos) const { require(pos < num_nonzeros()); return values_[pos]; }

      IndexVector&
      unique_indices()
      {
	if (!unique_indices_are_there_) find_unique_indices();
	return unique_indices_;
      }

      IndexVector&
      unique_cols()
      {
        if (!unique_cols_are_there_) find_unique_cols();
        return unique_cols_;
      }
      //@}

    private:

      void
      find_unique_indices()
      {
	// use a set temporarily
	std::unordered_set<Index> index_set;
	for (Count pos=0; pos<num_nonzeros(); ++pos)
	  {
	    index_set.insert(cols_[pos]);
	    index_set.insert(rows_[pos]);
	  }

	// convert to vector
	unique_indices_.assign(index_set.begin(), index_set.end());
	// set flag
	unique_indices_are_there_ = true;
      }

      void
      find_unique_cols()
      {
	// use an ordered set temporarily
	std::set<Index> col_set;
	for (Count pos=0; pos<num_nonzeros(); ++pos)
	  {
	    col_set.insert(cols_[pos]);
	  }

	// convert to vector
	unique_cols_.assign(col_set.begin(), col_set.end());
	// set flag
	unique_cols_are_there_ = true;
      }

      IndexVector cols_;
      IndexVector rows_;
      RealVector  values_;

      IndexVector unique_indices_;
      bool unique_indices_are_there_ = false;

      IndexVector unique_cols_;
      bool unique_cols_are_there_ = false;

    }; // class SparseMatrix

  } // namespace util
} // namespace highs::bilevel
#endif // UTIL_SPARSE_MATRIX_CCT

// Local Variables:
// mode:C++
// End:
