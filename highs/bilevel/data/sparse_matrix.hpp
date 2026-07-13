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

#include <fstream>

// ----------------------------------------------------------------------------
// class definitions
// ----------------------------------------------------------------------------

namespace highs::bilevel
{
  namespace util
  {

    template<typename T_Real, typename T_Dimension, typename T_Count>
    class Sparse_Matrix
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
      Sparse_Matrix() {}

      /**
       *  @brief  Copy constructor.
       */
      Sparse_Matrix(const Sparse_Matrix& mat)
      {
	cols_ = mat.cols();
	rows_ = mat.rows();
	values_ = mat.values();
      }

      Sparse_Matrix& operator=(const Sparse_Matrix&) = default;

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
      entry_at_pos(Index col, Index row, Real value, Count position)
      {
	cols_[position] = col;
	rows_[position] = row;
	values_[position] = value;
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

      void
      offset_row_indices(const Index& offset)
      {
	for(Count pos=0; pos<num_nonzeros(); pos++)
	  {
	    rows_[pos] += offset;
	  }
      }

      void
      offset_col_indices(const Index& offset)
      {
	for(Count pos=0; pos<num_nonzeros(); pos++)
	  {
	    cols_[pos] += offset;
	  }
      }

      /** @name Getter methods. */
      //@{
      const Index_Vector& cols()   const { return cols_; }
      const Index_Vector& rows()   const { return rows_; }
      const Real_Vector&  values() const { return values_; }

      Index col(Count pos)   const { require(pos < num_nonzeros()); return cols_[pos]; }
      Index row(Count pos)   const { require(pos < num_nonzeros()); return rows_[pos]; }
      Real  value(Count pos) const { require(pos < num_nonzeros()); return values_[pos]; }

      Index_Vector&
      unique_indices()
      {
	if (!unique_indices_are_there_) find_unique_indices();
	return unique_indices_;
      }

      Index_Vector&
      unique_cols()
      {
        if (!unique_cols_are_there_) find_unique_cols();
        return unique_cols_;
      }

      Sparse_Matrix
      transpose()
      {
      	Sparse_Matrix transpose = Sparse_Matrix();
      	transpose.resize(num_nonzeros());
      	for (Count pos=0; pos<num_nonzeros(); ++pos)
      	  {
      	    transpose.entry_at_pos(rows_[pos], cols_[pos], values_[pos], pos);
      	  }
	ensure(cols_   == transpose.rows());
	ensure(rows_   == transpose.cols());
	ensure(values_ == transpose.values());
	return transpose;
      }
      //@}

      void
      write(std::string filename, Count offset=0)
      {
	std::ofstream mat_file(filename.c_str());
	if (mat_file.is_open())
	  {
	    for (Count pos=0; pos<num_nonzeros(); ++pos)
	      {
		mat_file << row(pos) - offset  << " " << col(pos) - offset << " " << value(pos) << "\n";
	      }
	  }
      }

      /** @name Setter methods. */
      //@{
      void set_row(Count position, Index idx) // @todo  "set_" not required
      {
	require(position < num_nonzeros());
	rows_[position] = idx;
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

      Index_Vector cols_;
      Index_Vector rows_;
      Real_Vector  values_;

      Index_Vector unique_indices_;
      bool unique_indices_are_there_ = false;

      Index_Vector unique_cols_;
      bool unique_cols_are_there_ = false;

    }; // class Sparse_Matrix

  } // namespace util
} // namespace highs::bilevel
#endif // UTIL_SPARSE_MATRIX_CCT

// Local Variables:
// mode:C++
// End:
