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
	M_cols = mat.cols();
	M_rows = mat.rows();
	M_values = mat.values();
      }

      Sparse_Matrix& operator=(const Sparse_Matrix&) = default;

      void
      add_entry(Index col, Index row, Real value)
      {
	M_cols.push_back(col);
	M_rows.push_back(row);
	M_values.push_back(value);

	invariant(M_cols.size() == M_rows.size());
	invariant(M_rows.size() == M_values.size());
      }

      void
      entry_at_pos(Index col, Index row, Real value, Count position)
      {
	M_cols[position] = col;
	M_rows[position] = row;
	M_values[position] = value;
      }

      void
      resize(Count nnz)
      {
	M_cols.resize(nnz);
	M_rows.resize(nnz);
	M_values.resize(nnz);
      }

      Count
      num_nonzeros() const
      {
	ensure(M_cols.size() == M_rows.size());
	ensure(M_rows.size() == M_values.size());
	return Count(M_values.size());
      }

      void
      offset_row_indices(const Index& offset)
      {
	for(Count pos=0; pos<num_nonzeros(); pos++)
	  {
	    M_rows[pos] += offset;
	  }
      }

      void
      offset_col_indices(const Index& offset)
      {
	for(Count pos=0; pos<num_nonzeros(); pos++)
	  {
	    M_cols[pos] += offset;
	  }
      }

      /** @name Getter methods. */
      //@{
      const Index_Vector& cols()   const { return M_cols; }
      const Index_Vector& rows()   const { return M_rows; }
      const Real_Vector&  values() const { return M_values; }

      Index col(Count pos)   const { require(pos < num_nonzeros()); return M_cols[pos]; }
      Index row(Count pos)   const { require(pos < num_nonzeros()); return M_rows[pos]; }
      Real  value(Count pos) const { require(pos < num_nonzeros()); return M_values[pos]; }

      Index_Vector&
      unique_indices()
      {
	if (!M_unique_indices_are_there) M_find_unique_indices();
	return M_unique_indices;
      }

      Index_Vector&
      unique_cols()
      {
        if (!M_unique_cols_are_there) M_find_unique_cols();
        return M_unique_cols;
      }

      Sparse_Matrix
      transpose()
      {
      	Sparse_Matrix transpose = Sparse_Matrix();
      	transpose.resize(num_nonzeros());
      	for (Count pos=0; pos<num_nonzeros(); ++pos)
      	  {
      	    transpose.entry_at_pos(M_rows[pos], M_cols[pos], M_values[pos], pos);
      	  }
	ensure(M_cols   == transpose.rows());
	ensure(M_rows   == transpose.cols());
	ensure(M_values == transpose.values());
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
	M_rows[position] = idx;
      }
      //@}

    private:

      void
      M_find_unique_indices()
      {
	// use a set temporarily
	std::unordered_set<Index> index_set;
	for (Count pos=0; pos<num_nonzeros(); ++pos)
	  {
	    index_set.insert(M_cols[pos]);
	    index_set.insert(M_rows[pos]);
	  }

	// convert to vector
	M_unique_indices.assign(index_set.begin(), index_set.end());
	// set flag
	M_unique_indices_are_there = true;
      }

      void
      M_find_unique_cols()
      {
	// use an ordered set temporarily
	std::set<Index> col_set;
	for (Count pos=0; pos<num_nonzeros(); ++pos)
	  {
	    col_set.insert(M_cols[pos]);
	  }

	// convert to vector
	M_unique_cols.assign(col_set.begin(), col_set.end());
	// set flag
	M_unique_cols_are_there = true;
      }

      Index_Vector M_cols;
      Index_Vector M_rows;
      Real_Vector  M_values;

      Index_Vector M_unique_indices;
      bool M_unique_indices_are_there = false;

      Index_Vector M_unique_cols;
      bool M_unique_cols_are_there = false;

    }; // class Sparse_Matrix

  } // namespace util
} // namespace highs::bilevel
#endif // UTIL_SPARSE_MATRIX_CCT

// Local Variables:
// mode:C++
// End:
