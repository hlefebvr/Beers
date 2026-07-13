// -----------------------------------------------------------------------------
/// @file
/// @brief  Variable vector class
///
/// @author  Martin Schmidt
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef UTIL_VARIABLE_VECTOR_CCT
#define UTIL_VARIABLE_VECTOR_CCT 1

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

    /**
     * @brief  @todo TK doc!
     *
     */
    template<typename T_Real, typename T_Dimension, typename T_Count>
    class Variable_Vector
    {
    public:

      /** @name  Type definitions. */
      //@{
      using Real      = T_Real;
      using Dimension = T_Dimension;
      using Count     = T_Count;
      using Index     = Dimension;

      using Real_Vector  = std::vector<Real>;
      using Char_Vector  = std::vector<char>;
      using String_Vector = std::vector<std::string>;
      //@}

      /**
       *  @brief  Empty constructor.
       */
      Variable_Vector() {}

      /**
       *  @brief  Constructor.
       */
      Variable_Vector(Dimension size)
	: M_lbs(size),
	  M_ubs(size),
	  M_types(size),
	  M_names(size)
      {}

      void
      resize(Dimension size)
      {
	M_lbs.resize(size);
	M_ubs.resize(size);
	M_types.resize(size);
	M_names.resize(size);
      }


      void
      // @todo  TK  naming "+_at_pos"?
      add_entry(Index position, Real lb, Real ub, char type, std::string name="")
      {
	M_lbs[position] = lb;
	M_ubs[position] = ub;
	M_types[position] = type;
	M_names[position] = name;
      }


      const Dimension size() const { return Dimension(M_lbs.size()); }

      /** @name Getter methods. */
      //@{
      const Real_Vector lbs()     const { return M_lbs; }
      const Real_Vector ubs()     const { return M_ubs; }
      const Char_Vector types()   const { return M_types; }
      const String_Vector names() const { return M_names; }

      const Real lb(Index index)          const { require(index < size()); return M_lbs[index]; }
      const Real ub(Index index)          const { require(index < size()); return M_ubs[index]; }
      char type(Index index)              const { require(index < size()); return M_types[index]; }
      const std::string name(Index index) const { require(index < size()); return M_names[index]; }
      //@}

    private:

      /** @name  Vector data. */
      //@{
      Real_Vector M_lbs;     //< Vector of lower bounds
      Real_Vector M_ubs;     //< Vector of upper bounds
      Char_Vector M_types;   //< Vector of types
      String_Vector M_names; //< Vector of names
      //@}

    }; // class Variable_Vector

  } // namespace util
} // namespace highs::bilevel
#endif // UTIL_VARIABLE_VECTOR_CCT

// Local Variables:
// mode:C++
// End:
