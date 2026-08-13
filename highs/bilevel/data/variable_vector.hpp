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
    class VariableVector
    {
    public:

      /** @name  Type definitions. */
      //@{
      using Real      = T_Real;
      using Dimension = T_Dimension;
      using Count     = T_Count;
      using Index     = Dimension;

      using RealVector  = std::vector<Real>;
      using CharVector  = std::vector<char>;
      using StringVector = std::vector<std::string>;
      //@}

      /**
       *  @brief  Empty constructor.
       */
      VariableVector() {}

      /**
       *  @brief  Constructor.
       */
      VariableVector(Dimension size)
	: lbs_(size),
	  ubs_(size),
	  types_(size),
	  names_(size)
      {}

      void
      resize(Dimension size)
      {
	lbs_.resize(size);
	ubs_.resize(size);
	types_.resize(size);
	names_.resize(size);
      }


      void
      // @todo  TK  naming "+_at_pos"?
      add_entry(Index position, Real lb, Real ub, char type, std::string name="")
      {
	lbs_[position] = lb;
	ubs_[position] = ub;
	types_[position] = type;
	names_[position] = name;
      }


      const Dimension size() const { return Dimension(lbs_.size()); }

      /** @name Getter methods. */
      //@{
      // by reference: callers (ModelBuilder::variables and friends) only
      // read; returning by value copied four vectors per call
      const RealVector& lbs()     const { return lbs_; }
      const RealVector& ubs()     const { return ubs_; }
      const CharVector& types()   const { return types_; }
      const StringVector& names() const { return names_; }

      const Real lb(Index index)          const { require(index < size()); return lbs_[index]; }
      const Real ub(Index index)          const { require(index < size()); return ubs_[index]; }
      char type(Index index)              const { require(index < size()); return types_[index]; }
      const std::string name(Index index) const { require(index < size()); return names_[index]; }
      //@}

    private:

      /** @name  Vector data. */
      //@{
      RealVector lbs_;     //< Vector of lower bounds
      RealVector ubs_;     //< Vector of upper bounds
      CharVector types_;   //< Vector of types
      StringVector names_; //< Vector of names
      //@}

    }; // class VariableVector

  } // namespace util
} // namespace highs::bilevel
#endif // UTIL_VARIABLE_VECTOR_CCT

// Local Variables:
// mode:C++
// End:
