// -----------------------------------------------------------------------------
/// @file
/// @brief  Status codes for the HiGHS standalone LP-LP bilevel solver.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef BEERS_STATUS_CODES_CCT
#define BEERS_STATUS_CODES_CCT 1

namespace beers
{
  namespace core
  {
    enum class StatusCode : int
    {
      INPROGRESS           = 0,
      OPTIMAL              = 1,
      SUBOPTIMAL           = 2,
      INFEASIBLE           = 3,
      TIME_LIMIT           = 6,
      NUMERIC              = 7,
      MEMORY_LIMIT         = 8
    };
  } // namespace core
} // namespace beers

#endif // BEERS_STATUS_CODES_CCT
