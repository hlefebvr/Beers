// -----------------------------------------------------------------------------
/// @file
/// @brief  Status codes for the HiGHS standalone LP-LP bilevel solver.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef HIGHS_BILEVEL_STATUS_CODES_CCT
#define HIGHS_BILEVEL_STATUS_CODES_CCT 1

namespace highs::bilevel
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
} // namespace highs::bilevel

#endif // HIGHS_BILEVEL_STATUS_CODES_CCT
