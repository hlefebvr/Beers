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
  namespace highs_bilevel
  {
    enum class Status_Code : int
    {
      INPROGRESS           = 0,
      OPTIMAL              = 1,
      SUBOPTIMAL           = 2,
      INFEASIBLE           = 3,
      INFEASIBLE_OR_UNBOUNDED = 4,
      UNBOUNDED            = 5,
      TIME_LIMIT           = 6,
      NUMERIC              = 7,
      OUT_OF_MEMORY        = 8
    };
  } // namespace highs_bilevel
} // namespace highs::bilevel

#endif // HIGHS_BILEVEL_STATUS_CODES_CCT
