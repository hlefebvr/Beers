// -----------------------------------------------------------------------------
/// @file
/// @brief  The relaxation mode of the bilevel solve (beers::core::RelaxationMode
///         in solver.h and kkt_reformulation.h).
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef BEERS_PADM_RELAXATION_MODE_H
#define BEERS_PADM_RELAXATION_MODE_H 1

namespace beers
{
  namespace padm_heuristic
  {
    /**
     *  @brief  Relaxation mode for integer/binary variables.
     *          - NONE: no relaxation.
     *          - MIP_LP: relax lower-level integer/binary to continuous (mip-lp).
     *          - LP_LP: relax both levels' integer/binary to continuous (lp-lp).
     */
    enum class RelaxationMode { NONE, MIP_LP, LP_LP };
  } // namespace padm_heuristic
} // namespace beers

#endif // BEERS_PADM_RELAXATION_MODE_H
