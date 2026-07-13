/** ----------------------------------------------------------------------------
 * @file
 * @brief Simple programming by contract realization using assertions
 *
 * @author Martin Schmidt (stolen from Marc C. Steinbach)
 * -------------------------------------------------------------------------- */

/*
 * If any of the following debugging options are enabled,
 * we will implement them using assert(...),
 * in addition to any previously defined assertion macros.
 */
#if DEBUG_PRECON || DEBUG_POSTCON || DEBUG_INVAR
#include <cassert>
#endif

// Preconditions

#undef	require
#if DEBUG_PRECON
#define require(EX)assert(EX)
#else
#define	require(EX)((void)0)
#endif

// Postconditions

#undef	ensure
#if DEBUG_POSTCON
#define ensure(EX)assert(EX)
#else
#define	ensure(EX)((void)0)
#endif

// Invariants

#undef	invariant
#if DEBUG_INVAR
#define invariant(EX)assert(EX)
#else
#define	invariant(EX)((void)0)
#endif


// Local Variables:
// mode:C++
// End:
