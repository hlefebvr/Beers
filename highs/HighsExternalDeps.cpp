/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_data/HighsExternalDeps.cpp
 * @brief Defines the set of external features available
 */

#include "HighsExternalDeps.h"

namespace HighsExtras {

#ifdef ZLIB_FOUND
constexpr bool __zlib_enabled = true;
#include "zlib.h"  // defines ZLIB_VERSION
#else
constexpr bool __zlib_enabled = false;
#define ZLIB_VERSION "unknown"
#endif

const HighsExtrasFeatureInfo highs_family_info_[] = {
    {"pdqsort", "git:b1ef26a", "Zlib", true},
    {"zstr", "1.0.6", "MIT", __zlib_enabled},
    {"ZLIB", ZLIB_VERSION, "Zlib", __zlib_enabled}};

// defined in cpp to avoid link issues with BUILD_SHARED_LIBS
const HighsExtrasFeatureInfo* highs_family::getInfo() {
  return highs_family_info_;
}

}  // namespace HighsExtras