/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/lp_data/BilevelAnnotationDeletion.h
 * @brief The remap of the bilevel annotations through a column or row
 * deletion of the solver object's model (defined in
 * beers/lp_data/SolverBilevelMembers.cpp).
 */
#ifndef BEERS_LP_DATA_BILEVEL_ANNOTATION_DELETION_H_
#define BEERS_LP_DATA_BILEVEL_ANNOTATION_DELETION_H_

#include <vector>

#include "io/HighsIO.h"
#include "lp_data/HighsLp.h"
#include "util/HighsInt.h"

struct HighsIndexCollection;

namespace beers {

// The old -> new index map of a deletion: map[old] is the entry's index
// after compaction, or -1 if the entry was deleted.
std::vector<HighsInt> buildDeleteIndexMap(
    const HighsIndexCollection& index_collection, const HighsInt entry_dim);

// Push a column and/or row deletion through lp.bilevel_.
void deleteBilevelAnnotations(HighsLp& lp,
                              const std::vector<HighsInt>* col_map,
                              const std::vector<HighsInt>* row_map,
                              const HighsLogOptions& log_options);

}  // namespace beers

#endif  // BEERS_LP_DATA_BILEVEL_ANNOTATION_DELETION_H_
