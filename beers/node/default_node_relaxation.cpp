/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Node-relaxation interface of the Beers solver                      */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#include "beers/node/default_node_relaxation.h"

#include "mip/HighsLpRelaxation.h"

namespace beers {

DefaultNodeRelaxation::DefaultNodeRelaxation(HighsLpRelaxation& lp)
    : lp_(&lp) {}

const char* DefaultNodeRelaxation::name() const { return "default"; }

}  // namespace beers
