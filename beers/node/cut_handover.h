/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Node-relaxation interface of the Beers solver                      */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file node/cut_handover.h
 * @brief Node separation for a relaxation without a joint LP: the cut
 * pools are separated at the relaxation's point and the rows handed over.
 *
 * Every row of the pools is globally valid.  A row the relaxation refuses
 * (cutRowSupport) is released at once and stays in its pool, where it
 * keeps propagating on the domains, ages by the pool's own rule and is
 * offered again at the next separation: refusing rows can only weaken the
 * relaxation, never the search's correctness.
 */
#ifndef BEERS_NODE_CUT_HANDOVER_H_
#define BEERS_NODE_CUT_HANDOVER_H_

#include <cstdint>
#include <vector>

class HighsDomain;
class HighsMipWorker;
class HighsLp;
namespace beers {
namespace mip {
struct LambdaCleanup;
}  // namespace mip

class NodeRelaxation;

// Columns that cannot safely be handed to a primal-only relaxation.
std::vector<uint8_t> nodeCutDualMask(const HighsLp& model,
                                     const mip::LambdaCleanup& cleanup);

// Separates the worker's and the global cut pool at the relaxation's last
// point, hands the rows it supports over through acceptCuts, releases the
// others, and ages the worker's pool.
void separateCutsForRelaxation(HighsMipWorker& worker, HighsDomain& localdom,
                               NodeRelaxation& relaxation);

}  // namespace beers

#endif
