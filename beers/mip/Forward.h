/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/mip/Forward.h
 * @brief Forward declarations of the Beers types that the forked MIP
 * headers name.
 */
#ifndef BEERS_MIP_FORWARD_H_
#define BEERS_MIP_FORWARD_H_

namespace beers {
class NodeRelaxation;
namespace mip {
class TreeSearchDriver;
struct ComplBranchingState;
struct ComplBranchCandidate;
struct SeparationDiagnostics;
struct ProbePassConfig;
struct ProbePassOutputs;
struct ProbeProof;
}  // namespace mip
}  // namespace beers

#endif  // BEERS_MIP_FORWARD_H_
