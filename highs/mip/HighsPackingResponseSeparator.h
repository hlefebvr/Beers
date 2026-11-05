#ifndef HIGHS_MIP_PACKING_RESPONSE_SEPARATOR_H_
#define HIGHS_MIP_PACKING_RESPONSE_SEPARATOR_H_

#include "mip/HighsSeparator.h"

// Root-only, globally pooled cuts. A separate provider certifies an open
// raw-follower-free region; the numerical kernel certifies the cone cut.
class HighsPackingResponseSeparator : public HighsSeparator {
  const HighsMipSolver& mip_;
 public:
  explicit HighsPackingResponseSeparator(const HighsMipSolver& mip);
  void separateLpSolution(HighsLpRelaxation& lp,
                          HighsLpAggregator& aggregator,
                          HighsTransformedLp& transformed,
                          HighsCutPool& pool) override;
};
#endif
