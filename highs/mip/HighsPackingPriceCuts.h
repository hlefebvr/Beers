#ifndef MIP_HIGHS_PACKING_PRICE_CUTS_H_
#define MIP_HIGHS_PACKING_PRICE_CUTS_H_

#include <limits>
#include <vector>

#include "mip/HighsSeparator.h"

class HighsMipWorker;
const std::string kPackingPriceSepaString = "Separation: Packing resource bounds";

// Actual production cutoff arithmetic, also available for focused tests.
// kHighsInf denotes an unknown/unsupported upper certificate.
double packingPriceIncumbentUpperBound(double snapshot, double offset,
                                      double total_profit, double feastol);

// For producer-certified packing KKT models, capacity_i*pi_i <= p'y.
// An incumbent value U yields a cutoff-conditional bound pi_i <= U/b_i.
// These rows are globally valid in the improving objective sublevel and
// never claim infeasibility of worse feasible points or a local subtree.
class HighsPackingPriceCuts : public HighsSeparator {
 public:
  HighsPackingPriceCuts(const HighsMipSolver& solver,
                        const HighsMipWorker& worker)
      : HighsSeparator(solver, kPackingPriceSepaString), worker_(&worker) {}
  void separateLpSolution(HighsLpRelaxation& relaxation,
                          HighsLpAggregator& aggregator,
                          HighsTransformedLp& transformed,
                          HighsCutPool& cutpool) override;

 private:
  const HighsMipWorker* worker_;
  HighsInt cached_generation_ = -2;
  double last_upper_ = std::numeric_limits<double>::infinity();
  std::vector<double> emitted_cap_;
};
#endif
