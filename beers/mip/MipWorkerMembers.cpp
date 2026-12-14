/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Members of HighsMipWorker written for Beers: the search reset that keeps
// or rebuilds the node relaxation.  The forked
// beers/forked/mip/HighsMipWorker.cpp keeps the upstream members.
#include <memory>
#include <utility>

#include "beers/node/node_relaxation_registry.h"
#include "mip/HighsMipSolverData.h"
#include "mip/HighsMipWorker.h"

void HighsMipWorker::resetSearch(SearchOrigin origin) {
  const beers::NodeRelaxationSetup setup{*this, lp_, mipdata_.numRestarts};
  std::unique_ptr<beers::NodeRelaxation> relaxation =
      origin == SearchOrigin::kSameRoot
          ? search_ptr_->relaxation().clone(setup)
          : beers::createNodeRelaxation(setup);
  search_ptr_.reset();
  search_ptr_ =
      std::unique_ptr<HighsSearch>(new HighsSearch(*this, getPseudocost()));
  search_ptr_->setRelaxation(std::move(relaxation));
}
