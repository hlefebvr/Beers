// The registration hook of the engine's simplex solver implementation
// (see BeersSimplexSolver.h)
// Available under the MIT License; see LICENSE.
#include "lp_data/BeersSimplexSolver.h"

namespace {
// Constant-initialised, so a registration made during the dynamic
// initialisation of another translation unit is never overwritten.
BeersSimplexFactory registered_factory = nullptr;
}  // namespace

void setBeersSimplexFactory(BeersSimplexFactory factory) {
  registered_factory = factory;
}

BeersSimplexFactory beersSimplexFactory() { return registered_factory; }

const BeersSimplexAnswerNote& BeersSimplexSolver::answerNote() const {
  static const BeersSimplexAnswerNote generic;
  return generic;
}
