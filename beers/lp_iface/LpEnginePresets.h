// Available under the MIT License; see LICENSE.
// The configurations of the Beers LP engines the adapter builds: an engine
// that answers alone (the simplex interface's engine and the cold route's
// engine for a reduced LP), the node route's workspace engine and the
// cleanup lane's engine.  Each caller applies its preset where it set the
// fields itself: the standalone and the cleanup lane presets before load,
// the node workspace preset after it.
#ifndef LP_IFACE_LP_ENGINE_PRESETS_H_
#define LP_IFACE_LP_ENGINE_PRESETS_H_

#include <algorithm>
#include <cstdint>

#include "beers/lp/DualSimplex.h"

namespace lp_iface_engine_presets {

// An engine that answers alone: certified infeasibility, the standalone
// recoveries of the dual loop and entry perturbation on every solve, cold
// ones included, at the caller's feasibility tolerances; the random seed
// salts the engine's random choices (0: the fixed ones).  recover_declines:
// the engine's own restarts before a decline (Config::recoverDeclines).
inline void applyStandalonePreset(beers::lp::DualSimplex& ds, double primal_tolerance, double dual_tolerance,
                                  uint32_t random_seed, bool recover_declines) {
  ds.tolerances().primal = primal_tolerance;
  ds.tolerances().dual = dual_tolerance;
  beers::lp::Config& cfg = ds.config();
  cfg.certifiedInfeasible = true;
  cfg.standalone = true;
  cfg.entryPerturb = true;
  cfg.perturbColdSolves = true;
  cfg.recoverDeclines = recover_declines;
  cfg.seed = uint64_t(random_seed);
}

// The node route's workspace engine, after its load.  LPs of models
// outside the pair-tree route (mip_lp: integer branching, sub-MIP trees)
// run without the zero-cost entry perturbation.  It is tuned for the pair
// trees' vertex choice; on integer-branching trees it moves the trees off
// the reference solver's.  The users of these settings are the probe
// re-solves of such models.  Pair-tree node LPs take the artificial box as
// mode 3's phase-1 side (Config::phase1ArtificialBox).  A decline leaves
// the request unanswered (its caller handles it) and costs the engine's
// next start: the engine restarts by itself first (DualSimplex::recover).
inline void applyNodeWorkspacePreset(beers::lp::Config& cfg, bool mip_lp) {
  if (mip_lp)
    cfg.entryPerturb = false;
  else
    cfg.phase1ArtificialBox = true;
  cfg.recoverDeclines = true;
}

// The cleanup lane's engine (the lambda-cleanup auxiliary LP), before its
// load; perturb: the LP has at least the lane's perturbation row count.
inline void applyCleanupLanePreset(beers::lp::DualSimplex& ds, double primal_tolerance, double dual_tolerance,
                                   uint32_t random_seed, bool perturb) {
  ds.tolerances().primal = primal_tolerance;
  ds.tolerances().dual = dual_tolerance;
  beers::lp::Config& cfg = ds.config();
  // The lane keeps the certified infeasibility rule (the node LPs use the
  // native solver's absolute rule): an Infeasible answer here is
  // not a node-LP status but a subtree prune (kInfeasiblePrune, on the
  // feastol-widened rows of the correctness contract), so it must survive
  // the tolP relaxation; and the lane's unproven declines are rare
  // (2026-11-15 panel: 8 / 19 per 5 enigma-0.9 runs, none elsewhere), so
  // the certified rule costs nothing.  The rays it refuses are claimed
  // by the recovery chain's tolerance claim only in the re-solve at the
  // standard tolerance (BeersLpCleanupLane).
  cfg.certifiedInfeasible = true;
  // A zero-cost perturbation would act on the unweighted lambdas, i.e.
  // change which point of the optimal face is returned.
  cfg.entryPerturb = false;
  // Primal tolerance 1e-9: at 1e-7 the engine's optimum leaves basic
  // logicals up to tolP outside their (feastol-widened) rows, and these
  // LPs are badly conditioned (huge row duals), so the objective could
  // fall visibly below the true optimum.  Infeasible claims keep the
  // rounding margin plus the (now 1e-9) relaxation.  DSE weights by the
  // approximate update (no tau FTRAN), which is cheaper per call.
  ds.tolerances().primal = std::min(primal_tolerance, 1e-9);
  cfg.weightUpdate = 2;
  // Entry perturbation: on warm and cold solves and with free
  // structurals, on the large cleanup LPs (perturb).  The large cleanup
  // LPs (thousands of near-equality rows, mostly zero-cost lambdas) are
  // dual degenerate in nearly every ratio test; unperturbed, the dual path
  // crawls.
  if (perturb) {
    cfg.entryPerturb = true;
    cfg.perturbColdSolves = true;
    cfg.perturbFreeAbort = 0;
  }
  // A decline leaves the request unanswered and costs the lane's next
  // cold start: the engine restarts by itself first
  // (DualSimplex::recover).
  cfg.recoverDeclines = true;
  // No tolerance claim at the lane's own primal tolerance (below the
  // standard one): such an LP is often feasible at the standard
  // tolerance.  The lane's re-solve at the standard tolerance takes it.
  cfg.toleranceClaim = false;
  cfg.seed = uint64_t(random_seed);
}

}  // namespace lp_iface_engine_presets

#endif
