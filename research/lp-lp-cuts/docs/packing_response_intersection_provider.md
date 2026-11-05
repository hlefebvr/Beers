# Raw fixed-response provider for intersection cuts

The new source-only provider is
`highs/bilevel/core/packing_response_intersection.{h,cpp}`. It does not
construct the LP cone, remap facets, publish cuts or mutate a target model.
Those duties belong to the root-owned MIP integration and the separate
intersection-cut kernel. No builds, LPs or native tests were run while
preparing this provider; central validation remains required.

`produce(raw, original_point, wall_cap, settings)` accepts a genuine
pre-bilevel-presolve snapshot. It detects the strict packing/unit-gate class
internally and solves at most one serial pure-follower LP using the native
solver-neutral auxiliary interface. Only raw follower resource rows enter
that LP; leader rows are never imposed on the competitor. Original leader
values select availability upper bounds for guidance. Selected-optimum
follower pins, model-effective bounds and native follower-response services
are not used.

The provider's shared maximum is0.25 seconds, including detection, setup,
guidance and repair, subject to ordinary solver return latency. A small
reserve is withheld before the guidance solve for certification. The simplex
iteration cap is200000. An exhausted allowance or unsupported class returns
no set. LP status and reported objective are retained as diagnostics only.
A finite candidate from an interrupted solve can still be useful, but it
must pass the same independent proof as any other candidate.

The candidate is clipped to genuine unit/available bounds, scaled for raw
resource overloads and shrunk toward zero. The shrink ratio is guided by the
midpoint between candidate and selected profits. It need not be numerically
exact: the final represented response q and every resulting facet are checked
afresh. No tiny positive support coordinate is silently removed.

The pure `certify_response(data,nx,point,q,settings)` rechecks finite positive
profits, nonnegative raw resources, positive capacities, unit q boxes, all
resource loads, genuine gate-partner indices, an outward lower profit, an
outward upper current profit, and strict represented apex margins. It uses
round-to-nearest IEEE arithmetic with outward long-double operations; unsafe
arithmetic modes refuse. Unresolved resource equality is conservatively
refused. It returns either the entire free set or no set.

For every positive q_i it returns the original-column facet
`x_partner_i<=down(1-q_i)`. It also returns the complete original follower
profit facet `sum_i p_i*y_i<=lower(p'q)`, including profit terms whose
response coordinate is zero. Omitting such a term could enlarge the free set
and invalidate it. Downward thresholds shrink the free region and are safe
only when the returned apex margins remain strictly positive.

For any point in the free set's interior, these inequalities imply that q
is genuinely feasible for its follower and strictly improves its selected
profit. Thus no follower-optimal point lies inside. The argument applies to
continuous followers and uses neither a dual bound nor an integer plus-one
enlargement. Original integer type metadata is not modified by the provider.
Root/deeper-node scope of the eventual cut is decided by the cone and the
MIP integration, not by this raw response certificate.

`Result` retains the represented q, all original facets, lower/current profit
enclosures, guidance LP count/status/iterations, LP-only response_seconds,
whole-provider seconds and refusal reason. Native proof traces should retain
q explicitly. Downward-rounded availability thresholds alone do not uniquely
recover it for an independent raw-resource replay.

The new `check/bilevel/TestPackingResponseIntersection.cpp` source covers:
reversed gate maps; complete profit facets with zero-q coordinates; invalid
resource loads and conservative equality refusal; bad boxes and nonfinite
inputs; boundary-apex rejection; duplicate partners; unsupported rounding;
actual bounded guidance followed by status-independent recertification; and
zero-budget no-solve behavior. The test returns nonzero if its checks fail.
It is prepared for root registration and execution; it has not been built or
run by this agent. Existing native source, CMake, options and tests were not
edited by the provider task.

The geometry and prior-art scope remain in
[strategy_free_cone_candidate.md](strategy_free_cone_candidate.md). This is
an implementation of known fixed-response bilevel-free intersection geometry,
not a novelty or performance claim.
