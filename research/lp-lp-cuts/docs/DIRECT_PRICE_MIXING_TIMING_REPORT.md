# Direct competitive-price mixing: complete OR15 timing evidence

The direct KKT price-mixing cuts are **negative on this complete five-case screen**. Control solves 5/5; ten direct rounds solve 4/5 and lose `_7`. All four common solves are slower, with candidate/control shifted geometric mean ratios **1.200869** (shift 1) and **1.201217** (shift 10). Direct mixing plus radial solves 5/5 but is slower overall than both control and radial alone. These results support retaining the method as a default-off research option and do not establish automatic activation for 15-resource cases.

## Scope, configuration and integrity

All `OR30x100-0.50_{5,6,7,9,10}.dat-50` cases ran at seed 0 and 300 seconds including preparation/certification, with three concurrent single-thread jobs and four sequential arms: control, uniform radial alone, ten direct mixing rounds, and ten direct rounds plus radial. Every arm uses source `c941b6cc7727680aec3e17ebcee9b2c01473c8b7` and the same immutable executable/private-library pin as [the complete OR35 census](AUTO_HIGHER_OR35_CENSUS_REPORT.md). Saved Release validation finishes 217/217 bilevel tests and 15/15 focused LP/MIP/automatic controls.

This analysis independently rehashed all eight pin-manifest entries and all 80 entries in the shared OR35/OR15 input manifest, with no mismatch; forced `ldd` resolves the private pinned library. All **20/20** expected logs have completion footers, final solver `Timing` and the expected terminal status/exit code. All **24/24** actual-configuration known-objective preflights pass. The [analysis](../results/or15_direct_mixing/analysis.json) and [integrity audit](../results/or15_direct_mixing/integrity.json) report zero status/reference flags and zero flags across all six arm pairs. Source/pin metadata, [input manifest](../results/or15_direct_mixing/input-manifests.json), [frozen protocol](../results/or15_direct_mixing/protocol.md), [plan](../results/or15_direct_mixing/or15-direct-mixing-plan.json) and [complete original table](../results/or15_direct_mixing/per-instance-table.md) are retained. The protocol's “queued” wording describes launch state; all four arms are complete and finalized.

`HBS_PACKING_PRICE_MIXING_CUTS=1` and `HBS_PACKING_PRICE_MIXING_ROUNDS=10` select the direct arms; `HBS_RADIAL_POLICY_BOUND=1` selects the radial arms. Critical/vector parents and vector primal are explicitly zero in every arm. The recorded 60-second vector child allowance does not activate that disabled parent. Other experimental producers, including auxiliary simplex mixing, are zero. No cached primal candidate is injected and no main branching policy changes. Preparation, clone probes, repair and delivery are inside the direct producer's shared ten-second/user allowance and are included in the solver times.

## Complete timing and node tables

Seconds, all five predefined cases in every arm. `TL` is a completed 300-second limit; “Optimal” uses the solver's 0.01% relative gap tolerance. All results are Optimal except direct-only `_7`, which ends at **0.791% gap**, versus a completed control solve in 298.99 seconds.

| Case suffix | Control | Radial | Direct 10 | Direct 10 + radial |
|---:|---:|---:|---:|---:|
| 10 | 142.79 | 131.75 | 154.89 | 214.46 |
| 5 | 140.09 | 111.91 | 168.77 | 145.63 |
| 6 | 159.12 | 207.16 | 196.44 | 192.15 |
| 7 | 298.99 | 288.60 | 300.00 TL | 264.82 |
| 9 | 193.59 | 205.59 | 249.51 | 213.00 |

| Case suffix | Control nodes | Radial nodes | Direct 10 nodes | Direct 10 + radial nodes |
|---:|---:|---:|---:|---:|
| 10 | 218,093 | 230,430 | 226,500 | 321,560 |
| 5 | 239,792 | 214,492 | 264,761 | 232,751 |
| 6 | 290,494 | 387,706 | 295,390 | 315,865 |
| 7 | 530,676 | 559,169 | 484,051 | 365,663 |
| 9 | 322,138 | 401,652 | 355,372 | 339,752 |

Every pair is retained below. Ratios use the common solved cases of that pair and values above one favor the denominator. Gained/lost counts refer to the numerator arm. The only lost solve is direct-only `_7` against control and against radial; combined versus direct-only gains that same case.

| Numerator / denominator | Common | Gained / lost | Faster / slower | Shift 1 ratio | Shift 10 ratio |
|---|---:|---|---|---:|---:|
| radial / control | 5 | 0 / 0 | 3 / 2 | 0.996844 | 0.997920 |
| direct / control | 4 | 0 / 1 | 0 / 4 | 1.200869 | 1.201217 |
| direct-radial / control | 5 | 0 / 0 | 1 / 4 | 1.129259 | 1.128228 |
| direct / radial | 4 | 0 / 1 | 1 / 3 | 1.194982 | 1.193469 |
| direct-radial / radial | 5 | 0 / 0 | 2 / 3 | 1.132834 | 1.130579 |
| direct-radial / direct | 4 | 1 / 0 | 3 / 1 | 0.999398 | 0.999257 |

Radial alone is effectively tied in aggregate with control (0.996844 / 0.997920), with three faster and two slower cases. It still has substantial individual regressions: `_6` 159.12→207.16 seconds and `_9` 193.59→205.59. Direct alone regresses on all four common solves: `_10` +12.10 seconds, `_5` +28.68, `_6` +37.32 and `_9` +55.92, and loses `_7`. Combined regresses against control on `_10` +71.67, `_5` +5.54, `_6` +33.03 and `_9` +19.41; only `_7` improves (298.99→264.82). Against radial alone, combined is slower on `_10`, `_5` and `_9`, faster on `_6` and `_7`, with overall ratios 1.132834 / 1.130579. The isolated `_7` improvement does not justify a filename-specific switch.

## What the producer actually does

All ten enabled producer logs match the guarded domain and deliver **ten independently valid support rows in ten rounds**: 100 delivered direct rows total. Each logs **20 clone probes and ten captures**, all with `source=annotated-root-kkt-primal-dual`; totals are 200 probes and 100 captures. There is no LP-clone fallback in the reported final source. These are original KKT rows involving leader, follower and resource-dual columns, selected from captured primal/dual points. An independently guarded continuous-leader upper seed defines the competitive domain. Actual follower stationarity/layout, nonnegative duals, unit gates, bound-dual restrictions, continuous target leaders, and complete complementarity coverage are checked; outward one-sided coefficient repair owns validity. A favorable seed objective or large logged violation is not itself a certificate or a timing result.

| Case suffix | Arm | Seed LP solves | Nonzero tau count | Reported iterations | Producer seconds | First / last probe objective |
|---:|---|---:|---:|---:|---:|---|
| 10 | direct | 26 | 519 | 4586 | 0.385964 | 17855.6 / 17855.6 |
| 10 | direct-radial | 26 | 346 | 2290 | 0.300228 | 23670.9 / 23670.9 |
| 5 | direct | 28 | 514 | 4760 | 0.383260 | 18429.9 / 18429.9 |
| 5 | direct-radial | 28 | 346 | 2329 | 0.297962 | 24048.2 / 24048.2 |
| 6 | direct | 22 | 508 | 4990 | 0.376972 | 17625.8 / 17625.8 |
| 6 | direct-radial | 22 | 355 | 2200 | 0.302212 | 22991.1 / 22991.1 |
| 7 | direct | 32 | 523 | 4602 | 0.385951 | 18018.5 / 18018.5 |
| 7 | direct-radial | 32 | 365 | 2207 | 0.295557 | 23376.2 / 23376.2 |
| 9 | direct | 28 | 513 | 4504 | 0.381010 | 18282 / 18282 |
| 9 | direct-radial | 28 | 380 | 2354 | 0.298178 | 23555.5 / 23555.5 |

Each enabled arm totals 136 seed LP solves. Direct-only reports 23,442 iterations and 2,577 nonzero-tau entries, at 0.376972–0.385964 seconds per case; combined reports 11,380 iterations and 1,792 nonzero-tau entries, at 0.295557–0.302212 seconds. These are producer diagnostics; reported direct iterations do not include all nested annotated-probe work and are not a complete effort budget. The shared wall/user limit also covers that work. Every direct log retains a positive repaired final-round violation (about 14,507–16,804), yet its first and last probe objective are unchanged at printed precision. Separation of a point does not imply that the objective minimum improves.

Every radial-enabled case installs one early objective row with `automatic_exact=0` and all **16/16** radial branches certified: ten radial rows total over the two enabled arms. Producer times are about 0.019 seconds. This is explicit broad radial activation, not the automatically guarded exact-closure policy in the OR35 census.

First main-root bounds after ordinary separation, rounded as printed:

| Case suffix | Control | Radial | Direct 10 | Direct 10 + radial |
|---:|---:|---:|---:|---:|
| 10 | 17855.6 | 23670.9 | 17855.6 | 23670.9 |
| 5 | 18429.9 | 24048.2 | 18429.9 | 24048.2 |
| 6 | 17625.8 | 22991.1 | 17625.8 | 22991.1 |
| 7 | 18018.5 | 23376.2 | 18018.5 | 23376.2 |
| 9 | 18282 | 23555.5 | 18282 | 23555.5 |

The direct-only bounds equal control in all five cases. Combined bounds equal radial alone in all five cases. They also equal each direct arm's first and last annotated-probe objective. The radial floor accounts for the objective-bound lift; this experiment shows **no additional root objective-bound gain from direct mixing**. Rows can change joint geometry, incumbent timing and the search tree despite this equality, but the complete timing/node results do not show dependable benefit. One separate 64-round mechanism diagnostic also left its root bound unchanged at higher preparation cost; it is not an additional timing arm and is excluded from these aggregates.

## Decision and limits

Retain direct competitive-price mixing as default-off. The completed screen is a meaningful negative even though it successfully separates every captured point and installs all requested rows cheaply. A further method needs evidence of stronger effective relaxation or reliable search improvement; successful delivery and nonzero tau alone are insufficient selection criteria. All five instances have the same 100-item, 15-resource and 15-leader-budget structural class; the single favorable combined case is not an automatic structural family.

This single paired seed does not estimate long-run variability, and the five-case cohort is not the full benchmark library. It does establish that the predefined direct-ten configuration fails to improve this complete cohort, with the lost solve and every regression included. Direct KKT mixing refuses MIP-LP/integer-target use and unsupported scaling, layout, objective or dual bounds; it does not affect ordinary MIP defaults. Auxiliary price-box simplex mixing is a different default-off experiment and is not activated here. No automatic 15-resource activation or default change follows from this report.
