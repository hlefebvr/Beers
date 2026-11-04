# Corrected complete OR810: AUTO versus NONE

All 1,620 logs are complete, all 810 paired cases are retained, twelve actual-profile preflights passed, and objective/status/reference checks report zero flags. AUTO solves 650 cases versus 624 for NONE: 26 gained and no lost solves. Among the 624 common solves, shifted geometric-mean time ratios AUTO/NONE are 0.579711 and 0.552623 (shifts 1 and 10).

Both arms use native commit f408ba96e, the same sealed executable/private library, seed zero, 300 seconds including preparation, three jobs and one thread. The original two false infeasibility cases now solve optimally in both arms. The earlier defective-kernel census remains quarantined. The full quiet-log archive and its SHA are recorded in postprocess-complete.json; an archive filename expectation was repaired without modifying the sealed pin, analyses, measurements or flags.

| Resources | Cases | NONE solved | AUTO solved | Gained/lost | Common time ratio: shift 1 / 10 |
|---:|---:|---:|---:|---:|---:|
| 1 | 270 | 270 | 270 | 0/0 | 0.642089 / 0.610082 |
| 2 | 90 | 80 | 90 | 10/0 | 0.352958 / 0.316258 |
| 4 | 90 | 60 | 69 | 9/0 | 0.747002 / 0.665638 |
| 5 | 90 | 55 | 61 | 6/0 | 0.639010 / 0.498086 |
| 9 | 90 | 60 | 60 | 0/0 | 0.314858 / 0.239555 |
| 15 | 90 | 39 | 40 | 1/0 | 0.932452 / 0.900348 |
| 29 | 90 | 60 | 60 | 0/0 | 0.329424 / 0.266488 |

AUTO is a portfolio comparison including four/five-resource cached-primal preparation. It does not isolate density cuts. Density activates on only 150 cases in AUTO, all with 100 items and at least four resources, publishing 1,860 caps with no auxiliary solves. The full 810-case packing-only arm has passed six actual-profile preflights and is running on the same pin with the other new families and cached primals disabled. Its results will determine whether simplification is supported; no method has been removed.

Regressions are retained: among common solves, AUTO is faster on 377, slower on 208 and equal on 39. The rho=0.75 cohort has 270 common solves and ratios 1.978856/2.332350. No performance assertion is based on a favorable filtered subset. This is a single-seed full census, with controlled repeats needed for material borderline conclusions.

All 810 cases have historical reference intervals, but only 642 have a historical optimal result and SOS1-KKT evidence covers 61. Historical input hashes are unavailable; exact-name membership and duplicated database rows do not constitute independent full-population CPLEX certification. Known invalid historical endpoints remain explicitly rejected with provenance.

The paired measurements completed on October 29; the reviewed packing-only arm began November 4. The common machine, pin and settings are fixed. This timing separation is retained in provenance and should be considered when confirming regressions. Raw results remain in the task evaluation checkout; publication/finalization will preserve complete canonical history and all three arms.
