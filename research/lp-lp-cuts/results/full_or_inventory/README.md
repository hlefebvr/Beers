# Complete OR source inventory

The exact requested source directory
`/home/tkleinert/repositories/bobilib/interdiction/multidimensional-knapsack-interdiction/or`
contains **810 instances, not 870**: 810 AUX files and 810 compressed MPS
files, totaling 29,464,240 bytes. All 810 are retained. No runtime, size,
resource-count or observed-outcome filter is applied. This is the full
source-directory cohort, not the earlier curated 35 cases.

There are no missing pairs, unexpected entries, symlinks, resolved-path
aliases, exact pair-payload duplicates or display-name-normalized pair
duplicates. Normalization changes only the MPS NAME line and AUX @NAME/
@MPS display values; it is a byte-structural check, not an algebraic
equivalence claim. Duplicate diagnostics would not remove named cases.

The complete [inventory](full-or-inventory.json) records every absolute
unique stem, AUX/MPS paths and hashes, decompressed MPS hash, duplicate
keys, AUX counts and raw MPS row counts. The
[file manifest](full-or-file-manifest.json) hashes all 1,620 source files.
Both the [810 local stems](full-or-stems.txt) and
[810 absolute input stems](full-or-absolute-stems.txt) are retained.

| Follower item count from AUX | Cases |
|---:|---:|
| 100 | 270 |
| 250 | 270 |
| 500 | 270 |

| Raw follower-resource estimate | Cases |
|---:|---:|
| 1 | 270 |
| 2 | 90 |
| 4 | 90 |
| 5 | 90 |
| 9 | 90 |
| 15 | 90 |
| 29 | 90 |

The resource estimate is `AUX NUMCONSTRS - AUX NUMVARS`. On every case it
equals the number of named `KF` rows, with one named `I` gate row per
follower item. Leader budget row counts come from MPS nonobjective rows
outside the AUX follower-row list. These are raw inventory counts, not a
strict native canonical/KKT-binding or automatic-activation certificate.
The inventory retains all item/resource/leader-budget cells. In particular,
the current density producer's 128-item defensive limit cannot be treated
as support for all 810 cases; larger instances stay in the full cohort.

The MDKP parent has exactly two source children: `or` with 810 cases and
`imkp` with 144, totaling 954. There is no additional 60-case MDKP sibling.
That sibling is not added to the requested OR cohort. The user's estimated
870 count therefore does not define a different unlabelled union.

For two complete arms, one initial seed, 300 seconds per instance and three
single-threaded jobs, the nominal all-timeout solver budget is
`2 * 810 * 300 / 3 = 162000` wall seconds: **45 hours**, or 22.5 hours
per arm, at full utilization. Runner/startup/preflight/finalization overhead
adds wall time. This is a budget ceiling calculation, not an empirical
runtime prediction; no instance is removed because it may time out.

The intended next experiment is full automatic behavior versus none of the
new cuts/auxiliary methods on the same validated immutable pin. This
inventory does not define or launch those profiles; the root-owned frozen
profile plan must specify every relevant gate and actual-configuration
preflights before timing. Lower-resource packing/density replacement
experiments remain a subsequent, separately specified phase.

The standard-library [inventory script](inventory.py) imports no solver and
performs no build, LP or numerical solve. Original artifacts also live under
`/home/tkleinert/bench-campaigns/lp-response-lungo-20261023/` with the same
filenames. [Archive hashes](archive-sha256.json) preserve their exact bytes.
