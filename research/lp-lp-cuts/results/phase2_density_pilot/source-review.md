# Independent source review

Reviewed the density extension's detector, binder, certificate search,
publication, KKT activation, fixtures, CMake registration and option docs.
No builds, tests, LP calls or campaigns were run for this review. Native
execution and delivery validation remain required before a new timing pin.

The initial detector subtraction could overflow on a malformed negative
constraint count. It now compares `m < n + minimum_resources` before
subtracting; the existing bound on `n` makes this addition safe for the
internal minimum of one or two. The new malformed-count source fixture
exercises refusal. No remaining source correctness blocker was found.

The old detector and original-KKT binder retain their two-resource minimum.
The density-specific entry admits one resource with limits of 2000 items,
32 resources and 64 leader budgets, reusing the unchanged actual-KKT
validator. AUTO still requires at least three resources and at most 128
items. Actual zero follower lower bounds, nonnegative resource/bound duals,
stationarity, full complementarity, names/maps, objective/types and supported
upper-bound dual guards remain checked. Leader rows are checked for identity
but never enter the follower-optimality argument.

The ALL-optimal-selection theorem applies unchanged to one resource. If
`lambda_r > M`, resource complementarity makes the positive-capacity row
bind. Any positive follower variable has zero actual lower-bound dual, so
nonnegative other stationarity terms imply `p_i >= F_ri*lambda_r`. Every
positive consumption therefore belongs to the strict-high set. Unit gates
bound total consumption by that set's strictly subcapacity load, a
contradiction. Positive actual lower bounds or zero capacities invalidate
this argument and continue to refuse.

The larger candidate search has a monotone passing predicate. For positive
caps, round-to-nearest multiplication followed by predecessor rounding is
monotone in the cap. At cap zero the special product lower bound is zero;
positive-cap underflow can instead yield a negative subnormal lower bound,
but positive profits make membership true in both cases. Thus possible-high
sets remain nested. Deleting nonnegative summands cannot increase the
fixed-order upward-rounded accumulation, including its represented upper
and finite-sentinel refusal. Strict ties stay conservatively included.
Inputs and caps below `kHighsInf = 1e30` bound products below `1e60` and,
with at most 2000 entries, load below approximately `2e33`, so binary64
overflow cannot break monotonicity. The IEEE/default-rounding refusal and
finite backend-RHS guard remain. Binary search locates the first passing
candidate and then independently reruns the strict certificate. The
compatibility helper and all data of at most 128 items retain the old
ascending scan and cap arithmetic.

Prepared source controls cover actual one-resource KKT points, strict
capacity equality, zero RHS and positive lower bounds, reversed/nonprefix
maps, independent 500/2000-item critical caps, legacy admission limits,
large-search/exhaustive proof identity, ties, zero coefficients, subnormals,
unsupported rounding and backend infinity. These are coverage observations,
not claims that the checks have passed.
