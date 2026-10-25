# Native price-box simplex mixing

Status: source and independent analytic regression prepared; build and runtime
validation are pending coordinated execution. This concerns the auxiliary
continuous-leader price cover in `vector_price_bound`, not direct KKT cuts or
a main-MIP upper bound. Default settings retain the old search.

`Settings::simplex_mixing` requires `compact_relaxation`. The root integration
can select it with the default-off `HBS_VECTOR_PRICE_SIMPLEX_MIXING` child.
The compact LP's first block is availability `a=1-x`, followed by resource
prices and item products. It therefore stores the shifted plane directly as

```
A_i*a_i - sum_s c_si*lambda_s - z_i <= -sum_s c_si*low_s,
P_i = p_i - F_i'*low,
C = U - b'*low,
A_i = P_i-C*tau,
c_si = max(0,F_si-b_s*tau).
```

The endpoint proof in `price_simplex_mixing.md` applies on the intersection
of each covered price box with `b'*lambda<=U`. Every box LP includes that
simplex. The existing guarded feasible follower-dual witness supplies U for
the same auxiliary continuous leader domain; subsequently improved witnesses
may tighten it. The excluded complement has true objective above U, so a
whole-domain certificate is `min(U, repaired_box_lower)`.

Every item receives fixed row slots for tau0 and all distinct represented
positive ratios `F_si/b_s`. A represented nonnegative tau is itself a valid
parameter; rounded division affects guidance only. The slots are rewritten
on every box using its current low and the current guarded U. Slots with a
nonpositive weakened availability coefficient become redundant `-z_i<=0`
rows, so a previous box's constraint cannot survive accidentally. Existing
McCormick slots and basis dimensions remain fixed.

Construction encloses P downward and C upward, then rounds A downward and
c upward at every arithmetic operation. This weakens the shifted right side
because availability and `lambda-low` are nonnegative. The stored RHS is the
upward enclosure of `-sum(c_represented*low)` using the very same represented
c values. These joint coefficients and constant define the intended relaxed
row; an independently rounded constant would not suffice. Every represented
row enters the existing outward Lagrangian residual certificate, which
permits arbitrary returned LP multipliers and minimizes residuals over the
finite actual box. Tiny coefficients dropped by the auxiliary LP backend
therefore remain accounted for by that certificate's intended matrix.

A box is skipped only if an upper enclosure of `U-b'*low` is strictly
negative. Its bound is U, and it cannot enter the open queue. The existing
`pending_bound` retains a popped parent until both children finish; a time,
work, construction or numerical stop leaves this coverage intact. No LP
status alone certifies an empty box. Both row construction and rewriting
check the shared deadline/work allowances. Fixed additional ceilings of20000
mixing rows and1000000 stored mixing nonzeros prevent unbounded construction.

Results distinguish allocated mixing slots (`mixing_rows`), cumulative
positive-A rows generated (`mixing_rows_generated`) and rigorously skipped
boxes (`mixing_boxes_skipped`). These diagnose execution and are not runtime
benefit claims.

`TestVectorPriceSimplexMixing.cpp` uses a one-item problem with leader
`x<=3/4`, follower `4y<=2`, `y<=4`, `y<=1-x`, and profit1. Its true optimum
is1/4. At the tightened guarded root caps the ordinary compact lower bound
is23/128 and the mixing lower bound is3/16; comments derive both independently.
The test also requires live row generation, matched complete-search optimum,
retained parent coverage under interruption, zero-time refusal and the
compact-mode guard. It does not replace broader bilevel validation or
full-cohort measurements.

Validation update: Release build/all217bilevel cases and15focused controls pass. Full matched runtime validation remains pending.
