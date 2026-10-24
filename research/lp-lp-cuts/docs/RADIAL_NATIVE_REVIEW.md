# Independent native radial-policy review

This is a read-only mathematical/numerical review of radial_policy_bound.cpp,
not a timing result or a new validity claim. No production source changed.

For genuine unit gates and packing leaders, availability a=1-x obeys
Wa>=W*1-A. The implementation computes a downward cL<=W*1-A, so its
availability domain is an enlargement. The radial follower policy
min(1,min_s b_s/(F_s*a))*a is follower-feasible. Dense positive F and at least
one cL_j>0 give every denominator a positive lower bound throughout that
enlarged domain. The minimum of the availability objective and every
resource-fraction objective is therefore a valid global objective bound.

The transformed LP F_s*v=b_s, W*v-cL*t>=0, v<=t, v,t>=0 is the standard
Charnes-Cooper form. Its finite cap is computed upward from
b_s*max_i(W_ji/F_si)/cL_j, taking the minimum over positive cL rows.
Every candidate cap is an upper bound, so taking their minimum is safe.
The same downward cL appears in both the LP and cap proof. Sorted dense
resource rows ensure resource[e.column] has the intended coefficient.
Missing positivity, no positive availability budget or an unrepresentable
finite cap causes refusal, not a guessed truncation.

The repaired lower certificate uses the intended full matrix, arbitrary
finite row multipliers with only sign compatibility imposed, and outward
interval reduced costs minimized over every finite variable box. Equality
multipliers are free. It never trusts the LP objective or an unverified
claim of dual feasibility. This remains safe if the auxiliary solver drops
tiny coefficients, because the residual certificate uses the original LP
matrix. IEEE round-to-nearest and no-fast-math guards are present.

All resource branches and the availability branch must finish before valid
is set. The returned lower_bound stays zero on interruption or failure;
only linear_lower_bound can retain a partial diagnostic. add_root_bound
checks valid before delivery. This distinction is essential: in the analytic
test the availability and first resource branches have lower value1, while
the last branch and true bilevel optimum are3/4. An incomplete minimum1
would be unsafe.

The ordinary row is added in original follower columns. Deleted tiny
positive objective coefficients are compensated by subtracting their full
maximum contribution (genuine y_i<=1). The target model is not copied to a
continuous surrogate or retagged; only private auxiliary LPs are built.
The same ordinary add-row utilities used by the established vector bound
preserve original column types and complementarity pair indices.

No mathematical validity or numeric-rounding defect was found in this
inspection. The review does not establish a runtime benefit. Parent-owned
builds, tests, immutable pins and matched comparisons must establish that.
