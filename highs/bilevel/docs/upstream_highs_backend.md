# Conventional upstream HiGHS LP backend

`highs-upstream` executes pristine HiGHS 1.15.1 from upstream commit
`04024d701f79feb8e2f18bc3df0dffc04ef05088`. The existing name `highs`
continues to select our specialized fork and remains the default. This is
an architectural reference backend, not a performance claim or a replacement
of the specialized engine. PR23 and subsequent fork LP enhancements do not
enter upstream's compilation: on this backend the `HBS_EKK_*` knobs have
no effect and `HBS_NODE_LP_TRACE` is refused, while the backend-neutral λ-cleanup sparse updates and propagation
changes apply ([feature table](lp_solver_interface.md#tuned-backend-node-lp-features)).
Shared MIP and bilevel logic stays in the fork.

`--preset literature` selects this backend by default (2026-10-20), so the
literature-only arm runs on pristine HiGHS LPs; a build without it refuses
that preset unless `--lp-backend highs` is given ([solver_options.md](solver_options.md)).

## Build and provenance

CMake only, native GNU/Clang builds on macOS or Linux, shared libhighs:

```
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DLP_IFACE_UPSTREAM=ON
cmake --build build -j3
build/bin/highs-bilevel -i INSTANCE --lp-backend highs-upstream
```

The opt-in defaults OFF. CMake downloads the official pinned upstream archive,
verifies its SHA256, and verifies every archive member against the checked-in
SHA256 manifest before configuration and each build. An offline copy can be
supplied with `LP_IFACE_UPSTREAM_ARCHIVE`; the same archive hash is required.
The source files are not rewritten. Unsupported platforms/toolchains fail
configuration; no fallback to our modified engine occurs. The source archive
and hash changes require an explicit upstream-version update.

Upstream is a separate CMake project. Its private static library and the
adapter are linked into `libhbs_upstream_lp`, compiled with hidden symbols.
The dynamic export allowlist contains only the uniquely prefixed factory and
provenance functions. macOS uses two-level namespace binding; Linux also uses
symbolic local binding, excludes archive symbols, and resolves undefined
weak hooks locally rather than importing optional TLS initializers from the
fork. The ELF linker must support `-z nodynamic-undefined-weak`; configuration
checks that capability and refuses unsupported linkers. See the
[GNU linker options](https://sourceware.org/binutils/docs/ld/Options.html). Consequently upstream's
C++ classes, C API, scheduler globals and inline thread-local state do not
resolve against our fork. The neutral interface object crosses the boundary
by virtual calls; native model/options/basis objects never cross it. The
plugin and fork receive the same compiler paths, global/configuration flags,
compiler launchers, target/sysroot and macOS SDK/architecture/deployment
settings. Native single-configuration builds are supported; custom toolchain
files, cross compilation and multi-architecture macOS builds are refused,
so they cannot silently create an incompatible neutral C++ ABI.

The plugin is installed beside libhighs. Relocatable runtime search paths
resolve that dependency. Static-only and cross-compiled distributions are not provided: this
backend deliberately uses a separate dynamic-library boundary.

## API and budgets

The adapter forwards model edits and solves to upstream's public API.
It supports cold and resident warm solves, bases, status/solution/model views,
basis-inverse/tableau queries, Farkas rays, primal starts, primal simplex,
IPM and crossover. No fork-only options, annotations, fast entry points,
DSE basis payload or native iterate snapshots are passed to upstream.
Snapshots use the interface's documented basis-only emulation. Dual edge
weights and first-order methods are not advertised. Hints do not enable a
fork fast lane. The vanilla engine runs upstream `Highs::run()`.

Pristine upstream has no cumulative synthetic-tick API. The adapter supplies
an explicitly **uncalibrated backend-local work proxy** using only unchanged
public APIs: 100000 policy units per admitted solve (including presolved,
zero-pivot and failed solves), per simplex iteration and per IPM inner poll;
20 such quanta per IPM outer iteration. Inner polls are upstream's public
interrupt events with iteration -1, emitted by crossover, basis updates and
inner linear solves. Reported crossover iterations are diagnostic and are
not charged again. This proxy does not claim equivalence to HEkk ticks or
CPLEX deterministic time. Cross-backend budget calibration is deferred.

`honoursWorkLimit` is true for dual/primal simplex and IPM, with or without
crossover. Public iteration caps and interrupt callbacks enforce finite
relative work limits and absolute deadlines. A callback event may cross the
limit by its event charge (up to 20 quanta for an IPM iteration). Positive
sub-quantum remainders are consumed without entering the solver; exhausted
budgets stop without exposing an old optimal status. Counters are monotone
across resident solves and start at zero for a clone. Interrupts remain
distinct from work stops. `countsAllWork` stays false: presolve, factorization
and other unexposed native work are not comprehensively counted.

`HBS_DETERMINISTIC=1` is supported. The bilevel driver applies serial algorithm
scheduling after raw option overrides, reports the effective policy, and
uses work for phase caps and pools. The global hard wall deadline can still
truncate a run. Repeatability is for a fixed backend/build/seed/settings
before that deadline binds; it does not require identical searches across
engines. See [determinism.md](determinism.md). Ordinary non-bilevel HiGHS
parallel behavior is unchanged. Upstream scheduler configuration remains
isolated from the fork's scheduler.

Upstream keeps its own scheduler per calling thread, created by the first
upstream solve on that thread at that solve's `threads` option. Every
thread policy therefore names a count: `kSerial` and `kInherit` (the MIP
relaxation's policy) use the scheduler already on the thread, else one
thread; `kFixed` its `num_threads`. Upstream's default `threads = 0` is never
left in force: on each thread it would start an automatic-width scheduler
and refuse every later `threads = 1` solve there, whatever the caller's
`threads` option was.

## Validation

The conformance executable instantiates both engines in one process,
interleaves and clones them, changes per-instance tolerances/thread settings,
and checks cold/warm pin/release, infeasibility, cutoff, inverse/tableau/ray
signs, refused partial edits, interrupts and finite work limits. It configures
upstream's scheduler thread count independently of the fork's scheduler.
A serial auxiliary clone also works after an upstream two-thread scheduler
has been initialized: the adapter preserves that scheduler size while
setting upstream `parallel=off`; a fresh thread creates a one-thread
upstream scheduler. A deliberate pre-fix control reproduces the mismatch.
A MIP on this backend at `threads = 1`, and a `kInherit` LP on a fresh
thread, leave a later `threads = 1` LP on the same thread solvable
(`hbs_upstream_lp_inherit_policy`).
A separate executable links directly to pristine upstream, with no adapter,
for matching cold/warm controls. Dynamic symbol exports and pristine source
integrity are independently inspectable. These functional checks do not
claim benchmark performance.

Validation on macOS arm64 with Apple Clang covers ordinary LP/MIP, bilevel,
source integrity, symbol isolation, installed relocation and the generic
neutral-interface suite. Dedicated controls exercise work exhaustion and
zero-pivot progress, persistent rounding budgets, nominal/preparation budget
separation, and per-backend node/work-limited repeatability. The source
guard's deliberate modified-copy control fails as intended. Linux builds with
the backend enabled are covered by the existing CI job; Linux is not claimed as
locally tested. The first implementation is based on PR25 at
`1241fc4cff684006052e9cc2bd16ca6e813e97db`.

The optional-OFF build was also compiled: upstream selection refuses with
exit 1, while the unchanged specialized default solves the known synthetic
control. The registered OFF-selection refusal CTest passes.

## Mixed-integer presolve correctness

Validation with this backend exposed an existing fork presolve defect, shared
by both LP backends. Protecting a complementarity member in a doubleton equation
could swap the substitution direction and eliminate an integer variable in
favor of a continuous one. The shared presolver now declines that reduction;
otherwise postsolve can reconstruct a fractional original integer from an
integral reduced solution. This is a correctness repair in the common MIP
layer, independent of LP engine tuning. A nine-column regression checks the
known optimum with presolve on/off and both available HiGHS backends; seeded
`hp1.dat-100` MIP-LP controls cover the restart that exposed the defect.
