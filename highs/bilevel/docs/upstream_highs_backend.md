# Conventional upstream HiGHS LP backend

`highs-upstream` executes pristine HiGHS 1.15.1 from upstream commit
`04024d701f79feb8e2f18bc3df0dffc04ef05088`. The existing name `highs`
continues to select our specialized fork and remains the default. This is
an architectural reference backend, not a performance claim or a replacement
of the specialized engine. PR23 and subsequent fork LP enhancements do not
enter upstream's compilation. Shared MIP and bilevel logic stays in the fork.

## Build and provenance

CMake only, native GNU/Clang builds on macOS or Linux, shared libhighs:

```
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DLP_IFACE_UPSTREAM=ON
cmake --build build -j3
HBS_DETERMINISTIC=0 build/bin/highs-bilevel -i INSTANCE --lp-backend highs-upstream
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

Pristine upstream has no cumulative synthetic-tick API or calibrated native
deterministic-work API. `honoursWorkLimit` and `countsAllWork` return false,
`effort()` and result work are zero. The neutral base refuses finite work
limits/deadlines *before any mutation*. We deliberately do not substitute
iteration counts for calibrated HEkk work units. Iteration limits, wall
limits and simplex/IPM interrupt callbacks remain available.

Full bilevel runs must explicitly choose `HBS_DETERMINISTIC=0` to use the
existing wall-clock budget paths. Deterministic mode refuses upstream
selection before presolve. Direct interface clients may use unlimited work
with wall/iteration limits. A direct MIP client must likewise avoid finite
work requests; unsupported requests return an error rather than weakening
budgets. Comparing this backend with specialized HiGHS requires matching
wall-budget mode, LP options and toolchain. Scheduler thread configuration
is independent between the two engines, while upstream's own scheduler
rules still apply among upstream instances.

## Validation

The conformance executable instantiates both engines in one process,
interleaves and clones them, changes per-instance tolerances/thread settings,
and checks cold/warm pin/release, infeasibility, cutoff, inverse/tableau/ray
signs, refused partial edits, interrupts and refused work limits. It configures
upstream's scheduler thread count independently of the fork's scheduler.
A serial auxiliary clone also works after an upstream two-thread scheduler
has been initialized: the adapter preserves that scheduler size while
setting upstream `parallel=off`; a fresh thread creates a one-thread
upstream scheduler. A deliberate pre-fix control reproduces the mismatch.
A separate executable links directly to pristine upstream, with no adapter,
for matching cold/warm controls. Dynamic symbol exports and pristine source
integrity are independently inspectable. These functional checks do not
claim benchmark performance.

Local validation used macOS arm64 and Apple Clang: all 288 CTest cases passed
with the backend enabled, including ordinary LP/MIP, bilevel, source-integrity,
symbol-isolation and installed-relocation checks. The generic neutral-interface
suite includes upstream and passed 57 cases with 3,168,212 assertions. The source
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
