#!/usr/bin/env python3
"""Node PADM stops on its WORK budget under BEERS_DETERMINISTIC.

Mode `budget`: the work budget binds inside an LP block solve, not only
between solves: at 1x the remaining budget once the search holds an
incumbent, and only as a safety clamp at kNodePadmSafetyClampFactor (5) x
before that.  A tiny policy rate (BEERS_TICKS_PER_SEC) makes every node-PADM
budget far smaller than the first block solve on neos-1337307_0_100:
unclamped, that solve overshoots it 17-40x; the clamp stops it within one
simplex iteration or refactorization of the cap.

Mode `load`: at the default policy rate a node-PADM 1st block on
neos-1337307_0_100 refactorizes every few iterations, so its update ticks
alone stay far below its budget and the per-call wall cap used to end it:
how much work it did depended on machine speed and load.  Counting the
INVERT work makes the tick budget end it.  Two runs, one with every core
busy, must agree on every node-PADM run's work (budget digits excepted:
the node pools are sized from -t minus the wall preparation time,
docs/determinism.md) and on the final tree.

Mode `measure`: every PADM LP block solve (root and node, BEERS_PADM_SUBSOLVE_TRACE)
is charged ONE measure, update + build/64 + 0.25 x scan entries (PRICE,
CHUZC and CHUZR work, HEkk::cumulativeScanWork) + 26 x presolve units +
0.73 x postsolve units, by the clamp callback and
by synthetic_ticks() alike: build and scan work are never dropped, nothing
is counted twice, the callback's last reading is at most the post-solve
charge, synthetic_ticks() grows by exactly the charged work, and the
iteration count is per solve, not cumulative over the persistent model.
An INVERT-dominated solve (build/64 above the update ticks) must occur.

Mode `scan`: on mod010-0.500000, whose 1st PADM block is wide (147 x 2655),
a pricing-dominated block solve (scan term above the factor work) must
occur and be charged.  The control arm then sets the policy rate so that
the root PADM's first-alternation probe clamp falls between that 1st block
solve's factor work and its full work: the factor-only measure would let
it finish, the scan term must stop it, within one iteration of the clamp.
(This replaced a per-iteration pricing floor, measured and dropped:
docs/measured_negatives.md.)

Mode `root`: the serial root PADM (padm-root, padm-alt) tick-clamps every
LP block solve at 1x the remaining budget under BEERS_DETERMINISTIC, and a
stalled run stops at the penalty stall (until 2026-11-16 it jumped to
the maximum penalty; the stop now also covers runs holding a point, which
this instance's root runs do not).  On neos-1337307_0_100 seed 1 (Linux
x86-64) the 1st block re-solve after that jump stalled in a possibly-singular-basis
refactorization loop; unclamped it ran to the -t deadline (12x its 15 s
pool in work), clamped it spent the whole budget for no point.  At the
default rate every root run must end within one block-solve step of its
tick limit, the attempt without a point must stop on the stall far below
it (neos-1337307_0_100 seed 1, standard backend), and the alternate-seed
run must start from the main run's warm-state record ([padm-alt-warm]
installed=1) and find its point.  The alternate seed is the plain LP's
optimum, and it exists only where an aggregated strong-duality row is
appended; on neos-1337307_0_100 none is, so the alternate-seed runs use
OR10x100-0.50_10.dat-50 at seed 3, with the standard backend and with the
defaults.  The clamp arm stays on neos-1337307_0_100.  The clamp arm sets a
policy rate so low that the budget is smaller than the first block solve
(progress probe disarmed): the clamp must stop a run on its ticks.  A run
over its limit must be over by exactly its interrupted last block solve's
overshoot of that solve's clamp, and by at most that solve's own step (not
the largest step of any solve): its mean iteration, or its largest reading
(the interrupt callback's, or on an engine-answered solve the engine's
largest one-iteration charge, engine_max_step).
(docs/heuristics.md, "PADM penalty stall")

Mode `wall`: wall mode (BEERS_DETERMINISTIC=0) node PADM with and without an
incumbent: no tick clamp, the same charged measure, and every block solve's
wall limit is relative to its own start on the persistent model (Highs
reads time_limit against its cumulative run clock): no solve stops on its
time limit before that limit has elapsed in its own wall time.
"""
import multiprocessing
import os
import pathlib
import re
import subprocess
import sys

SAFETY_FACTOR = 5.0
SLACK = 1.05
# policy ticks per scan entry (kPolicyTicksPerScanEntry, BeersObjectLp.h)
SCAN_WEIGHT = 0.25
# policy ticks per LP presolve / postsolve unit (kPolicyTicksPerPresolveWork,
# kPolicyTicksPerPostsolveWork, BeersObjectLp.h)
PRESOLVE_WEIGHT = 26.0
POSTSOLVE_WEIGHT = 0.73

solver = instance = None

# No incumbent before node PADM: root heuristics, HiGHS heuristics and the
# lambda overlay off, and node PADM at every published node from the start
# (no warm-up), so it runs before the tree's first feasible leaf (Linux CI
# found an incumbent first at the default cadence).
NO_INC_ENV = {'BEERS_TEST_PADM_NODE_FREQ': '1', 'BEERS_NODE_HEUR_START': '0'}
NO_INC_ARGS = ['--no-builtin-root-heur', '-o', 'bilevel_dual_cleanup=off',
               '-o', 'mip_heuristic_effort=0',
               '-o', 'mip_heuristic_run_feasibility_jump=false']

SUB_RE = re.compile(r'^\[padm-sub\] (\w+) (.*)$', re.M)
K_TIME_LIMIT = 13
K_INTERRUPT = 17

RUN_RE = re.compile(r'^\[padm-node-dbg\] run=(\d+) incumbent=(\d) clamp=(\S+)x '
                    r'clamp_hits=(\d+) budget_ticks=(\S+) ticks_used=(\S+) '
                    r'iters=(\d+) limit=(\w+) ', re.M)


def solve(extra_env, extra_args, nodes, time_limit=120, inst=None, need_runs=True):
    env = dict(os.environ, BEERS_DETERMINISTIC='1', BEERS_PADM_DEBUG='1')
    env.update(extra_env)
    run = subprocess.run([solver, '-i', str(inst or instance), '-r', 'lp-lp',
                          '-t', str(time_limit), '-j', '1',
                          '-o', f'mip_max_nodes={nodes}', '-V']
                         + extra_args, env=env, text=True, stdout=subprocess.PIPE,
                         stderr=subprocess.STDOUT, timeout=600)
    # 0 optimal, 3 time limit, 8 the node limit.
    assert run.returncode in (0, 3, 8), run.stdout
    if env['BEERS_DETERMINISTIC'] == '1':
        assert 'LP work budgets, serial scheduling' in run.stdout, run.stdout
    runs = [dict(run=int(n), inc=inc == '1', factor=float(c), hits=int(h),
                 budget=float(b), used=float(u), iters=int(it), limit=lim)
            for n, inc, c, h, b, u, it, lim in RUN_RE.findall(run.stdout)]
    assert runs or not need_runs, ('no node-PADM run', run.stdout)
    return runs, run.stdout


def subsolves(log):
    out = []
    for block, rest in SUB_RE.findall(log):
        d = dict(kv.split('=', 1) for kv in rest.split())
        r = {k: (v if k == 'inst' else float(v)) for k, v in d.items()}
        r['block'] = block
        out.append(r)
    return out


def clamp_step(s):
    # One iteration's work, its whole INVERT work and a rebuild's scans: the
    # full PRICE of computeDual (every entry and column) and computePrimal,
    # twice for the rebuild after the interrupt.  The iteration is the
    # larger of the solve's mean and the largest step the interrupt
    # callback saw: the untuned simplex's per-iteration work is lumpier
    # than the former tuned kernels', so the last step before the
    # interrupt can exceed the mean.  An engine-answered solve stops at the
    # first iteration that starts with its limit spent (Request::workLimit),
    # so its last iteration can pass the clamp by its own charge: the
    # largest one-iteration charge the engine measured (engine_max_step).
    step = (s['update'] + SCAN_WEIGHT * s['scan'] + s.get('engine', 0.0)) / s['it']
    step = max(step, s.get('cb_max_step', 0.0), s.get('engine_max_step', 0.0))
    return (s['build'] + step
            + SCAN_WEIGHT * 2 * (s['nz'] + s['m'] + s['n']))


def presolve_step(subs):
    # the largest LP presolve + postsolve charge of one block solve
    # (on a routed block the reduction in front of a cold solve is the
    # engine's charge of a solve stopped before its first iteration: the
    # reduction is not interrupted by the clamp and is booked whole)
    return max([PRESOLVE_WEIGHT * s['presolve'] + POSTSOLVE_WEIGHT * s['postsolve']
                + (s.get('engine', 0.0) if s['it'] == 0 else 0.0)
                for s in subs] + [0.0])


def close(a, b, rel=1e-9, abs_=1e-6):
    return abs(a - b) <= max(abs_, rel * max(abs(a), abs(b)))


# The cases that read the built-in simplex's own counters (INVERT- and
# pricing-dominated solves, its run clock) pin the block LPs to the
# standard backend over the built-in simplex (with beers-lp the standard
# backend's solver object answers by the engine, whose work enters the
# update term alone); the budget, root and load cases run with the default
# options, the block LPs on the node-LP engine.
STANDARD_CLOCK = ['-o', 'bilevel_simplex_solver=highs']


def check_measure(subs, label, per_solve_iterations=False, standard_clock=False):
    """The one-measure contract on every traced block solve."""
    assert subs, (label, 'no traced PADM block solve')
    last_total = {}
    per_inst_its = {}
    for s in subs:
        factor = s['update'] + s['build']
        # `engine`: the node-LP engine's charge on a routed block (the
        # trace derives it as the work the standard solver's counters do
        # not account for, so the sum is exact; it must not be negative,
        # and it is 0 on a block the standard backend solves alone)
        engine = s.get('engine', 0.0)
        charged = (factor + SCAN_WEIGHT * s['scan']
                   + PRESOLVE_WEIGHT * s['presolve']
                   + POSTSOLVE_WEIGHT * s['postsolve'] + engine)
        assert close(s['work'], charged), (label, 'work is not factor + scan + presolve + postsolve work + engine charge', s)
        assert engine >= -1e-6 * max(1.0, s['work']), (label, 'negative engine charge', s)
        assert not standard_clock or close(engine, 0.0, abs_=1e-6 * max(1.0, s['work'])), \
            (label, 'engine charge on a block of the standard backend', s)
        if s['cb_it'] >= 0:
            # the callback's last reading is this solve's measure, at most
            # one iteration (or the final refactorization) short
            assert s['cb_it'] <= s['it'] <= s['cb_it'] + 1, (label, 'iterations', s)
            assert s['cb_work'] <= s['work'] * (1 + 1e-12) + 1e-6, (label, 'cb work', s)
            assert s['cb_max_step'] >= 0, (label, 'cb max step', s)
        if s['clamp'] > 0 and s['status'] == K_INTERRUPT and s['it'] > 0:
            # stopped by the clamp: overshoot of at most the last iteration
            # plus a rebuild (bounded generously by the solve's mean
            # iteration, its whole build work and two full PRICE passes)
            step = clamp_step(s)
            assert s['work'] <= s['clamp'] + step + 1e-6, (label, 'clamp overshoot', s)
            # tight part: the reading before the interrupting one was at
            # most the clamp, so the interrupting reading exceeds it by at
            # most the largest single-callback increment
            if s['cb_it'] >= 0:
                assert s['cb_work'] <= s['clamp'] + s['cb_max_step'] + 1e-6, \
                    (label, 'callback overshoot above one step', s)
        prev = last_total.get(s['inst'])
        if prev is not None and s['total'] + 1e-6 >= prev:
            # same live instance: synthetic_ticks() grew by exactly the
            # charged work (an untraced MIP 1st block solve in between adds
            # its factor work, so allow growth, never a shortfall)
            assert s['total'] - prev >= s['work'] * (1 - 1e-9) - 1e-6, \
                (label, 'charged work missing from synthetic_ticks', prev, s)
        else:
            assert s['total'] >= s['work'] * (1 - 1e-9) - 1e-6, (label, s)
        last_total[s['inst']] = s['total']
        per_inst_its.setdefault((s['inst'], s['block']), []).append(s['it'])
    # per-solve iteration counts on a persistent model: a cumulative counter
    # would never decrease
    assert not per_solve_iterations or any(any(b < a for a, b in zip(v, v[1:]))
               for v in per_inst_its.values() if len(v) > 1), \
        (label, 'iteration counts look cumulative', per_inst_its)


# Node PADM at every published node from the start, so that 300 nodes see
# enough node runs (the default cadence first fires after ~400 nodes here).
EVERY_NODE_ENV = {'BEERS_TEST_PADM_NODE_FREQ': '1', 'BEERS_NODE_HEUR_START': '0',
                  'BEERS_PADM_SUBSOLVE_TRACE': '1'}


def measure_mode():
    # OR10x500-0.50_6.dat-0: its root and node PADM runs include
    # INVERT-dominated block solves (on neos-1337307_0_100 the only one was
    # in the alternate-seed pass, which needs an appended aggregated row).
    inst = instance.parent.parent / 'benchmark-interdiction' / 'OR10x500-0.50_6.dat-0'
    _, log = solve(EVERY_NODE_ENV, STANDARD_CLOCK, 300, 60, inst=inst)
    subs = subsolves(log)
    check_measure(subs, 'default', per_solve_iterations=True, standard_clock=True)
    inv = [s for s in subs if s['build'] > s['update']]
    assert inv, ('no INVERT-dominated block solve', subs)
    print('PADM measure: %d solves, %d INVERT-dominated' % (len(subs), len(inv)))


def factor(s):
    # everything but the scan term: factor work plus the LP presolve and
    # postsolve
    return (s['update'] + s['build'] + PRESOLVE_WEIGHT * s['presolve']
            + POSTSOLVE_WEIGHT * s['postsolve'])


def scan_mode():
    wide = instance.parent / 'mod010-0.500000'
    rate = 1e8
    trace = dict(EVERY_NODE_ENV, BEERS_TICKS_PER_SEC=str(int(rate)))
    _, log = solve(trace, STANDARD_CLOCK, 300, 60, inst=wide)
    subs = subsolves(log)
    check_measure(subs, 'scan', standard_clock=True)
    priced = [s for s in subs if s['it'] > 0 and SCAN_WEIGHT * s['scan'] > factor(s)]
    assert priced, ('no pricing-dominated block solve', subs)
    # Root PADM: the 2nd block first, then the 1st block under the probe
    # clamp (the probe's remainder).  Neither binds at this rate.
    r2, r1 = subs[0], subs[1]
    assert r2['block'] == '2nd' and r1['block'] == '1st', subs[:2]
    assert r2['status'] != K_INTERRUPT and r1['status'] != K_INTERRUPT, subs[:2]
    assert r1['clamp'] > 0 and r1['scan'] > 0, r1
    probe = r1['clamp'] + r2['work']  # proportional to the rate
    # Control: put the 1st block's clamp midway between its factor work and
    # its full work.  Everything before that solve is rate-independent.
    target = r2['work'] + 0.5 * (factor(r1) + r1['work'])
    ctl_rate = rate * target / probe
    _, log = solve(dict(trace, BEERS_TICKS_PER_SEC=str(int(ctl_rate))),
                   STANDARD_CLOCK, 1, 60, inst=wide, need_runs=False)
    ctl = subsolves(log)
    check_measure(ctl, 'scan control', standard_clock=True)
    c2, c1 = ctl[0], ctl[1]
    assert c2['block'] == '2nd' and c1['block'] == '1st', ctl[:2]
    assert close(c2['work'], r2['work']) and c2['it'] == r2['it'], (c2, r2)
    # the factor-only measure would have let the whole solve finish ...
    assert c1['clamp'] > factor(r1), ('clamp not above the factor work', c1, r1)
    # ... the scan term stopped it, within one iteration of the clamp
    assert c1['status'] == K_INTERRUPT and c1['it'] < r1['it'], (c1, r1)
    assert c1['clamp'] <= c1['work'] <= c1['clamp'] + clamp_step(c1) + 1e-6, \
        ('overshoot', c1)
    print('PADM scan work: %d solves, %d pricing-dominated; control rate %.4g '
          'stopped the 1st block at %d of %d iterations (work %.6g, clamp %.6g, '
          'factor-only full solve %.6g)' % (len(subs), len(priced), ctl_rate,
          c1['it'], r1['it'], c1['work'], c1['clamp'], factor(r1)))


def wall_mode():
    env = {'BEERS_DETERMINISTIC': '0', 'BEERS_PADM_SUBSOLVE_TRACE': '1'}
    for label, extra_env, args in (('incumbent', {}, []),
                                   ('no incumbent', NO_INC_ENV, NO_INC_ARGS)):
        runs, log = solve(dict(env, **extra_env), args + STANDARD_CLOCK, 200, 60)
        subs = subsolves(log)
        check_measure(subs, 'wall ' + label, standard_clock=True)
        for r in runs:
            assert r['factor'] == 0.0 and r['budget'] == 0.0, (label, r)
        for s in subs:
            assert s['time_limit'] > 0, (label, s)
            if s['status'] == K_TIME_LIMIT:
                assert s['wall'] >= 0.9 * s['time_limit'], \
                    (label, 'stopped before its own wall limit', s)
        assert any(s['run_time0'] > 0 for s in subs), (label, 'no repeated solve')
        print('PADM wall mode (%s): %d runs, %d block solves' % (label, len(runs), len(subs)))


ROOT_RE = re.compile(r'^\[padm-root-dbg\] iters=(\d+) .*? exit=(.+?) limit=(\w+) '
                     r'ticks_used=(\S+) tick_limit=(\S+) clamp=(\S+)x ', re.M)
ALT_WARM_RE = re.compile(r'^\[padm-alt-warm\] installed=(\d)$', re.M)
# a heuristics-table row with an objective (the count table below it lists
# the same row with an integer count)
ALT_ROW_RE = re.compile(r'^\s+\*?\s*PADM \(alt\)\s+(-?[0-9]+\.[0-9]+(?:e[+-]?[0-9]+)?)\s', re.M)


def root_runs(env, args=(), standard_clock=None, inst=None, seed='1'):
    _, log = solve(env, ['--seed', seed] + list(args), 1, 120, inst=inst,
                   need_runs=False)
    subs = subsolves(log)
    check_measure(subs, 'root',
                  standard_clock=bool(args) if standard_clock is None else standard_clock)
    runs = [dict(iters=int(i), exit=ex, limit=lim, used=float(u), budget=float(b),
                 factor=float(c)) for i, ex, lim, u, b, c in ROOT_RE.findall(log)]
    assert runs, ('no root PADM run', log)
    for r in runs:
        assert r['factor'] == 1.0 and r['budget'] > 0, ('root run not clamped', r)
        assert root_overshoot_ok(r, subs), ('root run over budget', r)
    return runs, log


def own_step(s):
    # what one block solve may book past its clamp: one iteration and a
    # rebuild (clamp_step), or for a solve stopped before its first
    # iteration its build and two full PRICE passes; plus its LP presolve
    # and postsolve, which stop at their next limit check past the clamp
    # but book their fixed part (one sweep of the matrix, 4 per row and
    # column) whole
    base = (clamp_step(s) if s['it'] > 0 else
            s['build'] + SCAN_WEIGHT * 2 * (s['nz'] + s['m'] + s['n']))
    # (routed block: the reduction's charge of a solve stopped before its
    # first iteration, see presolve_step)
    return (base + PRESOLVE_WEIGHT * s['presolve']
            + POSTSOLVE_WEIGHT * s['postsolve']
            + (s.get('engine', 0.0) if s['it'] == 0 else 0.0))


def root_overshoot_ok(r, subs):
    # A root run's work above its tick limit is its last block solve's work
    # above that solve's clamp (the remaining budget): some interrupted
    # traced solve must carry exactly this overshoot (up to the 6 digits
    # the [padm-root-dbg] line prints), within that solve's own step.
    tol = 1e-5 * max(r['used'], r['budget']) + 1e-6
    over = r['used'] - r['budget']
    if over <= tol:
        return True
    if r['limit'] != 'ticks':
        return False
    return any(s['clamp'] > 0 and s['status'] == K_INTERRUPT
               and abs(s['work'] - s['clamp'] - over) <= tol
               and over <= own_step(s) + tol for s in subs)


def root_mode():
    trace = {'BEERS_PADM_SUBSOLVE_TRACE': '1'}
    # The stall that ends a root run early is a property of the
    # alternation's trajectory on the instance with the standard backend's
    # vertices (with the engine's the same run stalls at a different
    # alternation): that case pins the block LPs to the standard backend.
    # On neos-1337307_0_100 seed 1 the root run without a point stalls.
    runs, log = root_runs(trace, STANDARD_CLOCK)
    stalled = [r for r in runs if r['exit'] == 'Max penalty param reached']
    assert stalled, ('no stalled root PADM run', runs)
    for r in stalled:
        assert r['used'] < 0.2 * r['budget'], ('stall did not stop the run early', r)
    # The alternate seed needs an appended aggregated row (see the module
    # docstring): an instance where one is derived.
    alt = instance.parent.parent / 'benchmark-interdiction' / 'OR10x100-0.50_10.dat-50'
    runs, log = root_runs(trace, STANDARD_CLOCK, inst=alt, seed='3')
    assert ALT_ROW_RE.search(log), ('alternate-seed PADM found no point', log)
    assert ALT_WARM_RE.findall(log) == ['1'], log
    # Default options (the block LPs on the node-LP engine): within budget,
    # the alternate seed finds a point from the recorded warm state.
    runs, log = root_runs(trace, inst=alt, seed='3')
    assert ALT_ROW_RE.search(log), ('alternate-seed PADM found no point', log)
    # the alternate seed starts from the main run's record after its first
    # ADM iteration, not from the main run's end state
    warm = ALT_WARM_RE.findall(log)
    assert warm == ['1'], ('PADM (alt) did not install the warm-state record',
                           warm, log)
    print('root PADM within budget, stall stops early:', runs)
    # the progress probe (0.4 x the budget) would stop the first
    # alternation before the budget does: disarm it.  The completion runs
    # off: where its cold solve finds a point, the polish that follows spends
    # the tiny pool and the chain stops before PADM, so the case would test
    # nothing (the completion's vertex decides it).
    clamped, _ = root_runs(dict(trace, BEERS_TICKS_PER_SEC='1000000',
                                BEERS_PADM_PROBE='0'),
                           ['-o', 'bilevel_greedy=off'], standard_clock=False)
    assert any(r['limit'] == 'ticks' for r in clamped), ('clamp never bound', clamped)
    print('root PADM clamp at a tiny budget:', clamped)


def budget_mode():
    # With an incumbent (the default root heuristics find one): 1x the budget.
    # The completion runs off: where its cold solve finds the point, the
    # polish after it spends the tiny pool and no node PADM run follows (the
    # completion's vertex decides it); the incumbent then comes from the
    # rest of the chain.
    trace = {'BEERS_PADM_SUBSOLVE_TRACE': '1'}
    with_inc, log = solve(dict(trace, BEERS_TICKS_PER_SEC='1000000'),
                          ['-o', 'bilevel_greedy=off'], 200)
    subs = subsolves(log)
    check_measure(subs, 'budget, incumbent')
    # a block's LP presolve is booked whole past the clamp up to its next
    # limit check (its fixed sweep at least): one presolve of slack
    pre = presolve_step(subs)
    for r in with_inc:
        assert r['inc'] and r['budget'] > 0, with_inc
        assert r['used'] <= SLACK * r['budget'] + pre, ('incumbent run over budget', r, pre)
        assert r['factor'] == 1.0, with_inc
    # Without one: only the 5x safety clamp.
    no_inc, log = solve(dict(NO_INC_ENV, BEERS_TICKS_PER_SEC='1000000', **trace),
                        NO_INC_ARGS, 200)
    subs = subsolves(log)
    check_measure(subs, 'budget, no incumbent')
    pre = presolve_step(subs)
    first = [r for r in no_inc if not r['inc']]
    assert first, ('no node-PADM run without an incumbent', no_inc)
    for r in first:
        assert r['budget'] > 0, no_inc
        assert r['used'] <= SLACK * SAFETY_FACTOR * r['budget'] + pre, \
            ('no-incumbent run over the safety clamp', r, pre)
        assert r['factor'] == SAFETY_FACTOR, no_inc
    print('node PADM within budget: incumbent', with_inc, 'no incumbent', first)


def burn(stop):
    while not stop.is_set():
        pass


def tree(log):
    nodes = re.search(r'^\s*Nodes\s+(\d+)', log, re.M)
    lpit = re.search(r'^\s*LP iterations\s+(\d+)', log, re.M)
    primal = re.search(r'^\s*Primal bound\s+(\S+)', log, re.M)
    assert nodes and lpit and primal, log
    return nodes.group(1), lpit.group(1), primal.group(1)


def fingerprint(runs):
    # every field but the work numbers, which carry the budget's
    # load-dependent digits (see the module docstring)
    return [(r['run'], r['inc'], r['factor'], r['hits'], r['iters'], r['limit'])
            for r in runs]


# A run that stopped on its budget did the budget's work, and the budget
# carries load-dependent digits (up to ~1e-3 relative on a development machine under
# load): compare its work as a multiple of its budget.  Any other run's work
# must agree outright.  A wall stop under load does a fraction of the idle
# run's work.
def work_agrees(a, b):
    if abs(a['used'] - b['used']) <= 1e-6 * max(a['used'], b['used']):
        return True
    return a['limit'] == 'ticks' and \
        abs(a['used'] / a['budget'] - b['used'] / b['budget']) <= 1e-3


def allowed_cpus():
    # the CPUs this process may run on (taskset, a cpuset), not every CPU of
    # the machine; macOS has no affinity call
    try:
        return len(os.sched_getaffinity(0))
    except AttributeError:
        return os.cpu_count() or 2


def load_mode():
    idle_runs, idle_log = solve(NO_INC_ENV, NO_INC_ARGS, 100, 60)
    stop = multiprocessing.Event()
    burners = [multiprocessing.Process(target=burn, args=(stop,), daemon=True)
               for _ in range(max(2, allowed_cpus()))]
    for b in burners:
        b.start()
    try:
        busy_runs, busy_log = solve(NO_INC_ENV, NO_INC_ARGS, 100, 60)
    finally:
        stop.set()
        for b in burners:
            b.join()
    print('idle', idle_runs)
    print('busy', busy_runs)
    assert fingerprint(idle_runs) == fingerprint(busy_runs), \
        ('node-PADM runs depend on machine load',
         fingerprint(idle_runs), fingerprint(busy_runs))
    for a, b in zip(idle_runs, busy_runs):
        assert work_agrees(a, b), ('node-PADM work depends on machine load', a, b)
    assert tree(idle_log) == tree(busy_log), (tree(idle_log), tree(busy_log))
    # No run ended on its wall cap.  On macOS arm64 the INVERT-heavy 1st
    # block appears in run 2 and the work clamp stops it from inside
    # (clamp_hits=1, limit=ticks; before: limit=wall and a load-dependent
    # run count).  On Linux x86-64 (CI) these 100 nodes give only cheap
    # runs that end on their own, so there the case is a plain
    # reproducibility check; beers_node_padm_work_budget covers the clamp.
    assert all(r['limit'] != 'wall' for r in idle_runs + busy_runs), \
        ('wall stop', idle_runs, busy_runs)
    print('node PADM load-independent:', fingerprint(idle_runs), tree(idle_log))


if __name__ == '__main__':
    # the burners are spawned processes (macOS): nothing may run on import
    mode, solver, instances = sys.argv[1:4]
    instance = pathlib.Path(instances) / 'benchmark-pure-integer' / 'neos-1337307_0_100'
    {'budget': budget_mode, 'load': load_mode, 'measure': measure_mode,
     'root': root_mode,
     'scan': scan_mode, 'wall': wall_mode}[mode]()
