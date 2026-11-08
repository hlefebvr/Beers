#!/usr/bin/env python3
"""Node PADM stops on its WORK budget under HBS_DETERMINISTIC.

Mode `budget`: the work budget binds inside an LP block solve, not only
between solves: at 1x the remaining budget once the search holds an
incumbent, and only as a safety clamp at kNodePadmSafetyClampFactor (5) x
before that.  A tiny policy rate (HBS_TICKS_PER_SEC) makes every node-PADM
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

Mode `measure`: every PADM LP block solve (root and node, HBS_PADM_SUBSOLVE_TRACE)
is charged ONE measure, max(update + build/64, iterations x pricing floor),
by the clamp callback and by synthetic_ticks() alike: the charged work is
that maximum (build work never dropped, nothing counted twice), the
callback's last reading agrees with the post-solve charge within the last
iteration, synthetic_ticks() grows by exactly the charged work, and the
iteration count is per solve, not cumulative over the persistent model.
Both mechanisms must occur: an INVERT-dominated solve (build/64 above the
update ticks and the floor) and a pricing-dominated one (floor above both).
A control with HBS_PADM_TICKS_PER_NZ=0 charges the factor work alone.

Mode `wall`: wall mode (HBS_DETERMINISTIC=0) node PADM with and without an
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

solver = instance = None

# No incumbent before node PADM: root heuristics, HiGHS heuristics and the
# lambda overlay off, and node PADM at every published node from the start
# (no warm-up), so it runs before the tree's first feasible leaf (Linux CI
# found an incumbent first at the default cadence).
NO_INC_ENV = {'HBS_LAMBDA_CLEANUP': '0', 'HBS_PADM_NODE': '1',
              'HBS_NODE_HEUR_START': '0'}
NO_INC_ARGS = ['--no-builtin-root-heur',
               '--highs-option', 'mip_heuristic_effort=0',
               '--highs-option', 'mip_heuristic_run_feasibility_jump=false']

SUB_RE = re.compile(r'^\[padm-sub\] (\w+) (.*)$', re.M)
K_TIME_LIMIT = 13
K_INTERRUPT = 17

RUN_RE = re.compile(r'^\[padm-node-dbg\] run=(\d+) incumbent=(\d) clamp=(\S+)x '
                    r'clamp_hits=(\d+) budget_ticks=(\S+) ticks_used=(\S+) '
                    r'iters=(\d+) limit=(\w+) ', re.M)


def solve(extra_env, extra_args, nodes, time_limit=120):
    env = dict(os.environ, HBS_DETERMINISTIC='1', HBS_PADM_DEBUG='1')
    env.update(extra_env)
    run = subprocess.run([solver, '-i', str(instance), '-r', 'lp-lp',
                          '-t', str(time_limit), '-j', '1',
                          '--highs-option', f'mip_max_nodes={nodes}', '-V']
                         + extra_args, env=env, text=True, stdout=subprocess.PIPE,
                         stderr=subprocess.STDOUT, timeout=600)
    # 0 optimal, 3 time limit, 4 other limit (the node limit).
    assert run.returncode in (0, 3, 4), run.stdout
    if env['HBS_DETERMINISTIC'] == '1':
        assert 'backend work budgets, serial scheduling' in run.stdout, run.stdout
    runs = [dict(run=int(n), inc=inc == '1', factor=float(c), hits=int(h),
                 budget=float(b), used=float(u), iters=int(it), limit=lim)
            for n, inc, c, h, b, u, it, lim in RUN_RE.findall(run.stdout)]
    assert runs, ('no node-PADM run', run.stdout)
    return runs, run.stdout


def subsolves(log):
    out = []
    for block, rest in SUB_RE.findall(log):
        d = dict(kv.split('=', 1) for kv in rest.split())
        r = {k: (v if k == 'inst' else float(v)) for k, v in d.items()}
        r['block'] = block
        out.append(r)
    return out


def close(a, b, rel=1e-9, abs_=1e-6):
    return abs(a - b) <= max(abs_, rel * max(abs(a), abs(b)))


def check_measure(subs, label, per_solve_iterations=False):
    """The one-measure contract on every traced block solve."""
    assert subs, (label, 'no traced PADM block solve')
    last_total = {}
    per_inst_its = {}
    for s in subs:
        factor = s['update'] + s['build']
        assert close(s['work'], max(factor, s['floor'])), (label, 'not max', s)
        assert s['work'] >= factor - 1e-6, (label, 'build/update work dropped', s)
        if s['cb_it'] >= 0:
            # the callback's last reading is this solve's measure, at most
            # one iteration (or the final refactorization) short
            assert s['cb_it'] <= s['it'] <= s['cb_it'] + 1, (label, 'iterations', s)
            assert s['cb_work'] <= s['work'] * (1 + 1e-12) + 1e-6, (label, 'cb work', s)
            if s['it'] == s['cb_it'] and s['floor'] >= factor:
                assert close(s['cb_work'], s['work']), (label, 'cb != charge', s)
        if s['clamp'] > 0 and s['status'] == K_INTERRUPT and s['it'] > 0:
            # stopped by the clamp: overshoot of at most one iteration's floor
            # or one refactorization (bounded generously by the solve's own
            # largest per-iteration term)
            step = max(s['floor'] / s['it'], s['build'], s['update'] / s['it'])
            assert s['work'] <= s['clamp'] + step + 1e-6, (label, 'clamp overshoot', s)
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
EVERY_NODE_ENV = {'HBS_PADM_NODE': '1', 'HBS_NODE_HEUR_START': '0',
                  'HBS_PADM_SUBSOLVE_TRACE': '1'}


def measure_mode():
    _, log = solve(EVERY_NODE_ENV, [], 300, 60)
    subs = subsolves(log)
    check_measure(subs, 'default', per_solve_iterations=True)
    inv = [s for s in subs if s['build'] > s['update'] and s['build'] > s['floor']]
    wide = [s for s in subs if s['floor'] > s['update'] + s['build']]
    assert inv, ('no INVERT-dominated block solve', subs)
    assert wide, ('no pricing-dominated block solve', subs)
    _, log0 = solve(dict(EVERY_NODE_ENV, HBS_PADM_TICKS_PER_NZ='0'), [], 300, 60)
    subs0 = subsolves(log0)
    check_measure(subs0, 'floor off')
    assert all(s['floor'] == 0 for s in subs0), subs0
    print('PADM measure: %d solves, %d INVERT-dominated, %d pricing-dominated; '
          'control %d solves' % (len(subs), len(inv), len(wide), len(subs0)))


def wall_mode():
    env = {'HBS_DETERMINISTIC': '0', 'HBS_PADM_SUBSOLVE_TRACE': '1'}
    for label, extra_env, args in (('incumbent', {}, []),
                                   ('no incumbent', NO_INC_ENV, NO_INC_ARGS)):
        runs, log = solve(dict(env, **extra_env), args, 200, 60)
        subs = subsolves(log)
        check_measure(subs, 'wall ' + label)
        for r in runs:
            assert r['factor'] == 0.0 and r['budget'] == 0.0, (label, r)
        for s in subs:
            assert s['time_limit'] > 0, (label, s)
            if s['status'] == K_TIME_LIMIT:
                assert s['wall'] >= 0.9 * s['time_limit'], \
                    (label, 'stopped before its own wall limit', s)
        assert any(s['run_time0'] > 0 for s in subs), (label, 'no repeated solve')
        print('PADM wall mode (%s): %d runs, %d block solves' % (label, len(runs), len(subs)))


def budget_mode():
    # With an incumbent (the default root heuristics find one): 1x the budget.
    trace = {'HBS_PADM_SUBSOLVE_TRACE': '1'}
    with_inc, log = solve(dict(trace, HBS_TICKS_PER_SEC='1000000'), [], 200)
    check_measure(subsolves(log), 'budget, incumbent')
    for r in with_inc:
        assert r['inc'] and r['budget'] > 0, with_inc
        assert r['used'] <= SLACK * r['budget'], ('incumbent run over budget', r)
        assert r['factor'] == 1.0, with_inc
    # Without one: only the 5x safety clamp.
    no_inc, log = solve(dict(NO_INC_ENV, HBS_TICKS_PER_SEC='1000000', **trace),
                        NO_INC_ARGS, 200)
    check_measure(subsolves(log), 'budget, no incumbent')
    first = [r for r in no_inc if not r['inc']]
    assert first, ('no node-PADM run without an incumbent', no_inc)
    for r in first:
        assert r['budget'] > 0, no_inc
        assert r['used'] <= SLACK * SAFETY_FACTOR * r['budget'], \
            ('no-incumbent run over the safety clamp', r)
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
# carries load-dependent digits (up to ~1e-3 relative on the Mac under
# load): compare its work as a multiple of its budget.  Any other run's work
# must agree outright.  A wall stop under load does a fraction of the idle
# run's work.
def work_agrees(a, b):
    if abs(a['used'] - b['used']) <= 1e-6 * max(a['used'], b['used']):
        return True
    return a['limit'] == 'ticks' and \
        abs(a['used'] / a['budget'] - b['used'] / b['budget']) <= 1e-3


def load_mode():
    idle_runs, idle_log = solve(NO_INC_ENV, NO_INC_ARGS, 100, 60)
    stop = multiprocessing.Event()
    burners = [multiprocessing.Process(target=burn, args=(stop,), daemon=True)
               for _ in range(max(2, os.cpu_count() or 2))]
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
    # reproducibility check; hbs_node_padm_work_budget covers the clamp.
    assert all(r['limit'] != 'wall' for r in idle_runs + busy_runs), \
        ('wall stop', idle_runs, busy_runs)
    print('node PADM load-independent:', fingerprint(idle_runs), tree(idle_log))


if __name__ == '__main__':
    # the burners are spawned processes (macOS): nothing may run on import
    mode, solver, instances = sys.argv[1:4]
    instance = pathlib.Path(instances) / 'benchmark-pure-integer' / 'neos-1337307_0_100'
    {'budget': budget_mode, 'load': load_mode, 'measure': measure_mode,
     'wall': wall_mode}[mode]()
