#!/usr/bin/env python3
"""End-to-end recession preprocessing, status, options and scheduler checks."""
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile


def lp_threads(out, threads):
    """The expected LP thread count: `threads`, or for threads=0 (None) the
    automatic count the banner resolved it to."""
    if threads is not None:
        return threads
    m = re.search(r'^  Threads +([1-9][0-9]*) \(automatic\)$', out, re.M)
    assert m, out
    return m.group(1)


def main():
    solver = sys.argv[1]
    env = {k: v for k, v in os.environ.items()
           if not k.startswith(('BEERS_', 'BEERS_COMPL_'))}
    # These controls assert phase-wall caps and raw scheduler overrides.
    # Deterministic admission/certificates have separate focused controls.
    env['BEERS_DETERMINISTIC'] = '0'
    # The mip-lp runs use the internal relaxation (solver_options.md).
    env['BEERS_ALLOW_MIP_LP'] = '1'
    with tempfile.TemporaryDirectory(prefix='beers-recession-') as tmp:
        root = Path(tmp)

        def instance(name, sense, cost, bound='LO BND Y 0', row_sense='G',
                     row_y=1, shared_bound=True, integer_leader=False,
                     row_x=-1, row_rhs=0):
            stem = root / name
            leader_bound = 'BV BND X' if integer_leader else 'UP BND X 1'
            rows = ' L RU\n' if shared_bound else ''
            y_upper = '    Y RU 1\n' if shared_bound else ''
            rhs_upper = '    RHS RU 1\n' if shared_bound else ''
            stem.with_suffix('.mps').write_text(
                f'NAME {name}\nROWS\n N OBJ\n{rows} {row_sense} RF\n'
                f'COLUMNS\n    X OBJ 1\n    X RF {row_x}\n'
                f'    Y OBJ 1\n    Y RF {row_y}\n{y_upper}'
                f'RHS\n    RHS RF {row_rhs}\n{rhs_upper}'
                f'BOUNDS\n {leader_bound}\n {bound}\nENDATA\n')
            stem.with_suffix('.aux').write_text(
                f'@NUMVARS\n1\n@NUMCONSTRS\n1\n@{sense}\n'
                f'@VARSBEGIN\nY {cost}\n@VARSEND\n'
                '@CONSTRSBEGIN\nRF\n@CONSTRSEND\n')
            return stem

        def run(stem, args=(), code=0, extra_env=None):
            p = subprocess.run([solver, '-i', str(stem), '-t', '10', '-P', 'off',
                                *args], capture_output=True, text=True, env={**env, **(extra_env or {})},
                               timeout=25)
            out = p.stdout + p.stderr
            assert p.returncode == code, (stem.name, p.returncode, code, out)
            assert 'global scheduler has already been' not in out, out
            assert re.search(r'^  Status +', out, re.M), out
            return out

        flag = '--check-follower-unboundedness'
        disable = '--no-check-follower-unboundedness'
        improving = 'validated improving recession direction'
        max_stem = instance('max_lower', 'MAXIMIZE', 1)
        min_stem = instance('min_lower', 'MINIMIZE', -1)
        for stem in (max_stem, min_stem):
            out = run(stem, code=2)
            assert improving in out and 'Bilevel Presolve\n' in out, out
            assert out.index('Bilevel Presolve\n') < out.index('  Lower level\n') < out.index(improving), out
            assert 'Single-level Reformulation\n' not in out, out
            assert re.search(r'^  Nodes +0$', out, re.M), out
            assert re.search(r'[0-9.]+s \(bilevel presolve\)', out), out
            assert re.search(r'^    Unboundedness +.* \([0-9.]+s\)$', out, re.M), out
            assert 'Check time' not in out and 'LP threads' not in out, out
            assert 'Beers ' in out and 'Running HiGHS' not in out, out
        assert improving in run(max_stem, [flag], 2)
        assert improving in run(max_stem, [disable, flag], 2)
        for args in ([disable], [flag, disable]):
            out = run(max_stem, args, 2)
            assert '    Unboundedness' not in out and improving not in out, out
            assert 'Single-level Reformulation\n' in out, out
        # The check is independent of the lower-level presolve: with the
        # reductions off it still runs, and only its own option stops it.
        out = run(max_stem, ['-o', 'bilevel_presolve_lower_level=off'], 2)
        assert re.search(r'^    Reductions +off \(bilevel_presolve_lower_level\)$',
                         out, re.M), out
        assert improving in out and '    Unboundedness' in out, out
        out = run(max_stem, ['-o', 'bilevel_presolve_lower_level=off',
                             '-o', 'bilevel_follower_unboundedness_check=off'], 2)
        assert 'off (bilevel_presolve_lower_level)' in out and improving not in out, out
        assert '    Unboundedness' not in out, out
        out = run(max_stem, ['-o', 'bilevel_follower_unboundedness_check=off'], 2)
        assert improving not in out and '    Unboundedness' not in out, out

        for args, threads in [(['-j', '2'], '2'),
                              (['-j', '2', '--highs-option', 'threads=1'], '1'),
                              (['-j', '1', '--highs-option', 'threads=2'], '2'),
                              (['--highs-option', 'threads=0'], None)]:
            out = run(max_stem, [flag, '-V', *args], 2)
            assert re.search(r'^    LP threads +' + lp_threads(out, threads) + '$',
                             out, re.M), out
            assert improving in out, out
        mip_stem = instance('mip_lower', 'MAXIMIZE', 1, integer_leader=True)
        assert improving in run(mip_stem, ['-r', 'mip-lp'], 2)
        assert '    Unboundedness' not in run(mip_stem, [disable, '-r', 'mip-lp'], 2)

        upper = instance('min_upper', 'MINIMIZE', 1,
                         bound='MI BND Y\n UP BND Y 0', row_sense='L')
        assert improving in run(upper, [flag], 2)
        free = instance('free', 'MAXIMIZE', 1, bound='FR BND Y')
        assert improving in run(free, [flag], 2)
        boxed = instance('boxed', 'MAXIMIZE', 1,
                         bound='LO BND Y 0\n UP BND Y 1')
        out = run(boxed)
        assert 'all original follower variables boxed' in out and 'LP threads' not in out, out
        assert 'Bilevel Presolve\n' in out, out
        zero_box = instance('zero_box', 'MINIMIZE', 1)
        out = run(zero_box)
        assert 'direction box objective is exactly zero' in out and 'LP threads' not in out, out
        equality = instance('equality', 'MAXIMIZE', 1, row_sense='E')
        out = run(equality, ['-j', '2', '--highs-option', 'threads=1'])
        assert 'auxiliary optimum zero' in out and 'Bilevel Presolve\n' in out, out

        # y <= 1 bounds the follower through a row, while its variable upper
        # bound stays infinite. The recession LP must run and find optimum
        # zero under every thread setting. The bilevel optimum is x=0, y=1.
        row_bounded = instance('row_bounded_threads', 'MAXIMIZE', 1,
                               row_sense='L',
                               shared_bound=False, row_x=0, row_rhs=1,
                               integer_leader=True)
        thread_args = [(['-j', '2', '--highs-option', 'threads=1'], '1'),
                       (['-j', '1', '--highs-option', 'threads=2'], '2'),
                       (['-j', '2', '--highs-option', 'threads=0'], None),
                       (['-j', '2', '--highs-option', 'threads=2',
                         '--highs-option', 'threads=1'], '1')]
        for mode in ('lp-lp', 'mip-lp'):
            for enabled in (False, True):
                for args, threads in thread_args:
                    out = run(row_bounded, ([] if enabled else [disable]) +
                              ['-r', mode, '-V', *args])
                    assert re.search(r'^  Status +Optimal$', out, re.M), out
                    bound = re.search(r'^  Primal bound +([^\s]+)', out, re.M)
                    assert bound and abs(float(bound[1]) - 1) < 1e-9, out
                    if enabled:
                        assert 'auxiliary optimum zero' in out, out
                        assert re.search(r'^    LP threads +' + lp_threads(out, threads) + '$',
                                         out, re.M), out
                    else:
                        assert '    Unboundedness' not in out, out

        out = run(max_stem, ['--follower-unboundedness-time-limit', '0'], 2)
        assert 'inconclusive: check budget exhausted' in out and 'Bilevel Presolve\n' in out, out
        out = run(max_stem, ['--follower-unboundedness-time-limit', '0.000000001'], 2)
        assert 'inconclusive: check budget exhausted' in out and 'Bilevel Presolve\n' in out, out
        out = run(max_stem, ['-t', '0'], 3)
        assert 'global time limit reached' in out and 'Bilevel Presolve\n' in out, out
        assert 'Single-level Reformulation\n' not in out, out
        for value in ('-1', 'nan', 'inf', '1abc'):
            p = subprocess.run([solver, '--follower-unboundedness-time-limit', value],
                               capture_output=True, text=True, env=env, timeout=5)
            assert p.returncode == 1, (value, p.stdout, p.stderr)
        p = subprocess.run([solver, '-i', str(max_stem), flag,
                            '--highs-option', 'not_a_highs_option=1'],
                           capture_output=True, text=True, env=env, timeout=10)
        assert p.returncode == 1 and 'HiGHS rejected' in p.stdout + p.stderr, p
    print('Follower-unboundedness CLI checks passed')


if __name__ == '__main__':
    main()
