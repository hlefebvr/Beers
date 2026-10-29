#!/usr/bin/env python3
"""Explicitly gated native validation for the force-only density extension.

Preparation/import/--help never configures or builds. Without --execute this
only checks completion/review/idle gates. It never pins or starts a benchmark.
"""
import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import time

from finish_or810_campaign import active_measurement_processes
from or810_review_gate import ARTIFACTS as REVIEW_FILES, require_root_review

FOCUSED = r'^hbs_.*(density_resource_price|resource_core_price|resource_price_cap|packing_cut_policy)'
ORDINARY = ('[highs_test_mip_solver],[highs_test_presolve],'
            '[highs_test_presolve_rules],[presolve-col-sing],[highs_data],'
            '[highs_callback],[highs-callback],[highs_user_scale]')
NATIVE_FILES = ('cmake/sources.cmake', 'check/bilevel/CMakeLists.txt',
                'check/bilevel/TestDensityResourcePriceBound.cpp',
                'check/bilevel/reference_optima.txt',
                'highs/bilevel/core/density_resource_price_bound.h',
                'highs/bilevel/core/density_resource_price_bound.cpp',
                'highs/bilevel/core/resource_core_price_floor.h',
                'highs/bilevel/core/resource_core_price_floor.cpp',
                'highs/bilevel/core/packing_price_mixing_cuts.h',
                'highs/bilevel/core/packing_price_mixing_cuts.cpp',
                'highs/bilevel/core/vector_price_bound.h',
                'highs/bilevel/core/vector_price_bound.cpp',
                'highs/bilevel/core/kkt_reformulation.h',
                'highs/bilevel/core/kkt_reformulation.cpp',
                'highs/bilevel/core/solver.cpp')


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def review_gate(campaign, root_review):
    """Shared completed-census audit plus explicit root approval, read-only."""
    expected = campaign/'or810-auto-census-root-review.json'
    require(root_review == expected, 'Use the shared campaign root-review marker')
    reviewed = require_root_review(campaign)
    return {'root_review': str(root_review), 'root_review_sha256': digest(root_review),
            'artifacts_sha256': reviewed['artifacts_sha256'],
            'campaign_plan_sha256': reviewed['campaign_plan_sha256']}


def idle_gate(check_load=True):
    active = active_measurement_processes()
    require(not active, 'Active solver/benchmark/build processes: '+json.dumps(active))
    if check_load:
        require(os.getloadavg()[0] <= 1.5, 'One-minute machine load exceeds 1.5')


def git(repo, *arguments):
    return subprocess.check_output(['git', *arguments], cwd=repo, text=True).strip()


def tracked_clean(repo):
    require(not git(repo, 'status', '--porcelain', '--untracked-files=no'),
            'Commit all tracked source changes before native validation')


def source_hashes(repo):
    files = list(NATIVE_FILES)
    for stem in ('packing_density_one_resource', 'packing_density_auto_3'):
        files.extend('check/bilevel/instances/experimental-cuts/'+stem+suffix
                     for suffix in ('.aux', '.mps'))
    return {name: digest(repo/name) for name in files}


def write(path, value):
    temporary = path.with_suffix(path.suffix+'.tmp')
    temporary.write_text(json.dumps(value, indent=2, allow_nan=False)+'\n')
    temporary.replace(path)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--campaign', type=Path, required=True)
    parser.add_argument('--solver-repo', type=Path, required=True)
    parser.add_argument('--root-review', type=Path, required=True)
    parser.add_argument('--execute', action='store_true', help='Actually configure/build/test after all gates pass')
    a = parser.parse_args(argv)
    campaign, repo, review = (p.resolve() for p in (a.campaign, a.solver_repo, a.root_review))
    gates = review_gate(campaign, review)
    idle_gate()
    tracked_clean(repo)
    head = git(repo, 'rev-parse', 'HEAD')
    hashes = source_hashes(repo)
    build = repo/('build-density-phase2-'+head[:9])
    complete = campaign/'phase2-density-validation-complete.json'
    output = campaign/('phase2-density-validation-'+head[:9])
    require(not build.exists() and not output.exists() and not complete.exists(),
            'Validation/build output already exists; root must review before any rerun')
    if not a.execute:
        print(json.dumps({'gate': 'clear', 'execute': False, 'source_commit': head,
                          'build': str(build), 'output': str(output), 'gates': gates}, indent=2))
        return 0
    # Nothing above creates directories or executes a native binary/build tool.
    output.mkdir()
    state = {'status': 'running', 'source_commit': head, 'native_hashes': hashes,
             'gates': gates, 'build': str(build), 'steps': [], 'checks': {},
             'started_utc': datetime.now(timezone.utc).isoformat(),
             'scope': 'Native correctness validation only; no pin or timing campaign'}
    env = {k: v for k, v in os.environ.items()
           if not k.startswith(('HBS_', 'HIGHS_COMPL_'))}
    env['PYTHONDONTWRITEBYTECODE'] = '1'

    def unchanged():
        require(git(repo, 'rev-parse', 'HEAD') == head, 'HEAD changed during validation')
        tracked_clean(repo)
        require(source_hashes(repo) == hashes, 'Native source changed during validation')
        require(digest(review) == gates['root_review_sha256'], 'Root review changed')
        require(digest(campaign/'or810-auto-census-plan.json') == gates['campaign_plan_sha256'],
                'First campaign plan changed')
        require(not (campaign/'or810-auto-census-REVIEW-REQUIRED.txt').exists(),
                'Unresolved first-census audit marker appeared')
        require({name: digest(campaign/'or810-auto-census-analysis'/name)
                 for name in REVIEW_FILES} == gates['artifacts_sha256'],
                'Reviewed analysis artifacts changed')

    def stage(name, command):
        unchanged()
        idle_gate(check_load=False)  # Own earlier stages leave a decaying load average.
        start = time.monotonic()
        log = output/(name+'.log')
        with log.open('w') as stream:
            code = subprocess.run(command, cwd=repo, env=env, stdout=stream,
                                  stderr=subprocess.STDOUT).returncode
        state['steps'].append({'step': name, 'exit': code,
                               'seconds': time.monotonic()-start,
                               'command': command, 'log': str(log)})
        write(output/'status.json', state)
        require(code == 0, name+' failed; inspect '+str(log))
        print(name, code, flush=True)
        return log

    def selection(name, pattern, required=()):
        log = stage(name, ['ctest', '--test-dir', str(build), '-N',
                           '--show-only=json-v1', '-R', pattern])
        tests = [t['name'] for t in json.loads(log.read_text())['tests']]
        require(tests and set(required).issubset(tests),
                name+' selected no tests or omitted mandatory cases: '+repr(required))
        state[name] = tests
        return tests

    try:
        stage('configure', ['cmake', '-S', str(repo), '-B', str(build),
                            '-DCMAKE_BUILD_TYPE=Release', '-DBUILD_BILEVEL=ON',
                            '-DBUILD_TESTING=ON', '-DALL_TESTS=ON'])
        cache = (build/'CMakeCache.txt').read_text()
        require('CMAKE_HOME_DIRECTORY:INTERNAL='+str(repo)+'\n' in cache,
                'CMake source directory mismatch')
        stage('build', ['cmake', '--build', str(build), '-j', '3'])
        mandatory = ['hbs_unit_density_resource_price_bound']
        mandatory += ['hbs_density_resource_price_one_'+arm
                      for arm in ('force', 'auto', 'off', 'mip_force')]
        mandatory += ['hbs_density_resource_price_three_'+arm
                      for arm in ('default', 'auto', 'off', 'force', 'mip_auto', 'mip_force')]
        selection('focused_selection', FOCUSED, mandatory)
        stage('focused', ['ctest', '--test-dir', str(build), '-R', FOCUSED,
                          '--output-on-failure', '--no-tests=error'])
        state['checks'].update(density_force=True, auto_equivalence=True, mip_lp=True)
        selection('hbs_selection', '^hbs_', mandatory)
        stage('hbs', ['ctest', '--test-dir', str(build), '-R', '^hbs_',
                      '--output-on-failure', '--no-tests=error'])
        state['checks']['hbs'] = True
        ordinary = stage('ordinary', [str(build/'bin/unit_tests'), ORDINARY,
                                      '--reporter', 'compact'])
        require(re.search(r'Passed all [1-9][0-9]* test cases? with [1-9][0-9]* assertions?',
                          ordinary.read_text()), 'Ordinary selection did not report nonzero cases/assertions')
        state['checks']['ordinary'] = True
        selection('capi_selection', '^capi_unit_tests$', ['capi_unit_tests'])
        stage('capi', ['ctest', '--test-dir', str(build), '-R', '^capi_unit_tests$',
                       '--output-on-failure', '--no-tests=error'])
        state['checks']['capi'] = True
        unchanged()
        match = re.search(r'#define HIGHS_GITHASH "([^"]+)"', (build/'HConfig.h').read_text())
        require(match is not None and match.group(1) == head[:9], 'Built HConfig commit mismatch')
        state.update(status='passed', hconfig_githash=match.group(1),
                     complete_utc=datetime.now(timezone.utc).isoformat())
        write(output/'status.json', state)
        write(complete, state)
        print('COMPLETE', head, flush=True)
    except Exception as error:
        state.update(status='failed', error=f'{type(error).__name__}: {error}')
        write(output/'status.json', state)
        raise
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
