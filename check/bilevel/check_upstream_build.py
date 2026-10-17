#!/usr/bin/env python3
"""Check pristine source guard, private exports and relocated runtime binding."""
import ctypes
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

mode, *args = sys.argv[1:]
def run(argv, **kwargs):
    return subprocess.run(argv, text=True, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT, **kwargs)

if mode == 'source':
    cmake, source, manifest, script = args
    with tempfile.TemporaryDirectory(prefix='hbs-pristine-guard-') as tmp:
        fixture = Path(tmp)/'source'
        shutil.copytree(source, fixture)
        command = [cmake, f'-DUPSTREAM_SOURCE={fixture}', f'-DMANIFEST={manifest}', '-P', script]
        control = run(command)
        assert control.returncode == 0, control.stdout
        (fixture/'README.md').write_text('deliberately modified isolated fixture\n')
        refused = run(command)
        assert refused.returncode != 0 and 'source modified: README.md' in refused.stdout, refused.stdout
    print('Pristine-source guard: unchanged control accepted; modified fixture refused')
elif mode == 'exports':
    library, = args
    command = ['nm', '-gU', library] if sys.platform == 'darwin' else ['nm', '-D', '--defined-only', library]
    result = run(command)
    assert result.returncode == 0, result.stdout
    names = {line.split()[-1].lstrip('_') for line in result.stdout.splitlines() if line.strip()}
    expected = {'hbs_upstream_lp_create_v1', 'hbs_upstream_lp_provenance_v1'}
    assert names == expected, result.stdout
    undefined = run(['nm', '-u', library])
    assert undefined.returncode == 0, undefined.stdout
    assert not re.search(r'Highs|HEkk|scheduler', undefined.stdout), undefined.stdout
    loaded = ctypes.CDLL(library)
    loaded.hbs_upstream_lp_provenance_v1.restype = ctypes.c_char_p
    assert loaded.hbs_upstream_lp_provenance_v1().decode() == 'HiGHS 1.15.1 04024d701f79feb8e2f18bc3df0dffc04ef05088'
    print('Only two prefixed bridge exports; no upstream solver, C API or scheduler exports')
elif mode == 'install':
    cmake, build, instance = args
    with tempfile.TemporaryDirectory(prefix='hbs-upstream-install-') as tmp:
        prefix = Path(tmp)/'original'
        installed = run([cmake, '--install', build, '--prefix', str(prefix)])
        assert installed.returncode == 0, installed.stdout
        moved = Path(tmp)/'relocated'
        prefix.rename(moved)
        env = dict(os.environ, HBS_DETERMINISTIC='0')
        # The loader's diagnostic proves the installed plugin actually loaded.
        env['DYLD_PRINT_LIBRARIES' if sys.platform == 'darwin' else 'LD_DEBUG'] = '1' if sys.platform == 'darwin' else 'libs'
        solved = run([str(moved/'bin/highs-bilevel'), '-i', instance, '-t', '30',
                      '--lp-backend', 'highs-upstream'], env=env, timeout=60)
        assert solved.returncode == 0, solved.stdout
        assert re.search(r'LP backend\s+highs-upstream', solved.stdout), solved.stdout
        plugins = list(moved.rglob('libhbs_upstream_lp.*'))
        assert len(plugins) == 1, plugins
        expected_path = plugins[0].resolve()
        loader_lines = solved.stdout.splitlines()
        if sys.platform != 'darwin':
            loader_lines = [line for line in loader_lines if 'calling init:' in line]
        loaded_paths = []
        for line in loader_lines:
            match = re.search(r'(/[^\r\n]*libhbs_upstream_lp\.(?:so(?:\.[0-9]+)*|dylib))', line)
            if match:
                loaded_paths.append(Path(match.group(1)).resolve())
        assert expected_path in loaded_paths, solved.stdout
        assert str(Path(build)/'lib/libhbs_upstream_lp') not in solved.stdout, solved.stdout
    print('Relocated install solves through installed pristine plugin without build-tree resolution')
else:
    raise RuntimeError(f'unknown mode {mode}')
