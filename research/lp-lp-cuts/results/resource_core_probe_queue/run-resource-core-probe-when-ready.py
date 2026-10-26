"""Validate reviewed source after timing, then seal and measure its immutable pin."""
from pathlib import Path
import hashlib,json,os,shutil,subprocess,time
c=Path('/home/tkleinert/bench-campaigns/lp-response-lungo-20261023')
r=Path('/home/tkleinert/Documents/Codex/2026-10-23/please-work-on-finding-new-cutting/solver-worktree')
while not (c/'resource-core-probe-ready.json').exists():time.sleep(30)
while not (c/'high7-resource-core-repeat-controller-complete.txt').exists():time.sleep(30)
# Independent bounded prototype runs between timing and the next build.
research_env=os.environ.copy();research_env.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
with (c/'slack-clause-hull-queued.log').open('w') as out:
 try:
  z=subprocess.run(['python3',str(r/'research/lp-lp-cuts/scripts/prototype_slack_clause_hull.py'),'--instance-dir',str(c/'instances-or-high14'),'--output',str(r/'research/lp-lp-cuts/results/slack_clause_hull/screen.json'),'--seconds','10'],cwd=r,env=research_env,stdout=out,stderr=subprocess.STDOUT,timeout=20)
  (c/'slack-clause-hull-queued-exit.txt').write_text(str(z.returncode)+'\n')
 except subprocess.TimeoutExpired:
  (c/'slack-clause-hull-queued-exit.txt').write_text('outer20secondtimeout\n')
subprocess.run(['python3',str(c/'validate-resource-core-probe-once-idle.py')],cwd=c,check=True)
ready=json.loads((c/'resource-core-probe-ready.json').read_text())
assert subprocess.check_output(['git','rev-parse','HEAD'],cwd=r,text=True).strip()==ready['head']
assert all(hashlib.sha256((r/f).read_bytes()).hexdigest()==h for f,h in ready['native_hashes'].items())
assert not subprocess.check_output(['git','diff','--','highs','check','cmake'],cwd=r,text=True)
s=json.loads((c/'resource-core-probe-validation-summary.json').read_text())
assert len(s['steps'])==6 and all(x['exit']==0 for x in s['steps'])
pin=Path('/home/tkleinert/bench-pins')/('lp-resource-core-probe-'+ready['head'][:9]);assert not pin.exists();pin.mkdir()
cache=(r/'build/CMakeCache.txt').read_text();assert 'CMAKE_HOME_DIRECTORY:INTERNAL='+str(r) in cache
shutil.copy2(r/'build/bin/highs-bilevel',pin/'highs-bilevel.real')
for p in (r/'build/lib').glob('libhighs.so*'):
 if p.is_symlink():(pin/p.name).symlink_to(os.readlink(p))
 else:shutil.copy2(p,pin/p.name)
w=pin/'highs-bilevel';w.write_text('#!/bin/bash\nexport LD_LIBRARY_PATH='+str(pin)+'\nexec '+str(pin/'highs-bilevel.real')+' "$@"\n');w.chmod(0o755)
(pin/'highs-bilevel.git-commit').write_text(ready['head']+'\n')
shutil.copy2(r/'build/CMakeCache.txt',pin/'CMakeCache.txt')
(pin/'source.txt').write_text('repo='+str(r)+'\nbuild='+str(r/'build')+'\nbranch=feat/lp-lp-response-cuts\ncommit='+ready['head']+'\nvalidation=Release configure/build; focused; all registered hbs; relevant ordinary; CAPI; see campaign logs\n')
(pin/'native-source-sha256.json').write_text(json.dumps(ready['native_hashes'],indent=2)+'\n')
env=os.environ.copy();env['LD_LIBRARY_PATH']=str(pin)
ldd=subprocess.check_output(['ldd',str(pin/'highs-bilevel.real')],env=env,text=True)
assert 'libhighs' in ldd and all(str(pin) in line for line in ldd.splitlines() if 'libhighs' in line)
(pin/'ldd.txt').write_text(ldd)
(pin/'manifest.json').write_text(json.dumps({p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in pin.iterdir() if p.is_file() and not p.is_symlink()},indent=2)+'\n')
(c/'resource-core-probe-pin.txt').write_text(str(pin)+'\n')
plan=json.loads((c/'high7-resource-core-probe-DRAFT-plan.json').read_text());plan['pin']=str(pin)
(c/'high7-resource-core-probe-plan.json').write_text(json.dumps(plan,indent=2)+'\n')
print('Validated and sealed',pin,flush=True)
# Require an actual new row before starting a performance comparison.
from concurrent.futures import ThreadPoolExecutor
import re
mechanism=c/'resource-core-probe-mechanism';mechanism.mkdir(exist_ok=True)
def diagnostic(instance):
 env=os.environ.copy()
 for key in plan.get('unset',[]):env.pop(key,None)
 env.update(plan['common']);env.update(plan['variants']['core-native'])
 cmd=[str(pin/'highs-bilevel'),'-i',str(instance.with_suffix('')),'-r','lp-lp','-t','20','-j','1','--seed','0']
 z=subprocess.run(cmd,env=env,capture_output=True,text=True,timeout=40)
 output=z.stdout+z.stderr;(mechanism/(instance.stem+'.log')).write_text(output)
 counts=re.findall(r'^\[resource-core-probe-price-floor\].*?core_rows=(\d+)',output,re.M)
 return dict(instance=instance.stem,exit=z.returncode,core_rows=sum(map(int,counts)))
with ThreadPoolExecutor(max_workers=3) as pool:
 diagnostics=list(pool.map(diagnostic,sorted((c/'instances-high7').glob('*.aux'))))
(mechanism/'summary.json').write_text(json.dumps(diagnostics,indent=2)+'\n')
assert len(diagnostics)==7 and all(x['exit'] in [0,3] for x in diagnostics)
if not any(x['core_rows'] for x in diagnostics):
 raise SystemExit('No reduced-core row published on the seven-case mechanism screen; timing not launched.')
print('Actual reduced-core delivery confirmed on',sum(x['core_rows']>0 for x in diagnostics),'cases',flush=True)
subprocess.run(['python3',str(c/'run-high7-resource-core-probe.py')],cwd=c,check=True)
