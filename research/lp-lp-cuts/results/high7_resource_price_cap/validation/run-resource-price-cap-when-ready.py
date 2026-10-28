"""Validate reviewed source after timing, then seal and measure its immutable pin."""
from pathlib import Path
import hashlib,json,os,shutil,subprocess,time
c=Path('/home/tkleinert/bench-campaigns/lp-response-lungo-20261023')
r=Path('/home/tkleinert/Documents/Codex/2026-10-23/please-work-on-finding-new-cutting/solver-worktree')
while not (c/'resource-price-cap-ready.json').exists():time.sleep(30)
subprocess.run(['python3',str(c/'validate-resource-price-cap-once-idle.py')],cwd=c,check=True)
ready=json.loads((c/'resource-price-cap-ready.json').read_text())
assert subprocess.check_output(['git','rev-parse','HEAD'],cwd=r,text=True).strip()==ready['head']
assert all(hashlib.sha256((r/f).read_bytes()).hexdigest()==h for f,h in ready['native_hashes'].items())
assert not subprocess.check_output(['git','diff','--','highs','check','cmake'],cwd=r,text=True)
s=json.loads((c/'resource-price-cap-validation-summary.json').read_text())
assert len(s['steps'])==6 and all(x['exit']==0 for x in s['steps'])
pin=Path('/home/tkleinert/bench-pins')/('lp-resource-price-cap-'+ready['head'][:9]);assert not pin.exists();pin.mkdir()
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
(c/'resource-price-cap-pin.txt').write_text(str(pin)+'\n')
plan=json.loads((c/'high7-resource-price-cap-DRAFT-plan.json').read_text());plan['pin']=str(pin)
(c/'high7-resource-price-cap-plan.json').write_text(json.dumps(plan,indent=2)+'\n')
# Require an actual new row before starting a performance comparison.
from concurrent.futures import ThreadPoolExecutor
import re,sys
sys.path.insert(0,str(r/'research/lp-lp-cuts/scripts'))
from analyze_frozen_plan import diagnostic_rows
mechanism=c/'resource-price-cap-mechanism';mechanism.mkdir(exist_ok=True)
def diagnostic(task):
 variant,instance=task
 env=os.environ.copy()
 for key in plan.get('unset',[]):env.pop(key,None)
 env.update(plan['common']);env.update(plan['variants'][variant])
 cmd=[str(pin/'highs-bilevel'),'-i',str(instance.with_suffix('')),'-r','lp-lp','-t','20','-j','1','--seed','0']
 z=subprocess.run(cmd,env=env,capture_output=True,text=True,timeout=40)
 output=z.stdout+z.stderr;folder=mechanism/variant;folder.mkdir(exist_ok=True)
 (folder/(instance.stem+'.log')).write_text(output)
 caps=sum(int(row.get('added','0')) for row in diagnostic_rows(output,'resource-price-cap'))
 native=sum(int(row.get('added','0')) for row in diagnostic_rows(output,'native-diagonal-policy-cuts'))
 return dict(instance=instance.stem,variant=variant,exit=z.returncode,cap_rows=caps,native_rows=native)
tasks=[(variant,instance) for variant in ['packing-upper','native-policy'] for instance in sorted((c/'instances-high7').glob('*.aux'))]
with ThreadPoolExecutor(max_workers=3) as pool:diagnostics=list(pool.map(diagnostic,tasks))
(mechanism/'summary.json').write_text(json.dumps(diagnostics,indent=2)+'\n')
assert len(diagnostics)==14 and all(x['exit'] in [0,3] for x in diagnostics)
for variant,field in [('packing-upper','cap_rows'),('native-policy','native_rows')]:
 rows=[x for x in diagnostics if x['variant']==variant]
 assert len(rows)==7 and any(x[field] for x in rows),(variant,'no actual new row')
print('Actual cap and corrected native-policy delivery checked on all14 cases',flush=True)
subprocess.run(['python3',str(c/'run-high7-resource-price-cap.py')],cwd=c,check=True)
