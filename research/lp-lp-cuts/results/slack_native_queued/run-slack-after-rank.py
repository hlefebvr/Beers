"""Frozen source validation and isolated next campaign after all prior timing."""
import os,time,json,subprocess,shutil,gzip,hashlib,re
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
c=Path('/home/tkleinert/bench-campaigns/lp-response-lungo-20261023')
r=Path('/home/tkleinert/Documents/Codex/2026-10-23/please-work-on-finding-new-cutting/solver-worktree')
env=os.environ.copy();env.update(GIT_CONFIG_COUNT='1',GIT_CONFIG_KEY_0='gc.auto',GIT_CONFIG_VALUE_0='0')
while not all((c/n).exists() for n in ['rank-controller-complete.txt','rank-clean-unit-controller-complete.txt']):time.sleep(30)
assert not subprocess.check_output(['git','status','--porcelain','--','highs','check','cmake'],cwd=r,text=True)
source_head=subprocess.check_output(['git','rev-parse','HEAD'],cwd=r,text=True).strip()
source_files=['highs/bilevel/core/conic_exchange_cuts.cpp','highs/bilevel/core/conic_exchange_cuts.h','highs/bilevel/core/kkt_reformulation.cpp','check/bilevel/TestConicExchangeCuts.cpp']
hashes={f:hashlib.sha256((r/f).read_bytes()).hexdigest() for f in source_files}
summary=[]
for name,cmd,count in [('slack-build',['cmake','--build','build','--parallel','3'],0),('slack-focused',['ctest','--test-dir','build','-R','^hbs_.*conic','--output-on-failure','-j','3'],4),('slack-hbs',['ctest','--test-dir','build','-R','^hbs_','--output-on-failure','-j','3'],221)]:
 with (c/(name+'.log')).open('w') as f:z=subprocess.run(cmd,cwd=r,env=env,stdout=f,stderr=subprocess.STDOUT)
 summary.append(dict(step=name,exit=z.returncode));(c/'slack-posttiming-summary.json').write_text(json.dumps(summary,indent=2)+'\n')
 if z.returncode:raise SystemExit(z.returncode)
 if count:assert f'100% tests passed, 0 tests failed out of {count}' in (c/(name+'.log')).read_text()
assert hashes=={f:hashlib.sha256((r/f).read_bytes()).hexdigest() for f in source_files}
out=r/'research/lp-lp-cuts/results/conic_slack_native_validation';out.mkdir(exist_ok=True)
for n in ['slack-build','slack-focused','slack-hbs']:
 with gzip.open(out/(n+'.log.gz'),'wb') as f:f.write((c/(n+'.log')).read_bytes())
(out/'manifest.json').write_text(json.dumps(dict(validated_source_head=source_head,source_hashes=hashes,build_and_tests=summary,focused_count=4,hbs_count=221),indent=2)+'\n')
report=r/'research/lp-lp-cuts/docs/SLACK_NATIVE_VALIDATION.md';report.write_text('# Slack-assisted native validation\n\nThe exact changed Release worktree passed all four focused conic tests and all221registered bilevel tests after the rank timing and clean baseline completed. Source/binary provenance and compressed logs are retained in results/conic_slack_native_validation. This validates implementation controls, not runtime benefit.\n')
subprocess.run(['git','add',str(out),str(report)],cwd=r,env=env,check=True)
subprocess.run(['git','commit','-m','bilevel: record validated slack-assisted exchange implementation'],cwd=r,env=env,check=True)
subprocess.run(['git','push','origin','feat/lp-lp-response-cuts'],cwd=r,env=env,check=True)
commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=r,text=True).strip();pin=Path('/home/tkleinert/bench-pins/lp-slack-conic-'+commit[:9]);pin.mkdir(exist_ok=False)
for src,dst in [('build/bin/highs-bilevel','highs-bilevel.real'),('build/lib/libhighs.so.1.15.1','libhighs.so.1.15.1'),('build/CMakeCache.txt','CMakeCache.txt')]:shutil.copy2(r/src,pin/dst)
for n in ['libhighs.so','libhighs.so.1']:(pin/n).symlink_to('libhighs.so.1.15.1')
(pin/'highs-bilevel').write_text('#!/bin/bash\nexport LD_LIBRARY_PATH='+str(pin)+'\nexec '+str(pin/'highs-bilevel.real')+' "$@"\n');(pin/'highs-bilevel').chmod(0o755)
(pin/'highs-bilevel.git-commit').write_text(commit+'\n');(pin/'source.txt').write_text(f'repo={r}\nbuild={r}/build\nbranch=feat/lp-lp-response-cuts\ncommit={commit}\nvalidated_source_head={source_head}\nvalidation=Release;221hbs;4focusedconic;native source unchanged between build and commit;embedded build hash predates source commit\n')
(pin/'ldd.txt').write_text(subprocess.check_output(['ldd',str(pin/'highs-bilevel.real')],env={**env,'LD_LIBRARY_PATH':str(pin)},text=True));assert str(pin) in (pin/'ldd.txt').read_text()
(pin/'manifest.json').write_text(json.dumps({f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in pin.iterdir() if f.is_file() and not f.is_symlink()},indent=2)+'\n');(c/'slack-pin.txt').write_text(str(pin)+'\n')
p=json.loads((c/'or15-conic-plan.json').read_text());p['pin']=str(pin);p['common'].update(HBS_CONIC_EXCHANGE_CUTS='0',HBS_CONIC_EXCHANGE_RANK_THREE_CUTS='0',HBS_CONIC_EXCHANGE_SLACK_CUTS='0')
p['variants']={'control':{},'radial':{'HBS_RADIAL_POLICY_BOUND':'1'},'unit':{'HBS_CONIC_EXCHANGE_CUTS':'1'},'rank':{'HBS_CONIC_EXCHANGE_CUTS':'1','HBS_CONIC_EXCHANGE_RANK_THREE_CUTS':'1'},'slack':{'HBS_CONIC_EXCHANGE_CUTS':'1','HBS_CONIC_EXCHANGE_SLACK_CUTS':'1'},'slack-radial':{'HBS_CONIC_EXCHANGE_CUTS':'1','HBS_CONIC_EXCHANGE_SLACK_CUTS':'1','HBS_RADIAL_POLICY_BOUND':'1'}}
p['plan']=[['or15-slack-native',a,'or15-5',0,3] for a in p['variants']]
p['verdict_note']='Whole five-case six-arm screen,300s inclprep,seed0,jobs3/thread1. Rank arm includes numerical-guidance activation fix; old35f rank screen remains distinct. Slack candidates reuse existing selector guidance, no dedicated mining LP. All regressions retained. No automatic activation claim.'
(c/'or15-slack-native-plan.json').write_text(json.dumps(p,indent=2)+'\n')
diag=c/'slack-native-mechanism';diag.mkdir(exist_ok=True)
def mechanism(task):
 radial,name=task;e=env.copy();e.update(p['common']);e.update(p['variants']['slack-radial' if radial else 'slack']);z=subprocess.run([str(pin/'highs-bilevel'),'-i',str(c/'instances-or15-5'/name),'-r','lp-lp','-t','5','-j','1','--seed','0'],env=e,capture_output=True,text=True,timeout=30);s=z.stdout+z.stderr;(diag/(name+'-radial'+str(radial)+'.txt')).write_text(s);assert z.returncode in [0,3],(name,z.returncode);rows=re.findall(r'^\[conic-exchange-cuts\].*$',s,re.M);return dict(instance=name,radial=radial,exit=z.returncode,diagnostic=rows,slack_added=sum(int(v) for row in rows for v in re.findall(r'\bslack_added=(\d+)',row)))
with ThreadPoolExecutor(max_workers=3) as pool:rows=list(pool.map(mechanism,[(a,f.stem) for a in [0,1] for f in sorted((c/'instances-or15-5').glob('*.aux'))]))
(diag/'summary.json').write_text(json.dumps(rows,indent=2)+'\n');assert any(v['slack_added'] for v in rows),'No slack activation; stop before timing'
s=(c/'run-rank-controller.py').read_text().replace("c/'rank-pin.txt'","c/'slack-pin.txt'").replace("['or15-rank']","['or15-slack-native']").replace('rank-controller-complete.txt','slack-controller-complete.txt');(c/'run-slack-controller.py').write_text(s)
subprocess.run(['python3',str(c/'run-slack-controller.py')],cwd=r,env=env,check=True)
(c/'slack-posttiming-complete.txt').write_text('complete\n')
