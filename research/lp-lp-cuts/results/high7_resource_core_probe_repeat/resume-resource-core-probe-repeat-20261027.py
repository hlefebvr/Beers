"""Recover ONLY unfinished original frozen-plan logs, with preserved provenance."""
from pathlib import Path
from datetime import datetime, timezone
import hashlib,json,os,shutil,subprocess,time

c=Path('/home/tkleinert/bench-campaigns/lp-response-lungo-20261023')
r=Path('/home/tkleinert/Documents/Codex/2026-10-23/please-work-on-finding-new-cutting/solver-worktree')
e=c/'evaluation-worktree';prefix='high7-resource-core-probe-repeat'
p=json.loads((c/(prefix+'-plan.json')).read_text());pin=Path(p['pin'])
backup=c/'resource-core-probe-repeat-recovery-20261027';backup.mkdir(exist_ok=True)
scripts=r/'research/lp-lp-cuts/scripts'
now=lambda:datetime.now(timezone.utc).isoformat()
sha=lambda path:hashlib.sha256(path.read_bytes()).hexdigest()
base=os.environ.copy()
for key in p.get('unset',[]):base.pop(key,None)

def pincheck():
 for name,digest in json.loads((pin/'manifest.json').read_text()).items():assert sha(pin/name)==digest,name
pincheck()
pf=json.loads((c/(prefix+'-preflight/summary.json')).read_text());assert len(pf)==48 and all(x['passed'] for x in pf)
expected_names=sorted(f.stem for f in(c/'instances-high7').glob('*.aux'));assert len(expected_names)==7

inventory_path=backup/'inventory-before-resume.json'
if not inventory_path.exists():
 inv={'recorded_at':now(),'pin':str(pin),'plan_sha256':sha(c/(prefix+'-plan.json')),'completed_logs':{},'partial_logs':{},'original_params':{},'note':'Original interruption around2026-10-27T05:28UTC; recovery is a separate timing block after downtime. No continuous-session claim.'}
 for family,arm,subset,seed,jobs in p['plan']:
  name=f'lp-{family}-{arm}-s{seed}-300';d=e/'results'/name
  if (d/'params.json').exists():
   dest=backup/(name+'.params.original.json');shutil.copy2(d/'params.json',dest);inv['original_params'][name]={'path':str(dest),'sha256':sha(dest)}
  for log in d.glob('*.log'):
   if 'wall time:' in log.read_text(errors='replace'):inv['completed_logs'][str(log)]=sha(log)
   else:
    dest=backup/name/log.name;dest.parent.mkdir(exist_ok=True);shutil.copy2(log,dest);inv['partial_logs'][str(log)]={'saved':str(dest),'sha256':sha(dest)}
 inventory_path.write_text(json.dumps(inv,indent=2)+'\n')
inv=json.loads(inventory_path.read_text());assert inv['plan_sha256']==sha(c/(prefix+'-plan.json'))
for path,digest in inv['completed_logs'].items():assert sha(Path(path))==digest,path
for saved in inv['partial_logs'].values():assert sha(Path(saved['saved']))==saved['sha256']

def expected_params(arm,seed,jobs):
 return dict(solver=str(pin/'highs-bilevel'),git_commit=(pin/'highs-bilevel.git-commit').read_text().strip(),instance_dir=str(c/'instances-high7'),time_limit=300,jobs=jobs,solver_threads=1,solver_args=['-r','lp-lp','-t','300','-j','1','--seed',str(seed)],env_knobs={**p['common'],**p['variants'][arm]},sample=None,synchronised_by_instance=False)

def check_params(d,arm,seed,jobs):
 actual=json.loads((d/'params.json').read_text());want=expected_params(arm,seed,jobs)
 for key,value in want.items():assert actual.get(key)==value,(d.name,key,actual.get(key),value)
 assert actual['arms']==[dict(name=None,solver=want['solver'],git_commit=want['git_commit'],env_knobs=want['env_knobs'])]
 return actual

recovery=[]
print('Recovery started',now(),'original completed repeat logs',len(inv['completed_logs']),'preserved partial logs',len(inv['partial_logs']),flush=True)
for family,arm,subset,seed,jobs in p['plan']:
 name=f'lp-{family}-{arm}-s{seed}-300';d=e/'results'/name
 if (d/'params.json').exists():check_params(d,arm,seed,jobs)
 logs={f.stem:f for f in d.glob('*.log')};assert set(logs)<=set(expected_names),(name,set(logs)-set(expected_names))
 completed={n for n,f in logs.items() if 'wall time:' in f.read_text(errors='replace')}
 if completed==set(expected_names):
  print('Preserved complete run',name,flush=True);continue
 pincheck()
 while os.getloadavg()[0]>1.5:time.sleep(30)
 cmd=['python3','run_benchmark.py',name,'--solver',str(pin/'highs-bilevel'),'--instances',str(c/('instances-'+subset)),'--time-limit','300','--jobs',str(jobs),'--solver-threads','1','--flag=--seed','--flag',str(seed)]
 if d.exists():cmd+=['--resume']
 for key,value in {**p['common'],**p['variants'][arm]}.items():cmd+=['--env',key+'='+value]
 item=dict(run=name,start=now(),prior_completed=sorted(completed),command=cmd)
 print('Launching',name,'missing',len(expected_names)-len(completed),item['start'],flush=True)
 with(c/(name+'.resume-20261027.out')).open('a')as out:subprocess.run(cmd,cwd=e,env=base,stdout=out,stderr=subprocess.STDOUT,check=True)
 current=check_params(d,arm,seed,jobs)
 assert {f.stem for f in d.glob('*.log')}==set(expected_names)
 assert all('wall time:'in(d/(n+'.log')).read_text(errors='replace')for n in expected_names)
 item.update(end=now(),resumed_params_date=current['date'],params_sha256=sha(d/'params.json'))
 if name in inv['original_params']:
  original=json.loads(Path(inv['original_params'][name]['path']).read_text())
  assert {k:v for k,v in original.items()if k!='date'}=={k:v for k,v in current.items()if k!='date'}
  item['original_params_date']=original['date']
  (d/'resume_provenance.json').write_text(json.dumps(dict(original_params=original,resumed_params=current,started=item['start'],ended=item['end'],preserved_original=str(inv['original_params'][name]['path']),note='Same pin, instance set, options, environment and concurrency; only params date rewritten by original runner. All incomplete initial logs preserved separately.'),indent=2)+'\n')
 recovery.append(item);(backup/'resume-executions.json').write_text(json.dumps(recovery,indent=2)+'\n')
 print('Completed',name,item['end'],flush=True)
for path,digest in inv['completed_logs'].items():assert sha(Path(path))==digest,path
pincheck();(c/(prefix+'-campaign-complete.txt')).write_text('complete after documented20261027 recovery\n')
print('All56 repeat logs complete',now(),flush=True)

def execute(command,log):
 with(c/log).open('w')as out:subprocess.run(command,cwd=r,stdout=out,stderr=subprocess.STDOUT,check=True)

for chosen in ['high7-resource-core-probe',prefix]:
 out=r/'research/lp-lp-cuts/results'/chosen.replace('-','_');out.mkdir(exist_ok=True)
 for name in [chosen+'-plan.json','run-frozen-campaign.py']:shutil.copy2(c/name,out/name)
 shutil.copy2(c/'high7-menu-input-manifests.json',out/'input-manifests.json');shutil.copytree(c/(chosen+'-preflight'),out/'preflight',dirs_exist_ok=True);(out/'pin').mkdir(exist_ok=True)
 for name in ['manifest.json','source.txt','ldd.txt','highs-bilevel.git-commit']:shutil.copy2(pin/name,out/'pin'/name)
 if chosen==prefix:
  shutil.copytree(backup,out/'recovery',dirs_exist_ok=True)
  shutil.copy2(Path(__file__),out/Path(__file__).name)
 execute(['python3',str(scripts/'analyze_frozen_plan.py'),'--campaign',str(c),'--plan',str(c/(chosen+'-plan.json')),'--pin',str(pin),'--preflight',str(c/(chosen+'-preflight/summary.json')),'--inputs',str(c/'high7-menu-input-manifests.json'),'--output',str(out)],chosen+'-recovery-analysis.log')
execute(['python3',str(scripts/'finalize_frozen_plan.py'),'--campaign',str(c),'--plan',str(c/(prefix+'-plan.json')),'--analysis',str(r/'research/lp-lp-cuts/results'/prefix.replace('-','_')/'analysis.json'),'--prefix',prefix],prefix+'-recovery-finalize.log')
(c/(prefix+'-controller-complete.txt')).write_text('complete audited and finalized after documented20261027 recovery '+now()+'\n')
print('Audited and finalized resource-core-probe seed1/2 repeat',now(),flush=True)
