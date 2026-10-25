"""Sequential immutable-plan timing with actual-config known-objective checks."""
import os,sys,json,subprocess,time,re,hashlib
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor,as_completed
c=Path('/home/tkleinert/bench-campaigns/lp-response-lungo-20261023');e=c/'evaluation-worktree';prefix=sys.argv[1];plan=json.loads((c/(prefix+'-plan.json')).read_text());pin=Path(plan.get('pin') or (c/'price-mixing-auto-pin.txt').read_text().strip());base=os.environ.copy()
for key in plan.get('unset',[]):base.pop(key,None)
pf=c/(prefix+'-preflight');pf.mkdir(exist_ok=True)
known={'2AP05-1':-38.8571428571,'weish10.dat-100':2079.5,'rndgraph-80_3-3-3_002':5.28571428571,'interdiction35-6':259.95505618,'K5030W09.KNP':2148.81651376,'sorrell3_0_100':-256}
def hashcheck():
 for f,h in json.loads((pin/'manifest.json').read_text()).items():assert hashlib.sha256((pin/f).read_bytes()).hexdigest()==h
hashcheck()
def preflight(task):
 arm,seed,name=task;env=base.copy();env.update(plan['common']);env.update(plan['variants'][arm]);r=subprocess.run([str(pin/'highs-bilevel'),'-i','/home/tkleinert/repositories/bobilib/curated-test-set/'+name,'-r','lp-lp','-t','300','-j','1','--seed',str(seed)],env=env,capture_output=True,text=True,timeout=310);s=r.stdout+r.stderr;(pf/(arm+'-s'+str(seed)+'-'+name+'.txt')).write_text(s);v=re.findall(r'^\s*Primal bound\s+(\S+)',s,re.M);actual=float(v[-1]) if v else None
 return dict(arm=arm,seed=seed,instance=name,exit=r.returncode,actual=actual,passed=bool(r.returncode==0 and actual is not None and abs(actual-known[name])<=1e-6*max(1,abs(known[name]))))
pairs=sorted(set((a,s) for _,a,_,s,_ in plan['plan']));results=[]
with ThreadPoolExecutor(max_workers=3) as pool:
 for f in as_completed([pool.submit(preflight,(a,s,n)) for a,s in pairs for n in known]):results.append(f.result())
(pf/'summary.json').write_text(json.dumps(results,indent=2)+'\n');assert len(results)==6*len(pairs) and all(v['passed'] for v in results)
print('PASS',len(results),'actual-configuration preflights',flush=True)
while os.getloadavg()[0]>1.5:time.sleep(30)
for family,arm,subset,seed,jobs in plan['plan']:
 hashcheck();name=f'lp-{family}-{arm}-s{seed}-300';cmd=['python3','run_benchmark.py',name,'--solver',str(pin/'highs-bilevel'),'--instances',str(c/('instances-'+subset)),'--time-limit','300','--jobs',str(jobs),'--solver-threads','1','--flag=--seed','--flag',str(seed)]
 for key,value in {**plan['common'],**plan['variants'][arm]}.items():cmd+=['--env',key+'='+value]
 with (c/(name+'.out')).open('w') as f:subprocess.run(cmd,cwd=e,env=base,stdout=f,stderr=subprocess.STDOUT,check=True)
 print('Completed',name,flush=True)
(c/(prefix+'-campaign-complete.txt')).write_text('complete\n')
