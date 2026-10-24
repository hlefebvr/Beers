import os,subprocess,json,re,time,hashlib
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor,as_completed
c=Path('/home/tkleinert/bench-campaigns/lp-response-lungo-20261023');e=c/'evaluation-worktree';pin=Path((c/'or15-pin.txt').read_text().strip())/'highs-bilevel'
common=dict(HBS_CRITICAL_PRICE_BOUND='0',HBS_RADIAL_PROFIT_CUT='0',HBS_RESPONSE_CUTS='0',HBS_PACKING_STRATEGY_CUTS='0',HBS_PACKING_PRECEDENCE='0',HBS_PACKING_AGGREGATE='0',HBS_VECTOR_PRICE_SECONDS='60',HBS_VECTOR_PRICE_BOUND='0',HBS_VECTOR_PRICE_PRIMAL='0',HBS_VECTOR_PRICE_COMPACT='0',HBS_VECTOR_PRICE_WORK_SCALE='1',HBS_RADIAL_POLICY_BOUND='0',HBS_OPTIMIZED_RADIAL_BOUND='0',HBS_RADIAL_CGLP_CUTS='0')
variants={'control':{},'radial':dict(HBS_RADIAL_POLICY_BOUND='1'),'optimized':dict(HBS_OPTIMIZED_RADIAL_BOUND='1'),'cglp':dict(HBS_RADIAL_POLICY_BOUND='1',HBS_RADIAL_CGLP_CUTS='1'),'weighted-cglp':dict(HBS_OPTIMIZED_RADIAL_BOUND='1',HBS_RADIAL_CGLP_CUTS='1'),'compact':dict(HBS_VECTOR_PRICE_BOUND='1',HBS_VECTOR_PRICE_PRIMAL='1',HBS_VECTOR_PRICE_COMPACT='1',HBS_VECTOR_PRICE_WORK_SCALE='10')}
plan=[('or15',a,'or15-5',0,3) for a in ['control','radial','optimized','cglp','weighted-cglp']]
plan += [('or5-repeat',a,'or5-6',s,3) for s in [1,2] for a in ['control','compact']]
plan += [('or29-repeat',a,'or29-1',s,1) for s in [1,2] for a in ['control','radial']]
(c/'or15-plan.json').write_text(json.dumps({'common':common,'variants':variants,'plan':plan},indent=2)+'\n')
known={'2AP05-1':-38.8571428571,'weish10.dat-100':2079.5,'rndgraph-80_3-3-3_002':5.28571428571,'interdiction35-6':259.95505618,'K5030W09.KNP':2148.81651376,'sorrell3_0_100':-256}
pf=c/'or15-preflight';pf.mkdir(exist_ok=True)
def check(task):
 arm,seed,name=task;env=os.environ.copy();env.update(common);env.update(variants[arm])
 r=subprocess.run([str(pin),'-i','/home/tkleinert/repositories/bobilib/curated-test-set/'+name,'-r','lp-lp','-t','300','-j','1','--seed',str(seed)],env=env,capture_output=True,text=True,timeout=310)
 out=r.stdout+r.stderr;(pf/(arm+'-s'+str(seed)+'-'+name+'.txt')).write_text(out)
 v=re.findall(r'^\s*Primal bound\s+(\S+)',out,re.M);ok=r.returncode==0 and v and abs(float(v[-1])-known[name])<=1e-6*max(1,abs(known[name]))
 return dict(arm=arm,seed=seed,instance=name,exit=r.returncode,actual=float(v[-1]) if v else None,passed=bool(ok))
checks=sorted(set((a,s) for _,a,_,s,_ in plan));results=[]
with ThreadPoolExecutor(max_workers=3) as pool:
 for f in as_completed([pool.submit(check,(a,s,n)) for a,s in checks for n in known]):results.append(f.result())
(pf/'summary.json').write_text(json.dumps(results,indent=2)+'\n');assert len(results)==66 and all(r['passed'] for r in results),results
print('PASS66preflights',flush=True)
while os.getloadavg()[0]>1.5:time.sleep(30)
for family,arm,subset,seed,jobs in plan:
 for f,h in json.loads((pin.parent/'manifest.json').read_text()).items():assert hashlib.sha256((pin.parent/f).read_bytes()).hexdigest()==h
 name='lp-'+family+'-'+arm+'-s'+str(seed)+'-300';cmd=['python3','run_benchmark.py',name,'--solver',str(pin),'--instances',str(c/('instances-'+subset)),'--time-limit','300','--jobs',str(jobs),'--solver-threads','1','--flag=--seed','--flag',str(seed)]
 for k,v in {**common,**variants[arm]}.items():cmd+=['--env',k+'='+v]
 with (c/(name+'.out')).open('w') as f:subprocess.run(cmd,cwd=e,stdout=f,stderr=subprocess.STDOUT,check=True)
 print('Completed',name,flush=True)
(c/'or15-campaign-complete.txt').write_text('complete\n')
