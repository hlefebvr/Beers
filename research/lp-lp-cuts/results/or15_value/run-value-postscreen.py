import os,time,subprocess
from pathlib import Path
c=Path('/home/tkleinert/bench-campaigns/lp-response-lungo-20261023');r=Path('/home/tkleinert/Documents/Codex/2026-10-23/please-work-on-finding-new-cutting/solver-worktree');s=r/'research/lp-lp-cuts/scripts';out=r/'research/lp-lp-cuts/results/radial_policy';env=os.environ.copy();env.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
while not (c/'or15-value-campaign-complete.txt').exists():time.sleep(30)
def run(name,cmd):
 with (c/(name+'.out')).open('w') as f:subprocess.run(list(map(str,cmd)),cwd=r,env=env,stdout=f,stderr=subprocess.STDOUT,check=True)
 print('Completed',name,flush=True)
run('value20-audit',['python3',s/'analyze_frozen_plan.py','--campaign',c,'--plan',c/'or15-value-plan.json','--pin',Path((c/'or15-value-pin.txt').read_text().strip()),'--preflight',c/'or15-value-preflight/summary.json','--inputs',r/'research/lp-lp-cuts/results/or15_value/input-manifests.json','--output',r/'research/lp-lp-cuts/results/or15_value'])
base=['python3',s/'prototype_radial_policy_portfolio.py','--instance-dir',c/'instances-or-high14','--radial-screen',out/'screen.json','--weighted-screen',out/'weighted_screen.json','--previous-audit',r/'research/lp-lp-cuts/results/vector_price_primal/timing/analysis.json','--rounds','8','--max-branches','4096','--per-lp-seconds','.5']
for mode,seconds,lps in [('two-policy',90,20000),('local',180,100000)]:
 result=out/('portfolio_'+mode.replace('-','_')+'.json');args=base+['--seconds',str(seconds),'--max-lps',str(lps),'--output',result]
 if mode=='two-policy':args+=['--self-test']
 else:args+=['--local']
 run('portfolio-'+mode,args)
 run('portfolio-'+mode+'-replay',['python3',s/'replay_radial_policy_portfolio.py','--screen',result,'--instance-dir',c/'instances-or-high14'])
(c/'value-postscreen-complete.txt').write_text('complete\n')
