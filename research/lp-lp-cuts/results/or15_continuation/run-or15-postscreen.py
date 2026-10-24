import os,time,subprocess
from pathlib import Path
c=Path('/home/tkleinert/bench-campaigns/lp-response-lungo-20261023');r=Path('/home/tkleinert/Documents/Codex/2026-10-23/please-work-on-finding-new-cutting/solver-worktree');s=r/'research/lp-lp-cuts/scripts';out=r/'research/lp-lp-cuts/results/radial_policy';env=os.environ.copy();env.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
while not (c/'or15-campaign-complete.txt').exists():time.sleep(30)
while subprocess.run(['pgrep','-x','highs-bilevel.r'],capture_output=True).returncode==0 or subprocess.run(['pgrep','-x','highs-bilevel'],capture_output=True).returncode==0:time.sleep(30)
def run(name,args):
 with (c/(name+'.out')).open('w') as f:subprocess.run(['python3',*map(str,args)],cwd=r,env=env,stdout=f,stderr=subprocess.STDOUT,check=True)
 print('Completed',name,flush=True)
run('or15-audit',[s/'analyze_or15_continuation.py','--campaign',c,'--output',r/'research/lp-lp-cuts/results/or15_continuation'])
points=r/'research/lp-lp-cuts/results/radial_cutoff/main-root-leaders.json';previous=r/'research/lp-lp-cuts/results/vector_price_primal/timing/analysis.json'
run('local-radial-cglp',[s/'prototype_local_radial_cglp.py','--points',points,'--campaign',c,'--previous-audit',previous,'--seconds','90','--output',out/'local_cglp_screen.json'])
run('local-radial-cglp-replay',[s/'replay_local_radial_cglp.py','--screen',out/'local_cglp_screen.json','--instance-dir',c/'instances-or-high14'])
base=[s/'prototype_radial_value_cglp.py','--points',points,'--campaign',c,'--previous-audit',previous,'--radial-screen',out/'screen.json','--weighted-screen',out/'weighted_screen.json','--policies','uniform','global','--seconds','90','--per-lp-seconds','3']
for mode,floor in [('floor-lifted','best'),('captured','zero')]:
 result=out/('value_cglp_'+mode.replace('-','_')+'.json');args=base+['--floor',floor,'--objective-mode',mode,'--output',result]
 if mode=='floor-lifted':args+=['--self-test']
 run('value-cglp-'+mode,args)
 run('value-cglp-'+mode+'-replay',[s/'replay_radial_value_cglp.py','--screen',result,'--instance-dir',c/'instances-or-high14'])
(c/'or15-postscreen-complete.txt').write_text('complete\n')
