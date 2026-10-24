import os,time,subprocess
from pathlib import Path
c=Path('/home/tkleinert/bench-campaigns/lp-response-lungo-20261023');r=Path('/home/tkleinert/Documents/Codex/2026-10-23/please-work-on-finding-new-cutting/solver-worktree');s=r/'research/lp-lp-cuts/scripts';out=r/'research/lp-lp-cuts/results/radial_policy';env=os.environ.copy();env.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
while not (c/'or15-local-campaign-complete.txt').exists():time.sleep(30)
def run(name,cmd,allowed=(0,),extra=None):
 active=env.copy();active.update(extra or {})
 with (c/(name+'.out')).open('w') as f:result=subprocess.run(list(map(str,cmd)),cwd=r,env=active,stdout=f,stderr=subprocess.STDOUT)
 if result.returncode not in allowed:raise RuntimeError((name,result.returncode))
 print('Completed',name,flush=True)
run('local15-audit',['python3',s/'analyze_frozen_plan.py','--campaign',c,'--plan',c/'or15-local-plan.json','--pin',Path((c/'or15-local-pin.txt').read_text().strip()),'--preflight',c/'or15-local-preflight/summary.json','--inputs',r/'research/lp-lp-cuts/results/or15_local/input-manifests.json','--output',r/'research/lp-lp-cuts/results/or15_local'])
base=['python3',s/'prototype_radial_value_cglp.py','--points',r/'research/lp-lp-cuts/results/radial_cutoff/main-root-leaders.json','--campaign',c,'--previous-audit',r/'research/lp-lp-cuts/results/vector_price_primal/timing/analysis.json','--radial-screen',out/'screen.json','--weighted-screen',out/'weighted_screen.json','--policies','uniform','global','--seconds','90','--per-lp-seconds','3','--box-width-normalization']
for mode,floor in [('floor-lifted','best'),('captured','zero')]:
 result=out/('value_cglp_'+mode.replace('-','_')+'_width.json');args=base+['--floor',floor,'--objective-mode',mode,'--output',result]
 if mode=='floor-lifted':args+=['--self-test']
 run('value-width-'+mode,args)
 run('value-width-'+mode+'-replay',['python3',s/'replay_radial_value_cglp.py','--screen',result,'--instance-dir',c/'instances-or-high14'])
(c/'local-postscreen-complete.txt').write_text('complete\n')
while not (c/'radial-value-review-ready.txt').exists():time.sleep(30)
run('value-configure',['cmake','-S','.','-B','build','-DCMAKE_BUILD_TYPE=Release','-DBUILD_BILEVEL=ON','-DBUILD_TESTING=ON'])
run('value-build',['cmake','--build','build','-j','3'])
run('value-focused',['ctest','--test-dir','build','-R','hbs_.*(radial|vector_price)','--output-on-failure','--no-tests=error','-j','3'])
run('value-full-hbs',['ctest','--test-dir','build','-R','hbs','--output-on-failure','--no-tests=error','-j','3'])
knobs=dict(HBS_CRITICAL_PRICE_BOUND='0',HBS_RADIAL_PROFIT_CUT='0',HBS_RESPONSE_CUTS='0',HBS_PACKING_STRATEGY_CUTS='0',HBS_PACKING_PRECEDENCE='0',HBS_PACKING_AGGREGATE='0',HBS_VECTOR_PRICE_BOUND='0',HBS_VECTOR_PRICE_PRIMAL='0',HBS_RADIAL_POLICY_BOUND='1',HBS_OPTIMIZED_RADIAL_BOUND='0',HBS_RADIAL_CGLP_CUTS='0',HBS_RADIAL_LOCAL_POLICY='1',HBS_RADIAL_VALUE_CGLP='1')
run('value-native-or15-6-mechanism',[r/'build/bin/highs-bilevel','-i',c/'instances-or15-5/OR30x100-0.50_6.dat-50','-r','lp-lp','-t','60','-j','1','--seed','0'],allowed=(0,3),extra=knobs)
(c/'value-validation-complete.txt').write_text('complete\n')
