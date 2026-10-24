import os,time,subprocess,json
from pathlib import Path
c=Path('/home/tkleinert/bench-campaigns/lp-response-lungo-20261023');r=Path('/home/tkleinert/Documents/Codex/2026-10-23/please-work-on-finding-new-cutting/solver-worktree')
while not (c/'or15-postscreen-complete.txt').exists():time.sleep(30)
def run(name,cmd,env=None,allowed=(0,)):
 with (c/(name+'.out')).open('w') as f:
  result=subprocess.run(cmd,cwd=r,env=env,stdout=f,stderr=subprocess.STDOUT)
 if result.returncode not in allowed:raise RuntimeError((name,result.returncode))
 print('Completed',name,flush=True)
run('local-configure',['cmake','-S','.','-B','build','-DCMAKE_BUILD_TYPE=Release','-DBUILD_BILEVEL=ON','-DBUILD_TESTING=ON'])
run('local-build',['cmake','--build','build','-j','3'])
run('local-focused',['ctest','--test-dir','build','-R','hbs_.*(radial|vector_price)','--output-on-failure','--no-tests=error','-j','3'])
run('local-full-hbs',['ctest','--test-dir','build','-R','hbs','--output-on-failure','--no-tests=error','-j','3'])
env=os.environ.copy();env.update(HBS_CRITICAL_PRICE_BOUND='0',HBS_RADIAL_PROFIT_CUT='0',HBS_RESPONSE_CUTS='0',HBS_PACKING_STRATEGY_CUTS='0',HBS_PACKING_PRECEDENCE='0',HBS_PACKING_AGGREGATE='0',HBS_VECTOR_PRICE_BOUND='0',HBS_VECTOR_PRICE_PRIMAL='0',HBS_RADIAL_POLICY_BOUND='1',HBS_OPTIMIZED_RADIAL_BOUND='0',HBS_RADIAL_CGLP_CUTS='1',HBS_RADIAL_LOCAL_POLICY='1')
run('local-native-or15-6-mechanism',[str(r/'build/bin/highs-bilevel'),'-i',str(c/'instances-or15-5/OR30x100-0.50_6.dat-50'),'-r','lp-lp','-t','60','-j','1','--seed','0'],env,allowed=(0,3))
(c/'local-validation-complete.json').write_text(json.dumps({'source':subprocess.check_output(['git','rev-parse','HEAD'],cwd=r,text=True).strip(),'completed':True,'diagnostic_only':True},indent=2)+'\n')
