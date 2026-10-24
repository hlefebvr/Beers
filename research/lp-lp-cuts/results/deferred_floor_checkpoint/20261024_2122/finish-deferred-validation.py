import os,subprocess,json
from pathlib import Path
c=Path('/home/tkleinert/bench-campaigns/lp-response-lungo-20261023');r=Path('/home/tkleinert/Documents/Codex/2026-10-23/please-work-on-finding-new-cutting/solver-worktree');status={}
def run(name,cmd,env=None):
 with (c/(name+'.out')).open('w') as f:result=subprocess.run(list(map(str,cmd)),cwd=r,env=env,stdout=f,stderr=subprocess.STDOUT)
 status[name]=result.returncode;print(name,result.returncode,flush=True)
run('deferred-hbs-excluding-fixture',['ctest','--test-dir','build','-R','hbs','-E','hbs_unit_deferred_objective_floor','--output-on-failure','--no-tests=error','-j','3'])
run('deferred-ordinary',[r/'build/bin/unit_tests','[highs_test_mip_solver],[highs_test_presolve],[highs_test_presolve_rules],[presolve-col-sing],[highs_data],[highs_callback],[highs-callback],[highs_user_scale]'])
env=os.environ.copy();env.update(HBS_RADIAL_POLICY_BOUND='1',HBS_RADIAL_POLICY_BOUND_LATE='1',HBS_RADIAL_VALUE_CGLP='0',HBS_RADIAL_CGLP_CUTS='0',HBS_RADIAL_LOCAL_POLICY='0',HBS_OPTIMIZED_RADIAL_BOUND='0',HBS_RADIAL_PROFIT_CUT='0',HBS_VECTOR_PRICE_BOUND='0',HBS_VECTOR_PRICE_PRIMAL='0',HBS_CRITICAL_PRICE_BOUND='0',HBS_RESPONSE_CUTS='0',HBS_PACKING_STRATEGY_CUTS='0',HBS_PACKING_PRECEDENCE='0',HBS_PACKING_AGGREGATE='0')
run('deferred-or15-6-mechanism',[r/'build/bin/highs-bilevel','-i',c/'instances-or15-5/OR30x100-0.50_6.dat-50','-r','lp-lp','-t','60','-j','1','--seed','0'],env)
(c/'deferred-paused-validation.json').write_text(json.dumps(status,indent=2)+'\n')
