import time,subprocess,json,re
from pathlib import Path
c=Path('/home/tkleinert/bench-campaigns/lp-response-lungo-20261023');r=Path('/home/tkleinert/Documents/Codex/2026-10-23/please-work-on-finding-new-cutting/solver-worktree')
while not (c/'slack-repeat-controller-complete.txt').exists():time.sleep(30)
assert not subprocess.check_output(['git','status','--porcelain','--','highs','check','cmake'],cwd=r,text=True)
head=subprocess.check_output(['git','rev-parse','HEAD'],cwd=r,text=True).strip();summary=[]
ordinary='[highs_test_mip_solver],[highs_test_presolve],[highs_test_presolve_rules],[presolve-col-sing],[highs_data],[highs_callback],[highs-callback],[highs_user_scale]'
steps=[('configure',['cmake','-S','.','-B','build','-DCMAKE_BUILD_TYPE=Release','-DBUILD_BILEVEL=ON','-DBUILD_TESTING=ON']),('build',['cmake','--build','build','--parallel','3']),('focused',['ctest','--test-dir','build','-R','^hbs_.*(global_cut_menu|conic)','--output-on-failure','--no-tests=error','-j','3']),('hbs',['ctest','--test-dir','build','-R','^hbs_','--output-on-failure','--no-tests=error','-j','3']),('ordinary',[str(r/'build/bin/unit_tests'),ordinary,'--reporter','compact']),('capi',['ctest','--test-dir','build','-R','^capi_unit_tests$','--output-on-failure','--no-tests=error'])]
for name,cmd in steps:
 with (c/('global-menu-'+name+'.log')).open('w') as f:z=subprocess.run(cmd,cwd=r,stdout=f,stderr=subprocess.STDOUT)
 summary.append(dict(step=name,exit=z.returncode));(c/'global-menu-validation-summary.json').write_text(json.dumps(dict(source_head=head,steps=summary),indent=2)+'\n')
 if z.returncode:raise SystemExit(z.returncode)
 if name=='ordinary':assert re.search(r'[1-9][0-9]* test cases',(c/'global-menu-ordinary.log').read_text())
(c/'global-menu-validation-complete.txt').write_text('complete\n')
