import time,subprocess,json,re
from pathlib import Path
c=Path('/home/tkleinert/bench-campaigns/lp-response-lungo-20261023');r=Path('/home/tkleinert/Documents/Codex/2026-10-23/please-work-on-finding-new-cutting/solver-worktree')
while not (c/'hybrid-clipped-policy-phase-complete.json').exists() or not (c/'resource-price-cap-ready.json').exists():time.sleep(30)
ready=json.loads((c/'resource-price-cap-ready.json').read_text())
assert subprocess.check_output(['git','rev-parse','HEAD'],cwd=r,text=True).strip()==ready['head']
import hashlib
assert all(hashlib.sha256((r/f).read_bytes()).hexdigest()==h for f,h in ready['native_hashes'].items())
source_patch=subprocess.check_output(['git','diff','--','highs','check','cmake'],cwd=r,text=True);(c/'resource-price-cap-source.patch').write_text(source_patch)
head=subprocess.check_output(['git','rev-parse','HEAD'],cwd=r,text=True).strip();summary=[]
ordinary='[highs_test_mip_solver],[highs_test_presolve],[highs_test_presolve_rules],[presolve-col-sing],[highs_data],[highs_callback],[highs-callback],[highs_user_scale]'
steps=[('configure',['cmake','-S','.','-B','build','-DCMAKE_BUILD_TYPE=Release','-DBUILD_BILEVEL=ON','-DBUILD_TESTING=ON']),('build',['cmake','--build','build','--parallel','3']),('focused',['ctest','--test-dir','build','-R','^hbs_.*(global_cut_menu|conic|packing_cut_policy|radial|price_mixing|resource_core|slack_clause|native_packing_policy|native_diagonal|quantitative_recourse|resource_price_cap)','--output-on-failure','--no-tests=error','-j','3']),('hbs',['ctest','--test-dir','build','-R','^hbs_','--output-on-failure','--no-tests=error','-j','3']),('ordinary',[str(r/'build/bin/unit_tests'),ordinary,'--reporter','compact']),('capi',['ctest','--test-dir','build','-R','^capi_unit_tests$','--output-on-failure','--no-tests=error'])]
for name,cmd in steps:
 with (c/('resource-price-cap-'+name+'.log')).open('w') as f:z=subprocess.run(cmd,cwd=r,stdout=f,stderr=subprocess.STDOUT)
 summary.append(dict(step=name,exit=z.returncode));(c/'resource-price-cap-validation-summary.json').write_text(json.dumps(dict(source_head=head,steps=summary),indent=2)+'\n')
 if z.returncode:raise SystemExit(z.returncode)
 if name=='ordinary':assert re.search(r'[1-9][0-9]* test cases',(c/'resource-price-cap-ordinary.log').read_text())
(c/'resource-price-cap-validation-complete.txt').write_text('complete\n')
