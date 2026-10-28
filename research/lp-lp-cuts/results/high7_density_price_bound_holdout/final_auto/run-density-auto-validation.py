#!/usr/bin/env python3
"""Manual, gated final-HEAD automatic-density validation; never auto-started.

Run only after root has checked holdout timing is complete. If root queued
corrected-core screening, also pass --require-core-screen after that finishes.
Seven-case auto/force cap identity belongs to the subsequent root-owned pin
mechanism; this runner does not launch campaign or mechanism solves.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import time

ap=argparse.ArgumentParser(description=__doc__)
ap.add_argument('--require-core-screen',action='store_true')
args=ap.parse_args()
r=Path('/home/tkleinert/Documents/Codex/2026-10-23/please-work-on-finding-new-cutting/solver-worktree')
c=Path('/home/tkleinert/bench-campaigns/lp-response-lungo-20261023')
holdout=c/'high7-density-price-bound-holdout-controller-complete.txt'
assert holdout.is_file(),'Holdout completion marker absent; no build or test may run'
gates={str(holdout):hashlib.sha256(holdout.read_bytes()).hexdigest()}
if args.require_core_screen:
    core=c/'corrected-resource-core-screen-controller-complete.json'
    assert core.is_file(),'Explicitly required corrected-core screen is not complete'
    core_result=json.loads(core.read_text())
    assert core_result.get('steps') and all(s['exit']==0 for s in core_result['steps']),core_result
    gates[str(core)]=hashlib.sha256(core.read_bytes()).hexdigest()
assert subprocess.run(['git','diff','--quiet'],cwd=r).returncode==0,'Commit tracked source changes first'
head=subprocess.check_output(['git','rev-parse','HEAD'],cwd=r,text=True).strip()
files=['cmake/sources.cmake','check/bilevel/CMakeLists.txt',
       'check/bilevel/TestDensityResourcePriceBound.cpp','check/bilevel/TestResourceCorePriceFloor.cpp',
       'check/bilevel/reference_optima.txt',
       'check/bilevel/instances/experimental-cuts/packing_density_auto_3.mps',
       'check/bilevel/instances/experimental-cuts/packing_density_auto_3.aux',
       'highs/bilevel/core/density_resource_price_bound.h','highs/bilevel/core/density_resource_price_bound.cpp',
       'highs/bilevel/core/kkt_reformulation.h','highs/bilevel/core/kkt_reformulation.cpp',
       'highs/bilevel/core/solver.cpp','highs/bilevel/core/resource_core_price_floor.h',
       'highs/bilevel/core/resource_core_price_floor.cpp']
def hashes():return {f:hashlib.sha256((r/f).read_bytes()).hexdigest() for f in files}
out=c/'density-auto-native-validation'
out.mkdir(exist_ok=True)
complete=c/'density-auto-validation-complete.json'
assert not complete.exists(),'Previous completion marker exists; root must review before rerunning'
state={'head':head,'native_hashes':hashes(),'gates':gates,'steps':[],
       'started_utc':time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),
       'seven_case_auto_force_identity':'pending separate root-owned immutable-pin mechanism'}
commands=[
 ('configure',['cmake','-S','.','-B','build','-DCMAKE_BUILD_TYPE=Release','-DBUILD_BILEVEL=ON','-DBUILD_TESTING=ON']),
 ('build',['cmake','--build','build','-j','3']),
 ('focused',['ctest','--test-dir','build','-R','density_resource_price|resource_core_price|resource_price_cap','--output-on-failure','--no-tests=error']),
 ('hbs',['ctest','--test-dir','build','-R','hbs','--output-on-failure','--no-tests=error']),
 ('ordinary',['build/bin/unit_tests','[highs_test_mip_solver],[highs_test_presolve],[highs_test_presolve_rules],[presolve-col-sing],[highs_data],[highs_callback],[highs-callback],[highs_user_scale]','--reporter','compact']),
 ('capi',['ctest','--test-dir','build','-R','^capi_unit_tests$','--output-on-failure','--no-tests=error'])]
env=os.environ.copy()
env.pop('HBS_DENSITY_RESOURCE_PRICE_BOUND',None)
for name,command in commands:
    assert subprocess.check_output(['git','rev-parse','HEAD'],cwd=r,text=True).strip()==head,'HEAD changed during validation'
    assert hashes()==state['native_hashes'],'Source changed during validation'
    start=time.monotonic();log=out/(name+'.log')
    with log.open('w') as stream:code=subprocess.run(command,cwd=r,env=env,stdout=stream,stderr=subprocess.STDOUT).returncode
    state['steps'].append({'step':name,'exit':code,'seconds':time.monotonic()-start,'command':command,'log':str(log)})
    (out/'status.json').write_text(json.dumps(state,indent=2)+'\n')
    print(name,code,flush=True)
    assert code==0,str(log)
    if name=='ordinary':
        text=log.read_text()
        assert re.search(r'Passed all [1-9][0-9]* test cases? with [1-9][0-9]* assertions?',text),text[-300:]
        state['ordinary_summary']=text.strip()
assert subprocess.check_output(['git','rev-parse','HEAD'],cwd=r,text=True).strip()==head
assert hashes()==state['native_hashes']
assert subprocess.run(['git','diff','--quiet'],cwd=r).returncode==0
hconfig=(r/'build/HConfig.h').read_text()
githash=re.search(r'#define HIGHS_GITHASH "([^"]+)"',hconfig).group(1)
assert githash==head[:9],(head,githash)
state.update({'hconfig_githash':githash,'status':'all six validation stages passed at unchanged final HEAD',
              'complete_utc':time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime())})
temporary=complete.with_suffix('.json.tmp')
temporary.write_text(json.dumps(state,indent=2)+'\n')
temporary.replace(complete)
print('COMPLETE',head,flush=True)
