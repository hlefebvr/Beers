import hashlib,json,pathlib,re,subprocess,sys,time
repo=pathlib.Path('/home/tkleinert/Documents/Codex/2026-10-23/please-work-on-finding-new-cutting/solver-worktree')
c=pathlib.Path('/home/tkleinert/bench-campaigns/lp-response-lungo-20261023')
out=c/'density-native-validation'
head=subprocess.check_output(['git','rev-parse','HEAD'],cwd=repo,text=True).strip()
files=['cmake/sources.cmake','check/bilevel/CMakeLists.txt','check/bilevel/TestDensityResourcePriceBound.cpp','highs/bilevel/core/density_resource_price_bound.h','highs/bilevel/core/density_resource_price_bound.cpp','highs/bilevel/core/kkt_reformulation.h','highs/bilevel/core/kkt_reformulation.cpp','highs/bilevel/core/solver.cpp']
def hashes(): return {f:hashlib.sha256((repo/f).read_bytes()).hexdigest() for f in files}
state={'head':head,'started_utc':time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),'native_hashes':hashes(),'steps':[]}
commands=[
('configure',['cmake','-S','.','-B','build','-DCMAKE_BUILD_TYPE=Release','-DBUILD_BILEVEL=ON','-DBUILD_TESTING=ON']),
('build',['cmake','--build','build','-j','3']),
('focused',['ctest','--test-dir','build','-R','density_resource_price','--output-on-failure','--no-tests=error']),
('hbs',['ctest','--test-dir','build','-R','hbs','--output-on-failure','--no-tests=error']),
('ordinary',['build/bin/unit_tests','[highs_test_mip_solver],[highs_test_presolve],[highs_test_presolve_rules],[presolve-col-sing],[highs_data],[highs_callback],[highs-callback],[highs_user_scale]','--reporter','compact']),
('capi',['ctest','--test-dir','build','-R','^capi_unit_tests$','--output-on-failure','--no-tests=error'])]
for name,cmd in commands:
    start=time.monotonic()
    log=out/(name+'.log')
    with log.open('w') as stream: code=subprocess.run(cmd,cwd=repo,stdout=stream,stderr=subprocess.STDOUT).returncode
    state['steps'].append({'step':name,'exit':code,'seconds':time.monotonic()-start,'command':cmd,'log':str(log)})
    (out/'status.json').write_text(json.dumps(state,indent=2)+'\n')
    print(name,code,flush=True)
    if code: sys.exit(code)
    if name=='ordinary':
        text=log.read_text()
        assert re.search(r'Passed all [1-9][0-9]* test cases? with [1-9][0-9]* assertions?',text),text[-300:]
assert subprocess.check_output(['git','rev-parse','HEAD'],cwd=repo,text=True).strip()==head,'HEAD changed'
assert hashes()==state['native_hashes'],'Native files changed'
assert subprocess.run(['git','diff','--quiet'],cwd=repo).returncode==0,'Tracked edits present'
hconfig=(repo/'build/HConfig.h').read_text()
githash=re.search(r'#define HIGHS_GITHASH "([^"]+)"',hconfig).group(1)
assert head.startswith(githash),('HConfig mismatch',head,githash)
state['hconfig_githash']=githash
state['complete_utc']=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime())
state['status']='all validation passed; source unchanged and HConfig matches final HEAD'
temporary=c/'density-price-bound-validation-complete.json.tmp'
temporary.write_text(json.dumps(state,indent=2)+'\n')
temporary.replace(c/'density-price-bound-validation-complete.json')
print('COMPLETE',head,flush=True)
