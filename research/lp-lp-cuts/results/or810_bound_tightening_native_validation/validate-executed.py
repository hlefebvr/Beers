import datetime, hashlib, json, os, re, subprocess, sys, time
from pathlib import Path
r=Path('/home/tkleinert/Documents/Codex/2026-10-23/please-work-on-finding-new-cutting/solver-worktree')
c=Path('/home/tkleinert/bench-campaigns/lp-response-lungo-20261023')
sys.path.insert(0,str(r/'research/lp-lp-cuts/scripts'))
from validate_phase2_density import ORDINARY, NATIVE_FILES
b=r/'build-or810-tightening-20261104'; out=c/'or810-tightening-validation-final';out.mkdir(exist_ok=False)
head=subprocess.check_output(['git','rev-parse','HEAD'],cwd=r,text=True).strip()
extra=['highs/mip/HighsSdRootAggregate.cpp','highs/mip/HighsSdRootAggregate.h','check/bilevel/TestSdRootAggScaling.cpp','check/bilevel/TestSdRootAggWarning.cpp','check/bilevel/TestOtherResourceDensityPriceBound.cpp','highs/bilevel/core/other_resource_density_price_bound.h','highs/bilevel/core/other_resource_density_price_bound.cpp']
hashes={n:hashlib.sha256((r/n).read_bytes()).hexdigest() for n in sorted(set(NATIVE_FILES)|set(extra))}
state=dict(status='running',source_commit=head,native_hashes=hashes,checks={},steps=[],build=str(b))
def write(): (out/'status.json').write_text(json.dumps(state,indent=2)+'\n')
env={k:v for k,v in os.environ.items() if not k.startswith(('HBS_','HIGHS_COMPL_'))}
def stage(name,cmd,extra_env={}):
    assert all(hashlib.sha256((r/n).read_bytes()).hexdigest()==h for n,h in hashes.items())
    start=time.monotonic()
    with (out/(name+'.log')).open('x') as f: code=subprocess.run(cmd,cwd=r,env={**env,**extra_env},stdout=f,stderr=subprocess.STDOUT).returncode
    state['steps'].append(dict(name=name,exit=code,seconds=time.monotonic()-start,command=cmd,environment=extra_env));write()
    assert code==0,(name,code)
    print(name,'passed',flush=True)
try:
    for name,pattern,settings in [('hbs','^hbs_',{}),('hbs_scaled','^hbs_',{'HBS_SD_ROOT_AGG_EXACT_SCALE':'1'})]:
        selection=json.loads(subprocess.check_output(['ctest','--test-dir',str(b),'-N','--show-only=json-v1','-R',pattern],cwd=r,text=True))
        assert len(selection['tests'])>0
        state[name+'_count']=len(selection['tests'])
        stage(name,['ctest','--test-dir',str(b),'-R',pattern,'--output-on-failure','--no-tests=error'],settings)
        state['checks'][name]=True
    stage('ordinary',[str(b/'bin/unit_tests'),ORDINARY,'--reporter','compact'])
    assert re.search(r'Passed all [1-9][0-9]* test cases? with [1-9][0-9]* assertions?',(out/'ordinary.log').read_text())
    state['checks']['ordinary']=True
    stage('capi',['ctest','--test-dir',str(b),'-R','^capi_unit_tests$','--output-on-failure','--no-tests=error'])
    state['checks'].update(capi=True,mip_lp=True,density_force=True,auto_equivalence=True,other_resource_caps=True,sd_exact_scaling=True)
    assert 'CMAKE_HOME_DIRECTORY:INTERNAL='+str(r)+'\n' in (b/'CMakeCache.txt').read_text()
    hconfig=(b/'HConfig.h').read_text(); match=re.search(r'#define HIGHS_GITHASH "([^"]+)"',hconfig)
    state['hconfig_githash']=match.group(1) if match else None
    assert match and match.group(1)==head[:9],(state['hconfig_githash'],head)
    state.update(status='passed',completed_utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
    state['evidence_sha256']={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in out.glob('*.log')}
    write();(c/'or810-tightening-native-validation-complete.json').write_text(json.dumps(state,indent=2)+'\n')
except Exception as error:
    state.update(status='failed',error=repr(error));write();raise
