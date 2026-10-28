"""Seal the validated density build, certify delivery, then time frozen42."""
from pathlib import Path
from fractions import Fraction as Q
from concurrent.futures import ThreadPoolExecutor
import hashlib,json,os,re,shutil,subprocess,sys,time,traceback
c=Path('/home/tkleinert/bench-campaigns/lp-response-lungo-20261023')
r=Path('/home/tkleinert/Documents/Codex/2026-10-23/please-work-on-finding-new-cutting/solver-worktree')
scripts=r/'research/lp-lp-cuts/scripts';prefix='high7-density-price-bound'
done=c/'density-price-bound-validation-complete.json'
while not done.exists():time.sleep(30)
ready=json.loads(done.read_text());head=ready['head']
assert subprocess.check_output(['git','rev-parse','HEAD'],cwd=r,text=True).strip()==head
assert all(z['exit']==0 for z in ready['steps'])
assert {'configure','build','focused','hbs','ordinary','capi'}<={z['step'] for z in ready['steps']}
assert all(hashlib.sha256((r/p).read_bytes()).hexdigest()==h for p,h in ready['native_hashes'].items())
assert not subprocess.check_output(['git','diff','HEAD','--','highs','check','cmake'],cwd=r,text=True)
assert re.search(r'#define HIGHS_GITHASH "'+head[:9]+'"',(r/'build/HConfig.h').read_text())
pin=Path('/home/tkleinert/bench-pins')/('lp-density-price-bound-'+head[:9]);assert not pin.exists();pin.mkdir()
assert 'CMAKE_HOME_DIRECTORY:INTERNAL='+str(r) in (r/'build/CMakeCache.txt').read_text()
shutil.copy2(r/'build/bin/highs-bilevel',pin/'highs-bilevel.real')
for p in (r/'build/lib').glob('libhighs.so*'):
    if p.is_symlink():(pin/p.name).symlink_to(os.readlink(p))
    else:shutil.copy2(p,pin/p.name)
w=pin/'highs-bilevel';w.write_text('#!/bin/bash\nexport LD_LIBRARY_PATH='+str(pin)+'\nexec '+str(pin/'highs-bilevel.real')+' "$@"\n');w.chmod(0o755)
(pin/'highs-bilevel.git-commit').write_text(head+'\n')
shutil.copy2(r/'build/CMakeCache.txt',pin/'CMakeCache.txt')
(pin/'source.txt').write_text('repo='+str(r)+'\nbuild='+str(r/'build')+'\nbranch=feat/lp-lp-response-cuts\ncommit='+head+'\nvalidation=density-price-bound-validation-complete.json\n')
(pin/'native-source-sha256.json').write_text(json.dumps(ready['native_hashes'],indent=2)+'\n')
env=os.environ.copy();env['LD_LIBRARY_PATH']=str(pin)
ldd=subprocess.check_output(['ldd',str(pin/'highs-bilevel.real')],env=env,text=True)
assert 'libhighs' in ldd and all(str(pin) in line for line in ldd.splitlines() if 'libhighs' in line)
(pin/'ldd.txt').write_text(ldd)
(pin/'manifest.json').write_text(json.dumps({p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in pin.iterdir() if p.is_file() and not p.is_symlink()},indent=2)+'\n')
(c/'density-price-bound-pin.txt').write_text(str(pin)+'\n')
plan=json.loads((c/(prefix+'-DRAFT-plan.json')).read_text());plan['pin']=str(pin)
(c/(prefix+'-plan.json')).write_text(json.dumps(plan,indent=2)+'\n')
while os.getloadavg()[0]>1.5:time.sleep(30)
mechanism=c/'density-price-bound-mechanism';mechanism.mkdir(exist_ok=True)
def capture(aux):
    env=os.environ.copy()
    for key in plan['unset']:env.pop(key,None)
    env.update(plan['common']);env.update(plan['variants']['density'])
    result=subprocess.run([str(pin/'highs-bilevel'),'-i',str(aux.with_suffix('')),'-r','lp-lp','-t','5','-j','1','--seed','0'],env=env,capture_output=True,text=True,timeout=20)
    text=result.stdout+result.stderr;(mechanism/(aux.stem+'.log')).write_text(text)
    assert result.returncode in (0,3),(aux.stem,result.returncode)
    summaries=re.findall(r'^\[density-resource-price-bound\].*$',text,re.M)
    assert len(summaries)==1 and all(token in summaries[0] for token in ['matched=1','added=15','finite_caps=15','lp_solves=0'])
    rows=[dict(re.findall(r'(\w+)=([^ ]+)',line)) for line in re.findall(r'^\[density-resource-price-bound-row\].*$',text,re.M)]
    assert len(rows)==15
    return aux.stem,rows
with ThreadPoolExecutor(max_workers=3) as pool:captured=dict(pool.map(capture,sorted((c/'instances-high7').glob('*.aux'))))
# Independently bind every published cap to original named rows and exact data.
sys.path.insert(0,str(scripts));from verify_critical_price_exact import read_mps,read_aux
source=json.loads((r/'research/lp-lp-cuts/results/fresh-recourse-diagonal-screen.json').read_text())
proofs=[]
for old in source['records']:
    name=old['instance'];d=old['data'];base=c/'instances-high7'/name
    profits,followers,_=read_aux(Path(str(base)+'.aux'))
    types,coeffs,columns,rhs,_,_,_=read_mps(Path(str(base)+'.mps.gz'))
    follower_names=[n for n,t in types.items() if t!='N' and n in followers]
    leader_count=sum(t!='N' and n not in followers for n,t in types.items())
    names=set()
    for row in captured[name]:
        local=int(row['follower_row']);resource=follower_names[local];j=d['resource_names'].index(resource);names.add(resource)
        assert int(row['resource_row'])==leader_count+local and int(row['column'])==len(columns)+local
        assert types[resource]=='L' and [coeffs[resource].get(n,Q(0)) for n in d['follower_names']]==list(map(Q,d['F'][j]))
        cap=Q(float(row['cap']));upper=Q(float(row['high_load_upper']));b=Q(d['B'][j])
        assert Q(float(row['rhs']))==b==rhs[resource]
        exact_high=sum(Q(f) for p,f in zip(d['p'],d['F'][j]) if Q(p)>cap*Q(f))
        assert 0<=exact_high<=upper<b and cap>=0
        proofs.append({'instance':name,'resource':resource,'row':row,'exact_strict_high_load':str(exact_high),'rhs':str(b),'valid':True})
    assert names==set(d['resource_names'])
assert len(proofs)==105
(mechanism/'summary.json').write_text(json.dumps({'cases':7,'rows':105,'all_exact_native_certificates_pass':True,'proofs':proofs},indent=2)+'\n')
print('All105 actual native caps independently certified before timing',flush=True)
def execute(args,log):
    with (c/log).open('w') as f:subprocess.run(args,cwd=r,stdout=f,stderr=subprocess.STDOUT,check=True)
execute(['python3',str(c/'run-frozen-campaign.py'),prefix],prefix+'-campaign-launch.log')
out=r/'research/lp-lp-cuts/results'/prefix.replace('-','_');out.mkdir(exist_ok=True)
for name in [prefix+'-plan.json','run-frozen-campaign.py','run-high7-density-price-bound.py','density-price-bound-validation-complete.json']:shutil.copy2(c/name,out/name)
shutil.copy2(c/'high7-menu-input-manifests.json',out/'input-manifests.json')
shutil.copytree(c/(prefix+'-preflight'),out/'preflight',dirs_exist_ok=True)
shutil.copytree(mechanism,out/'mechanism',dirs_exist_ok=True)
(out/'pin').mkdir(exist_ok=True)
for name in ['manifest.json','source.txt','ldd.txt','highs-bilevel.git-commit']:shutil.copy2(pin/name,out/'pin'/name)
execute(['python3',str(scripts/'analyze_density_plan.py'),'--campaign',str(c),'--plan',str(c/(prefix+'-plan.json')),'--pin',str(pin),'--preflight',str(c/(prefix+'-preflight/summary.json')),'--inputs',str(c/'high7-menu-input-manifests.json'),'--output',str(out)],prefix+'-analysis.log')
execute(['python3',str(scripts/'finalize_frozen_plan.py'),'--campaign',str(c),'--plan',str(c/(prefix+'-plan.json')),'--analysis',str(out/'analysis.json'),'--prefix',prefix],prefix+'-finalize-launch.log')
(c/(prefix+'-controller-complete.txt')).write_text('complete\n')
print('Audited and finalized density42',flush=True)
