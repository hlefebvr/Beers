"""Validate automatic delivery only after the immutable holdout has finished."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import hashlib,json,os,re,shutil,subprocess,sys,time,traceback
c=Path('/home/tkleinert/bench-campaigns/lp-response-lungo-20261023')
r=Path('/home/tkleinert/Documents/Codex/2026-10-23/please-work-on-finding-new-cutting/solver-worktree')
gate=c/'high7-density-price-bound-holdout-controller-complete.txt'
while not gate.exists():time.sleep(30)
while os.getloadavg()[0]>1.5:time.sleep(30)
out=c/'density-auto-final-controller';out.mkdir(exist_ok=True)
try:
    with (out/'validation.log').open('w') as f:
        z=subprocess.run([sys.executable,str(c/'run-density-auto-validation.py')],cwd=r,stdout=f,stderr=subprocess.STDOUT)
    assert z.returncode==0,'automatic source validation failed; see log'
    ready=json.loads((c/'density-auto-validation-complete.json').read_text());head=ready['head']
    assert subprocess.check_output(['git','rev-parse','HEAD'],cwd=r,text=True).strip()==head
    assert all(x['exit']==0 for x in ready['steps'])
    assert all(hashlib.sha256((r/f).read_bytes()).hexdigest()==h for f,h in ready['native_hashes'].items())
    assert not subprocess.check_output(['git','diff','HEAD','--','highs','check','cmake'],cwd=r,text=True)
    pin=Path('/home/tkleinert/bench-pins')/('lp-density-auto-'+head[:9]);assert not pin.exists();pin.mkdir()
    shutil.copy2(r/'build/bin/highs-bilevel',pin/'highs-bilevel.real')
    for p in (r/'build/lib').glob('libhighs.so*'):
        if p.is_symlink():(pin/p.name).symlink_to(os.readlink(p))
        else:shutil.copy2(p,pin/p.name)
    w=pin/'highs-bilevel';w.write_text('#!/bin/bash\nexport LD_LIBRARY_PATH='+str(pin)+'\nexec '+str(pin/'highs-bilevel.real')+' "$@"\n');w.chmod(0o755)
    (pin/'highs-bilevel.git-commit').write_text(head+'\n')
    shutil.copy2(r/'build/CMakeCache.txt',pin/'CMakeCache.txt')
    (pin/'source.txt').write_text('repo='+str(r)+'\nbuild='+str(r/'build')+'\nbranch=feat/lp-lp-response-cuts\ncommit='+head+'\nvalidation=density-auto-validation-complete.json\n')
    (pin/'native-source-sha256.json').write_text(json.dumps(ready['native_hashes'],indent=2)+'\n')
    env=os.environ.copy();env['LD_LIBRARY_PATH']=str(pin)
    ldd=subprocess.check_output(['ldd',str(pin/'highs-bilevel.real')],env=env,text=True)
    assert 'libhighs' in ldd and all(str(pin) in line for line in ldd.splitlines() if 'libhighs' in line)
    (pin/'ldd.txt').write_text(ldd)
    (pin/'manifest.json').write_text(json.dumps({p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in pin.iterdir() if p.is_file() and not p.is_symlink()},indent=2)+'\n')
    (c/'density-auto-pin-sealed.json').write_text(json.dumps({'pin':str(pin),'head':head,'status':'validated unchanged source sealed with private library'},indent=2)+'\n')
    plan=json.loads((c/'high7-density-price-bound-plan.json').read_text())
    old=json.loads((c/'density-price-bound-mechanism/summary.json').read_text())
    sys.path.insert(0,str(r/'research/lp-lp-cuts/scripts'))
    import analyze_frozen_plan as frozen
    expected={}
    for proof in old['proofs']:
        row=proof['row'];expected.setdefault(proof['instance'],{})[int(row['follower_row'])]={k:row[k] for k in ['follower_row','resource_row','column','cap','high_load_upper','rhs']}
    modes=['default','force','off'];folder=out/'mechanism';folder.mkdir(exist_ok=True)
    def run(task):
        mode,aux=task;env=os.environ.copy()
        # Exercise actual defaults, keeping original heuristic/search settings.
        for key in set(plan['common'])|set(plan['unset']):env.pop(key,None)
        env.pop('HBS_DENSITY_RESOURCE_PRICE_BOUND',None)
        if mode!='default':env['HBS_DENSITY_RESOURCE_PRICE_BOUND']='1' if mode=='force' else '0'
        z=subprocess.run([str(pin/'highs-bilevel'),'-i',str(aux.with_suffix('')),'-r','lp-lp','-t','5','-j','1','--seed','0'],env=env,capture_output=True,text=True,timeout=20)
        text=z.stdout+z.stderr;(folder/(mode+'-'+aux.stem+'.log')).write_text(text)
        assert z.returncode in [0,3],(mode,aux.stem,z.returncode)
        other=frozen.new_diagnostics(text)
        assert not any(other[k+'_added'] for k in frozen.TAGS),(mode,aux.stem,'another experimental cut became active under defaults')
        lines=re.findall(r'^\[density-resource-price-bound\].*$',text,re.M)
        rows=[dict(re.findall(r'(\w+)=([^ ]+)',s)) for s in re.findall(r'^\[density-resource-price-bound-row\].*$',text,re.M)]
        if mode=='off':assert not lines and not rows
        else:
            assert len(lines)==1 and 'matched=1' in lines[0] and 'added=15' in lines[0]
            assert ('mode=auto' if mode=='default' else 'mode=force') in lines[0]
            actual={int(row['follower_row']):row for row in rows};assert actual==expected[aux.stem],(mode,aux.stem,'native caps differ from independently certified timing pin')
        return {'instance':aux.stem,'mode':mode,'exit':z.returncode,'rows':len(rows),'identical_to_timing_pin':mode!='off'}
    while os.getloadavg()[0]>1.5:time.sleep(30)
    tasks=[(mode,aux) for mode in modes for aux in sorted((c/'instances-high7').glob('*.aux'))]
    with ThreadPoolExecutor(max_workers=3) as pool:records=list(pool.map(run,tasks))
    assert len(records)==21 and sum(x['rows'] for x in records)==210
    (out/'complete.json').write_text(json.dumps({'head':head,'pin':str(pin),'checks':records,'status':'full automatic build/tests pass; all105 default and105 forced caps exactly match certified timing pin; off emits zero rows','holdout_gate_sha256':hashlib.sha256(gate.read_bytes()).hexdigest()},indent=2)+'\n')
    print('Automatic default and force delivery identity verified on all seven cases',flush=True)
except Exception as e:
    (out/'failed.json').write_text(json.dumps({'error':repr(e)},indent=2)+'\n');traceback.print_exc();raise
