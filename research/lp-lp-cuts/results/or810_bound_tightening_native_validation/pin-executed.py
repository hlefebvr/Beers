import datetime, hashlib, json, os, shlex, shutil, subprocess, sys
from pathlib import Path
c=Path('/home/tkleinert/bench-campaigns/lp-response-lungo-20261023')
r=Path('/home/tkleinert/Documents/Codex/2026-10-23/please-work-on-finding-new-cutting/solver-worktree')
sys.path.insert(0,str(r/'research/lp-lp-cuts/scripts'))
from run_phase2_density_pilot import verify_validation_and_pin
cert=c/'or810-tightening-native-validation-complete.json'
s=json.loads(cert.read_text()); assert s['status']=='passed'
b=Path(s['build']);head=s['source_commit']; assert s['hconfig_githash']==head[:9]
for n,h in s['native_hashes'].items():
    assert hashlib.sha256((r/n).read_bytes()).hexdigest()==h
    raw=subprocess.check_output(['git','show',head+':'+n],cwd=r)
    assert hashlib.sha256(raw).hexdigest()==h
pin=Path('/home/tkleinert/bench-pins')/('lp-or810-tightening-'+head[:9]);pin.mkdir(exist_ok=False)
shutil.copy2(b/'bin/highs-bilevel',pin/'highs-bilevel.real')
for p in (b/'lib').glob('libhighs.so*'): shutil.copy2(p,pin/p.name,follow_symlinks=False)
(pin/'highs-bilevel.git-commit').write_text(head+'\n')
(pin/'native-source-sha256.json').write_text(json.dumps(s['native_hashes'],indent=2,sort_keys=True)+'\n')
shutil.copy2(b/'HConfig.h',pin/'HConfig.h')
(pin/'PROVENANCE.txt').write_text('OR810 tightening experimental immutable pin\nsource_commit='+head+'\nbranch=feat/lp-lp-response-cuts\nvalidation='+str(cert)+'\nvalidation_sha256='+hashlib.sha256(cert.read_bytes()).hexdigest()+'\ncreated='+datetime.datetime.now(datetime.timezone.utc).isoformat()+'\n')
(pin/'highs-bilevel').write_text('#!/bin/sh\nexport LD_LIBRARY_PATH='+shlex.quote(str(pin))+'\nexec '+shlex.quote(str(pin/'highs-bilevel.real'))+' "$@"\n')
(pin/'highs-bilevel').chmod(0o755)
ldd=subprocess.check_output(['ldd',str(pin/'highs-bilevel.real')],env={**os.environ,'LD_LIBRARY_PATH':str(pin)},text=True)
assert any('libhighs' in x for x in ldd.splitlines())
assert all(str(pin)+'/' in x and 'not found' not in x for x in ldd.splitlines() if 'libhighs' in x)
(pin/'ldd.txt').write_text(ldd)
manifest={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(pin.iterdir())}
(pin/'manifest.json').write_text(json.dumps(manifest,indent=2,sort_keys=True)+'\n')
record=verify_validation_and_pin(cert,pin)
(c/'or810-tightening-pin.json').write_text(json.dumps({'pin':str(pin),**record},indent=2)+'\n')
print(pin)
