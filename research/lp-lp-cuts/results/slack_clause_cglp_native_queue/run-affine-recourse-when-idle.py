"""User-authorized bounded diagnostic after the current timing campaign."""
import hashlib,json,os,subprocess,time
from pathlib import Path
c=Path('/home/tkleinert/bench-campaigns/lp-response-lungo-20261023')
r=Path('/home/tkleinert/Documents/Codex/2026-10-23/please-work-on-finding-new-cutting/solver-worktree')
def gate():
 if (c/'high7-slack-clause-cglp-repeat-controller-complete.txt').exists():return 'all63 timing outcomes audited and finalized'
 p=c/'slack-clause-cglp-mechanism/summary.json'
 if (c/'slack-clause-cglp-validation-complete.txt').exists() and p.exists():
  rows=json.loads(p.read_text())
  if len(rows)==7 and all(x['exit'] in [0,3] for x in rows) and not any(x['cglp_rows'] for x in rows):return 'all7 actual mechanism cases delivered zero CGLP rows; no timing launched'
 return None
while not (reason:=gate()):time.sleep(30)
while os.getloadavg()[0]>1.5:time.sleep(30)
# Refuse overlap with any actual benchmark runner or solver process.
for proc in Path('/proc').iterdir():
 if not proc.name.isdigit():continue
 try:args=proc.joinpath('cmdline').read_bytes().decode(errors='replace').split('\0')
 except (OSError,ProcessLookupError):continue
 assert not any(Path(x).name=='run_benchmark.py' for x in args[:2]),args[:2]
 assert not (args and Path(args[0]).name=='highs-bilevel.real'),args[:2]
ready=json.loads((r/'research/lp-lp-cuts/results/exchange-recourse-affine-ready.json').read_text())
assert all(hashlib.sha256((r/f).read_bytes()).hexdigest()==h for f,h in ready['sha256'].items())
(c/'exchange-recourse-affine-launch.json').write_text(json.dumps({'reason':reason,'commands':ready['commands'],'sha256':ready['sha256'],'authorized_scope':'user requested sustained cut research and machine computations'},indent=2)+'\n')
for name in ['solve','replay']:
 with (c/('exchange-recourse-affine-'+name+'.log')).open('w') as stream:
  subprocess.run(ready['commands'][name],cwd=r,stdout=stream,stderr=subprocess.STDOUT,check=True,timeout=180 if name=='solve' else 40)
(c/'exchange-recourse-affine-complete.txt').write_text('complete\n')
print('Complete: affine recourse old-point screen and exact replay',flush=True)
