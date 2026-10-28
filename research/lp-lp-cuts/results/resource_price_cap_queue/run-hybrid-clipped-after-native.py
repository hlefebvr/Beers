"""Bounded independent diagnostic after all native-diagonal timing ends."""
from pathlib import Path
import json,os,subprocess,time
c=Path('/home/tkleinert/bench-campaigns/lp-response-lungo-20261023')
r=Path('/home/tkleinert/Documents/Codex/2026-10-23/please-work-on-finding-new-cutting/solver-worktree')
while not (c/'high7-native-diagonal-policy-repeat-controller-complete.txt').exists():time.sleep(30)
while os.getloadavg()[0]>1.5:time.sleep(30)
steps=[]
for name,cmd,limit in [
 ('solve',['python3','research/lp-lp-cuts/scripts/prototype_hybrid_clipped_policy.py','--solve'],120),
 ('replay',['python3','-S','research/lp-lp-cuts/scripts/prototype_hybrid_clipped_policy.py','--replay','research/lp-lp-cuts/results/hybrid-clipped-policy-screen.json'],40)]:
 try:
  with (c/('hybrid-clipped-policy-'+name+'.log')).open('w') as f:
   z=subprocess.run(cmd,cwd=r,stdout=f,stderr=subprocess.STDOUT,timeout=limit)
  steps.append({'step':name,'exit':z.returncode})
 except Exception as error:steps.append({'step':name,'error':repr(error),'exit':1})
 if steps[-1]['exit']:break
# This marker denotes an idle completed phase, not mathematical success.
(c/'hybrid-clipped-policy-phase-complete.json').write_text(json.dumps({'steps':steps,'passed':len(steps)==2 and all(x['exit']==0 for x in steps)},indent=2)+'\n')
print(json.dumps(steps),flush=True)
