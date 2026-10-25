from pathlib import Path
import subprocess,time,json
c=Path('/home/tkleinert/bench-campaigns/lp-response-lungo-20261023');r=Path('/home/tkleinert/Documents/Codex/2026-10-23/please-work-on-finding-new-cutting/solver-worktree')
while not (c/'auto-direct-controller-complete.txt').exists():time.sleep(15)
pin=Path((c/'price-mixing-auto-pin.txt').read_text().strip())
for f in Path('/proc').glob('[0-9]*/cmdline'):
 try:argv=f.read_bytes().split(b'\0')
 except (PermissionError,FileNotFoundError,ProcessLookupError):continue
 assert not argv or argv[0]!=str(pin/'highs-bilevel.real').encode(),str(f)
cmd=['python3','research/lp-lp-cuts/scripts/prototype_joint_price_rlt.py','--instance-dir',str(c/'instances-or15-5'),'--instances-file',str(c/'or15-five-membership.txt'),'--previous-audit','research/lp-lp-cuts/results/vector_price_primal/timing/analysis.json','--output',str(c/'or15-joint-price-rlt.json'),'--seconds','120','--lp-seconds','4','--variants','mixing','leader-rlt','combined-rlt']
with (c/'or15-joint-price-rlt-screen.log').open('w') as f:subprocess.run(cmd,cwd=r,stdout=f,stderr=subprocess.STDOUT,check=True)
cmd=['python3','research/lp-lp-cuts/scripts/prototype_joint_price_rlt.py','--instance-dir',str(c/'instances-or15-5'),'--replay',str(c/'or15-joint-price-rlt.json')]
with (c/'or15-joint-price-rlt-replay.log').open('w') as f:subprocess.run(cmd,cwd=r,stdout=f,stderr=subprocess.STDOUT,check=True)
(c/'or15-joint-price-rlt-complete.txt').write_text('complete\n');print('Complete no-overlap combined RLT diagnostic',flush=True)
