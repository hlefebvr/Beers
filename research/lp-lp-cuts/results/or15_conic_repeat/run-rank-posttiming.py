import time,subprocess,json,hashlib
from pathlib import Path
c=Path('/home/tkleinert/bench-campaigns/lp-response-lungo-20261023');r=Path('/home/tkleinert/Documents/Codex/2026-10-23/please-work-on-finding-new-cutting/solver-worktree')
while not (c/'conic-controller-complete.txt').exists():time.sleep(30)
commands=[('rank-build',['cmake','--build','build','--parallel','3']),('rank-focused',['ctest','--test-dir','build','-R','^hbs_.*conic','--output-on-failure','-j','3']),('rank-hbs',['ctest','--test-dir','build','-R','^hbs_','--output-on-failure','-j','3']),('slack-posttiming',['python3','-S','research/lp-lp-cuts/scripts/prototype_slack_assisted_conic.py','--screen','research/lp-lp-cuts/results/conic_exchange_or15/root-screen.json','--extra-witnesses','research/lp-lp-cuts/results/conic_rank_objective_face/witnesses.json','--output','research/lp-lp-cuts/results/slack_assisted_conic/posttiming-screen.json'])]
summary=[]
for name,cmd in commands:
 with (c/(name+'.log')).open('w') as f:result=subprocess.run(cmd,cwd=r,stdout=f,stderr=subprocess.STDOUT)
 summary.append({'step':name,'exit':result.returncode});(c/'rank-posttiming-summary.json').write_text(json.dumps(summary,indent=2)+'\n')
 if result.returncode:raise SystemExit(result.returncode)
(c/'rank-posttiming-complete.txt').write_text('complete\n')
