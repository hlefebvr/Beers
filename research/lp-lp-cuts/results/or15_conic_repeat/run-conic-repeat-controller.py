import subprocess,json,shutil,time
from pathlib import Path
c=Path('/home/tkleinert/bench-campaigns/lp-response-lungo-20261023');r=Path('/home/tkleinert/Documents/Codex/2026-10-23/please-work-on-finding-new-cutting/solver-worktree');scripts=r/'research/lp-lp-cuts/scripts';pin=Path((c/'conic-pin.txt').read_text().strip())
def execute(cmd,log):
 with (c/log).open('w') as f:subprocess.run(cmd,cwd=r,stdout=f,stderr=subprocess.STDOUT,check=True)
while not (c/'rank-posttiming-summary.json').exists():time.sleep(30)
while True:
 status=json.loads((c/'rank-posttiming-summary.json').read_text())
 if (c/'rank-posttiming-complete.txt').exists() or any(v['exit'] for v in status):break
 time.sleep(30)
for prefix in ['or15-conic-repeat']:
 execute(['python3',str(c/'run-frozen-campaign.py'),prefix],prefix+'-campaign-launch.log')
 out=r/'research/lp-lp-cuts/results'/prefix.replace('-','_');out.mkdir(exist_ok=True)
 for name in [prefix+'-plan.json','run-frozen-campaign.py']:shutil.copy2(c/name,out/name)
 shutil.copy2(c/'auto-input-manifests.json',out/'input-manifests.json');shutil.copytree(c/(prefix+'-preflight'),out/'preflight',dirs_exist_ok=True);(out/'pin').mkdir(exist_ok=True)
 for name in ['manifest.json','source.txt','ldd.txt','highs-bilevel.git-commit']:shutil.copy2(pin/name,out/'pin'/name)
 execute(['python3',str(scripts/'analyze_frozen_plan.py'),'--campaign',str(c),'--plan',str(c/(prefix+'-plan.json')),'--pin',str(pin),'--preflight',str(c/(prefix+'-preflight/summary.json')),'--inputs',str(c/'auto-input-manifests.json'),'--output',str(out)],prefix+'-analysis.log')
 execute(['python3',str(scripts/'finalize_frozen_plan.py'),'--campaign',str(c),'--plan',str(c/(prefix+'-plan.json')),'--analysis',str(out/'analysis.json'),'--prefix',prefix],prefix+'-finalize-launch.log')
 print('Audited and finalized',prefix,flush=True)
(c/'conic-repeat-controller-complete.txt').write_text('complete\n')
