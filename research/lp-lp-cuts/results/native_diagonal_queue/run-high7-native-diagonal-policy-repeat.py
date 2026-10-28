import subprocess,json,shutil,time
from pathlib import Path
c=Path('/home/tkleinert/bench-campaigns/lp-response-lungo-20261023');r=Path('/home/tkleinert/Documents/Codex/2026-10-23/please-work-on-finding-new-cutting/solver-worktree');scripts=r/'research/lp-lp-cuts/scripts'
while not (c/'high7-native-diagonal-policy-controller-complete.txt').exists():time.sleep(30)
pin=Path((c/'native-diagonal-policy-pin.txt').read_text().strip())
p=json.loads((c/'high7-native-diagonal-policy-repeat-DRAFT-plan.json').read_text());p['pin']=str(pin);(c/'high7-native-diagonal-policy-repeat-plan.json').write_text(json.dumps(p,indent=2)+'\n')
def execute(cmd,log):
 with (c/log).open('w') as f:subprocess.run(cmd,cwd=r,stdout=f,stderr=subprocess.STDOUT,check=True)
assert (c/'native-diagonal-policy-validation-complete.txt').exists()
for prefix in ['high7-native-diagonal-policy-repeat']:
 execute(['python3',str(c/'run-frozen-campaign.py'),prefix],prefix+'-campaign-launch.log')
 out=r/'research/lp-lp-cuts/results'/prefix.replace('-','_');out.mkdir(exist_ok=True)
 for name in [prefix+'-plan.json','run-frozen-campaign.py']:shutil.copy2(c/name,out/name)
 shutil.copy2(c/'high7-menu-input-manifests.json',out/'input-manifests.json');shutil.copytree(c/(prefix+'-preflight'),out/'preflight',dirs_exist_ok=True);(out/'pin').mkdir(exist_ok=True)
 for name in ['manifest.json','source.txt','ldd.txt','highs-bilevel.git-commit']:shutil.copy2(pin/name,out/'pin'/name)
 execute(['python3',str(scripts/'analyze_frozen_plan.py'),'--campaign',str(c),'--plan',str(c/(prefix+'-plan.json')),'--pin',str(pin),'--preflight',str(c/(prefix+'-preflight/summary.json')),'--inputs',str(c/'high7-menu-input-manifests.json'),'--output',str(out)],prefix+'-analysis.log')
 execute(['python3',str(scripts/'finalize_frozen_plan.py'),'--campaign',str(c),'--plan',str(c/(prefix+'-plan.json')),'--analysis',str(out/'analysis.json'),'--prefix',prefix],prefix+'-finalize-launch.log')
 print('Audited and finalized',prefix,flush=True)
(c/'high7-native-diagonal-policy-repeat-controller-complete.txt').write_text('complete\n')
