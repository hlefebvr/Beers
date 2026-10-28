"""Unmodified pin; new prospective seeds on the complete fixed cohort."""
from pathlib import Path
import hashlib,json,os,shutil,subprocess,time
c=Path('/home/tkleinert/bench-campaigns/lp-response-lungo-20261023')
r=Path('/home/tkleinert/Documents/Codex/2026-10-23/please-work-on-finding-new-cutting/solver-worktree')
prefix='high7-density-price-bound-holdout';scripts=r/'research/lp-lp-cuts/scripts'
plan_path=c/(prefix+'-plan.json');plan=json.loads(plan_path.read_text());pin=Path(plan['pin'])
assert hashlib.sha256(plan_path.read_bytes()).hexdigest()==json.loads((c/(prefix+'-freeze.json')).read_text())['plan_sha256']
assert (c/'high7-density-price-bound-controller-complete.txt').exists()
assert len(plan['plan'])==6 and {z[3] for z in plan['plan']}=={3,4,5}
while os.getloadavg()[0]>1.5:time.sleep(30)
def execute(args,log):
    with (c/log).open('w') as f:subprocess.run(args,cwd=r,stdout=f,stderr=subprocess.STDOUT,check=True)
execute(['python3',str(c/'run-frozen-campaign.py'),prefix],prefix+'-campaign-launch.log')
out=r/'research/lp-lp-cuts/results'/prefix.replace('-','_');out.mkdir(exist_ok=True)
for name in [prefix+'-plan.json',prefix+'-freeze.json','run-frozen-campaign.py','run-high7-density-price-bound-holdout.py']:shutil.copy2(c/name,out/name)
shutil.copy2(c/'high7-menu-input-manifests.json',out/'input-manifests.json')
shutil.copytree(c/(prefix+'-preflight'),out/'preflight',dirs_exist_ok=True)
(out/'pin').mkdir(exist_ok=True)
for name in ['manifest.json','source.txt','ldd.txt','highs-bilevel.git-commit']:shutil.copy2(pin/name,out/'pin'/name)
execute(['python3',str(scripts/'analyze_density_plan.py'),'--campaign',str(c),'--plan',str(plan_path),'--pin',str(pin),'--preflight',str(c/(prefix+'-preflight/summary.json')),'--inputs',str(c/'high7-menu-input-manifests.json'),'--output',str(out)],prefix+'-analysis.log')
execute(['python3',str(scripts/'finalize_frozen_plan.py'),'--campaign',str(c),'--plan',str(plan_path),'--analysis',str(out/'analysis.json'),'--prefix',prefix],prefix+'-finalize-launch.log')
(c/(prefix+'-controller-complete.txt')).write_text('complete\n')
print('Audited and finalized density holdout42',flush=True)
