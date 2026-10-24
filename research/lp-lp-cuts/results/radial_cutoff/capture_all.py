# Research-only capture runner. Run from the solver worktree root.
import os, subprocess, json, hashlib
from pathlib import Path
root=Path.cwd();out=root/'research/lp-lp-cuts/results/radial_cutoff';out.mkdir(exist_ok=True)
c=Path('/home/tkleinert/bench-campaigns/lp-response-lungo-20261023')
names=[n for n in (c/'subset-or-high14.txt').read_text().split() if n.startswith('OR30x100')]
assert len(names)==5
lib=root/'build/lib/libhighs.so';libhash=hashlib.sha256(lib.read_bytes()).hexdigest()
records={}
for name in names:
 records[name]={}
 for label,radial in [('off','0'),('on','1')]:
  env=os.environ.copy();env.update({k:'0' for k in ['HBS_VECTOR_PRICE_BOUND','HBS_VECTOR_PRICE_PRIMAL','HBS_VECTOR_PRICE_COMPACT','HBS_CRITICAL_PRICE_BOUND','HBS_RESPONSE_CUTS','HBS_PACKING_STRATEGY_CUTS','HBS_PACKING_PRECEDENCE','HBS_PACKING_AGGREGATE']});env['HBS_RADIAL_POLICY_BOUND']=radial
  cmd=['/tmp/capture_root_leader',str(c/'instances-or-high14'/name),'3']
  p=subprocess.run(cmd,capture_output=True,text=True,env=env,timeout=10)
  text=p.stdout+p.stderr;(out/f'{name}-root-{label}.txt').write_text(text)
  lines=[s[len('ROOT_LEADER_JSON '):] for s in text.splitlines() if s.startswith('ROOT_LEADER_JSON ')]
  assert p.returncode==0 and len(lines)==1,(name,label,p.returncode,text[-500:])
  point=json.loads(lines[0]);assert len(point['point'])==100
  records[name][label]=point
  print('captured',name,label,'leader_sum',sum(point['point'].values()),'root_bound',point['dual_bound'],'incumbent',point['incumbent'],flush=True)
  (out/'main-root-leaders.json').write_text(json.dumps(records,indent=2)+'\n')
assert hashlib.sha256(lib.read_bytes()).hexdigest()==libhash
meta={'note':'Research-only root observer, no candidate submissions or extra LP services. No timing claim. Observer exit0 means capture succeeded, not solver optimality.','stage':'kRoot/kFirst after SD setup; before potentially later root cut rounds','time_limit':3,'threads':1,'builtin_root_heuristics':False,'seed':0,'observer_source':'research/lp-lp-cuts/scripts/capture_root_leader.cpp','observer_sha256':hashlib.sha256(Path('/tmp/capture_root_leader').read_bytes()).hexdigest(),'linked_libhighs':str(lib.resolve()),'linked_libhighs_sha256':libhash,'libhash_unchanged_during_captures':True}
(out/'capture-meta.json').write_text(json.dumps(meta,indent=2)+'\n')
print('DONE',out/'main-root-leaders.json')
