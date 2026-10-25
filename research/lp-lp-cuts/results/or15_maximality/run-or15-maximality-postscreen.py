import os,sys,time,json,subprocess,hashlib
from pathlib import Path
c=Path('/home/tkleinert/bench-campaigns/lp-response-lungo-20261023')
r=Path('/home/tkleinert/Documents/Codex/2026-10-23/please-work-on-finding-new-cutting/solver-worktree')
pin=Path((c/'or15-deferred-pin.txt').read_text().strip())
while not (c/'or15-deferred-campaign-complete.txt').exists():time.sleep(15)
for name,digest in json.loads((pin/'manifest.json').read_text()).items():assert hashlib.sha256((pin/name).read_bytes()).hexdigest()==digest
for f in Path('/proc').glob('[0-9]*/cmdline'):
 try:argv=f.read_bytes().split(b'\0')
 except (FileNotFoundError,PermissionError,ProcessLookupError):continue
 assert not argv or argv[0]!=str(pin/'highs-bilevel.real').encode(),str(f)
d=c/'or15-maximality';d.mkdir(exist_ok=True)
binary=d/'capture_root_joint'
cmd=['g++','-std=c++17','-O2','-DNDEBUG','-I.','-Ihighs','-Ibuild','-Iextern','research/lp-lp-cuts/scripts/capture_root_joint.cpp','-L'+str(pin),'-Wl,-rpath,'+str(pin),'-lhighs','-pthread','-o',str(binary)]
build_command=list(cmd)
with (d/'build.log').open('w') as f:subprocess.run(cmd,cwd=r,stdout=f,stderr=subprocess.STDOUT,check=True)
linked=subprocess.check_output(['ldd',str(binary)],text=True);assert str(pin/'libhighs.so.1') in linked
(d/'ldd.txt').write_text(linked)
plan=json.loads((c/'or15-deferred-plan.json').read_text());env=os.environ.copy();env.update(plan['common']);env.update(plan['variants']['control'])
sys.path.insert(0,str(r/'research/lp-lp-cuts/scripts'))
from verify_critical_price_exact import read_aux
points=[];capture_summaries=[]
for aux in sorted((c/'instances-or15-5').glob('*.aux')):
 stem=aux.with_suffix('');out=subprocess.run([str(binary),str(stem),'3','0'],env=env,capture_output=True,text=True,timeout=20)
 (d/(stem.name+'.txt')).write_text(out.stdout+out.stderr);assert out.returncode==0,(stem.name,out.returncode)
 records=[json.loads(s.removeprefix('ROOT_JOINT_JSON ')) for s in out.stdout.splitlines() if s.startswith('ROOT_JOINT_JSON ')]
 profit,_,_=read_aux(aux);order=list(profit)
 assert records and any(p['stage']=='kRootDone-before-deferred' for p in records),stem.name
 for point in records:
  assert set(order)==set(point['follower_names']);idx=[point['follower_names'].index(n) for n in order]
  original={key:list(point[key]) for key in ['availability','follower']}
  point['availability']=[point['availability'][i] for i in idx];point['follower']=[point['follower'][i] for i in idx]
  point['aux_item_order']=order;point['original_native_vectors']=original
  residual=max([0.]+[-v for k in ['availability','follower'] for v in point[k]]+[v-1 for k in ['availability','follower'] for v in point[k]])
  assert residual<=1e-7,(stem.name,residual)
  point['point_only_box_clipping_max']=residual
  for key in ['availability','follower']:point[key]=[max(0.,min(1.,v)) for v in point[key]]
  points.append(point)
 capture_summaries.append(dict(instance=stem.name,records=len(records),stages=[p['stage'] for p in records]))
(d/'joint-points.json').write_text(json.dumps(points,indent=2)+'\n')
(d/'capture-summary.json').write_text(json.dumps(capture_summaries,indent=2)+'\n')
cmd=[sys.executable,str(r/'research/lp-lp-cuts/scripts/prototype_packing_maximality.py'),'--instance-dir',str(c/'instances-or15-5'),'--points',str(d/'joint-points.json'),'--output',str(d/'joint-screen.json'),'--seconds','90','--cglp-seconds','6']
with (d/'screen.log').open('w') as f:subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,check=True)
cmd=[sys.executable,str(r/'research/lp-lp-cuts/scripts/prototype_packing_maximality.py'),'--instance-dir',str(c/'instances-or15-5'),'--replay',str(d/'joint-screen.json')]
with (d/'replay.log').open('w') as f:subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,check=True)
(d/'source.json').write_text(json.dumps(dict(source_commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=r,text=True).strip(),library_pin=str(pin),diagnostic_only=True,build_command=build_command,capture_env={**plan['common'],**plan['variants']['control']},files={str(f.relative_to(r)):hashlib.sha256(f.read_bytes()).hexdigest() for f in [r/'research/lp-lp-cuts/scripts/capture_root_joint.cpp',r/'research/lp-lp-cuts/scripts/prototype_packing_maximality.py']},capture_binary_sha256=hashlib.sha256(binary.read_bytes()).hexdigest()),indent=2)+'\n')
(d/'complete.txt').write_text('complete\n')
print('Complete joint maximality screen',flush=True)
