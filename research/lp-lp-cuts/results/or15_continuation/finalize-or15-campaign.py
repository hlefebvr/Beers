import os,json,subprocess,sqlite3,sys
from pathlib import Path
c=Path('/home/tkleinert/bench-campaigns/lp-response-lungo-20261023');e=c/'evaluation-worktree';r=Path('/home/tkleinert/Documents/Codex/2026-10-23/please-work-on-finding-new-cutting/solver-worktree');sys.path.insert(0,str(r/'research/lp-lp-cuts/scripts'));import analyze_lungo_native as audit
os.environ['PATH']=str(Path.home()/'.local/bin')+':'+os.environ['PATH']
d=json.loads((r/'research/lp-lp-cuts/results/or15_continuation/analysis.json').read_text());assert d['integrity']['completed_logs']==53 and d['integrity']['status_reference_pair_flags']==0
plan=json.loads((c/'or15-plan.json').read_text());runs=d['runs'];live=sqlite3.connect('/home/tkleinert/repositories/bilevel-benchmarks/results/runs.db');db=sqlite3.connect(e/'results/runs.db');live_names={x[0] for x in live.execute('select dirname from runs')};old={x[0] for x in db.execute('select dirname from runs')};assert live_names<=old
expected=set(runs);assert {p.parent.name for p in (e/'results').glob('*/params.json')}-old==expected
(c/'or15-before-finalize-counts.json').write_text(json.dumps(dict(live=len(live_names),task=len(old),new=len(expected)),indent=2)+'\n')
for family,arm,subset,seed,jobs in plan['plan']:
 name=f'lp-{family}-{arm}-s{seed}-300';base_arm=('radial' if family in ['or15','or29-repeat'] else 'compact') if arm=='control' else 'control';base=f'lp-{family}-{base_arm}-s{seed}-300'
 b,v=runs[base],runs[name];names=sorted(v['records']);p=audit.analyze(b,v,names,1e-4);assert not p['pair_flags']
 verdict=f"Frozen3a4c263e6 matched {family} {arm} seed{seed},300s including preparation,jobs{jobs}/thread1; compared to paired {base_arm}. Solves {p['candidate']['solved']}/{len(names)} vs{p['base']['solved']}/{len(names)}; common sgm1 ratio{p['common_shift1_candidate_over_base']:.6f},sgm10 ratio{p['common_shift10_candidate_over_base']:.6f}; all53 timing logs/66 preflights pass, unchanged executable/library/input hashes,zero status/reference/all-pair flags. "
 verdict+=('Paired off control; reverse comparison to on arm for bookkeeping. ' if arm=='control' else '')
 verdict+=('Exploratory five-case screen; regressions retained; no broad/default activation. ' if family=='or15' else 'Independent paired repeat; compact includes certified cached primal, radial-only injects no primal. ')
 with (c/(name+'-finalize.log')).open('w') as f:subprocess.run(['./bench.sh','finalize',name,'--base',base,'--verdict',verdict,'--tags','experiment,lp-response,'+family+(','+'paired-control' if arm=='control' else '')],cwd=e,stdout=f,stderr=subprocess.STDOUT,check=True)
 print('Finalized',name,flush=True)
check=sqlite3.connect(e/'results/runs.db');after={x[0] for x in check.execute('select dirname from runs')};assert old|expected<=after
tracked=subprocess.check_output(['git','ls-files','results'],cwd=e,text=True).splitlines();assert sum(Path(f).suffix=='.log' and Path(f).parent.name in expected for f in tracked)==53
(c/'or15-finalization-complete.json').write_text(json.dumps(dict(finalized_runs=13,tracked_logs=53,live_history_preserved=True,task_db_runs=len(after)),indent=2)+'\n')
