#!/usr/bin/env python3
"""Finalize an authorized, fully audited frozen-plan campaign only."""
import argparse,hashlib,json,os,sqlite3,subprocess
from pathlib import Path
import analyze_lungo_native as audit

def main():
 p=argparse.ArgumentParser(description=__doc__)
 for n in ['campaign','plan','analysis','prefix']:p.add_argument('--'+n,required=True)
 a=p.parse_args();c=Path(a.campaign);e=c/'evaluation-worktree';plan=json.loads(Path(a.plan).read_text());data=json.loads(Path(a.analysis).read_text());runs=data['runs'];i=data['integrity'];assert i['status_reference_all_pair_flags']==0 and i['expected_logs']==i['completed_logs'] and i['expected_runs']==i['completed_runs']
 live=sqlite3.connect('/home/tkleinert/repositories/bilevel-benchmarks/results/runs.db');db=sqlite3.connect(e/'results/runs.db');live_names={r[0] for r in live.execute('select dirname from runs')};old={r[0] for r in db.execute('select dirname from runs')};assert live_names<=old
 live_labels={r[0] for r in live.execute('select label from runs')};old_labels={r[0] for r in db.execute('select label from runs')};assert live_labels<=old_labels
 pending={p.parent.name for p in (e/'results').glob('*/params.json')}-old;assert pending==set(runs),(pending,set(runs))
 for family,arm,subset,seed,jobs in plan['plan']:
  name=f'lp-{family}-{arm}-s{seed}-300';v=runs[name];names=sorted(v['records']);assert not v['flags'] and all(r['complete'] for r in v['records'].values());pin=Path(v['params'][0]['solver']).parent
  for f,h in json.loads((pin/'manifest.json').read_text()).items():assert hashlib.sha256((pin/f).read_bytes()).hexdigest()==h
  peers=[f'lp-{f}-{ar}-s{s}-300' for f,ar,sub,s,j in plan['plan'] if (f,sub,s,j)==(family,subset,seed,jobs) and ar!='control']
  base=plan.get('comparators',{}).get(name)
  if base is None:base=peers[0] if arm=='control' else f'lp-{family}-control-s{seed}-300'
  if base in runs:b=runs[base]
  else:
   assert base in old,('External comparator must already be finalized',base)
   b=audit.read_run([e/'results'/base],names,audit.load_parser(e),1e-4)
   assert not b['flags'] and all(r['complete'] for r in b['records'].values())
   for key in ['solver','git_commit','time_limit','jobs','solver_threads','solver_args']:assert b['params'][0][key]==v['params'][0][key],(base,key)
  comparison=audit.analyze(b,v,names,1e-4);assert not comparison['pair_flags']
  verdict=f"Frozen{v['params'][0]['git_commit'][:9]} {family} {arm},seed{seed},300s including preparation,jobs{jobs}/thread1; paired comparator {base}. Solves{comparison['candidate']['solved']}/{len(names)} vs{comparison['base']['solved']}/{len(names)},common sgm1 ratio{comparison['common_shift1_candidate_over_base']:.6f},sgm10 ratio{comparison['common_shift10_candidate_over_base']:.6f}. All{i['completed_logs']} logs/{i['preflight_passes']} preflights pass,unchanged pins/inputs,zero status/reference/all-pair flags. Complete predefined cohort; all regressions retained. {plan.get('verdict_note', 'Exploratory selection data; no automatic activation change.')} "
  if arm=='control':verdict+=' Off control recorded against paired on arm in reverse for bookkeeping.'
  env=os.environ.copy();env['PATH']=str(Path.home()/'.local/bin')+':'+env['PATH']
  gc_index=int(env.get('GIT_CONFIG_COUNT','0'));env['GIT_CONFIG_COUNT']=str(gc_index+1);env[f'GIT_CONFIG_KEY_{gc_index}']='gc.auto';env[f'GIT_CONFIG_VALUE_{gc_index}']='0'
  with (c/(name+'-finalize.log')).open('w') as out:subprocess.run(['./bench.sh','finalize',name,'--base',base,'--verdict',verdict,'--tags','experiment,lp-response,'+family+(',paired-control' if arm=='control' else '')],cwd=e,env=env,stdout=out,stderr=subprocess.STDOUT,check=True)
  print('Finalized',name,flush=True)
 after={r[0] for r in sqlite3.connect(e/'results/runs.db').execute('select dirname from runs')};assert old|set(runs)<=after
 after_db=sqlite3.connect(e/'results/runs.db');after_labels={r[0] for r in after_db.execute('select label from runs')};assert old_labels<=after_labels
 tracked=subprocess.check_output(['git','ls-files','results'],cwd=e,text=True).splitlines();n=sum(Path(f).suffix=='.log' and Path(f).parent.name in runs for f in tracked);assert n==i['completed_logs']
 (c/(a.prefix+'-finalization-complete.json')).write_text(json.dumps(dict(finalized_runs=len(runs),tracked_logs=n,live_history_preserved=True,task_db_runs=len(after_labels),task_db_unique_directories=len(after),live_labels_preserved=True),indent=2)+'\n')
if __name__=='__main__':main()
