"""Predeclared full-cohort follow-up; no source changes or builds."""
import json,subprocess,os,time,math
from pathlib import Path
c=Path('/home/tkleinert/bench-campaigns/lp-response-lungo-20261023')
r=Path('/home/tkleinert/Documents/Codex/2026-10-23/please-work-on-finding-new-cutting/solver-worktree')
scripts=r/'research/lp-lp-cuts/scripts';out=r/'research/lp-lp-cuts/results/or15_maximality_native';pin=Path((c/'or15-maximality-native-pin.txt').read_text().strip())
while not (c/'or15-maximality-native-campaign-complete.txt').exists():time.sleep(15)
def execute(cmd,name):
 with (c/name).open('w') as f:subprocess.run(cmd,cwd=r,stdout=f,stderr=subprocess.STDOUT,check=True)
def audit(plan,preflight,destination):
 execute(['python3',str(scripts/'analyze_frozen_plan.py'),'--campaign',str(c),'--plan',str(plan),'--pin',str(pin),'--preflight',str(preflight),'--inputs',str(out/'input-manifests.json'),'--output',str(destination)],destination.name+'-audit.log')
def finalize(plan,analysis,prefix):
 execute(['python3',str(scripts/'finalize_frozen_plan.py'),'--campaign',str(c),'--plan',str(plan),'--analysis',str(analysis),'--prefix',prefix],prefix+'-finalize-launch.log')
plan_path=c/'or15-maximality-native-plan.json';audit(plan_path,c/'or15-maximality-native-preflight/summary.json',out);finalize(plan_path,out/'analysis.json','or15-maximality-native')
a=json.loads((out/'analysis.json').read_text());base='lp-or15-maximality-native-control-s0-300';eligible=[];review=[]
for arm in ['joint','joint-radial']:
 name='lp-or15-maximality-native-'+arm+'-s0-300';q=a['pairs'][base+'__'+name];common=q['common_solved'];substantial=[n for n in common if (a['runs'][base]['records'][n]['time']+1)/(a['runs'][name]['records'][n]['time']+1)>=1.5]
 family_gain=(q['candidate']['solved']>=q['base']['solved'] and q['common_shift1_candidate_over_base']<=.95 and q['faster']>=math.ceil(len(common)/2))
 trigger=bool(substantial or q['gained_solves'] or family_gain)
 record=dict(arm=arm,trigger=trigger,substantial_cases=substantial,family_gain=family_gain,gained=q['gained_solves'],lost=q['lost_solves'],common_ratio=q['common_shift1_candidate_over_base']);review.append(record)
 if trigger:eligible.append((len(q['lost_solves'])-len(q['gained_solves']),q['common_shift1_candidate_over_base'],arm))
selection={'rule':'Repeat if any >=1.5 shifted per-case speedup, gained solve, or >=5% common aggregate improvement with no lost solve and at least half common cases faster. Choose fewer net losses then best common ratio; always repeat all five cases. Exploratory method selection, no activation change.','review':review,'selected':min(eligible)[2] if eligible else None}
(c/'or15-maximality-repeat-selection.json').write_text(json.dumps(selection,indent=2)+'\n');(out/'repeat-selection.json').write_text(json.dumps(selection,indent=2)+'\n')
if eligible:
 arm=selection['selected'];original=json.loads(plan_path.read_text());repeat=dict(common=original['common'],variants={'control':{},arm:original['variants'][arm]},plan=[['or15-maximality-repeat',x,'or15-5',s,3] for s in [1,2] for x in ['control',arm]])
 rep_plan=c/'or15-maximality-repeat-plan.json';rep_plan.write_text(json.dumps(repeat,indent=2)+'\n')
 source=(c/'run-or15-maximality-native-campaign.py').read_text()
 start=source.index('common=dict(');end=source.index("known=",start)
 source=source[:start]+"common="+repr(repeat['common'])+"\nvariants="+repr(repeat['variants'])+"\nplan="+repr([tuple(x) for x in repeat['plan']])+"\n"+source[end:]
 source=source.replace('or15-maximality-native-preflight','or15-maximality-repeat-preflight').replace('assert len(results)==18','assert len(results)==24').replace('PASS18preflights','PASS24preflights').replace('or15-maximality-native-campaign-complete.txt','or15-maximality-repeat-campaign-complete.txt')
 launcher=c/'run-or15-maximality-repeat-campaign.py';launcher.write_text(source)
 execute(['python3',str(launcher)],'or15-maximality-repeat-campaign-launch.log')
 rep_out=r/'research/lp-lp-cuts/results/or15_maximality_repeat';audit(rep_plan,c/'or15-maximality-repeat-preflight/summary.json',rep_out);finalize(rep_plan,rep_out/'analysis.json','or15-maximality-repeat')
(c/'or15-maximality-controller-complete.txt').write_text('complete\n');print('Completed audit and predeclared full-cohort repeat controller',flush=True)
