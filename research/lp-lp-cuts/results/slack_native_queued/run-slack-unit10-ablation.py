"""Predeclared whole-cohort slot-budget control, queued before slack results."""
from pathlib import Path
import time,json,subprocess,os
c=Path('/home/tkleinert/bench-campaigns/lp-response-lungo-20261023');r=Path('/home/tkleinert/Documents/Codex/2026-10-23/please-work-on-finding-new-cutting/solver-worktree')
while not (c/'slack-posttiming-complete.txt').exists():time.sleep(30)
p=json.loads((c/'or15-slack-native-plan.json').read_text());p['variants']={'unit10':{'HBS_CONIC_EXCHANGE_CUTS':'1','HBS_CONIC_EXCHANGE_MAXCUTS':'10'}};p['plan']=[['or15-slack-unit10','unit10','or15-5',0,3]];p['comparators']={'lp-or15-slack-unit10-unit10-s0-300':'lp-or15-slack-native-slack-s0-300'};p['verdict_note']='Predeclared before slack code was built: allfivecase reduced unit budget control. Slack reserves10of20slots, so compare against ordinaryunitMAXCUTS10 tocheckwhethergainsmerelyremoveunitrows. Finalizationrecordsunit10as candidateversusslack(reverse bookkeeping); primaryinterpretationslackversusunit10mustuseproperdirection. Allregressionsretained.';(c/'or15-slack-unit10-plan.json').write_text(json.dumps(p,indent=2)+'\n')
s=(c/'run-slack-controller.py').read_text().replace("['or15-slack-native']","['or15-slack-unit10']").replace('slack-controller-complete.txt','slack-unit10-controller-complete.txt');(c/'run-slack-unit10-controller.py').write_text(s)
e=os.environ.copy();e.update(GIT_CONFIG_COUNT='1',GIT_CONFIG_KEY_0='gc.auto',GIT_CONFIG_VALUE_0='0');subprocess.run(['python3',str(c/'run-slack-unit10-controller.py')],cwd=r,env=e,check=True)
