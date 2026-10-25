# Compact price60/workscale10 on the full OR15 cohort

Exploratory follow-up selected after the completed radial early/late comparison.
All five cases retained, seed0,300seconds including60-second preparation,
jobs3/thread1. Candidate uses the same frozen89b03d637 executable/private
library and immediately preceding off-control logs. Pin provenance/hashes
are in ../or15_deferred/pin; twelve preflights comprise six reused off-control
checks and six new actual compact-configuration checks. No extra off rerun.
The run-name prefix preserves the existing paired control; compact uses no
radial or deferred path.

Bound plus normally certified cached primal: one objective row and one
ordinary candidate submission. Compact4/5 versus plain5/5, allfour common
solves slower, candidate/plain sgm1/sgm10 ratios1.37926/1.37958. Lost `_7`
solve;1.26% gap at timeout. This is negative and remains defaultoff.
All10 paired logs pass complete status/reference/pair/hash audit.
