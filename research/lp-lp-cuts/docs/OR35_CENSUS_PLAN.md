# Full LUNGO OR objective-cut census

User requested a full OR on/off census at 300 seconds on 2026-10-23.
The frozen population is exactly all35 OR names in the evaluation repository
instance-sets/lungo.txt:13 single-resource and22 multi-resource cases.
No instance is selected by observed performance.

Use immutable pin0968d9027, whose arithmetic was validated in164 native tests;
final automatic detection changes are irrelevant to explicit knobs here.
Verify executable/library and all raw input hashes before and after.
Run six known objectives for each of the three actual knob combinations.
Use seed0, LP-LP,300s total including preparation, jobs3, solver threads1.
No competing builds or solves. The four subruns execute sequentially:

| Cohort | Arm | Scalar bound | Vector bound |
|---|---|---:|---:|
| OR13 | off |0|0|
| OR22 | off |0|0|
| OR13 | on |1|0|
| OR22 | on |0|1|

All other experimental response/packing gates are0. This tests one applicable
global objective row, without double delivery on single-resource models.
The vector gate explicitly enables the whole supported multi-resource class;
it goes beyond the production default of exactly two follower resources.
One paired seed is a census, not a claim of seed-independent significance.
Earlier three-seed measurements provide separate evidence on OR13 and OR8.

Combine disjoint subruns only after all70 expected logs have completion
markers and the pin has no runner/solver processes. Check status and reference
intervals before reporting timings. Report solves, gained/lost, common-solved
shifted geometric means with shifts1/10, and every instance's incumbent,
lower bound, gap, time and delivered row count. Keep all regressions and
unsupported/failure cases. Finalize all four authorized campaigns and push
results on the existing task branches without merging integration branches.

The latest tagged live baseline remains fbbt-dualfix2-300 (300s/jobs3/thread1);
it does not cover the multi-resource OR22. This census creates fresh same-pin
controls, avoiding historical code/configuration confounding.
