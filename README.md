# Continuous LP–LP bilevel cut laboratory

Research branch for developing and falsifying cutting planes for optimistic,
fully continuous linear bilevel optimization. This is an experimental project,
not a production solver. Candidate formulations are not claims of new prior art.

## Model convention

The follower minimizes `d @ y` subject to `B @ y >= b - A @ x`.
All follower bounds are encoded as rows of this system. The leader minimizes
`c @ [x,y]` subject to `C @ [x,y] <= h` and finite leader bounds.
Follower alternatives must satisfy only follower constraints; upper-level
constraints are never imposed on these alternatives.

## Dependencies and execution

Python 3.10+, NumPy, SciPy (HiGHS), and optionally Matplotlib. Tests use unittest.
Run commands from this directory. Full reproduction commands and findings will
be added alongside the experiments.

## Research discipline

* Prove validity, state domain restrictions, and check cuts over every enumerated
  dual-optimal face on small instances, including tied follower optima.
* Compare against the high-point relaxation and safe primal–dual relaxations.
* Report failures, redundancy, runtimes, and limited benchmark scope.
* Distinguish established construction principles from candidate refinements.
