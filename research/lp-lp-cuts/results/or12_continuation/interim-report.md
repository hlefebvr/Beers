# OR12 continuation: first paired screen

One paired seed0,300s total,jobs3/thread1,same immutable b43a195e0 pin.
This is an interim result; the all-OR objective remains active.

| Instance | Plain time/status | Radial time/status | Compact+candidate time/status |
|---|---:|---:|---:|
| OR10x250-0.50_1.dat-50 | 17.43s / Optimal | 17.04s / Optimal | 9.67s / Optimal |
| OR10x250-0.50_2.dat-50 | 20.01s / Optimal | 19.79s / Optimal | 10.67s / Optimal |
| OR10x500-0.50_10.dat-50 | 300.00s / TL | 300.01s / TL | 50.50s / Optimal |
| OR10x500-0.50_2.dat-50 | 235.30s / Optimal | 153.52s / Optimal | 38.67s / Optimal |
| OR10x500-0.50_8.dat-50 | 174.46s / Optimal | 130.73s / Optimal | 29.49s / Optimal |
| OR10x500-0.50_9.dat-50 | 151.94s / Optimal | 131.25s / Optimal | 30.28s / Optimal |
| OR30x100-0.50_10.dat-50 | 143.00s / Optimal | 132.36s / Optimal | — |
| OR30x100-0.50_5.dat-50 | 141.14s / Optimal | 114.59s / Optimal | — |
| OR30x100-0.50_6.dat-50 | 160.51s / Optimal | 209.43s / Optimal | — |
| OR30x100-0.50_7.dat-50 | 300.00s / TL | 292.58s / Optimal | — |
| OR30x100-0.50_9.dat-50 | 194.68s / Optimal | 208.84s / Optimal | — |
| OR30x500-0.50_5.dat-0 | 9.84s / Optimal | 0.56s / Optimal | — |

Radial solves11/12 versus10/12, gains the hard fifteen-resource _7 case,
and loses none, but two other fifteen-resource instances slow down.
The29-resource case improves9.84→0.56s.

Compact plus certified candidate solves all6 five-resource cases at the
root (9.67–50.50s), versus5/6 plain, with every common solve faster.
Common-solved sgm1 speedup3.616x,sgm10 3.723x. These are one-seed
measurements; repeated evidence is still required before default changes.

All30 logs complete,18 preflights pass,pin/input hashes unchanged,zero
reference/status/pair flags. Raw logs finalized and pushed in evaluation
PR4. Automatic cut activation remains single/two resources.

The fifteen-resource CGLP and optimized policy investigations continue.
