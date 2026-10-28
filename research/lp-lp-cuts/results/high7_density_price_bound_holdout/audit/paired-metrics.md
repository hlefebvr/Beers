# Paired density timing metrics

Ratios are density/control on the stated common solved set. Pooled observations repeat seven cases across three seeds; they are not independent new instances.

| Group/seed | Solved control/density | Common | Shift 1 ratio | Shift 10 ratio | Faster/slower | Gained/lost |
|---|---:|---:|---:|---:|---:|---:|
| all7__s3 | 6/7 | 6 | 0.879874 | 0.884561 | 5/1 | 1/0 |
| all7__s4 | 6/7 | 6 | 0.700678 | 0.702612 | 5/1 | 1/0 |
| all7__s5 | 6/7 | 6 | 0.867361 | 0.869436 | 5/1 | 1/0 |
| all7__pooled | 18/21 | 18 | 0.811649 | 0.814286 | 15/3 | 3/0 |
| OR5__s3 | 4/5 | 4 | 0.834377 | 0.834502 | 4/0 | 1/0 |
| OR5__s4 | 4/5 | 4 | 0.624934 | 0.625016 | 4/0 | 1/0 |
| OR5__s5 | 4/5 | 4 | 0.850138 | 0.851378 | 3/1 | 1/0 |
| OR5__pooled | 12/15 | 12 | 0.762443 | 0.762571 | 11/1 | 3/0 |
| pb6_sento1_controls2__s3 | 2/2 | 2 | 0.979231 | 1.002749 | 1/1 | 0/0 |
| pb6_sento1_controls2__s4 | 2/2 | 2 | 0.882112 | 0.902196 | 1/1 | 0/0 |
| pb6_sento1_controls2__s5 | 2/2 | 2 | 0.902763 | 0.906698 | 2/0 | 0/0 |
| pb6_sento1_controls2__pooled | 6/6 | 6 | 0.920481 | 0.936484 | 4/2 | 0/0 |

| Instance | Observed ratios s3/s4/s5 | Common solved seeds | Shift 1 ratio | Shift 10 ratio |
|---|---:|---:|---:|---:|
| OR30x100-0.50_10.dat-50 | 0.812792/0.478236/0.819203 | 3 | 0.682716 | 0.681403 |
| OR30x100-0.50_5.dat-50 | 0.846211/0.633188/0.775984 | 3 | 0.746346 | 0.746134 |
| OR30x100-0.50_6.dat-50 | 0.863179/0.766715/0.802631 | 3 | 0.809878 | 0.809918 |
| OR30x100-0.50_7.dat-50 | 0.836500/0.752967/0.802300 | 0 | — | — |
| OR30x100-0.50_9.dat-50 | 0.816315/0.656889/1.023041 | 3 | 0.818611 | 0.818555 |
| pb6.dat-50 | 0.745969/0.719700/0.879066 | 3 | 0.778610 | 0.778827 |
| sento1.dat-50 | 1.276867/1.073963/0.925837 | 3 | 1.082903 | 1.083571 |

Any time-limited control is censored at 300 seconds; common-solved metrics exclude those observations.
