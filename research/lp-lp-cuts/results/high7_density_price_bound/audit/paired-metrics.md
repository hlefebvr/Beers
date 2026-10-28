# Paired density timing metrics

Ratios are density/control on the stated common solved set. Pooled observations repeat seven cases across three seeds; they are not independent new instances.

| Group/seed | Solved control/density | Common | Shift 1 ratio | Shift 10 ratio | Faster/slower | Gained/lost |
|---|---:|---:|---:|---:|---:|---:|
| all7__s0 | 6/7 | 6 | 0.880670 | 0.883253 | 5/1 | 1/0 |
| all7__s1 | 7/7 | 7 | 0.883098 | 0.888564 | 6/1 | 0/0 |
| all7__s2 | 7/7 | 7 | 0.913080 | 0.913362 | 5/2 | 0/0 |
| all7__pooled | 20/21 | 20 | 0.892750 | 0.895643 | 16/4 | 1/0 |
| OR5__s0 | 4/5 | 4 | 0.836777 | 0.837257 | 4/0 | 1/0 |
| OR5__s1 | 5/5 | 5 | 0.824716 | 0.825598 | 5/0 | 0/0 |
| OR5__s2 | 5/5 | 5 | 0.863654 | 0.863027 | 4/1 | 0/0 |
| OR5__pooled | 14/15 | 14 | 0.841905 | 0.842174 | 13/1 | 1/0 |
| pb6_sento1_controls2__s0 | 2/2 | 2 | 0.976347 | 0.992308 | 1/1 | 0/0 |
| pb6_sento1_controls2__s1 | 2/2 | 2 | 1.049562 | 1.087279 | 1/1 | 0/0 |
| pb6_sento1_controls2__s2 | 2/2 | 2 | 1.051089 | 1.069210 | 1/1 | 0/0 |
| pb6_sento1_controls2__pooled | 6/6 | 6 | 1.025091 | 1.049095 | 3/3 | 0/0 |

| Instance | Observed ratios s0/s1/s2 | Common solved seeds | Shift 1 ratio | Shift 10 ratio |
|---|---:|---:|---:|---:|
| OR30x100-0.50_10.dat-50 | 0.854869/0.789570/0.762122 | 3 | 0.801248 | 0.801172 |
| OR30x100-0.50_5.dat-50 | 0.739022/0.722402/1.161400 | 3 | 0.852676 | 0.852283 |
| OR30x100-0.50_6.dat-50 | 0.902562/0.702101/0.785415 | 3 | 0.792470 | 0.792329 |
| OR30x100-0.50_7.dat-50 | 0.752867/0.966711/0.736888 | 2 | 0.844029 | 0.844168 |
| OR30x100-0.50_9.dat-50 | 0.859576/0.984877/0.938371 | 3 | 0.926158 | 0.926246 |
| pb6.dat-50 | 0.835734/0.699785/0.865299 | 3 | 0.796770 | 0.795940 |
| sento1.dat-50 | 1.135191/1.558582/1.270591 | 3 | 1.310095 | 1.310958 |

OR7 seed-zero control is time limited; its observed ratio uses 300 seconds and is censored. Its common-solved means use seeds one and two only.
