# Complete fifteen-resource seed-0 screen

All five cases in all five configurations, same 3a4c263e6 executable/private libraries; 300s total, jobs3/thread1. All25 logs complete; zero status/reference/all-ten-pair correctness flags. This is exploratory selection data, not held-out validation.

| Instance | Plain | Uniform radial | Optimized radial | Uniform+CGLP | Optimized+weighted CGLP |
|---|---:|---:|---:|---:|---:|
| OR30x100-0.50_10.dat-50 | 143.97s | 132.65s | 149.60s | 134.30s | 137.96s |
| OR30x100-0.50_5.dat-50 | 141.31s | 113.45s | 133.27s | 123.47s | 124.08s |
| OR30x100-0.50_6.dat-50 | 161.64s | 208.64s | 218.80s | 194.63s | 185.27s |
| OR30x100-0.50_7.dat-50 | 300.00s TL | 291.52s | 269.70s | 300.00s TL | 300.00s TL |
| OR30x100-0.50_9.dat-50 | 194.37s | 208.43s | 197.11s | 234.44s | 279.58s |

Uniform and optimized radial each gain one solve (5/5 versus4/5 plain),
but common-solved sgm1 candidate/plain ratios are1.0061 and1.0770;
sgm10 ratios1.0077 and1.0777. Uniform CGLP and optimized weighted CGLP
each solve4/5, with sgm1 ratios1.0432 and1.0855, sgm10 ratios1.0446
and1.0876. All regressions remain. Stronger certified policy bounds and
point-separating CGLPs do not establish useful overall runtime value here.

The local-policy and objective-lifted investigations continue. No all-OR
success or broad/default activation is claimed.
