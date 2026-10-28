# Paired CAP timing comparisons

Ratios are candidate/base on the stated common solved set; below one is faster. Pooled rows treat each instance/seed pair as one observation. Seeds are repeated measurements of seven selected cases, not 21 independent instances. Gained/lost outcomes are omitted from common solved timing means and listed explicitly in audit.json.

| Base | Candidate | Seed | Solved base/candidate | Common | Ratio shift 1 | Ratio shift 10 | Faster/slower | Gained/lost |
|---|---|---|---:|---:|---:|---:|---:|---:|
| control | native-policy | s0 | 6/7 | 6 | 1.079258 | 1.068849 | 2/4 | 1/0 |
| control | native-policy | s1 | 7/7 | 7 | 0.931783 | 0.935517 | 4/3 | 0/0 |
| control | native-policy | s2 | 7/6 | 6 | 1.009172 | 1.008190 | 2/4 | 0/1 |
| control | box | s0 | 6/6 | 6 | 1.170444 | 1.165872 | 0/6 | 0/0 |
| control | box | s1 | 7/6 | 6 | 0.881519 | 0.891133 | 5/1 | 0/1 |
| control | box | s2 | 7/6 | 6 | 1.008716 | 1.010593 | 3/3 | 0/1 |
| control | packing-upper | s0 | 6/7 | 6 | 1.141453 | 1.139674 | 1/5 | 1/0 |
| control | packing-upper | s1 | 7/7 | 7 | 0.946511 | 0.946210 | 4/3 | 0/0 |
| control | packing-upper | s2 | 7/6 | 6 | 0.991601 | 0.991517 | 4/2 | 0/1 |
| native-policy | box | s0 | 7/6 | 6 | 1.084489 | 1.090774 | 1/5 | 0/1 |
| native-policy | box | s1 | 7/6 | 6 | 0.966018 | 0.972990 | 3/3 | 0/1 |
| native-policy | box | s2 | 6/6 | 6 | 0.999548 | 1.002384 | 4/2 | 0/0 |
| native-policy | packing-upper | s0 | 7/7 | 7 | 1.051508 | 1.058425 | 2/5 | 0/0 |
| native-policy | packing-upper | s1 | 7/7 | 7 | 1.015806 | 1.011430 | 2/5 | 0/0 |
| native-policy | packing-upper | s2 | 6/6 | 6 | 0.982588 | 0.983463 | 4/2 | 0/0 |
| box | packing-upper | s0 | 6/7 | 6 | 0.975230 | 0.977529 | 4/2 | 1/0 |
| box | packing-upper | s1 | 6/7 | 6 | 1.053503 | 1.040782 | 3/3 | 1/0 |
| box | packing-upper | s2 | 6/6 | 6 | 0.983033 | 0.981124 | 3/3 | 0/0 |
| control | native-policy | pooled 0/1/2 | 20/20 | 19 | 1.000893 | 0.998651 | 8/11 | 1/1 |
| control | box | pooled 0/1/2 | 20/18 | 18 | 1.013396 | 1.016275 | 8/10 | 0/2 |
| control | packing-upper | pooled 0/1/2 | 20/20 | 19 | 1.019001 | 1.018026 | 9/10 | 1/1 |
| native-policy | box | pooled 0/1/2 | 20/18 | 18 | 1.015492 | 1.020938 | 8/10 | 0/2 |
| native-policy | packing-upper | pooled 0/1/2 | 20/20 | 20 | 1.017976 | 1.019194 | 8/12 | 0/0 |
| box | packing-upper | pooled 0/1/2 | 18/20 | 18 | 1.003310 | 0.999376 | 10/8 | 2/0 |
