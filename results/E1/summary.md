cases: 964 in 16 sequences; well-posed 916, main set (clean + well-posed) 762

## SSE ratio core / reference (both evaluated in double)

| set | n | p50 | p90 | max | > 1.001 | > 1.01 |
|---|---|---|---|---|---|---|
| main (clean, well-posed) | 762 | 1.000000 | 1.000006 | 1.015447 | 2 | 1 |
| well-posed, not clean | 154 | 0.998051 | 1.000007 | 21.086557 | 12 | 12 |
| not well-posed | 48 | 1.000000 | 1.880304 | 4304.705731 | 11 | 10 |
| all | 964 | 0.999999 | 1.000006 | 4304.705731 | 25 | 23 |

well-posed cases with ratio > 1.01:

| seq | case | clean | init RMS px | init behind | ratio | core status | core iters | clamped | ref iters |
|---|---|---|---|---|---|---|---|---|---|
| indoor_forward_9 | 00002 | False | 264.4 | 2 | 21.0866 | 2 | 50 | 9 | 33 |
| indoor_forward_6 | 00041 | False | 187.1 | 2 | 7.3082 | 3 | 50 | 9 | 59 |
| V2_01_easy | 00017 | False | 2886.0 | 16 | 6.4077 | 2 | 50 | 61 | 65 |
| indoor_forward_6 | 00024 | False | 587.0 | 2 | 6.0857 | 3 | 47 | 1 | 75 |
| V2_01_easy | 00044 | False | 140.8 | 0 | 4.3001 | 2 | 50 | 50 | 74 |
| V2_01_easy | 00010 | False | 195.3 | 36 | 3.8575 | 2 | 50 | 74 | 93 |
| V2_02_medium | 00000 | False | 45.2 | 4 | 3.4946 | 2 | 50 | 66 | 60 |
| indoor_forward_10 | 00001 | False | 25.8 | 0 | 2.0543 | 2 | 50 | 20 | 68 |
| indoor_forward_9 | 00008 | False | 573.3 | 3 | 1.5244 | 0 | 38 | 67 | 63 |
| indoor_forward_10 | 00037 | False | 809.4 | 1 | 1.3932 | 2 | 50 | 0 | 69 |
| indoor_forward_7 | 00000 | False | 149.8 | 5 | 1.0801 | 0 | 31 | 46 | 75 |
| V1_03_difficult | 00035 | False | 126.1 | 0 | 1.0268 | 0 | 47 | 2 | 66 |
| indoor_forward_7 | 00069 | True | 1.6 | 0 | 1.0154 | 2 | 50 | 56 | 81 |

## Validity of the core solution

- points with inverse depth <= 0: 0 (all cases)
- observations behind a camera after the solve: 0 (main set), 98 (all; initial 191); reference: 0 (main), 135 (all)
- core status counts: {0: 663, 3: 219, 2: 82} (0 function tol, 1 gradient, 2 max iterations, 3 radius underflow)
- LDL^T failures (not positive definite, step rejected): 92 in 24 cases; cheirality rejects: 137

## Iterations (main set)

| quantity | p50 | p90 | max |
|---|---|---|---|
| core LM iterations (accepted + rejected) | 9 | 22 | 50 |
| core accepted steps | 4 | 8 | 47 |
| core linearizations (passes) | 9 | 22 | 50 |
| core clamped inverse depths | 0 | 0 | 82 |
| reference iterations | 20 | 43 | 500 |

## Operation counts per solve (main set, W recomputed)

| phase | mul p50 | add p50 | div p50 | sqrt p50 | other p50 | mul+add p50 | mul+add p90 | mul+add max |
|---|---|---|---|---|---|---|---|---|
| ba_linearize | 4.96e+05 | 2.3e+05 | 7.25e+03 | 0 | 0 | 7.27e+05 | 2.08e+06 | 6.36e+06 |
| ba_schur | 2.37e+06 | 2.29e+06 | 1.09e+03 | 0 | 5.58e+03 | 4.66e+06 | 1.34e+07 | 3.68e+07 |
| ba_solve | 3.88e+05 | 3.56e+05 | 540 | 0 | 1.08e+03 | 7.44e+05 | 1.82e+06 | 4.13e+06 |
| ba_backsub | 7.23e+05 | 4.17e+05 | 8.55e+03 | 90 | 6.05e+03 | 1.14e+06 | 3.33e+06 | 9.87e+06 |
| ba_eval | 1.76e+05 | 1.42e+05 | 8.14e+03 | 0 | 0 | 3.18e+05 | 8.3e+05 | 2.39e+06 |
| **total** | 4.2e+06 | 3.49e+06 | 2.57e+04 | 90 | 1.27e+04 | 7.68e+06 | 2.16e+07 | 5.95e+07 |

| per linearization pass | p50 | p90 | max |
|---|---|---|---|
| mul+add per pass (all phases / passes) | 9.9e+05 | 1.23e+06 | 1.33e+06 |
| observations | 975 | 1258 | 1390 |
| points | 141 | 162 | 229 |

## W recomputed vs stored (main set)

| variant | arena peak p50 [B] | arena peak max [B] | mul+add p50 | mul+add max | backsub mul+add p50 |
|---|---|---|---|---|---|
| recompute W | 26752 | 27232 | 7.68e+06 | 5.95e+07 | 1.14e+06 |
| store W | 55088 | 65776 | 6.73e+06 | 5.06e+07 | 1.18e+05 |

same iteration count in both variants: 100.0% of cases

## PC time (reference only, single thread)

| solver | p50 [ms] | p90 [ms] | max [ms] |
|---|---|---|---|
| core float32 | 2.69 | 8.13 | 20.73 |
| Ceres double (tolerances 1e-15) | 53.31 | 98.42 | 1172.47 |
