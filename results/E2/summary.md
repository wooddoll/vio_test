cases: 964 in 16 sequences; main set 762, well-posed not clean 154

## Iteration caps

model_stop = 1 (default) unless marked: a step whose predicted decrease is <= function_tolerance x cost ends the solve. 'no model_stop' is the E1 behaviour.

### main set (clean, well-posed)

| loss | run | n | ratio p50 | p90 | p99 | max | > 1.01 | > 1.1 | remaining p90 | max | iters p50 | p99 | Mop p50 | p99 | max | stop |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| none | it4 | 762 | 1.000001 | 1.000037 | 1.3747 | 3.8645 | 35 | 13 | 5.92e-05 | 1.14e+01 | 4 | 4 | 3.38 | 5.18 | 5.35 | func 509, max_iter 253 |
| none | it8 | 762 | 1.000000 | 1.000007 | 1.0562 | 2.0690 | 17 | 6 | 2.29e-05 | 2.30e-01 | 4 | 8 | 3.64 | 8.69 | 10.24 | func 683, max_iter 79 |
| none | it16 | 762 | 1.000000 | 1.000006 | 1.0066 | 1.0816 | 5 | 0 | 1.71e-05 | 8.39e-02 | 4 | 16 | 3.76 | 12.73 | 19.17 | func 722, max_iter 40 |
| none | it50 | 762 | 1.000000 | 1.000006 | 1.0000 | 1.0154 | 1 | 0 | 1.52e-05 | 2.00e-03 | 4 | 50 | 3.78 | 25.29 | 59.55 | func 741, max_iter 21 |
| none | it50 no model_stop | 762 | 1.000000 | 1.000006 | 1.0000 | 1.0154 | 1 | 0 | 1.43e-05 | 2.00e-03 | 9 | 50 | 7.68 | 29.55 | 59.55 | func 568, max_iter 22, radius 172 |
| huber | it4 | 762 | 1.000025 | 1.000976 | 1.0840 | 3.5318 | 25 | 7 | 2.28e-03 | 5.14e-01 | 4 | 4 | 4.23 | 5.60 | 5.72 | func 52, max_iter 710 |
| huber | it8 | 762 | 1.000002 | 1.000054 | 1.0439 | 1.9319 | 14 | 6 | 1.31e-04 | 1.91e-01 | 7 | 8 | 6.40 | 10.48 | 11.38 | func 470, max_iter 292 |
| huber | it16 | 762 | 1.000001 | 1.000009 | 1.0052 | 1.1021 | 7 | 1 | 3.94e-05 | 1.42e-01 | 7 | 16 | 6.99 | 17.50 | 20.56 | func 665, max_iter 97 |
| huber | it50 | 762 | 1.000001 | 1.000006 | 1.0000 | 1.0295 | 1 | 0 | 2.64e-05 | 6.00e-03 | 7 | 50 | 7.12 | 28.50 | 53.94 | func 751, max_iter 11 |
| huber | it50 no model_stop | 762 | 1.000000 | 1.000006 | 1.0000 | 1.0295 | 1 | 0 | 2.36e-05 | 6.00e-03 | 13 | 50 | 10.88 | 36.14 | 56.40 | func 606, max_iter 17, radius 139 |

### well-posed, not clean

| loss | run | n | ratio p50 | p90 | p99 | max | > 1.01 | > 1.1 | remaining p90 | max | iters p50 | p99 | Mop p50 | p99 | max | stop |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| none | it4 | 154 | 1.006110 | 76.182913 | 11088.0835 | 1408377.4085 | 76 | 66 | 3.67e-01 | 1.38e+00 | 4 | 4 | 2.39 | 4.96 | 5.02 | func 5, max_iter 149 |
| none | it8 | 154 | 0.999999 | 4.068828 | 537.0780 | 7301.3883 | 46 | 38 | 1.77e-02 | 7.50e-01 | 8 | 8 | 4.27 | 9.73 | 9.89 | func 29, max_iter 125 |
| none | it16 | 154 | 0.999051 | 1.056764 | 7.7127 | 143.3858 | 17 | 10 | 6.89e-05 | 5.98e-02 | 16 | 16 | 6.95 | 18.38 | 19.20 | func 55, max_iter 99 |
| none | it50 | 154 | 0.998051 | 1.000007 | 6.8310 | 21.0866 | 12 | 10 | 1.06e-06 | 4.58e-02 | 30 | 50 | 12.32 | 54.19 | 57.46 | func 115, max_iter 39 |
| none | it50 no model_stop | 154 | 0.998051 | 1.000007 | 6.8310 | 21.0866 | 12 | 10 | 1.06e-06 | 4.58e-02 | 34 | 50 | 14.92 | 54.78 | 57.46 | func 78, max_iter 46, radius 30 |
| huber | it4 | 154 | 1.000704 | 3.023346 | 124.8380 | 10177.6653 | 58 | 42 | 2.52e-01 | 1.41e+00 | 4 | 4 | 2.54 | 5.27 | 5.30 | max_iter 154 |
| huber | it8 | 154 | 1.000010 | 1.553338 | 10.1475 | 21.2801 | 40 | 29 | 5.17e-02 | 5.81e-01 | 8 | 8 | 4.96 | 10.48 | 10.51 | func 6, max_iter 148 |
| huber | it16 | 154 | 0.999931 | 1.005219 | 5.7216 | 8.0507 | 12 | 8 | 1.75e-03 | 4.43e-01 | 16 | 16 | 8.51 | 20.61 | 20.91 | func 37, max_iter 117 |
| huber | it50 | 154 | 0.999478 | 1.000582 | 2.2544 | 7.0093 | 10 | 6 | 6.13e-05 | 1.82e-01 | 36 | 50 | 15.29 | 56.91 | 62.19 | func 106, max_iter 48 |
| huber | it50 no model_stop | 154 | 0.999477 | 1.000582 | 2.2544 | 7.0093 | 10 | 6 | 5.52e-05 | 1.82e-01 | 38 | 50 | 17.44 | 56.91 | 62.19 | func 80, max_iter 56, radius 18 |

## Op budget (max_ops, max_iterations 50)

Budget in mul+add of the BA phases. The solver does not start a pass whose estimate would overrun the budget, so `Mop max` stays at or below the budget.

### main set (clean, well-posed)

| loss | run | n | ratio p50 | p90 | p99 | max | > 1.01 | > 1.1 | remaining p90 | max | iters p50 | p99 | Mop p50 | p99 | max | stop |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| none | 3 M | 762 | 1.000002 | 1.000132 | 1.1304 | 2.1675 | 24 | 9 | 2.60e-04 | 1.00e+00 | 3 | 11 | 2.45 | 2.99 | 3.00 | func 167, budget 595 |
| none | 5 M | 762 | 1.000000 | 1.000008 | 1.0496 | 2.1675 | 15 | 6 | 2.76e-05 | 1.00e+00 | 4 | 17 | 3.77 | 4.98 | 5.00 | func 596, budget 166 |
| none | 10 M | 762 | 1.000000 | 1.000006 | 1.0007 | 1.0341 | 3 | 0 | 1.68e-05 | 5.50e-02 | 4 | 27 | 3.78 | 9.87 | 9.98 | func 719, budget 43 |
| none | 20 M | 762 | 1.000000 | 1.000006 | 1.0001 | 1.0154 | 1 | 0 | 1.53e-05 | 1.46e-02 | 4 | 50 | 3.78 | 19.49 | 19.95 | func 737, max_iter 9, budget 16 |
| huber | 3 M | 762 | 1.000247 | 1.002267 | 1.0445 | 2.5778 | 14 | 6 | 6.79e-03 | 2.80e-01 | 2 | 12 | 2.55 | 2.99 | 3.00 | func 7, budget 755 |
| huber | 5 M | 762 | 1.000011 | 1.000260 | 1.0079 | 1.2354 | 8 | 2 | 8.40e-04 | 1.91e-01 | 4 | 17 | 4.50 | 4.99 | 5.00 | func 93, budget 669 |
| huber | 10 M | 762 | 1.000001 | 1.000013 | 1.0010 | 1.0443 | 2 | 0 | 5.17e-05 | 1.80e-01 | 7 | 28 | 7.12 | 9.90 | 9.98 | func 589, budget 173 |
| huber | 20 M | 762 | 1.000001 | 1.000007 | 1.0002 | 1.0295 | 2 | 0 | 2.89e-05 | 9.42e-02 | 7 | 46 | 7.12 | 19.05 | 19.88 | func 729, max_iter 3, budget 30 |

### well-posed, not clean

| loss | run | n | ratio p50 | p90 | p99 | max | > 1.01 | > 1.1 | remaining p90 | max | iters p50 | p99 | Mop p50 | p99 | max | stop |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| none | 3 M | 154 | 1.001331 | 13.479466 | 1686.4103 | 14636.4805 | 63 | 54 | 3.61e-01 | 1.00e+00 | 4 | 15 | 2.60 | 2.98 | 2.99 | func 17, budget 137 |
| none | 5 M | 154 | 0.999996 | 4.509326 | 1596.8591 | 7261.7064 | 40 | 31 | 5.50e-02 | 1.00e+00 | 7 | 26 | 4.56 | 4.97 | 4.97 | func 32, budget 122 |
| none | 10 M | 154 | 0.999399 | 1.063813 | 56.8491 | 950.3454 | 22 | 15 | 9.00e-04 | 4.91e-01 | 12 | 50 | 9.18 | 9.95 | 9.98 | func 63, max_iter 3, budget 88 |
| none | 20 M | 154 | 0.998884 | 1.000150 | 6.8310 | 7.5222 | 13 | 10 | 3.25e-06 | 4.69e-02 | 20 | 50 | 12.32 | 19.95 | 19.99 | func 90, max_iter 13, budget 51 |
| huber | 3 M | 154 | 1.000305 | 1.628169 | 13.9885 | 23.2524 | 45 | 32 | 1.55e-01 | 1.00e+00 | 4 | 15 | 2.64 | 2.97 | 2.99 | func 2, budget 152 |
| huber | 5 M | 154 | 1.000001 | 1.069335 | 7.9229 | 16.7137 | 20 | 14 | 1.64e-02 | 1.00e+00 | 7 | 25 | 4.52 | 4.99 | 5.00 | func 12, budget 142 |
| huber | 10 M | 154 | 0.999992 | 1.014932 | 5.7289 | 8.9674 | 17 | 12 | 4.07e-03 | 5.07e-01 | 14 | 50 | 9.27 | 9.95 | 9.99 | func 37, max_iter 3, budget 114 |
| huber | 20 M | 154 | 0.999628 | 1.003283 | 4.9691 | 8.4944 | 12 | 9 | 1.51e-04 | 4.77e-01 | 22 | 50 | 15.01 | 19.93 | 19.95 | func 75, max_iter 18, budget 61 |

## Op-cost model (ba_estimate_ops)

Checked against the op-count build on every run: `counted` = sum of mul+add over the five BA phases, `est` = report.est_ops (initial + passes x per-iteration estimate).

| file | n | counted/est max | min | exact (clean) |
|---|---|---|---|---|
| ops_huber_it16.csv | 964 | 1.000000 | 0.721 | 532/532 |
| ops_huber_it4.csv | 964 | 1.000000 | 0.698 | 772/772 |
| ops_huber_it50.csv | 964 | 1.000000 | 0.739 | 523/523 |
| ops_huber_it50_nomstop.csv | 964 | 1.000000 | 0.739 | 491/491 |
| ops_huber_it8.csv | 964 | 1.000000 | 0.713 | 707/707 |
| ops_none_it16.csv | 964 | 1.000000 | 0.635 | 738/738 |
| ops_none_it4.csv | 964 | 1.000000 | 0.620 | 755/755 |
| ops_none_it50.csv | 964 | 1.000000 | 0.644 | 732/732 |
| ops_none_it50_nomstop.csv | 964 | 1.000000 | 0.644 | 730/730 |
| ops_none_it8.csv | 964 | 1.000000 | 0.626 | 748/748 |
| ops_huber_budget1e7.csv | 964 | 1.000000 | 0.725 | 557/557 |
| ops_huber_budget2e7.csv | 964 | 1.000000 | 0.738 | 523/523 |
| ops_huber_budget3e6.csv | 964 | 1.000000 | 0.679 | 754/754 |
| ops_huber_budget5e6.csv | 964 | 1.000000 | 0.715 | 704/704 |
| ops_none_budget1e7.csv | 964 | 1.000000 | 0.629 | 734/734 |
| ops_none_budget2e7.csv | 964 | 1.000000 | 0.638 | 734/734 |
| ops_none_budget3e6.csv | 964 | 1.000000 | 0.614 | 755/755 |
| ops_none_budget5e6.csv | 964 | 1.000000 | 0.623 | 747/747 |
| opmodel/kf_huber_f10_it1.csv | 964 | 1.000000 | 0.621 | 794/794 |
| opmodel/kf_huber_f10_it2.csv | 964 | 1.000000 | 0.676 | 781/781 |
| opmodel/kf_huber_f5_it1.csv | 964 | 1.000000 | 0.621 | 790/790 |
| opmodel/kf_huber_f5_it2.csv | 964 | 1.000000 | 0.676 | 778/778 |
| opmodel/kf_huber_k3_it1.csv | 910 | 1.000000 | 0.617 | 815/815 |
| opmodel/kf_huber_k3_it2.csv | 910 | 1.000000 | 0.655 | 808/808 |
| opmodel/kf_huber_k5_it1.csv | 922 | 1.000000 | 0.590 | 847/847 |
| opmodel/kf_huber_k5_it2.csv | 922 | 1.000000 | 0.601 | 842/842 |
| opmodel/kf_huber_k7_it1.csv | 937 | 1.000000 | 0.587 | 848/848 |
| opmodel/kf_huber_k7_it2.csv | 937 | 1.000000 | 0.585 | 844/844 |
| opmodel/kf_huber_k9_it1.csv | 964 | 1.000000 | 0.581 | 771/771 |
| opmodel/kf_huber_k9_it2.csv | 964 | 1.000000 | 0.610 | 759/759 |
| opmodel/kf_none_f10_it1.csv | 964 | 1.000000 | 0.624 | 788/788 |
| opmodel/kf_none_f10_it2.csv | 964 | 1.000000 | 0.688 | 767/767 |
| opmodel/kf_none_f5_it1.csv | 964 | 1.000000 | 0.624 | 790/790 |
| opmodel/kf_none_f5_it2.csv | 964 | 1.000000 | 0.677 | 768/768 |
| opmodel/kf_none_k3_it1.csv | 910 | 1.000000 | 0.624 | 816/816 |
| opmodel/kf_none_k3_it2.csv | 910 | 1.000000 | 0.666 | 807/807 |
| opmodel/kf_none_k5_it1.csv | 922 | 1.000000 | 0.593 | 844/844 |
| opmodel/kf_none_k5_it2.csv | 922 | 1.000000 | 0.593 | 839/839 |
| opmodel/kf_none_k7_it1.csv | 937 | 1.000000 | 0.590 | 841/841 |
| opmodel/kf_none_k7_it2.csv | 937 | 1.000000 | 0.591 | 841/841 |
| opmodel/kf_none_k9_it1.csv | 964 | 1.000000 | 0.582 | 770/770 |
| opmodel/kf_none_k9_it2.csv | 964 | 1.000000 | 0.624 | 765/765 |
| opmodel/ops_huber_it1.csv | 964 | 1.000000 | 0.572 | 792/792 |
| opmodel/ops_huber_it2.csv | 964 | 1.000000 | 0.627 | 781/781 |
| opmodel/ops_none_it1.csv | 964 | 1.000000 | 0.572 | 787/787 |
| opmodel/ops_none_it2.csv | 964 | 1.000000 | 0.604 | 769/769 |

Upper bound holds on every case: max counted/est = 1.000000. 'clean' = no clamped point, no LDL^T failure, not stopped by the gradient test (those skip work, so the estimate is above the count).

Per-iteration estimate on the dumps (11 KF): p50 0.883 M, p99 1.295 M, max 1.326 M; once per solve: max 50.0 k.

