I ran the original full-noise comparison at 3, 6, 9, and 12 rounds (d = 3,
p = 0.007, 10,000 shots). Columns: rounds, Tanner-graph checks / variables /
edges, logical failures, BP convergence rate, time per shot.
=== Z errors only, no Y errors (graphlike, MWPM sees the whole model) ===
rounds checks   vars  edges  shots    MWPM fails      BM fails  BM/MWPM  BP conv  MWPM µs    BM µs  time x
     3     24     67    110   2000    73 (3.65%)    74 (3.70%)    1.01x    95.5%      0.3       15     54x
     3     24     67    110  10000   416 (4.16%)   432 (4.32%)    1.04x    96.3%      0.2       14     57x
     6     48    127    218   2000   155 (7.75%)   164 (8.20%)    1.06x    90.1%      0.6       40     73x
     6     48    127    218  10000   779 (7.79%)   799 (7.99%)    1.03x    91.1%      0.5       38     74x
     9     72    187    326   2000  230 (11.50%)  237 (11.85%)    1.03x    85.5%      0.8       75     94x
     9     72    187    326  10000 1115 (11.15%) 1127 (11.27%)    1.01x    85.9%      0.8       72     92x
    12     96    247    434   2000  302 (15.10%)  305 (15.25%)    1.01x    80.6%      1.1      115    109x
    12     96    247    434  10000 1427 (14.27%) 1459 (14.59%)    1.02x    80.9%      1.0      116    112x
Explain why belief-matching's time per shot grows the way it does. Does this
show that belief-matching is algorithmically slow?

output to conclusion.md