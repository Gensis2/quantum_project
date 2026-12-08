# Why belief-matching's time per shot grows the way it does

## Short answer

Belief-matching's time per shot grows faster than the problem size. Going from 3 to 12 rounds makes the Tanner graph 3.95× larger, but the time per shot grows 8.3×, from 14 µs to 116 µs. This does **not** show that belief-matching is algorithmically slow.

The data fit a simple model in which every shot costs time in proportion to the graph size, and only the mix of shots changes:

- **Shots where BP converges** take a cheap early exit.
- **Shots where BP does not converge** run the full fallback, which costs about 10× more.
- **As the graph grows,** more shots fall through to the fallback.

That mix effect is bounded: once almost no shot converges, the time per shot grows linearly with size again. The large gap to PyMatching, 54× to 112×, is mostly a constant factor from how the beliefmatching package is written.

## About the data

The message describes the runs as the original full-noise comparison, but the table header says "Z errors only, no Y errors (graphlike)". The numbers agree with the header:

- **No accuracy advantage:** belief-matching fails 1.01× to 1.06× as often as MWPM. Under full noise it failed only 0.86× as often.
- **Graphlike model:** each error mechanism touches 1.6 to 1.8 detectors on average (edges ÷ variables), consistent with no mechanism touching more than two.
- **Same failure rate as the Z-only run:** the 3-round, 10,000-shot row (MWPM 4.16%) is close to the Z-only setting rather than the full-noise one (3.82% for MWPM, 3.27% for belief-matching).

So I treat this as the Z-only run. The timing explanation below does not depend on which noise model it was.

## How the time grows

Rows with 10,000 shots:

| Rounds | Tanner-graph edges | BP did not converge | PyMatching µs | Belief-matching µs | Belief-matching µs per 100 edges |
|---|---|---|---|---|---|
| 3 | 110 | 3.7% | 0.2 | 14 | 12.7 |
| 6 | 218 | 8.9% | 0.5 | 38 | 17.4 |
| 9 | 326 | 14.1% | 0.8 | 72 | 22.1 |
| 12 | 434 | 19.1% | 1.0 | 116 | 26.7 |

The graph grows linearly, by 8 checks, 20 variables and 36 edges per round. PyMatching's time grows roughly linearly too; its values are too coarsely rounded to say more. Belief-matching's cost per edge doubles over the range, so its total time grows faster than linearly. The 2,000-shot rows give timings within about 5% of the 10,000-shot rows, so the timings are repeatable.

## Why: two kinds of shot

`BeliefMatching.decode` has two paths:

1. **BP converges.** BP finds a correction that explains the whole syndrome. The decoder returns it after a few iterations, and an all-zero syndrome takes even less. Each BP iteration updates messages on every edge of the Tanner graph, so even this cheap path costs time in proportion to the graph size.
2. **BP does not converge.** BP runs all 30 iterations over the whole graph. The package then turns the BP probabilities into edge weights, builds a new `pymatching.Matching` from the full check matrix, and matches. Every step is proportional to the graph size, and the constant is much larger.

So the expected time per shot is roughly:

`time ≈ rounds × (cost per round of a converged shot + P(not converged) × extra cost per round of a non-converged shot)`

Fitting this to the four 10,000-shot rows gives:

`time ≈ rounds × (3.45 µs + 32.4 µs × P(not converged))`

| Rounds | Measured | Model | Share of time spent on non-converged shots |
|---|---|---|---|
| 3 | 14 µs | 14.0 µs | 29% |
| 6 | 38 µs | 38.0 µs | 50% |
| 9 | 72 µs | 72.2 µs | 63% |
| 12 | 116 µs | 115.8 µs | 71% |

With two fitted constants, the model matches all four rows to within the rounding of the data:

- **Converged shot:** about 3.5 µs per round, or about 0.1 µs per Tanner-graph edge.
- **Non-converged shot:** about 36 µs per round, or about 1 µs per edge, roughly 10× more.

**Why more shots fail to converge as rounds increase.** Convergence is a global test: BP's correction must explain every detection event in the shot at once. Each extra round adds a fresh chance of an error pattern that BP cannot settle in 30 iterations. One example is two explanations that are almost equally likely, which leaves BP's probabilities stuck near 50/50 or oscillating. The data show a steady rate: from 6 rounds on, each additional round multiplies the convergence rate by about 0.981. So each round adds about a 2% chance of non-convergence, and the non-convergence rate grows almost linearly over this range.

**Where the faster-than-linear growth comes from.** The chance of needing the fallback grows in proportion to the graph size, and so does the fallback's cost. Their product grows with the square of the size. That product is the growing share of time in the last column, from 29% to 71%. A shrinking fraction of all-zero syndromes, which are the cheapest shots, adds a little more curvature at small sizes.

## Does this show that belief-matching is algorithmically slow?

No, for three reasons.

1. **The faster-than-linear growth is temporary.** P(not converged) cannot exceed 1, so the model's time per shot can never exceed about 36 µs per round, and that limit is linear in the size. Extrapolating the 2%-per-round rate, about half the shots would fail to converge at around 37 rounds. Beyond that, the curve bends toward the linear limit. The growth we see is the cheap early exit being used less often, not a worse rate of growth.
2. **Each path costs time in proportion to the graph size.** BP costs at most 30 iterations times the number of edges. Building the matching graph costs time in proportion to its edges. Matching itself grows roughly linearly with the number of detection events, as PyMatching's own column shows. This agrees with the beliefmatching README: belief-matching has the same worst-case complexity as MWPM, and its expected running time is roughly linear in the size of the Tanner graph.
3. **The large constant comes from the implementation.** Every shot goes through a Python loop. BP runs on the full Tanner graph with a parallel schedule. On every non-converged shot, the package builds a new `Matching` object from scratch instead of reusing one graph and changing its weights. The README says this implementation is over 100× slower than PyMatching because it has not been optimised. The 54× to 112× here is in line with that.

**What is genuinely more expensive about the method.** Even a well-written belief-matching does more work than plain matching:

- **BP's cost** scales with the size of the whole graph times the number of iterations.
- **Matching's cost** scales mainly with the number of detection events.

So a constant-factor gap would remain in any implementation, and it would be largest at low p, where detection events are sparse. That is a larger constant, not a worse complexity. An optimised implementation could cut the fallback's cost, for example by reusing the matching graph, which shrinks the faster-than-linear term. It cannot remove the two-path structure.

## Caveats

- **Inferred, not measured:** the split into converged and non-converged costs comes from fitting two constants to four timing points. The good fit supports it but does not prove it. Timing the two kinds of shot separately would confirm it, and timing BP and the rebuild separately within non-converged shots would show which costs more.
- **Rounded inputs:** the timings are rounded, so PyMatching's growth rate in particular is only rough.
- **Extrapolation:** the extrapolation to 37 rounds assumes the 2%-per-round non-convergence rate holds beyond 12 rounds.

## Aside: my Z-only prediction (output2.md), checked against the 3-round, 10,000-shot row

- **PyMatching error rate:** I predicted about 5.5% (4.5% to 7%); measured 4.16% ± 0.20%. My estimate of the extra fault probability from splitting the CNOT noise into independent flips was too high.
- **Belief-matching vs. PyMatching:** I predicted a tie; measured 4.32% vs. 4.16%, a ratio of 1.04×. That is about 0.6σ apart if the two rates are treated as independent, so it counts as a tie. Belief-matching is slightly worse in all eight rows, though, so it may have a small real deficit under this noise model. The shot-by-shot failure counts would settle it.
- **Runtimes:** PyMatching's 0.2 µs matches my prediction of about 0.15 to 0.25 µs. Belief-matching took 14 µs against my predicted 35 to 60 µs, so it ran much faster than I expected. It also ran 5× faster than under full noise (71 µs), more of a drop than I predicted.
