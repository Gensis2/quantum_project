# Testing what the first run could not

The last section of explanation.md, "What this run does not test", listed three gaps: how belief-matching's 71 µs per shot splits, how precise the timings are, and whether the results hold at other settings. I rebuilt `compare_decoders.py` so that one run measures all three. I have not run it.

The new script replaces the old one, but its first setting is the original run: d=3, 3 rounds, p=0.007, seed 2026, 10,000 shots. It samples the same shots, so it should report exactly the original error counts: 382 for PyMatching and 327 for belief-matching, with 74 shots where only PyMatching failed and 19 where only belief-matching failed. If those numbers differ, something other than the script has changed, such as a package version.

## 1. How belief-matching's time splits

**What the script does.** After the timed runs, it makes one more pass over the shots. On each shot it repeats `BeliefMatching.decode` from beliefmatching 0.2.0 step by step: it uses the decoder's own BP object and matrices and the same arithmetic, and times each step. It records whether BP converged on that shot, and it checks that its predictions match `decode_batch` (the line should say they differ on 0 shots).

**What it prints.** A table with one row per kind of shot:

| Row | Meaning |
|---|---|
| no detection events | the syndrome is all zeros, so BP converges at once |
| BP converged | BP found a correction that explains the syndrome, so no matching is needed |
| BP did not converge | 30 BP iterations, then a new matching graph is built and matched |

For each row the table gives the number and share of shots, the mean time per shot, the mean time in each step, and the row's share of the total time. The steps are BP, the observable flip from BP's correction (converged shots only), and three steps for non-converged shots only: computing edge weights, building the `pymatching.Matching`, and matching. The script also prints the mean number of detection events per shot and the size of the error model: detectors, BP variables, Tanner-graph edges and matching-graph edges.

**What this tests, and what I expect:**

- **"About half the shots have no detection events."** Read the share of the "no detection events" row. A rough count of fault locations gives about one detectable fault per shot at p=0.007. That puts the zero-event fraction at about e⁻¹ ≈ 37%, so I now expect 30 to 45%, a bit below my earlier "about half".
- **"Rebuilding the matching graph costs the most."** Compare the step times in the "BP did not converge" row, and read that row's share of the total time. I expect:
  - **Share of shots:** 10 to 25% of shots fail to converge, but they take more than half the time.
  - **At d=3:** building the `Matching` plus the first match costs more than the 30 BP iterations. Much of the build is fixed Python and scipy work.
  - **At d=5 and d=7:** BP's share of a non-converged shot grows, because its cost grows with the graph while part of the build cost does not.
  - **Confidence:** moderate. BP's 30 iterations could turn out to cost about as much as the build even at d=3.

**Limits:**

- **Matching includes a build step.** The "match" step includes PyMatching's search-graph build, which happens on the first decode of a new `Matching`. PyMatching's public interface does not let me time the two separately.
- **The pass adds a little time.** The timer calls add a little overhead, so the instrumented pass's mean time per shot will differ slightly from the timed `decode_batch` runs. Use `decode_batch` for the headline time and the instrumented pass for the shares.

## 2. Timing precision

**What the script does.** Each decoder is now timed `REPEATS = 5` times on all 10,000 shots. The decoders take turns: PyMatching batch, PyMatching loop, belief-matching, then repeat. That way, slow changes in machine speed affect all three alike. The script reports the median time per shot and the range over the five runs.

**What this tests.** The range shows the run-to-run spread on your machine, which the first run could not show. The original single-run timings (0.25, 2.10 and 71.25 µs) should fall inside or close to the ranges in the first block. On an idle machine I expect the spread to be under about 10%.

**Still untested: other machines.** Only running the script elsewhere addresses that. The ratio of belief-matching's time to PyMatching's is likely to carry over between machines better than the absolute times.

## 3. Other settings

The script loops over eight settings in `CONFIGS`, with rounds = d in each, and ends with a summary table. For each setting the summary gives both error rates, their ratio, the paired difference and its significance, the BP convergence rate, the share of shots with no detection events, and both median times.

**Distance (d = 3, 5, 7 at p=0.007).** This tests my claim that belief-matching's advantage grows with distance.

- **The scaling argument:** the paper reports thresholds of 0.94% for belief-matching and 0.82% for MWPM. If the logical error rate scales as (p/threshold)^((d+1)/2), then each step of 2 in distance multiplies the ratio BM/MWPM by about 0.82/0.94 ≈ 0.87.
- **Expected ratio:** starting from the measured 0.86 at d=3, I expect about 0.75 at d=5 and about 0.65 at d=7, each give or take about 0.1.
- **Expected timing:** BP convergence should fall as d grows, and belief-matching's time per shot should grow faster than the graph size, as in conclusion.md.

**Noise strength (p = 0.003, 0.005, 0.009 at d=3).** The same scaling argument gives a ratio that does not depend on p at fixed d. So I expect BM/MWPM to stay roughly between 0.8 and 0.9 across p. At p=0.003 there will be only about 50 to 100 failures, so that ratio will have wide error bars.

**Seeds (2027 and 2028 at the original setting).** These rerun the original setting on new samples.

- **Expected spread:** both error rates should land within about ±0.2% (1σ) of row 1, and the paired difference should stay near 0.55% ± 0.10%.
- **What that confirms:** the quoted error bars already describe how much the results vary from seed to seed. Beyond that, more seeds add nothing that more shots would not.

## Running it

The command and package versions are the same as before. Expect the run to take several minutes, mostly for d=7: belief-matching decodes all 10,000 shots six times per setting (five timed runs plus the instrumented pass). To run faster, lower `REPEATS` or remove rows from `CONFIGS`. I only checked that the script compiles. It reads two private attributes of the BeliefMatching object (`_bpd` and `_matrices`), which exist in beliefmatching 0.2.0 but could change in other versions.
