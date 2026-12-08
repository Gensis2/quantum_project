# Belief-matching vs. PyMatching: results explained

Setup: rotated surface code, X-basis memory, d=3, 3 rounds, circuit-level depolarizing noise p=0.007, 10,000 shots (seed 2026), BP limited to 30 iterations. Versions: stim 1.16.0, pymatching 2.4.0, beliefmatching 0.2.0, ldpc 2.4.1. Both decoders used the same detector error model and decoded the same shots.

## Results

| Decoder | Logical errors | Logical error rate (±1σ) | Time per shot |
|---|---|---|---|
| PyMatching (MWPM) | 382 / 10,000 | 3.82% ± 0.19% | 0.25 µs (`decode_batch`), 2.10 µs (Python loop of `decode`) |
| BeliefMatching | 327 / 10,000 | 3.27% ± 0.18% | 71.25 µs |

Comparing the two decoders shot by shot:

| | BeliefMatching correct | BeliefMatching failed |
|---|---|---|
| **PyMatching correct** | 9,599 | 19 |
| **PyMatching failed** | 74 | 308 |

- **Accuracy:** belief-matching makes 55 fewer logical errors. That is 0.55 percentage points absolute, or a 14.4% ± 2.5% relative reduction (PyMatching's rate is 1.17× belief-matching's).
- **Significance:** the paired difference is 0.55% ± 0.10%, which is 5.7σ. A sign test on the 93 shots where exactly one decoder failed gives p ≈ 8 × 10⁻⁹ (two-sided).
- **Speed:** belief-matching is about 285× slower than PyMatching's batch decode, and about 34× slower when both are called one shot at a time from Python.

## Did the results match my prediction?

Mostly. I got the direction of both effects right, and belief-matching's error rate and runtime came out inside my predicted ranges. I overestimated PyMatching's error rate slightly and its runtime by a lot.

| Quantity | Predicted | Measured | Verdict |
|---|---|---|---|
| Decoder with the lower error rate | belief-matching | belief-matching | Correct |
| PyMatching error rate | 4-5% | 3.82% ± 0.19% | Slightly low: just under the range, about 1σ from 4% |
| Belief-matching error rate | ~3-4% | 3.27% ± 0.18% | Inside the range |
| Relative reduction | 15-30% | 14.4% ± 2.5% | At the bottom of the range, within error |
| Error bar for each decoder | ~±0.2% | ±0.19%, ±0.18% | Correct |
| Significance of the paired difference | 2-5σ | 5.7σ | Slightly stronger than predicted |
| PyMatching, `decode_batch` | ~1 µs | 0.25 µs | 4× faster than predicted |
| PyMatching, Python loop | 5-15 µs | 2.10 µs | 2.4-7× faster than predicted |
| Belief-matching | 50-300 µs | 71.25 µs | Inside the range, at the low end |
| Belief-matching slowdown vs. batch PyMatching | ~100× | ~285× | Larger, because PyMatching was faster than I expected |

## Why belief-matching has the lower error rate

The logical observable of an X-basis memory is flipped by Z errors on the data qubits, and those Z errors are detected by the X-type stabilizers. Depolarizing noise also produces Y errors (Y = XZ). A Y error flips X-type detectors through its Z part and Z-type detectors through its X part. From round 2 onward, stim's circuit has Z-type detectors as well.

PyMatching needs a graph in which every error touches at most two detectors. Stim therefore splits each such error into an X-type edge and a Z-type edge, and PyMatching treats the two as independent, each with a fixed weight. As a result, the matching graph splits into an X-type part and a Z-type part, and only the X-type part can flip the observable. So PyMatching's logical decision ignores what the Z-type detectors saw.

Belief-matching first runs belief propagation (BP) on the full error model, in which a Y error is a single error that touches both kinds of detector. Suppose a Z-type detection event shows up next to a pair of X-type detection events. BP then raises the probability that a Y error happened there. That lowers the weight of the matching edge for the Y error's Z part, so the matching prefers it. In effect, the Z-type detectors help decode the Z errors.

The gain at d=3 is real but modest (1.17×). One reason is that p=0.007 is not far below threshold for either decoder. The paper reports thresholds of 0.94% for belief-matching and 0.82% for MWPM, so p=0.007 is about 85% of MWPM's threshold. Close to threshold, a larger distance suppresses errors only weakly, and a decoder's extra accuracy has less room to show. Because belief-matching has the higher threshold, its advantage should grow with distance at this p. This run tests d=3 only, so it does not check that.

## What the shot-by-shot table shows

- **Most failures happen for both decoders.** 308 of PyMatching's 382 failures (81%) also fail under belief-matching. At d=3, two faults are enough to cause a logical error. Many of these syndromes are probably explained best by an error in the wrong logical class, and no decoder can fix that.
- **The paired test is sharper.** Because both decoders share most of their failures, the paired uncertainty (0.10%) is 2.7× smaller than the uncertainty from treating the two rates as independent (0.26%, which would give only 2.1σ). Decoding the same shots is what makes the 0.55% gap clearly significant with only 10,000 shots.
- **Belief-matching is not better on every shot.** It fixes 74 of PyMatching's failures but fails on 19 shots that PyMatching gets right. This run does not show why. Three possible causes:
  - BP gives only approximate probabilities on this error model, which has many short loops.
  - When BP finds a correction that matches the syndrome, BeliefMatching returns that correction directly and skips matching. That correction can be in the wrong logical class.
  - When BP does not converge within 30 iterations, its probabilities may still be oscillating.

## Why belief-matching is slower

- **PyMatching:** at d=3 with 3 rounds there are only 24 detectors and few detection events per shot. PyMatching's run time grows with the number of detection events, so each shot takes a fraction of a microsecond in its compiled code (0.25 µs). Calling `decode` once per shot from Python adds about 1.85 µs per call, which gives 2.10 µs.
- **Belief-matching:** `decode_batch` is a Python loop over `decode`, so it pays the same ~2 µs per call. That leaves about 69 µs per shot of actual work: up to 30 BP iterations over every error in the model, a few numpy/scipy operations, and, on shots where BP does not converge, building a new `pymatching.Matching` from a check matrix before matching. The 34× gap against the per-shot PyMatching loop shows that this work, not Python call overhead, dominates.
- **The package, not the method, is slow.** The beliefmatching README says this implementation is over 100× slower than PyMatching because it is not optimized, and that belief-matching has the same worst-case complexity as MWPM. I predicted ~100× and measured ~285×, mainly because PyMatching was faster than I expected.

## What this run does not test

- **How the 71 µs splits.** The script does not record how many shots BP converged on, or how long each kind of shot took. So it cannot test my claim that rebuilding the matching graph costs the most, or that about half the shots have no detection events. Counting `bm._bpd.converge` after each `bm.decode`, and timing each kind of shot, would test both.
- **Timing precision.** Each timing comes from a single run on one machine, with no repeats, so treat it as accurate to within tens of percent. Batch PyMatching times in particular depend on the CPU.
- **Other settings.** The results cover one distance, one noise strength and one seed. The error-rate difference is well resolved (5.7σ), but how it changes with d and p was not measured.
