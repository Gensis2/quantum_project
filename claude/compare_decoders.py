"""Compare belief-matching with plain minimum-weight perfect matching (PyMatching).

Both decoders get the same detector error model and decode the same detector samples.
For each setting in CONFIGS the script reports:
  - each decoder's logical error rate (binomial 1 sigma) and the paired difference,
  - time per shot as the median and range over REPEATS timed runs,
  - where belief-matching's time goes, from one instrumented pass that repeats
    BeliefMatching.decode step by step.
The first setting is the original run (d=3, 3 rounds, p=0.007, seed 2026), so its
error counts should match the earlier output exactly.
Written for: stim 1.16.0, pymatching 2.4.0, beliefmatching 0.2.0, ldpc 2.4.1.
"""

import time
from importlib.metadata import version

import numpy as np
import pymatching
import stim
from beliefmatching import BeliefMatching

NUM_SHOTS = 10_000
MAX_BP_ITERS = 30
REPEATS = 5
# (distance, p, seed), with rounds = distance. Rows 2-3 repeat the original setting on
# new samples, rows 4-5 change the distance, rows 6-8 change p.
CONFIGS = [
    (3, 0.007, 2026),
    (3, 0.007, 2027),
    (3, 0.007, 2028),
    (5, 0.007, 2026),
    (7, 0.007, 2026),
    (3, 0.003, 2026),
    (3, 0.005, 2026),
    (3, 0.009, 2026),
]
STEPS = ("BP", "observables", "edge weights", "build Matching", "match")


def make_circuit(distance, p):
    return stim.Circuit.generated(
        "surface_code:rotated_memory_x",
        distance=distance,
        rounds=distance,
        after_clifford_depolarization=p,  # DEPOLARIZE2 after each CNOT, DEPOLARIZE1 after each 1-qubit gate
        before_round_data_depolarization=p,
        after_reset_flip_probability=p,
        before_measure_flip_probability=p,
    )


def timed_repeats(decoders, dets):
    """Time each decoder on all shots REPEATS times, taking turns so that drift in machine
    speed affects every decoder alike. Returns each decoder's predictions and its
    seconds per shot in every run."""
    preds, times = {}, {name: [] for name in decoders}
    for _ in range(REPEATS):
        for name, decode in decoders.items():
            start = time.perf_counter()
            preds[name] = decode(dets)
            times[name].append((time.perf_counter() - start) / len(dets))
    return preds, {name: np.array(t) for name, t in times.items()}


def time_text(t):
    return (
        f"{np.median(t) * 1e6:.2f} us "
        f"(range {t.min() * 1e6:.2f} to {t.max() * 1e6:.2f} over {len(t)} runs)"
    )


def rate_text(fails):
    rate = fails.mean()
    se = np.sqrt(rate * (1 - rate) / len(fails))
    return (
        f"{int(fails.sum())}/{len(fails)} logical errors, "
        f"logical error rate = {rate:.4f} +/- {se:.4f} (1 sigma, binomial)"
    )


def instrumented_decode(bm, dets):
    """Repeat BeliefMatching.decode from beliefmatching 0.2.0 shot by shot, timing each step.

    Returns the predictions, whether BP converged on each shot, and the seconds each shot
    spent in each of STEPS.
    """
    bpd, m = bm._bpd, bm._matrices
    preds = np.zeros((len(dets), m.observables_matrix.shape[0]), dtype=bool)
    converged = np.zeros(len(dets), dtype=bool)
    steps = np.zeros((len(dets), len(STEPS)))
    clock = time.perf_counter
    for i, syndrome in enumerate(dets):
        t0 = clock()
        corr = bpd.decode(syndrome)
        t1 = clock()
        if bpd.converge:
            preds[i] = (m.observables_matrix @ corr) % 2
            converged[i] = True
            steps[i, :2] = t1 - t0, clock() - t1
            continue
        ps_h = 1 / (1 + np.exp(bpd.log_prob_ratios))
        ps_e = np.clip(m.hyperedge_to_edge_matrix @ ps_h, 1e-14, 1 - 1e-14)
        weights = -np.log(ps_e)
        t2 = clock()
        matching = pymatching.Matching.from_check_matrix(
            m.edge_check_matrix,
            weights=weights,
            faults_matrix=m.edge_observables_matrix,
            use_virtual_boundary_node=True,
        )
        t3 = clock()
        # The first decode on a new Matching also builds PyMatching's search graph.
        preds[i] = matching.decode(syndrome)
        steps[i] = t1 - t0, 0, t2 - t1, t3 - t2, clock() - t3
    return preds, converged, steps


def run(distance, p, seed):
    circuit = make_circuit(distance, p)
    # One error model for both decoders. PyMatching needs the hyperedges decomposed into edges;
    # BeliefMatching runs BP on the undecomposed hyperedges and uses the decomposition to
    # turn BP marginals into matching-graph edge weights.
    dem = circuit.detector_error_model(decompose_errors=True)

    dets, obs = circuit.compile_detector_sampler(seed=seed).sample(
        NUM_SHOTS, separate_observables=True
    )
    dets = dets.astype(np.uint8)

    mwpm = pymatching.Matching.from_detector_error_model(dem)
    bm = BeliefMatching(dem, max_bp_iters=MAX_BP_ITERS)

    # Decoder construction is not timed. One warm-up decode each also keeps PyMatching's
    # lazy build of its search graph (done on first use) out of the timing.
    mwpm.decode(dets[0])
    bm.decode(dets[0])

    preds, times = timed_repeats(
        {
            "mwpm_batch": mwpm.decode_batch,
            # BeliefMatching.decode_batch is a Python loop over decode(), so PyMatching is
            # also timed that way, for a like-for-like comparison.
            "mwpm_loop": lambda d: [mwpm.decode(s) for s in d],
            "bm": bm.decode_batch,
        },
        dets,
    )
    mwpm_fail = np.any(preds["mwpm_batch"].astype(bool) != obs, axis=1)
    bm_fail = np.any(preds["bm"] != obs, axis=1)

    m = bm._matrices
    print(
        f"\n=== d={distance}, rounds={distance}, p={p}, seed={seed}, "
        f"shots={NUM_SHOTS}, BP max_iter={MAX_BP_ITERS} ==="
    )
    print(
        f"size: {dem.num_detectors} detectors, {m.check_matrix.shape[1]} BP variables "
        f"(error mechanisms), {m.check_matrix.nnz} Tanner-graph edges, "
        f"{m.edge_check_matrix.shape[1]} matching-graph edges"
    )
    print(f"PyMatching (MWPM): {rate_text(mwpm_fail)}")
    print(f"  time per shot, decode_batch:            {time_text(times['mwpm_batch'])}")
    print(f"  time per shot, Python loop of decode:   {time_text(times['mwpm_loop'])}")
    print(f"BeliefMatching: {rate_text(bm_fail)}")
    print(f"  time per shot, decode_batch (a loop):   {time_text(times['bm'])}")

    # Same shots for both decoders, so compare them with a paired test: only shots
    # where exactly one decoder failed carry information about the difference.
    only_mwpm = int(np.sum(mwpm_fail & ~bm_fail))
    only_bm = int(np.sum(bm_fail & ~mwpm_fail))
    diff = (only_mwpm - only_bm) / NUM_SHOTS
    diff_se = (
        np.sqrt(only_mwpm + only_bm - (only_mwpm - only_bm) ** 2 / NUM_SHOTS)
        / NUM_SHOTS
    )
    print(
        f"paired: only PyMatching failed on {only_mwpm} shots, only BeliefMatching failed on {only_bm}; "
        f"LER(PyMatching) - LER(BeliefMatching) = {diff:.4f} +/- {diff_se:.4f} (1 sigma)"
    )

    bm_pred, converged, steps = instrumented_decode(bm, dets)
    num_events = dets.sum(axis=1)
    shot_time = steps.sum(axis=1)
    mismatches = int(np.any(bm_pred != preds["bm"], axis=1).sum())
    print(
        f"BeliefMatching time breakdown, from one instrumented pass "
        f"({shot_time.mean() * 1e6:.2f} us per shot; differs from decode_batch on "
        f"{mismatches} shots, expected 0). Mean detection events per shot: {num_events.mean():.2f}"
    )
    print(
        f"  {'shots':<21}{'count':>7}{'share':>8}{'us/shot':>9}"
        + "".join(f"{s:>16}" for s in STEPS)
        + f"{'% of time':>11}"
    )
    groups = {
        "no detection events": converged & (num_events == 0),
        "BP converged": converged & (num_events > 0),
        "BP did not converge": ~converged,
    }
    for label, mask in groups.items():
        n = int(mask.sum())
        mean_steps = steps[mask].mean(axis=0) * 1e6 if n else np.zeros(len(STEPS))
        print(
            f"  {label:<21}{n:>7}{n / NUM_SHOTS:>8.1%}{mean_steps.sum():>9.2f}"
            + "".join(f"{s:>16.2f}" for s in mean_steps)
            + f"{shot_time[mask].sum() / shot_time.sum():>11.1%}"
        )

    return (
        distance,
        p,
        seed,
        mwpm_fail.mean(),
        bm_fail.mean(),
        diff,
        diff / diff_se if diff_se else 0.0,
        converged.mean(),
        (num_events == 0).mean(),
        np.median(times["mwpm_batch"]) * 1e6,
        np.median(times["bm"]) * 1e6,
    )


def main():
    print(
        "versions:",
        ", ".join(
            f"{pkg} {version(pkg)}"
            for pkg in ("stim", "pymatching", "beliefmatching", "ldpc")
        ),
    )
    rows = [run(*config) for config in CONFIGS]

    print(f"\n=== summary (rounds = d, {NUM_SHOTS} shots each, median times) ===")
    print(
        f"{'d':>2} {'p':>6} {'seed':>5} {'MWPM LER':>9} {'BM LER':>9} {'BM/MWPM':>8} "
        f"{'LER diff (sigma)':>16} {'BP conv':>8} {'no events':>10} {'MWPM us':>8} {'BM us':>9}"
    )
    for d, p, seed, ler_m, ler_b, diff, z, conv, zero, t_m, t_b in rows:
        print(
            f"{d:>2} {p:>6} {seed:>5} {ler_m:>9.4f} {ler_b:>9.4f} {ler_b / ler_m:>8.2f} "
            f"{diff:>+9.4f} ({z:>4.1f}) {conv:>8.1%} {zero:>10.1%} {t_m:>8.2f} {t_b:>9.1f}"
        )


if __name__ == "__main__":
    main()
