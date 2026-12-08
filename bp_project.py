import argparse
import csv
import math
import time
from pathlib import Path

import numpy as np
import pymatching
import scipy.stats
import stim
from beliefmatching import BeliefMatching

# Matches the paper (Higgott et al. 2023, Appendix A, m_iter = 30).
# Fixed across the whole grid, not tuned per point.
MAX_BP_ITERS = 30
NOISE_MODELS = ["full", "data_meas", "z_only"]
DISTANCES = [3, 5]
PS = [0.004, 0.005, 0.006, 0.007, 0.008, 0.009, 0.010]
N = 10_000
BASE_SEED = 1234
RESULTS_DIR = Path(__file__).parent / "results"
COLUMNS = [
    "noise",
    "d",
    "rounds",
    "p",
    "N",
    "seed",
    "max_bp_iters",
    "num_errors",
    "num_hyperedges",
    "bp_checks",
    "bp_vars",
    "bp_edges",
    "mwpm_fails",
    "mwpm_rate",
    "mwpm_ci_lo",
    "mwpm_ci_hi",
    "bm_fails",
    "bm_rate",
    "bm_ci_lo",
    "bm_ci_hi",
    "only_mwpm_fail",
    "only_bm_fail",
    "mcnemar_p",
    "bp_converged_frac",
    "mwpm_us_per_shot",
    "bm_us_per_shot",
]

t0 = time.perf_counter()


def log(msg):
    print(f"[{time.perf_counter() - t0:7.2f}s] {msg}", flush=True)


def build_circuit(noise, d, p, rounds=None):
    """Rotated surface code X-memory experiment under one noise model.

    rounds defaults to d.
    """
    if rounds is None:
        rounds = d
    if noise == "data_meas":
        return stim.Circuit.generated(
            "surface_code:rotated_memory_x",
            rounds=rounds,
            distance=d,
            before_round_data_depolarization=p,
            before_measure_flip_probability=p,
        )
    circuit = stim.Circuit.generated(
        "surface_code:rotated_memory_x",
        rounds=rounds,
        distance=d,
        after_clifford_depolarization=p,
        before_round_data_depolarization=p,
        before_measure_flip_probability=p,
        after_reset_flip_probability=p,
    )
    if noise == "full":
        return circuit
    # "z_only" is a custom adaptation, not from the paper: each depolarizing
    # channel becomes a Z error on the same qubits with that qubit's Z-flip
    # probability under the full model (Y or Z: 2q/3 for DEPOLARIZE1, 8q/15 for
    # DEPOLARIZE2). It drops the X/Y components and the two-qubit correlation,
    # so the error model is graphlike (no hyperedges).
    z_only = stim.Circuit()
    for inst in circuit.flattened():
        if inst.name == "DEPOLARIZE1":
            q = inst.gate_args_copy()[0]
            z_only.append("Z_ERROR", inst.targets_copy(), 2 * q / 3)
        elif inst.name == "DEPOLARIZE2":
            q = inst.gate_args_copy()[0]
            z_only.append("Z_ERROR", inst.targets_copy(), 8 * q / 15)
        else:
            z_only.append(inst)
    return z_only


def count_errors(dem):
    """Return (total error instructions, those with a separator, i.e. hyperedges)."""
    errors = [inst for inst in dem.flattened() if inst.type == "error"]
    hyper = sum(any(t.is_separator() for t in e.targets_copy()) for e in errors)
    return len(errors), hyper


def wilson_ci(k, n, z=1.959964):
    """95% Wilson score interval for k successes out of n trials."""
    phat = k / n
    denom = 1 + z**2 / n
    center = (phat + z**2 / (2 * n)) / denom
    half = z * math.sqrt(phat * (1 - phat) / n + z**2 / (4 * n**2)) / denom
    return center - half, center + half


def run_point(noise, d, p, N, seed, max_bp_iters, rounds=None):
    if rounds is None:
        rounds = d
    log(f"Point noise={noise} d={d} rounds={rounds} p={p} N={N} seed={seed}")
    circuit = build_circuit(noise, d, p, rounds)
    dem = circuit.detector_error_model(decompose_errors=True)
    num_errors, num_hyperedges = count_errors(dem)
    log(f"  Error model: {num_errors} errors, {num_hyperedges} hyperedges")

    # Both decoders decode exactly these shots.
    dets, obs = circuit.compile_detector_sampler(seed=seed).sample(
        N, separate_observables=True
    )
    log("  Sampling done")

    # Timings cover the decode calls only, not sampling or decoder setup. They
    # measure this implementation, not the algorithm's complexity.
    mwpm = pymatching.Matching.from_detector_error_model(dem)
    start = time.perf_counter()
    pred_m = mwpm.decode_batch(dets)
    mwpm_time = time.perf_counter() - start
    log("  MWPM done")

    # Shot-by-shot decode is what bm.decode_batch does internally; we loop
    # ourselves to read whether BP alone converged on each shot.
    bm = BeliefMatching(dem, max_bp_iters=max_bp_iters)
    # The Tanner graph BP runs on: one check per detector, one variable per
    # distinct error mechanism (BeliefMatching merges ones with the same detectors).
    pcm = bm._matrices.check_matrix  # _matrices is a private attribute
    pred_b = np.zeros_like(obs)
    converged = 0
    checkpoints = {N * k // 4 for k in (1, 2, 3, 4)}
    start = time.perf_counter()
    for i in range(N):
        pred_b[i] = bm.decode(dets[i])
        converged += bool(bm._bpd.converge)  # _bpd is a private attribute
        if i + 1 in checkpoints:
            log(f"  Belief-matching: {i + 1}/{N} shots")
    bm_time = time.perf_counter() - start

    fail_m = np.any(pred_m != obs, axis=1)
    fail_b = np.any(pred_b != obs, axis=1)
    mwpm_fails = int(fail_m.sum())
    bm_fails = int(fail_b.sum())
    only_m = int(np.sum(fail_m & ~fail_b))
    only_b = int(np.sum(~fail_m & fail_b))
    # Exact McNemar test: under "no difference", each disagreement is a fair coin.
    mcnemar_p = (
        scipy.stats.binomtest(only_b, only_m + only_b, 0.5).pvalue
        if only_m + only_b > 0
        else float("nan")
    )
    log(
        f"  Result: MWPM {mwpm_fails}/{N}, BM {bm_fails}/{N}, "
        f"only MWPM failed {only_m}, only BM failed {only_b}"
    )

    mwpm_lo, mwpm_hi = wilson_ci(mwpm_fails, N)
    bm_lo, bm_hi = wilson_ci(bm_fails, N)
    return {
        "noise": noise,
        "d": d,
        "rounds": rounds,
        "p": p,
        "N": N,
        "seed": seed,
        "max_bp_iters": max_bp_iters,
        "num_errors": num_errors,
        "num_hyperedges": num_hyperedges,
        "bp_checks": pcm.shape[0],
        "bp_vars": pcm.shape[1],
        "bp_edges": pcm.nnz,
        "mwpm_fails": mwpm_fails,
        "mwpm_rate": mwpm_fails / N,
        "mwpm_ci_lo": mwpm_lo,
        "mwpm_ci_hi": mwpm_hi,
        "bm_fails": bm_fails,
        "bm_rate": bm_fails / N,
        "bm_ci_lo": bm_lo,
        "bm_ci_hi": bm_hi,
        "only_mwpm_fail": only_m,
        "only_bm_fail": only_b,
        "mcnemar_p": mcnemar_p,
        "bp_converged_frac": converged / N,
        "mwpm_us_per_shot": mwpm_time / N * 1e6,
        "bm_us_per_shot": bm_time / N * 1e6,
    }


def print_summary(rows):
    print(
        f"{'noise':<10}{'d':>3}{'p':>7}{'MWPM':>9}{'BM':>9}"
        f"{'onlyM':>7}{'onlyB':>7}{'McNemar p':>11}{'BPconv':>8}"
        f"{'MWPM us':>9}{'BM us':>9}"
    )
    for r in rows:
        print(
            f"{r['noise']:<10}{r['d']:>3}{r['p']:>7.3f}"
            f"{r['mwpm_rate']:>9.4f}{r['bm_rate']:>9.4f}"
            f"{r['only_mwpm_fail']:>7}{r['only_bm_fail']:>7}"
            f"{r['mcnemar_p']:>11.2e}{r['bp_converged_frac']:>8.3f}"
            f"{r['mwpm_us_per_shot']:>9.1f}{r['bm_us_per_shot']:>9.1f}"
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--quick",
        action="store_true",
        help="only d=5, p=0.007, N=2000 for each noise model",
    )
    args = parser.parse_args()

    if args.quick:
        points = [(noise, 5, 0.007) for noise in NOISE_MODELS]
        shots = 2000
        out_path = RESULTS_DIR / "bp_comparison_quick.csv"
    else:
        points = [
            (noise, d, p) for noise in NOISE_MODELS for d in DISTANCES for p in PS
        ]
        shots = N
        out_path = RESULTS_DIR / "bp_comparison.csv"

    rows = [
        run_point(noise, d, p, shots, BASE_SEED + i, MAX_BP_ITERS)
        for i, (noise, d, p) in enumerate(points)
    ]

    RESULTS_DIR.mkdir(exist_ok=True)
    with open(out_path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=COLUMNS)
        writer.writeheader()
        writer.writerows(rows)
    log(f"Wrote {len(rows)} rows to {out_path}")
    print_summary(rows)
