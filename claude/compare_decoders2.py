"""Compare belief-matching with plain minimum-weight perfect matching (PyMatching)
under Z-only noise.

Same as compare_decoders.py, except that every depolarizing channel is replaced by Z flips
on the same qubits, at that qubit's Z-flip probability under the original channel:
DEPOLARIZE1(p) -> Z_ERROR(2p/3), DEPOLARIZE2(p) -> Z_ERROR(8p/15) on each of its qubits.
Reset and measurement flips are unchanged.

Both decoders get the same detector error model and decode the same detector samples.
Written for: stim 1.16.0, pymatching 2.4.0, beliefmatching 0.2.0, ldpc 2.4.1.
"""

import time
from importlib.metadata import version

import numpy as np
import pymatching
import stim
from beliefmatching import BeliefMatching

DISTANCE = 3
ROUNDS = 3
P = 0.007
NUM_SHOTS = 10_000
MAX_BP_ITERS = 30
SEED = 2026


def z_only_noise(circuit):
    """Replace each depolarizing channel with Z_ERROR on the same qubits.

    The Z_ERROR probability is the chance that the original channel leaves a Z or Y on
    that qubit: 2p/3 for DEPOLARIZE1(p), 8p/15 for each qubit of DEPOLARIZE2(p).
    """
    out = stim.Circuit()
    for inst in circuit:
        if isinstance(inst, stim.CircuitRepeatBlock):
            out += z_only_noise(inst.body_copy()) * inst.repeat_count
        elif inst.name == "DEPOLARIZE1":
            out.append("Z_ERROR", inst.targets_copy(), 2 * inst.gate_args_copy()[0] / 3)
        elif inst.name == "DEPOLARIZE2":
            out.append(
                "Z_ERROR", inst.targets_copy(), 8 * inst.gate_args_copy()[0] / 15
            )
        else:
            out.append(inst)
    return out


def timed(fn, dets):
    """Run fn(dets); return its result and the wall-clock seconds per shot."""
    start = time.perf_counter()
    result = fn(dets)
    return result, (time.perf_counter() - start) / len(dets)


def report(name, fails, time_text):
    n = int(fails.sum())
    rate = n / NUM_SHOTS
    se = np.sqrt(rate * (1 - rate) / NUM_SHOTS)
    print(
        f"{name}: {n}/{NUM_SHOTS} logical errors, "
        f"logical error rate = {rate:.4f} +/- {se:.4f} (1 sigma, binomial), "
        f"time per shot = {time_text}"
    )


def main():
    print(
        "versions:",
        ", ".join(
            f"{pkg} {version(pkg)}"
            for pkg in ("stim", "pymatching", "beliefmatching", "ldpc")
        ),
    )

    circuit = z_only_noise(
        stim.Circuit.generated(
            "surface_code:rotated_memory_x",
            distance=DISTANCE,
            rounds=ROUNDS,
            after_clifford_depolarization=P,  # DEPOLARIZE2 after each CNOT, DEPOLARIZE1 after each 1-qubit gate
            before_round_data_depolarization=P,
            after_reset_flip_probability=P,
            before_measure_flip_probability=P,
        )
    )
    assert "DEPOLARIZE" not in str(circuit)
    # One error model for both decoders. PyMatching needs the hyperedges decomposed into edges;
    # BeliefMatching runs BP on the undecomposed hyperedges and uses the decomposition to
    # turn BP marginals into matching-graph edge weights.
    dem = circuit.detector_error_model(decompose_errors=True)

    dets, obs = circuit.compile_detector_sampler(seed=SEED).sample(
        NUM_SHOTS, separate_observables=True
    )
    dets = dets.astype(np.uint8)

    mwpm = pymatching.Matching.from_detector_error_model(dem)
    bm = BeliefMatching(dem, max_bp_iters=MAX_BP_ITERS)

    # Decoder construction is not timed. One warm-up decode each also keeps PyMatching's
    # lazy build of its search graph (done on first use) out of the timing.
    mwpm.decode(dets[0])
    bm.decode(dets[0])

    mwpm_pred, mwpm_batch_t = timed(mwpm.decode_batch, dets)
    # BeliefMatching.decode_batch is a Python loop over decode(), so time PyMatching
    # the same way too, for a like-for-like comparison.
    _, mwpm_loop_t = timed(lambda d: [mwpm.decode(s) for s in d], dets)
    bm_pred, bm_t = timed(bm.decode_batch, dets)

    mwpm_fail = np.any(mwpm_pred.astype(bool) != obs, axis=1)
    bm_fail = np.any(bm_pred != obs, axis=1)

    print(
        f"rotated surface code, X memory, d={DISTANCE}, rounds={ROUNDS}, p={P}, "
        f"Z-only noise (DEPOLARIZE1 -> Z_ERROR(2p/3), DEPOLARIZE2 -> Z_ERROR(8p/15) per qubit), "
        f"shots={NUM_SHOTS}, BP max_iter={MAX_BP_ITERS}, seed={SEED}"
    )
    report(
        "PyMatching (MWPM)",
        mwpm_fail,
        f"{mwpm_batch_t * 1e6:.2f} us (decode_batch), {mwpm_loop_t * 1e6:.2f} us (Python loop of decode)",
    )
    report(
        "BeliefMatching",
        bm_fail,
        f"{bm_t * 1e6:.2f} us (decode_batch = Python loop of decode)",
    )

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


if __name__ == "__main__":
    main()
