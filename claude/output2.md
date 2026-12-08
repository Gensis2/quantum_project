# Prediction for Z-only noise (d=3, 3 rounds, p=0.007)

## What the new noise model contains

- Every `DEPOLARIZE1(p)` becomes `Z_ERROR(2p/3)` on the same qubit. That covers the flips after each single-qubit gate (H) and the flips on data qubits before each round.
- Every `DEPOLARIZE2(p)` after a CNOT becomes an independent `Z_ERROR(8p/15)` on each of the two qubits.
- Reset and measurement flips stay as they were. The ancillas get X flips. The data qubits get Z flips, because they are reset and measured in the X basis.

So the data qubits never get X or Y errors, and the only X flips anywhere are reset and measurement flips on the ancillas.

## Does my earlier explanation still apply?

Only partly.

- **The reason belief-matching won no longer applies.** Its advantage came from Y errors, which flip X-type and Z-type detectors together. Belief propagation used that link to sharpen the matching weights. With Z-only noise there are no Y errors.
  - **Z-type detectors:** these now fire only on reset or measurement flips of the Z-type ancillas. Those flips never reach a data qubit, so they never touch the X-type detectors or the logical observable.
  - **X-type detectors:** Z errors, whether on data qubits or on Z-type ancillas that spread to data qubits through later CNOTs, flip only X-type detectors. From the CNOT order, I expect each such fault to flip at most two of them.
  - **Result:** the error model should contain no hyperedges, so belief propagation has no correlation to exploit. The beliefmatching README says the same: belief-matching beats MWPM when hyperedge errors are present.
- **The shared failures and the paired test still apply.** Both decoders should still fail on mostly the same shots, and the paired difference is still the right way to compare them.
- **The runtime explanation still applies.** The code paths are the same: a Python loop, belief propagation on every shot, and a rebuilt matching graph on every shot where belief propagation does not converge. Only the sizes change.

## Prediction

| | Original noise (measured) | Z-only noise (predicted) |
|---|---|---|
| PyMatching error rate | 3.82% | about 5.5% (range 4.5 to 7%) |
| Belief-matching error rate | 3.27% | equal to PyMatching within error |
| Paired difference | 0.55% ± 0.10% (5.7σ) | within about 2σ of zero; only tens of shots where just one decoder fails, split roughly evenly |
| PyMatching, `decode_batch` | 0.25 µs | about 0.15 to 0.25 µs |
| PyMatching, Python loop | 2.10 µs | about 2 µs |
| Belief-matching | 71 µs | about 35 to 60 µs, still 150 to 300× slower than batch PyMatching |

### Why both error rates should rise

Each qubit keeps the same probability of a Z flip, but the correlation between the two qubits of a CNOT is gone.

- **Before:** under `DEPOLARIZE2(p)`, the chance that at least one of the two qubits gets a Z flip is 12p/15. In 4p/15 of that, both qubits get one together, and that pair acts like a single Z flip at a slightly different time.
- **Now:** with independent `Z_ERROR(8p/15)` on each qubit, the chance of at least one flip is about 16p/15. That is a third more single-fault probability at every CNOT.
- **Per round:** adding up every fault that can flip an X-type detector, I get roughly 34p of fault probability per round before and 40p now, about 19% more.
- **Effect on the error rate:** at d=3, a logical error needs two faults, so the rate grows roughly with the square of that: 1.19² ≈ 1.4×, or about 5.3%. Close to threshold the rate can grow faster than the square, which is why my range reaches 7%.

### Why the two decoders should tie

Without hyperedges, belief propagation can only reweight a graph that PyMatching already weights correctly from the same error model. On a d=3 graph that is a small effect, and it can go either way:

- Belief propagation gives only approximate probabilities on a graph with many short loops.
- When belief propagation converges, the package returns its correction without matching, and that correction can be in the wrong logical class.

So I expect a statistical tie, within a few percent relative in either direction.

One caveat: some Z faults might flip three or more X-type detectors, though I don't expect that from the CNOT order. If they do, belief-matching could keep a small edge.

### Why runtimes should change little

- **Fewer detection events:** the Z-type detectors now fire only on ancilla reset and measurement flips. X-type detection events rise by about 20% and Z-type events fall by about 75%, so a shot has roughly 30% fewer detection events overall.
- **PyMatching:** batch time follows the number of detection events, so it should get slightly faster. The Python-loop time is mostly call overhead and should barely change.
- **Belief-matching:** the error model has noticeably fewer error mechanisms, with no Y hyperedges and no X errors on data qubits. That makes each belief-propagation iteration cheaper and the rebuilt matching graph smaller. More shots also have no detection events and return after one iteration. The fixed per-shot cost of the Python loop, belief propagation, and rebuilding still dominates, so belief-matching stays about two orders of magnitude slower than batch PyMatching.
