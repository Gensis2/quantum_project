Here is the output of your script:
versions: stim 1.16.0, pymatching 2.4.0, beliefmatching 0.2.0, ldpc 2.4.1
rotated surface code, X memory, d=3, rounds=3, p=0.007, shots=10000, BP max_iter=30, seed=2026
PyMatching (MWPM): 382/10000 logical errors, logical error rate = 0.0382 +/- 0.0019 (1 sigma, binomial), time per shot = 0.25 us (decode_batch), 2.10 us (Python loop of decode)
BeliefMatching: 327/10000 logical errors, logical error rate = 0.0327 +/- 0.0018 (1 sigma, binomial), time per shot = 71.25 us (decode_batch = Python loop of decode)
paired: only PyMatching failed on 74 shots, only BeliefMatching failed on 19; LER(PyMatching) - LER(BeliefMatching) = 0.0055 +/- 0.0010 (1 sigma)
Explain these results. Do they match your prediction?

output to explanation.md.