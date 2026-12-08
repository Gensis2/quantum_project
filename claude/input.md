I want to compare two surface-code decoders. Write one self-contained Python
script that compares belief-matching against ordinary minimum-weight perfect matching (PyMatching) on
the same surface-code samples. Make the comparison fair. You can find the belief matching repo in one dir above (../) but do not look at any other code implementations.

Setup:
- Stim's rotated surface code, X-basis memory experiment, distance 3, 3 rounds.
- Circuit-level depolarizing noise with p = 0.007: two-qubit depolarizing after
  each CNOT, single-qubit depolarizing after each single-qubit gate,
  depolarizing on data qubits before each round, and bit flips after reset and
  before measurement, all with probability p.
- 10,000 shots. Belief propagation limited to at most 30 iterations.
- Versions: stim 1.16.0, pymatching 2.4.0, beliefmatching 0.2.0, ldpc 2.4.1.

For each decoder, report the logical error rate with its statistical
uncertainty, and the decoding time per shot.

Do not run the code; I will run it and send you the output. After the code,
predict in a short paragraph which decoder will have the lower logical error
rate and why, and how their runtimes will compare and why.

Save your output prediction in a markdown file called "output.md"