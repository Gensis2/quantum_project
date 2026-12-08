Now change the noise model. Replace every depolarizing channel with Z errors
only, on the same qubits, at that qubit's probability of a Z flip under the
original channel: 2p/3 for single-qubit depolarizing, and 8p/15 on each qubit
for two-qubit depolarizing. Keep the reset and measurement bit flips as they
are. Everything else stays the same.

1. Before writing code: does your earlier explanation still apply? Predict
   how the two decoders' logical error rates and runtimes will compare under
   this noise model, and why.
   put this in output2.md
2. Then give me the modified script. Again, do not run it.
    make it a new script in compare_decoders2.py