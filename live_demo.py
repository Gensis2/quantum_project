from bp_project import BASE_SEED, MAX_BP_ITERS, run_point

D = 3
P = 0.007
ROUNDS = (3, 6, 9, 12)
SHOT_COUNTS = (2000, 10000)

NOISE_MODELS = (
    ("full", "Full circuit noise, including Y errors (hyperedges MWPM must split)"),
    ("z_only", "Z errors only, no Y errors (graphlike, MWPM sees the whole model)"),
)

HEADER = (
    f"{'rounds':>6} {'checks':>6} {'vars':>6} {'edges':>6} {'shots':>6}"
    f" {'MWPM fails':>13} {'BM fails':>13} {'BM/MWPM':>8} {'BP conv':>8}"
    f" {'MWPM µs':>8} {'BM µs':>8} {'time x':>7}"
)


def row(r):
    def fails(key):
        return f"{r[key + '_fails']} ({r[key + '_rate']:.2%})"

    ratio = r["bm_fails"] / r["mwpm_fails"] if r["mwpm_fails"] else float("nan")
    return (
        f"{r['rounds']:>6} {r['bp_checks']:>6} {r['bp_vars']:>6} {r['bp_edges']:>6}"
        f" {r['N']:>6} {fails('mwpm'):>13} {fails('bm'):>13} {ratio:>7.2f}x"
        f" {r['bp_converged_frac']:>8.1%} {r['mwpm_us_per_shot']:>8.1f}"
        f" {r['bm_us_per_shot']:>8.0f} {r['bm_us_per_shot'] / r['mwpm_us_per_shot']:>6.0f}x"
    )


print()
print(f"Rotated surface code, d = {D}, p = {P:.1%}, BP max {MAX_BP_ITERS} iterations")
print("Tanner graph: checks = detectors, vars = error mechanisms, edges = nonzeros")

for noise, description in NOISE_MODELS:
    print()
    print(f"=== {description} ===")
    rows = [
        run_point(noise, D, P, shots, BASE_SEED, MAX_BP_ITERS, rounds)
        for rounds in ROUNDS
        for shots in SHOT_COUNTS
    ]
    print()
    print(f"=== {description} ===")
    print(HEADER)
    for r in rows:
        print(row(r))
