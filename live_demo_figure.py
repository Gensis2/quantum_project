"""Live demo as figures: same runs as live_demo.py, plotted instead of printed.

Each figure changes one setting and holds the rest at the baseline
(full noise, d = 3, 3 rounds, p = 0.7%, 10,000 shots):
  live_noise  noise model: full vs z_only
  live_size   Tanner-graph size: 3, 6, 9, 12 rounds
  live_shots  shot count: 2,000 vs 10,000

Run:  python live_demo_figure.py   (about 70 s)
Writes PDF and PNG (200 dpi) to results/figures/.
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from bp_project import BASE_SEED, MAX_BP_ITERS, run_point

D = 3
P = 0.007
ROUNDS = (3, 6, 9, 12)
SHOT_COUNTS = (2000, 10000)
NOISE_MODELS = ("full", "z_only")
BASE = dict(noise="full", rounds=3, shots=10000)

OUT_DIR = Path(__file__).parent / "results" / "figures"
DECODERS = (("mwpm", "MWPM", "#DD8452"), ("bm", "Belief-matching", "#378CBE"))
NOISE_LABEL = {"full": "Full circuit\ndepolarizing", "z_only": "Z-only\n(graphlike)"}

plt.rcParams.update(
    {"font.size": 9, "axes.spines.top": False, "axes.spines.right": False}
)

_cache = {}


def run(noise=BASE["noise"], rounds=BASE["rounds"], shots=BASE["shots"]):
    """Run one point once; every figure that needs it reuses the result."""
    key = (noise, rounds, shots)
    if key not in _cache:
        _cache[key] = run_point(noise, D, P, shots, BASE_SEED, MAX_BP_ITERS, rounds)
    return _cache[key]


def error_bars(ax, results, labels):
    """Grouped bars of logical error rate with 95% Wilson intervals."""
    x = np.arange(len(results))
    width = 0.38
    for i, (key, name, color) in enumerate(DECODERS):
        rate = np.array([r[key + "_rate"] for r in results])
        lo = rate - np.array([r[key + "_ci_lo"] for r in results])
        hi = np.array([r[key + "_ci_hi"] for r in results]) - rate
        ax.bar(
            x + (i - 0.5) * width,
            rate * 100,
            width,
            yerr=[lo * 100, hi * 100],
            capsize=3,
            color=color,
            label=name,
        )
    ax.set_xticks(x, labels)
    ax.set_ylabel("Logical error rate (%)")


def time_bars(ax, results, labels):
    """Grouped bars of decode time per shot, log scale."""
    x = np.arange(len(results))
    width = 0.38
    for i, (key, name, color) in enumerate(DECODERS):
        us = [r[key + "_us_per_shot"] for r in results]
        bars = ax.bar(x + (i - 0.5) * width, us, width, color=color, label=name)
        ax.bar_label(bars, labels=[f"{u:.1f}" if u < 10 else f"{u:.0f}" for u in us],
                     fontsize=7, padding=1)
    ax.set_yscale("log")
    ax.set_xticks(x, labels)
    ax.set_ylabel("Decode time per shot (µs)")


def save(fig, name):
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    handles, labels = fig.axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(0.5, 1.0),
               ncol=2, frameon=False)
    for ext in ("pdf", "png"):
        fig.savefig(OUT_DIR / f"{name}.{ext}", dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote {OUT_DIR / name}.pdf/.png")


def fig_noise():
    results = [run(noise=n) for n in NOISE_MODELS]
    labels = [NOISE_LABEL[n] for n in NOISE_MODELS]
    fig, (a, b) = plt.subplots(1, 2, figsize=(7, 2.6))
    error_bars(a, results, labels)
    time_bars(b, results, labels)
    a.set_title("(a) Accuracy")
    b.set_title("(b) Decode time")
    save(fig, "live_noise")


def fig_size():
    results = [run(rounds=r) for r in ROUNDS]
    x = [r["bp_edges"] for r in results]
    labels = [f"{r['rounds']} rounds\n{r['bp_edges']} edges" for r in results]
    fig, (a, b) = plt.subplots(1, 2, figsize=(7, 2.6))
    for key, name, color in DECODERS:
        a.plot(
            x, [r[key + "_us_per_shot"] for r in results], "o-", color=color, label=name
        )
    a.set_yscale("log")
    a.set_ylabel("Decode time per shot (µs)")
    b.plot(
        x, [r["bp_converged_frac"] * 100 for r in results], "o-", color=DECODERS[1][2]
    )
    b.set_ylabel("Shots where BP converged (%)")
    b.set_ylim(0, 100)
    for ax in (a, b):
        ax.set_xticks(x, labels, fontsize=7)
        ax.set_xlabel("Tanner-graph size")
    a.set_title("(a) Decode time")
    b.set_title("(b) BP convergence")
    save(fig, "live_size")


def fig_shots():
    results = [run(shots=s) for s in SHOT_COUNTS]
    labels = [f"{s:,} shots" for s in SHOT_COUNTS]
    fig, ax = plt.subplots(figsize=(3.5, 2.6))
    error_bars(ax, results, labels)
    save(fig, "live_shots")


if __name__ == "__main__":
    print(
        f"Baseline: {BASE['noise']} noise, d = {D}, {BASE['rounds']} rounds, "
        f"p = {P:.1%}, {BASE['shots']:,} shots, BP max {MAX_BP_ITERS} iterations"
    )
    fig_noise()
    fig_size()
    fig_shots()
