"""Plot the belief-matching vs MWPM comparison in results/bp_comparison.csv.

Run:  python plot_results.py
Writes fig1..fig7 as PDF and PNG (200 dpi) to results/figures/.
"""

import csv
import math
import os

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator

HERE = os.path.dirname(os.path.abspath(__file__))
CSV_PATH = os.path.join(HERE, "results", "bp_comparison.csv")
OUT_DIR = os.path.join(HERE, "results", "figures")

# Ordered palette: k-color figures use the first k entries; single-color figures use blue.
PALETTE = [
    "#378CBE",
    "#DD8452",
    "#55A868",
    "#C44E52",
    "#8172B3",
    "#CCA43B",
]  # blue, matte orange, matte green, red, purple, gold
DECODER_COLOR = {"mwpm": PALETTE[1], "bm": PALETTE[0]}
DECODER_LABEL = {"mwpm": "MWPM", "bm": "Belief-matching"}
NOISES = ["full", "data_meas", "z_only"]
NOISE_COLOR = dict(zip(NOISES, PALETTE[:3]))
NOISE_LABEL = {
    "full": "Full circuit depolarizing",
    "data_meas": "Data depolarizing + meas. flips",
    "z_only": "Z-only (graphlike)",
}
DISTANCES = [3, 5]
D_STYLE = {3: dict(linestyle="-", marker="o"), 5: dict(linestyle="--", marker="s")}
P_LABEL = "Physical error rate p (per operation)"
RUNTIME_NOTE = "one run of the unoptimized reference code"

plt.rcParams.update(
    {"font.size": 10, "axes.spines.top": False, "axes.spines.right": False}
)


def read_rows(path):
    """Read the CSV into a list of dicts with numeric fields converted."""
    rows = []
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            row = {k: (v if k == "noise" else float(v)) for k, v in r.items()}
            row["d"] = int(row["d"])
            rows.append(row)
    return rows


def select(rows, noise, d):
    """Rows for one noise model and distance, sorted by p."""
    return sorted(
        (r for r in rows if r["noise"] == noise and r["d"] == d), key=lambda r: r["p"]
    )


def wilson(k, n, z=1.96):
    """Wilson score 95% interval for k successes out of n."""
    phat = k / n
    denom = 1 + z**2 / n
    center = (phat + z**2 / (2 * n)) / denom
    half = z * math.sqrt(phat * (1 - phat) / n + z**2 / (4 * n**2)) / denom
    return center - half, center + half


def d_legend_handles():
    """Gray legend entries explaining the d=3 / d=5 line styles."""
    return [
        Line2D([], [], color="gray", label=f"d = {d}", **D_STYLE[d]) for d in DISTANCES
    ]


def color_handles(colors, labels, keys):
    return [Line2D([], [], color=colors[k], lw=2, label=labels[k]) for k in keys]


def save(fig, name):
    for ext in ("pdf", "png"):
        fig.savefig(
            os.path.join(OUT_DIR, f"{name}.{ext}"), dpi=200, bbox_inches="tight"
        )
    plt.close(fig)


def fig1_error_rate(rows):
    fig, axes = plt.subplots(1, 3, figsize=(12, 4), sharey=True)
    for ax, noise in zip(axes, NOISES):
        for d in DISTANCES:
            sel = select(rows, noise, d)
            for dec in ("mwpm", "bm"):
                color = DECODER_COLOR[dec]
                ok = [r for r in sel if r[f"{dec}_fails"] > 0]
                zero = [r for r in sel if r[f"{dec}_fails"] == 0]
                ax.errorbar(
                    [r["p"] for r in ok],
                    [r[f"{dec}_rate"] for r in ok],
                    yerr=[
                        [r[f"{dec}_rate"] - r[f"{dec}_ci_lo"] for r in ok],
                        [r[f"{dec}_ci_hi"] - r[f"{dec}_rate"] for r in ok],
                    ],
                    color=color,
                    ms=5,
                    capsize=2,
                    **D_STYLE[d],
                )
                # Zero failures: plot the Wilson upper bound as a hollow down-triangle.
                ax.plot(
                    [r["p"] for r in zero],
                    [r[f"{dec}_ci_hi"] for r in zero],
                    "v",
                    ms=8,
                    mfc="none",
                    mec=color,
                    ls="none",
                )
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_title(NOISE_LABEL[noise])
        ax.set_xlabel(P_LABEL)
    axes[0].set_ylabel("Logical error rate (per shot)")
    handles = (
        color_handles(DECODER_COLOR, DECODER_LABEL, ["mwpm", "bm"]) + d_legend_handles()
    )
    handles.append(
        Line2D(
            [],
            [],
            marker="v",
            mfc="none",
            mec="gray",
            ls="none",
            ms=8,
            label="0 failures: Wilson 95% upper bound",
        )
    )
    fig.legend(
        handles=handles,
        loc="lower center",
        ncol=5,
        frameon=False,
        bbox_to_anchor=(0.5, -0.08),
    )
    fig.text(
        0.5,
        -0.13,
        "Error bars: Wilson 95% CI, N = 10,000 shots per point",
        ha="center",
        fontsize=8,
        color="gray",
    )
    fig.suptitle("Logical error rate", y=1.04)
    save(fig, "fig1_error_rate")


def fig2_ratio(rows):
    fig, ax = plt.subplots(figsize=(7, 4.5))
    for noise in NOISES:
        color = NOISE_COLOR[noise]
        for d in DISTANCES:
            sel = [r for r in select(rows, noise, d) if r["mwpm_fails"] > 0]
            ps = [r["p"] for r in sel]
            ratio = [r["bm_rate"] / r["mwpm_rate"] for r in sel]
            ax.plot(ps, ratio, color=color, ls=D_STYLE[d]["linestyle"])
            for p, y, r in zip(ps, ratio, sel):
                fill = color if r["mcnemar_p"] < 0.05 else "white"
                ax.plot(p, y, marker=D_STYLE[d]["marker"], color=color, mfc=fill, ms=6)
    ax.axhline(1, color="black", lw=0.8, ls=":")
    ax.set_xlabel(P_LABEL)
    ax.set_ylabel("BM / MWPM logical error rate (ratio)")
    ax.set_title("Belief-matching relative to MWPM")
    handles = (
        color_handles(NOISE_COLOR, NOISE_LABEL, NOISES)
        + d_legend_handles()
        + [
            Line2D(
                [],
                [],
                marker="o",
                color="gray",
                mfc="gray",
                ls="none",
                label="McNemar p < 0.05",
            ),
            Line2D(
                [],
                [],
                marker="o",
                color="gray",
                mfc="white",
                ls="none",
                label="McNemar p ≥ 0.05",
            ),
        ]
    )
    ax.legend(
        handles=handles, loc="upper left", bbox_to_anchor=(1.01, 1), frameon=False
    )
    ax.text(
        1.01,
        0.02,
        "Below 1: belief-matching\nhas fewer logical errors",
        transform=ax.transAxes,
        fontsize=8,
        color="gray",
    )
    save(fig, "fig2_ratio")


def fig3_disagreements(rows):
    fig, axes = plt.subplots(1, 3, figsize=(12, 4), sharey=True)
    for ax, noise in zip(axes, NOISES):
        for d in DISTANCES:
            sel = [
                r
                for r in select(rows, noise, d)
                if r["only_mwpm_fail"] + r["only_bm_fail"] > 0
            ]
            ps, share, lo, hi = [], [], [], []
            for r in sel:
                k, n = r["only_mwpm_fail"], r["only_mwpm_fail"] + r["only_bm_fail"]
                a, b = wilson(k, n)
                ps.append(r["p"])
                share.append(k / n)
                lo.append(k / n - a)
                hi.append(b - k / n)
            ax.errorbar(
                ps,
                share,
                yerr=[lo, hi],
                color=PALETTE[0],
                ms=5,
                capsize=2,
                alpha=1.0 if d == 3 else 0.55,
                **D_STYLE[d],
            )
        ax.axhline(0.5, color="gray", lw=0.8, ls=":")
        ax.set_ylim(0, 1.05)
        ax.set_title(NOISE_LABEL[noise])
        ax.set_xlabel(P_LABEL)
    axes[0].set_ylabel("Share of disagreements won by BM")
    handles = [
        Line2D(
            [],
            [],
            color=PALETTE[0],
            alpha=1.0 if d == 3 else 0.55,
            label=f"d = {d}",
            **D_STYLE[d],
        )
        for d in DISTANCES
    ]
    handles.append(
        Line2D([], [], color="gray", lw=0.8, ls=":", label="0.5 = no difference")
    )
    fig.legend(
        handles=handles,
        loc="lower center",
        ncol=3,
        frameon=False,
        bbox_to_anchor=(0.5, -0.08),
    )
    fig.text(
        0.5,
        -0.13,
        "Won by BM = shots only MWPM failed / shots exactly one decoder failed."
        " Error bars: Wilson 95% CI",
        ha="center",
        fontsize=8,
        color="gray",
    )
    fig.suptitle("Shots where the decoders disagree", y=1.04)
    save(fig, "fig3_disagreements")


def fig4_hyperedges(rows):
    fig, ax = plt.subplots(figsize=(7, 4.5))
    for noise in NOISES:
        for d in DISTANCES:
            sel = [r for r in select(rows, noise, d) if r["mwpm_fails"] > 0]
            ax.plot(
                [r["num_hyperedges"] / r["num_errors"] for r in sel],
                [1 - r["bm_rate"] / r["mwpm_rate"] for r in sel],
                ls="none",
                marker=D_STYLE[d]["marker"],
                color=NOISE_COLOR[noise],
                ms=6,
                alpha=0.8,
            )
    ax.axhline(0, color="black", lw=0.8, ls=":")
    ax.set_xlabel("Hyperedge share of error mechanisms (hyperedges / errors)")
    ax.set_ylabel("Relative reduction, 1 − BM/MWPM")
    ax.set_title("Belief-matching gain vs hyperedge share")
    handles = color_handles(NOISE_COLOR, NOISE_LABEL, NOISES) + [
        Line2D(
            [],
            [],
            marker=D_STYLE[d]["marker"],
            color="gray",
            ls="none",
            label=f"d = {d}",
        )
        for d in DISTANCES
    ]
    ax.legend(
        handles=handles, loc="upper left", bbox_to_anchor=(1.01, 1), frameon=False
    )
    ax.text(
        1.01,
        0.02,
        "One point per p (0.004 to 0.010)",
        transform=ax.transAxes,
        fontsize=8,
        color="gray",
    )
    save(fig, "fig4_hyperedges")


def fig5_bp_convergence(rows):
    fig, ax = plt.subplots(figsize=(7, 4.5))
    for noise in NOISES:
        for d in DISTANCES:
            sel = select(rows, noise, d)
            ax.plot(
                [r["p"] for r in sel],
                [r["bp_converged_frac"] for r in sel],
                color=NOISE_COLOR[noise],
                ms=5,
                **D_STYLE[d],
            )
    ax.set_ylim(0, 1.02)
    ax.set_xlabel(P_LABEL)
    ax.set_ylabel("Shots where BP converged (fraction)")
    ax.set_title("BP convergence")
    handles = color_handles(NOISE_COLOR, NOISE_LABEL, NOISES) + d_legend_handles()
    ax.legend(
        handles=handles, loc="upper left", bbox_to_anchor=(1.01, 1), frameon=False
    )
    save(fig, "fig5_bp_convergence")


def fig6_runtime(rows):
    fig, axes = plt.subplots(1, 3, figsize=(12, 4), sharey=True)
    for ax, noise in zip(axes, NOISES):
        for d in DISTANCES:
            sel = select(rows, noise, d)
            for dec in ("mwpm", "bm"):
                ax.plot(
                    [r["p"] for r in sel],
                    [r[f"{dec}_us_per_shot"] for r in sel],
                    color=DECODER_COLOR[dec],
                    ms=5,
                    **D_STYLE[d],
                )
        ax.set_yscale("log")
        ax.set_title(NOISE_LABEL[noise])
        ax.set_xlabel(P_LABEL)
    axes[0].set_ylabel("Decode time per shot\n(µs, this implementation)")
    handles = (
        color_handles(DECODER_COLOR, DECODER_LABEL, ["mwpm", "bm"]) + d_legend_handles()
    )
    fig.legend(
        handles=handles,
        loc="lower center",
        ncol=4,
        frameon=False,
        bbox_to_anchor=(0.5, -0.08),
    )
    fig.text(
        0.5,
        -0.13,
        f"Wall-clock time, {RUNTIME_NOTE}",
        ha="center",
        fontsize=8,
        color="gray",
    )
    fig.suptitle("Decoding runtime", y=1.04)
    save(fig, "fig6_runtime")


def fig7_runtime_vs_convergence(rows):
    fig, axes = plt.subplots(1, 2, figsize=(10, 4))
    for ax, d in zip(axes, DISTANCES):
        for noise in NOISES:
            sel = select(rows, noise, d)
            ax.plot(
                [1 - r["bp_converged_frac"] for r in sel],
                [r["bm_us_per_shot"] for r in sel],
                color=NOISE_COLOR[noise],
                ms=5,
                **D_STYLE[d],
            )
        ax.set_ylim(bottom=0)
        ax.set_xlim(left=0)
        ax.xaxis.set_major_locator(MaxNLocator(5))
        ax.set_title(f"d = {d}")
        ax.set_xlabel("Shots where BP did not converge (fraction)")
    axes[0].set_ylabel("BM decode time per shot\n(µs, this implementation)")
    handles = color_handles(NOISE_COLOR, NOISE_LABEL, NOISES)
    fig.legend(
        handles=handles,
        loc="lower center",
        ncol=3,
        frameon=False,
        bbox_to_anchor=(0.5, -0.08),
    )
    fig.text(
        0.5,
        -0.13,
        f"One point per p; {RUNTIME_NOTE}",
        ha="center",
        fontsize=8,
        color="gray",
    )
    fig.suptitle("Belief-matching runtime vs BP non-convergence", y=1.04)
    save(fig, "fig7_runtime_vs_convergence")


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    rows = read_rows(CSV_PATH)
    fig1_error_rate(rows)
    fig2_ratio(rows)
    fig3_disagreements(rows)
    fig4_hyperedges(rows)
    fig5_bp_convergence(rows)
    fig6_runtime(rows)
    fig7_runtime_vs_convergence(rows)


if __name__ == "__main__":
    main()
