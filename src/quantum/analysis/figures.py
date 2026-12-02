"""Figures for the QAOA results: depth sweep (small, medium) and scaling with N.

Usage (from the repository root, after src.quantum.qiskit.qaoa and src.quantum.qiskit.scaling):
    python -m src.quantum.analysis.figures

Reads results/quantum/<tier>/<variant>/qaoa_<mixer>_gibbs.json and results/quantum/scaling_<variant>.csv.
Writes figures/quantum/depth_sweep.png, figures/quantum/scaling.png and
results/quantum/summary_<variant>.csv (one row per tier, mixer and depth).
"""
import json
from math import comb

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from src.core.check import all_scores
from src.core.instance import DEFAULT_VARIANT, load
from src.core.paths import FIGURES, RESULTS
from src.quantum.qiskit.qaoa import shots_to_99

# reference palette, categorical slots 1-2 (validated adjacent pair); markers as secondary encoding
STYLE = {"xy": dict(color="#257de0", marker="o", label="XY-mixer QAOA (Dicke start)"),
         "x": dict(color="#f47230", marker="s", label="Penalty QAOA (X mixer)")}
BASE = dict(color="#9c9c9c", linestyle="--", linewidth=1.5)
INK, INK2 = "#1f1f1f", "#6b6b6b"


def style_axes(ax):
    for side in ["top", "right"]:
        ax.spines[side].set_visible(False)
    for side in ["left", "bottom"]:
        ax.spines[side].set_color(INK2)
    ax.tick_params(colors=INK2, labelcolor=INK)
    ax.grid(axis="y", color="#e6e6e6", linewidth=0.8)
    ax.set_axisbelow(True)


def random_mean_ratio(tier, variant):
    inst = load(tier, variant)
    _, F = all_scores(inst)
    return F.mean() / F.max()


def load_runs(variant):
    rows = []
    for tier in ["small", "medium"]:
        for mixer in ["xy", "x"]:
            path = RESULTS / "quantum" / tier / variant / f"qaoa_{mixer}_gibbs.json"
            if not path.exists():
                continue
            run = json.loads(path.read_text())
            for r in run["depths"]:
                rows.append(dict(tier=tier, n=run["n"], p=run["p"], mixer=mixer, depth=r["depth"],
                                 p_opt=r["p_opt"], p_opt_random_valid=1 / comb(run["n"], run["p"]),
                                 shots_99=shots_to_99(r["p_opt"]),
                                 shots_99_random_valid=shots_to_99(1 / comb(run["n"], run["p"])),
                                 p_feasible=r["p_feasible"], expected_ratio_feasible=r["expected_ratio_feasible"],
                                 best_ratio=r.get("best_ratio"), best_rank=r.get("best_rank"),
                                 most_likely_ratio=r["most_likely_ratio"], cx=r["gates"]["cx"],
                                 circuit_depth=r["gates"]["depth"], lam=run["lam"], objective=run["objective"],
                                 eta=run["eta"], angles=r["note"], file=str(path.relative_to(RESULTS.parent))))
    return pd.DataFrame(rows)


def depth_sweep(df, variant):
    tiers = [t for t in ["small", "medium"] if t in set(df.tier)]
    fig, axes = plt.subplots(2, len(tiers), figsize=(5.2 * len(tiers), 7.4), squeeze=False)
    for c, tier in enumerate(tiers):
        d = df[df.tier == tier]
        n, p = d.n.iloc[0], d.p.iloc[0]
        ax = axes[0, c]
        for mixer, g in d.groupby("mixer"):
            ax.plot(g.depth, g.p_opt, linewidth=2, markersize=8, markeredgecolor="white", **STYLE[mixer])
            ax.annotate(f"{g.p_opt.iloc[-1]:.3f}", (g.depth.iloc[-1], g.p_opt.iloc[-1]), xytext=(6, 0),
                        textcoords="offset points", va="center", color=INK, fontsize=9)
        ax.axhline(1 / comb(n, p), **BASE)
        ax.annotate(f"random valid set, 1/C({n},{p})", (d.depth.min(), 1 / comb(n, p)), xytext=(0, 5),
                    textcoords="offset points", color=INK2, fontsize=9)
        ax.set_yscale("log")
        ax.set_title(f"{tier} tier: N = {n}, p = {p}", color=INK, loc="left")
        ax.set_ylabel("probability of sampling the optimum" if c == 0 else "", color=INK)

        ax = axes[1, c]
        for mixer, g in d.groupby("mixer"):
            ax.plot(g.depth, g.expected_ratio_feasible, linewidth=2, markersize=8, markeredgecolor="white",
                    **STYLE[mixer])
        base = random_mean_ratio(tier, variant)
        ax.axhline(base, **BASE)
        ax.annotate("random valid set (mean)", (d.depth.min(), base), xytext=(0, 5), textcoords="offset points",
                    color=INK2, fontsize=9)
        ax.set_ylim(0.4, 1.0)
        ax.set_xlabel("QAOA depth (layers)", color=INK)
        ax.set_ylabel("expected F / F(S*) over valid samples" if c == 0 else "", color=INK)
        for a in axes[:, c]:
            a.set_xticks(sorted(d.depth.unique()))
            style_axes(a)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=2, frameon=False, labelcolor=INK)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    return fig


def scaling(sc):
    depth = sc.depth.max()
    s = sc[sc.depth == depth]
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.2))
    ax = axes[0]
    for mixer, g in s.groupby("mixer"):
        ax.plot(g.n, g.p_opt, linewidth=2, markersize=7, markeredgecolor="white", **STYLE[mixer])
    ns = np.arange(s.n.min(), s.n.max() + 1)
    ax.plot(ns, [1 / comb(int(n), int(s.p.iloc[0])) for n in ns], **BASE, label="random valid set")
    ax.set_yscale("log")
    ax.set_ylabel("probability of sampling the optimum", color=INK)
    ax = axes[1]
    for mixer, g in s.groupby("mixer"):
        ax.plot(g.n, g.expected_ratio_feasible, linewidth=2, markersize=7, markeredgecolor="white", **STYLE[mixer])
    ax.set_ylim(0.3, 1.0)
    ax.set_ylabel("expected F / F(S*) over valid samples", color=INK)
    ax = axes[2]
    for mixer, g in s.groupby("mixer"):
        ax.plot(g.n, g.p_feasible, linewidth=2, markersize=7, markeredgecolor="white", **STYLE[mixer])
    ax.set_ylim(0, 1.05)
    ax.set_ylabel("share of valid samples (exactly p open)", color=INK)
    for i, ax in enumerate(axes):
        ax.axvline(10, color="#bdbdbd", linewidth=1, linestyle=":")
        ax.annotate("angles tuned at N = 10", (10, 0.6 if i == 2 else 0), xycoords=("data", "axes fraction"),
                    xytext=(4, 6),
                    textcoords="offset points", color=INK2, fontsize=9)
        ax.set_xlabel("candidate sites N (p = 3)", color=INK)
        style_axes(ax)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=3, frameon=False, labelcolor=INK)
    fig.suptitle(f"Depth-{depth} QAOA with angles transferred from the small tier, no re-optimisation",
                 y=0.91, color=INK, fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.89))
    return fig


def main(variant=DEFAULT_VARIANT):
    out = FIGURES / "quantum"
    out.mkdir(parents=True, exist_ok=True)
    df = load_runs(variant)
    df.to_csv(RESULTS / "quantum" / f"summary_{variant}.csv", index=False)
    depth_sweep(df, variant).savefig(out / "depth_sweep.png", dpi=150)
    sc_path = RESULTS / "quantum" / f"scaling_{variant}.csv"
    if sc_path.exists():
        scaling(pd.read_csv(sc_path)).savefig(out / "scaling.png", dpi=150)
    print(f"-> {out}")


if __name__ == "__main__":
    main()
