"""BF-DCQO on the coverage vs delivery-route trade-off: what the quantum runs picked, on the exact front.

Usage (from the repository root, after src.classical.tradeoff and the BF-DCQO runs
`python -m src.quantum.qiskit.bfdcqo --tier small medium` and `--beta <b>`):
    python -m src.quantum.analysis.tradeoff_figure

Reads results/classical/tradeoff_<tier>.csv (every set: true objective F and exact route km, Pareto flag)
and results/quantum/<tier>/<variant>/bfdcqo[_beta<b>].json. For each BF-DCQO run it marks the run's
answer: the lowest-energy set sampled up to its stopping round (the bias field repeats), which needs no
knowledge of the optimum. It is compared with the run's target, the exact QUBO optimum at that beta
(S* for beta = 0); a missed target would be marked with a cross. P is the probability of the target at
the stopping round, i.e. how concentrated the final distribution is. Nothing here is recomputed; every
point is scored with the true objective and the exact (Held-Karp) route.

Writes figures/quantum/tradeoff.png.
"""
import json
import re

import matplotlib.pyplot as plt
import pandas as pd

from src.core.instance import DEFAULT_VARIANT
from src.core.paths import FIGURES, RESULTS

TIERS = ["small", "medium"]
FRONT, PICK, ALL, INK, INK2 = "#257de0", "#f47230", "#c9c9c9", "#1f1f1f", "#6b6b6b"


def runs(tier, variant):
    """(beta, target set, answer set, P(target) at the stopping round, round the answer was found, stopping round)."""
    out = []
    for path in sorted((RESULTS / "quantum" / tier / variant).glob("bfdcqo*.json")):
        if "nocd" in path.name:
            continue
        m = re.search(r"_beta([0-9.]+)\.json$", path.name)
        r = json.loads(path.read_text())
        a = r["answer"]
        at_stop = r["round_results"][a["stop_round"] - 1]
        out.append(dict(beta=float(m.group(1)) if m else 0.0, target="+".join(r["opt_set"]),
                        pick="+".join(a["sites"]), p_target=at_stop["p_opt"], found=a["found_in_round"],
                        stop=a["stop_round"], shots=a["shots_used"], cap=a["stop_round"] == r["rounds"]))
    return sorted(out, key=lambda d: d["beta"])


def main(variant=DEFAULT_VARIANT):
    fig, axes = plt.subplots(1, len(TIERS), figsize=(7.2 * len(TIERS), 5.4), squeeze=False)
    for ax, tier in zip(axes[0], TIERS):
        df = pd.read_csv(RESULTS / "classical" / f"tradeoff_{tier}.csv").set_index("sites")
        top = df.F.max()
        ax.scatter(df.km, df.F / 1e3, s=6, c=ALL, lw=0, rasterized=True, label="every possible set (exact)")
        fr = df[df.pareto].sort_values("km")
        ax.plot(fr.km, fr.F / 1e3, "-", c=FRONT, lw=2, zorder=2, label="Pareto front (exact)")
        ax.scatter(fr.km, fr.F / 1e3, s=22, c=FRONT, edgecolor="white", lw=1, zorder=3)
        first_hit, first_miss = True, True
        for k, r in enumerate(runs(tier, variant)):
            hit = r["pick"] == r["target"]
            p, t = df.loc[r["pick"]], df.loc[r["target"]]
            ax.scatter(p.km, p.F / 1e3, s=170, facecolor="none", edgecolor=PICK, lw=2.4, zorder=5,
                       label="BF-DCQO answer (lowest energy found, at its stopping round)" if first_hit else None)
            first_hit = False
            text = (f"beta = {r['beta']:g}: {p.F / 1e3:.1f} k, {p.km:.0f} km\nfound in round {r['found']}, "
                    f"stopped at {r['stop']}{' (round cap)' if r['cap'] else ''} ({r['shots']:,} shots), "
                    f"P = {r['p_target']:.2g}" if hit else
                    f"beta = {r['beta']:g}: missed the target ({t.F / 1e3:.1f} k, {t.km:.0f} km);\n"
                    f"answered {p.F / 1e3:.1f} k, {p.km:.0f} km")
            offset = (-150, 12) if p.F == top else (30, 8 - 34 * k)      # S* label to the left, others stacked
            ax.annotate(text, (p.km, p.F / 1e3), xytext=offset, textcoords="offset points", fontsize=8.5,
                        color=INK, bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.9), zorder=6,
                        arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8))
            if not hit:
                ax.scatter(t.km, t.F / 1e3, s=90, marker="X", c=INK, zorder=6,
                           label="target BF-DCQO missed" if first_miss else None)
                ax.annotate("", xy=(p.km, p.F / 1e3), xytext=(t.km, t.F / 1e3), zorder=4,
                            arrowprops=dict(arrowstyle="->", color=INK2, lw=1, ls="--"))
                first_miss = False
        ax.set_title(f"{tier} tier: BF-DCQO at several delivery-cost weights beta", fontsize=11, color=INK, loc="left")
        ax.set_xlabel("delivery route from CEASA-RJ (km, exact tour, road estimate)", color=INK2)
        ax.set_ylabel("food-insecure residents newly within 30 min (k)", color=INK2)
        for side in ["top", "right"]:
            ax.spines[side].set_visible(False)
        ax.grid(alpha=0.25)
        ax.set_ylim(top=top / 1e3 * 1.16)
    unique = {l: h for ax in axes[0] for h, l in zip(*ax.get_legend_handles_labels())}   # one entry per label
    fig.legend(list(unique.values()), list(unique.keys()), loc="lower center", bbox_to_anchor=(0.5, 0.05), ncol=4,
               fontsize=9, frameon=False)
    fig.text(0.01, 0.005, "Answer = lowest-energy set sampled before the bias field repeats (no knowledge of the optimum).\n"
             "P = probability of the target (exact QUBO optimum at that beta; S* for beta = 0) at the stopping round. "
             "Grey points and the front: exact classical results (src/classical/tradeoff.py).", fontsize=8, color=INK2)
    fig.tight_layout(rect=(0, 0.12, 1, 1))
    out = FIGURES / "quantum"
    out.mkdir(parents=True, exist_ok=True)
    fig.savefig(out / "tradeoff.png", dpi=160)
    plt.close(fig)
    print(f"-> {out / 'tradeoff.png'}")


if __name__ == "__main__":
    main()
