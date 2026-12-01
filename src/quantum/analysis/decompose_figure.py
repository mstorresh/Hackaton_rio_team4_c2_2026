"""Map of the all-47 decomposition: the 47 candidate CRAS, the 4 each Planning Area keeps, and the final plan.

Usage (from the repository root, after python -m src.quantum.qiskit.decompose):
    python -m src.quantum.analysis.decompose_figure
    python -m src.quantum.analysis.decompose_figure --run decompose_3body

Reads results/quantum/all47/<variant>/<run>.json (BF-DCQO stages). Writes figures/quantum/decompose.png.
"""
import argparse
import json

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

from src.core.instance import DEFAULT_VARIANT
from src.core.maps import INK, INK_2, SITE_COLOURS, depot, fac, planning_areas
from src.core.paths import FIGURES, RESULTS


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--variant", default=DEFAULT_VARIANT)
    ap.add_argument("--run", default="decompose", help="result file name without .json")
    args = ap.parse_args()
    run = json.loads((RESULTS / "quantum" / "all47" / args.variant / f"{args.run}.json").read_text())
    q = run["bfdcqo"]

    fig, ax = plt.subplots(figsize=(13, 7.6))
    planning_areas(ax)
    handles = []
    for k, st in enumerate(q["stage1"]):
        c = SITE_COLOURS[k]
        cand = fac.loc[st["sites"]]
        kept = fac.loc[st["picked"]]
        ax.scatter(cand.lon, cand.lat, s=30, facecolor="white", edgecolor=c, linewidth=1.4, zorder=3)
        ax.scatter(kept.lon, kept.lat, s=70, color=c, edgecolor="white", linewidth=1, zorder=4)
        handles.append(Line2D([], [], ls="", marker="o", color=c, ms=8,
                              label=f"AP{st['planning_area']}: {st['n']} qubits, keeps {len(st['picked'])}"))
    final = fac.loc[q["final_sites"]]
    ax.scatter(final.lon, final.lat, s=330, marker="^", facecolor="none", edgecolor=INK, linewidth=2.2, zorder=5)
    for sid, r in final.iterrows():
        ax.annotate(sid, (r.lon, r.lat), xytext=(8, 8), textcoords="offset points", fontsize=10, weight="bold",
                    color=INK, zorder=6)
    ax.scatter(depot.lon, depot.lat, s=380, marker="*", c="gold", edgecolor=INK, zorder=6)
    handles += [Line2D([], [], ls="", marker="o", mfc="white", mec=INK_2, label="candidate not kept"),
                Line2D([], [], ls="", marker="^", mfc="none", mec=INK, mew=2, ms=13,
                       label=f"final plan: pooled stage, {q['stage2']['n']} qubits"),
                Line2D([], [], ls="", marker="*", color="gold", mec=INK, ms=15, label="CEASA-RJ depot")]
    ax.legend(handles=handles, loc="lower left", fontsize=9.5, frameon=False)
    ax.set_title(f"47 CRAS, at most {q['max_qubits']} qubits at a time: the decomposition finds the exact best plan",
                 fontsize=14, color=INK, loc="left", weight="bold")
    fig.text(0.01, 0.01,
             f"BF-DCQO per Planning Area, then on the {q['pool_size']} kept sites. "
             f"{q['newly_served_food_insecure']:,.0f} food-insecure residents newly within 30 min "
             f"(= exact optimum over all C(47,4) = 178,365 plans). {q['shots_total']:,} shots in all.",
             fontsize=9, color=INK_2)
    fig.tight_layout()
    out = FIGURES / "quantum"
    out.mkdir(parents=True, exist_ok=True)
    fig.savefig(out / "decompose.png", dpi=170)
    print(f"-> {out / 'decompose.png'}")


if __name__ == "__main__":
    main()
