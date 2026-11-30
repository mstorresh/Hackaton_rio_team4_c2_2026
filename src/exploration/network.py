"""First look at the territory as a network (Challenge 2).

Nodes: the CEASA-RJ depot (supplier), the candidate CRAS (facilities we may open),
the existing food facilities, and the populated H3 hexagons (communities).
Links: hexagon -> CRAS when the trip by walk + public transport takes at most T
minutes (access), and depot -> CRAS (delivery).

Usage (from the repository root):  python -m src.exploration.network [T_minutes]
Writes figures/network/<tier>_network.png for the small and medium tiers, and the
step-by-step maps opening the first k = 2..10 small-tier CRAS (figures/network/steps/,
figures/network/steps_2_to_10.png).
"""
import json
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

from src.paths import DATA, FIGURES

T = int(sys.argv[1]) if len(sys.argv) > 1 else 30
OUT = FIGURES / "network"
OUT.mkdir(parents=True, exist_ok=True)

hexes = pd.read_csv(DATA / "hexagons.csv")
tt = pd.read_csv(DATA / "travel_times_bus_rail.csv", index_col="hex_id")
fac = pd.read_csv(DATA / "public_facilities.csv").set_index("facility_id")
depot = pd.read_csv(DATA / "depot.csv").iloc[0]
tiers = json.load(open(DATA / "tiers.json"))
existing = fac.index[fac.existing_food_facility == 1]
pop = hexes.population_2022.to_numpy()
served_now = (tt[existing] <= T).any(axis=1).to_numpy()
# 20 distinct colours without greys (grey means "served now" / "not served")
PALETTE = [c for i, c in enumerate(plt.get_cmap("tab20").colors) if i not in (14, 15)] + list(plt.get_cmap("Dark2").colors[:2])
PALETTE = PALETTE[0::2] + PALETTE[1::2]  # strong colours first, so the small tier gets them


def dot(c, **kw):
    return Line2D([], [], ls="", marker=kw.pop("marker", "o"), color=c, **kw)


LEGEND = ([dot("gold", marker="*", ms=14, mec="k"), dot("w", marker="^", ms=9, mec="k"),
           dot("#1f4e8c", ms=4), Line2D([], [], c="0.45", ls="--"),
           dot("#cfe0f3", ms=6), dot("0.6", ms=6), dot("k", ms=6), dot("#e6e6e6", ms=6)],
          ["CEASA-RJ depot (supplier)", "candidate CRAS (label: new residents it can serve)",
           "existing food facility", "delivery link depot → CRAS",
           f"already served (≤ {T} min to an existing facility)",
           "newly served by one CRAS (its colour)", "newly served by 2+ CRAS (overlap)", "not served"])


def draw(ax, cands, labels=True):
    """Draw the network for a set of open CRAS; return the newly served population."""
    reach = (tt[cands] <= T).to_numpy() & ~served_now[:, None]  # new people each CRAS can serve
    n = reach.sum(1)
    ax.scatter(hexes.x_km, hexes.y_km, s=2, c=np.where(served_now, "#cfe0f3", "#e6e6e6"))
    one = n == 1
    ax.scatter(hexes.x_km[one], hexes.y_km[one], s=3, c=[PALETTE[j] for j in reach[one].argmax(1)])
    ax.scatter(hexes.x_km[n > 1], hexes.y_km[n > 1], s=3, c="k")
    for j, site in enumerate(cands):
        f = fac.loc[site]
        ax.plot([depot.x_km, f.x_km], [depot.y_km, f.y_km], c="0.45", lw=0.7, ls="--", zorder=2)
        ax.scatter(f.x_km, f.y_km, s=110 if labels else 50, marker="^", color=PALETTE[j], edgecolor="k", zorder=4)
        if labels:
            ax.annotate(f"{site}\n{pop[reach[:, j]].sum() / 1e3:.0f} k", (f.x_km, f.y_km), fontsize=7,
                        xytext=(5, 3), textcoords="offset points", zorder=5,
                        bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.8))
    ax.scatter(fac.loc[existing].x_km, fac.loc[existing].y_km, s=10 if labels else 4, c="#1f4e8c", zorder=3)
    ax.scatter(depot.x_km, depot.y_km, s=300 if labels else 120, marker="*", c="gold", edgecolor="k", zorder=6)
    ax.set_aspect("equal")
    return pop[n > 0].sum(), pop[n > 1].sum()


# one map per tier: all candidates open
for tier in ("small", "medium"):
    cands = tiers[tier]["candidate_sites"]
    fig, ax = plt.subplots(figsize=(13, 7))
    new, overlap = draw(ax, cands)
    ax.legend(*LEGEND, loc="lower left", fontsize=8)
    ax.set_xlabel("x (km east of Centro)")
    ax.set_ylabel("y (km north of Centro)")
    ax.set_title(f"Territorial network, {tier} tier ({len(cands)} candidate CRAS), access within {T} min")
    fig.tight_layout()
    fig.savefig(OUT / f"{tier}_network.png", dpi=150)
    plt.close(fig)
    print(f"{tier}: newly servable residents {new:,.0f}, of which in overlaps {overlap:,.0f}")

# step by step: open the first k CRAS of the small tier (tiers.json order), k = 2..10
steps = OUT / "steps"
steps.mkdir(exist_ok=True)
order = tiers["small"]["candidate_sites"]
grid, axs = plt.subplots(3, 3, figsize=(18, 11))
prev = 0
for k, axg in zip(range(2, 11), axs.flat):
    cands = order[:k]
    fig, ax = plt.subplots(figsize=(13, 7))
    new, overlap = draw(ax, cands)
    head = f"{k} CRAS open: {new / 1e3:,.0f} k newly served"
    ax.legend(*LEGEND, loc="lower left", fontsize=8)
    ax.set_xlabel("x (km east of Centro)")
    ax.set_ylabel("y (km north of Centro)")
    ax.set_title(f"{head} (+{(new - prev) / 1e3:,.0f} k with {cands[-1]}), access within {T} min")
    fig.tight_layout()
    fig.savefig(steps / f"step_{k:02d}.png", dpi=150)
    plt.close(fig)
    draw(axg, cands, labels=False)
    axg.set_xticks([])
    axg.set_yticks([])
    axg.set_title(f"{head}\n+{(new - prev) / 1e3:,.0f} k by adding {cands[-1]}", fontsize=10)
    print(f"k={k:2d} +{cands[-1]}: newly served {new:,.0f} (+{new - prev:,.0f}), overlap {overlap:,.0f}")
    prev = new
grid.legend(*LEGEND, loc="lower center", ncol=4, fontsize=9, frameon=False)
grid.suptitle(f"Opening the small-tier CRAS one at a time (tiers.json order), access within {T} min", fontsize=13)
grid.tight_layout(rect=(0, 0.06, 1, 0.97), h_pad=3)
grid.savefig(OUT / "steps_2_to_10.png", dpi=130)
print(f"saved {OUT}")
