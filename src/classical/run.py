"""Solve formulation C with brute force and ILP for a grid of lam, both tiers.

Usage (from the repository root):  python -m src.classical.run
Writes results/classical/<tier>_lambda_sweep.csv, <tier>_curve.csv and
figures/classical/<tier>_curve.png, <tier>_plans.png.
"""
import time

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import MaxNLocator

from src.classical import brute_force, ilp
from src.classical.instance import build_instance
from src.paths import DATA, FIGURES, RESULTS

LAMBDAS = np.arange(0, 25001, 500)  # cost of opening one CRAS, in food-insecure people
MAP_LAMBDAS = (5000, 10000, 15000)
OUT_R, OUT_F = RESULTS / "classical", FIGURES / "classical"
OUT_R.mkdir(parents=True, exist_ok=True)
OUT_F.mkdir(parents=True, exist_ok=True)
fac = pd.read_csv(DATA / "public_facilities.csv").set_index("facility_id")
depot = pd.read_csv(DATA / "depot.csv").iloc[0]
existing = fac.index[fac.existing_food_facility == 1]


def plan_metrics(inst, x):
    """What a plan means for Rio: people reached and city coverage within T."""
    open_ = np.asarray(x, bool)
    new = inst.hex_reach[:, open_].any(1)
    pop = inst.hexes.population_2022.to_numpy()
    return {"n_open": int(open_.sum()),
            "sites": " ".join(np.array(inst.sites)[open_]),
            "food_insecure_new": inst.hex_weight[new].sum(),
            "residents_new": pop[new].sum(),
            "food_insecure_new_pct_of_reachable": 100 * inst.hex_weight[new].sum() / inst.W.sum(),
            "city_coverage_pct": 100 * pop[inst.served_now | new].sum() / pop.sum()}


for tier in ("small", "medium"):
    inst = build_instance(tier)
    t0 = time.perf_counter()
    table = brute_force.enumerate_values(inst)  # all 2^N subsets, once per tier
    t_enum = time.perf_counter() - t0
    rows = []
    for lam in LAMBDAS:
        bf = brute_force.solve(inst, lam, table)
        lp = ilp.solve(inst, lam)
        rows.append({"lambda": lam, "bf_objective": bf["objective"], "ilp_objective": lp["objective"],
                     "same_objective": abs(bf["objective"] - lp["objective"]) < 1e-6 * max(1, abs(bf["objective"])),
                     "same_sites": bool((bf["x"] == lp["x"]).all()), "ilp_status": lp["status"],
                     "bf_seconds": bf["seconds"], "ilp_seconds": lp["seconds"], **plan_metrics(inst, bf["x"])})
    sweep = pd.DataFrame(rows)
    sweep.to_csv(OUT_R / f"{tier}_lambda_sweep.csv", index=False, float_format="%.4f")
    curve = pd.DataFrame([{"p": r["p"], "food_insecure_new": r["value"],
                           "sites": " ".join(np.array(inst.sites)[r["x"].astype(bool)])}
                          for r in brute_force.best_per_size(inst, table)])
    curve.to_csv(OUT_R / f"{tier}_curve.csv", index=False, float_format="%.1f")
    print(f"{tier}: beta={inst.beta:.2f}, reachable food-insecure={inst.W.sum():,.0f}, "
          f"BF=ILP objective in {sweep.same_objective.mean():.0%} of {len(sweep)} lambdas, "
          f"same sites in {sweep.same_sites.mean():.0%}; "
          f"brute force: {1e3 * t_enum:.0f} ms to enumerate 2^{inst.n} subsets + "
          f"{1e3 * sweep.bf_seconds.mean():.1f} ms per lambda, "
          f"ILP {1e3 * sweep.ilp_seconds.mean():.0f} ms per lambda")

    # ---- figure 1: exact curve (best value for each number of CRAS) + chosen number vs lambda
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.2))
    ax = axs[0]
    ax.plot(curve.p, curve.food_insecure_new / 1e3, marker="o", c="#257de0", lw=2)
    for lam in MAP_LAMBDAS:
        k = int(sweep.loc[sweep["lambda"] == lam, "n_open"].iloc[0])
        v = curve.food_insecure_new[k] / 1e3
        ax.annotate(f"λ = {lam / 1e3:.0f} k → {k} CRAS", (k, v), xytext=(10, -18), textcoords="offset points",
                    fontsize=8, arrowprops=dict(arrowstyle="-", color="0.5"))
    ax.set_xlabel("number of CRAS opened (p)")
    ax.set_ylabel("food-insecure residents newly served (thousands)")
    ax.set_title("Best possible plan for each number of CRAS (exact)", fontsize=10)
    ax.xaxis.set_major_locator(MaxNLocator(integer=True))
    ax.grid(color="#eeeeee")
    ax = axs[1]
    ax.step(sweep["lambda"] / 1e3, sweep.n_open, where="post", c="#f47230", lw=2)
    ax.set_xlabel("λ: food-insecure residents a CRAS must add to be worth opening (thousands)")
    ax.set_ylabel("CRAS opened in the optimum")
    ax.yaxis.set_major_locator(MaxNLocator(integer=True))
    ax.set_title("How many CRAS the optimum opens, as a function of λ", fontsize=10)
    ax.grid(color="#eeeeee")
    fig.suptitle(f"{tier} tier ({inst.n} candidates), access within {inst.T} min", fontsize=11)
    fig.tight_layout()
    fig.savefig(OUT_F / f"{tier}_curve.png", dpi=150)
    plt.close(fig)

    # ---- figure 2: maps of the optimal plan for three values of lambda
    fig, axs = plt.subplots(1, len(MAP_LAMBDAS), figsize=(18, 4.6))
    h = inst.hexes
    for ax, lam in zip(axs, MAP_LAMBDAS):
        r = sweep[sweep["lambda"] == lam].iloc[0]
        chosen = r.sites.split()
        new = inst.hex_reach[:, [s in chosen for s in inst.sites]].any(1)
        ax.scatter(h.x_km, h.y_km, s=1, c=np.where(inst.served_now, "#cfe0f3", "#e6e6e6"))
        ax.scatter(h.x_km[new], h.y_km[new], s=1.5, c="#f47230")
        ax.scatter(fac.loc[existing].x_km, fac.loc[existing].y_km, s=4, c="#1f4e8c")
        c = fac.loc[inst.sites]
        ax.scatter(c.x_km, c.y_km, s=40, marker="^", facecolor="none", edgecolor="0.4", lw=0.8)
        ax.scatter(c.loc[chosen].x_km, c.loc[chosen].y_km, s=70, marker="^", c="#ec4647", edgecolor="k")
        for s in chosen:
            ax.annotate(s, (c.x_km[s], c.y_km[s]), fontsize=7, xytext=(3, 3), textcoords="offset points")
        ax.scatter(depot.x_km, depot.y_km, s=120, marker="*", c="gold", edgecolor="k")
        ax.set_aspect("equal")
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_title(f"λ = {lam / 1e3:.0f} k → {int(r.n_open)} CRAS: {r.food_insecure_new / 1e3:.1f} k food-insecure"
                     f" ({r.food_insecure_new_pct_of_reachable:.0f}% of reachable)\n"
                     f"city coverage ≤ {inst.T} min: {r.city_coverage_pct:.1f}%", fontsize=9)
    fig.suptitle(f"Optimal plans, {tier} tier. Red: opened CRAS; hollow: not opened; orange: newly served; "
                 "light blue: already served by kitchens/restaurants; blue dots: kitchens/restaurants", fontsize=10)
    fig.tight_layout()
    fig.savefig(OUT_F / f"{tier}_plans.png", dpi=150)
    plt.close(fig)
print(f"saved {OUT_R} and {OUT_F}")
