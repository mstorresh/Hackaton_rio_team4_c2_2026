"""Solve formulation C with brute force and ILP for a grid of lam, on the small and medium tiers.

Usage (from the repository root):  python -m src.classical.run
Writes results/classical/<tier>_lambda_sweep.csv, <tier>_curve.csv and
figures/classical/<tier>_curve.png, <tier>_plans.png.
"""
import time
from dataclasses import dataclass, field

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import MaxNLocator

from src.classical.brute_force import BruteForce
from src.classical.coverage import CoverageInstance
from src.classical.ilp import ILP
from src.core.maps import City
from src.core.paths import FIGURES, RESULTS

LAMBDAS = np.arange(0, 25001, 500)  # cost of opening one CRAS, in food-insecure people
MAP_LAMBDAS = (5000, 10000, 15000)
OUT_R, OUT_F = RESULTS / "classical", FIGURES / "classical"


@dataclass
class LambdaSweep:
    """Both exact solvers on one tier for every lam; they must agree."""
    tier: str
    lambdas: np.ndarray = field(default_factory=lambda: LAMBDAS)
    map_lambdas: tuple = MAP_LAMBDAS

    def __post_init__(self):
        self.inst = CoverageInstance.build(self.tier)
        t0 = time.perf_counter()
        self.brute_force = BruteForce(self.inst)          # all 2^N subsets, once per tier
        self.enumeration_seconds = time.perf_counter() - t0
        self.ilp = ILP()

    def sweep(self):
        """One row per lam: both objectives, whether they agree, timings and what the plan means."""
        rows = []
        for lam in self.lambdas:
            bf, lp = self.brute_force.solve(lam), self.ilp.solve(self.inst, lam)
            rows.append({"lambda": lam, "bf_objective": bf.objective, "ilp_objective": lp.objective,
                         "same_objective": abs(bf.objective - lp.objective) < 1e-6 * max(1, abs(bf.objective)),
                         "same_sites": bool((bf.x == lp.x).all()), "ilp_status": lp.status,
                         "bf_seconds": bf.seconds, "ilp_seconds": lp.seconds, **self.inst.plan_metrics(bf.x)})
        return pd.DataFrame(rows)

    def curve(self):
        """The best plan for every number of open CRAS."""
        return pd.DataFrame([{"p": r["p"], "food_insecure_new": r["value"],
                              "sites": " ".join(np.array(self.inst.sites)[r["x"].astype(bool)])}
                             for r in self.brute_force.best_per_size()])

    def plot_curve(self, sweep, curve, path):
        """Exact curve (best value for each number of CRAS) and the number chosen as a function of lam."""
        inst = self.inst
        fig, axs = plt.subplots(1, 2, figsize=(12, 4.2))
        ax = axs[0]
        ax.plot(curve.p, curve.food_insecure_new / 1e3, marker="o", c="#257de0", lw=2)
        for lam in self.map_lambdas:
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
        fig.suptitle(f"{self.tier} tier ({inst.n} candidates), access within {inst.T} min", fontsize=11)
        fig.tight_layout()
        fig.savefig(path, dpi=150)
        plt.close(fig)

    def plot_plans(self, sweep, path):
        """Maps of the optimal plan for three values of lam."""
        inst, city = self.inst, City.load()
        fac, depot, existing = city.fac, city.depot, city.existing
        fig, axs = plt.subplots(1, len(self.map_lambdas), figsize=(18, 4.6))
        h = inst.hexes
        for ax, lam in zip(axs, self.map_lambdas):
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
        fig.suptitle(f"Optimal plans, {self.tier} tier. Red: opened CRAS; hollow: not opened; orange: newly served; "
                     "light blue: already served by kitchens/restaurants; blue dots: kitchens/restaurants", fontsize=10)
        fig.tight_layout()
        fig.savefig(path, dpi=150)
        plt.close(fig)


def main():
    OUT_R.mkdir(parents=True, exist_ok=True)
    OUT_F.mkdir(parents=True, exist_ok=True)
    for tier in ("small", "medium"):
        study = LambdaSweep(tier)
        sweep, curve = study.sweep(), study.curve()
        sweep.to_csv(OUT_R / f"{tier}_lambda_sweep.csv", index=False, float_format="%.4f")
        curve.to_csv(OUT_R / f"{tier}_curve.csv", index=False, float_format="%.1f")
        inst = study.inst
        print(f"{tier}: beta={inst.beta:.2f}, reachable food-insecure={inst.W.sum():,.0f}, "
              f"BF=ILP objective in {sweep.same_objective.mean():.0%} of {len(sweep)} lambdas, "
              f"same sites in {sweep.same_sites.mean():.0%}; "
              f"brute force: {1e3 * study.enumeration_seconds:.0f} ms to enumerate 2^{inst.n} subsets + "
              f"{1e3 * sweep.bf_seconds.mean():.1f} ms per lambda, "
              f"ILP {1e3 * sweep.ilp_seconds.mean():.0f} ms per lambda")
        study.plot_curve(sweep, curve, OUT_F / f"{tier}_curve.png")
        study.plot_plans(sweep, OUT_F / f"{tier}_plans.png")
    print(f"saved {OUT_R} and {OUT_F}")


if __name__ == "__main__":
    main()
