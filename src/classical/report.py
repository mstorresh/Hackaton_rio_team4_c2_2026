"""Numbers and figures for the classical results report at the chosen lam.

Usage (from the repository root):  python -m src.classical.report [lam]      (default lam = 10000)
Writes results/classical/lambda<k>_{summary,sites,left_out,by_planning_area}.csv and
figures/classical/lambda<k>_plans.png, lambda<k>_marginal.png.
"""
import sys
from dataclasses import dataclass, field

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from src.classical.brute_force import BruteForce
from src.classical.coverage import CoverageInstance
from src.classical.ilp import ILP
from src.core.maps import City
from src.core.paths import FIGURES, RESULTS

CIRCUITY = 1.4  # road km / straight-line km (assumption, no road distances supplied)
COLORS = ["#257de0", "#f47230", "#00b894", "#6a4ce2", "#ec4647", "#f2a600"]
OUT_R, OUT_F = RESULTS / "classical", FIGURES / "classical"


@dataclass
class LambdaReport:
    """The optimal plan at one lam on each tier: what every open CRAS brings, and the best ones left out."""
    lam: float = 10000
    tiers: tuple = ("small", "medium")
    plans: dict = field(default_factory=dict, init=False, repr=False)

    @property
    def tag(self):
        return f"lambda{self.lam / 1e3:.0f}k"

    def analyse(self):
        """Solve each tier exactly (brute force = ILP) and fill the four report tables."""
        fac, depot = City.load().fac, City.load().depot
        rows_sites, rows_next, rows_ap, rows_sum = [], [], [], []
        for tier in self.tiers:
            inst = CoverageInstance.build(tier)
            bf, lp = BruteForce(inst).solve(self.lam), ILP().solve(inst, self.lam)
            x = bf.x
            assert (x == lp.x).all() and abs(bf.objective - lp.objective) < 1e-6
            chosen = list(np.flatnonzero(x))
            V = inst.value(x)
            rows_sum.append({"tier": tier, "lambda": self.lam, "n_open": len(chosen),
                             "sites": " ".join(inst.sites[j] for j in chosen),
                             "objective_F": bf.objective, "food_insecure_new": V,
                             "cost_lambda_times_n": self.lam * len(chosen),
                             "reachable_food_insecure": inst.W.sum(),
                             "residents_new": inst.hexes.population_2022.to_numpy()[
                                 inst.hex_reach[:, x.astype(bool)].any(1)].sum(),
                             "subsets_checked_bf": 2 ** inst.n, "ilp_status": lp.status})
            pop = inst.hexes.population_2022.to_numpy()
            for j in chosen:  # what each opened CRAS brings, and what is lost if it is closed
                others = x.copy()
                others[j] = 0
                alone = inst.hex_reach[:, j]
                only_j = alone & ~inst.hex_reach[:, others.astype(bool)].any(1)
                f = fac.loc[inst.sites[j]]
                rows_sites.append({"tier": tier, "site": inst.sites[j], "name": f["name"], "address": f.address,
                                   "planning_area": int(f.planning_area),
                                   "food_insecure_alone": inst.hex_weight[alone].sum(),
                                   "marginal_gain": V - inst.value(others),
                                   "residents_new_only_this_site": pop[only_j].sum(),
                                   "depot_road_km_est": CIRCUITY * np.hypot(f.x_km - depot.x_km, f.y_km - depot.y_km)})
            for j in set(range(inst.n)) - set(chosen):  # best CRAS left out: their gain is below lam
                more = x.copy()
                more[j] = 1
                rows_next.append({"tier": tier, "site": inst.sites[j], "gain_if_added": inst.value(more) - V,
                                  "food_insecure_alone": inst.hex_weight[inst.hex_reach[:, j]].sum()})
            new = inst.hex_reach[:, x.astype(bool)].any(1)
            for k, g in pd.Series(inst.hex_weight[new]).groupby(inst.hexes.planning_area.to_numpy()[new]):
                rows_ap.append({"tier": tier, "planning_area": int(k), "food_insecure_new": g.sum()})
            self.plans[tier] = (inst, chosen)
        self.summary, self.sites, self.left_out, self.by_ap = map(pd.DataFrame, (rows_sum, rows_sites, rows_next, rows_ap))
        return self

    def write(self):
        self.summary.to_csv(OUT_R / f"{self.tag}_summary.csv", index=False, float_format="%.1f")
        self.sites.to_csv(OUT_R / f"{self.tag}_sites.csv", index=False, float_format="%.1f")
        self.left_out.sort_values(["tier", "gain_if_added"], ascending=[True, False]).to_csv(
            OUT_R / f"{self.tag}_left_out.csv", index=False, float_format="%.1f")
        self.by_ap.to_csv(OUT_R / f"{self.tag}_by_planning_area.csv", index=False, float_format="%.1f")
        pd.set_option("display.width", 200)
        print(self.summary.T, self.sites,
              self.left_out.sort_values(["tier", "gain_if_added"], ascending=[True, False]).groupby("tier").head(4),
              self.by_ap, sep="\n\n")

    def plot_plans(self, path):
        """The optimal plan of each tier, each CRAS with its own colour."""
        city = City.load()
        fac, depot, existing = city.fac, city.depot, city.existing
        fig, axs = plt.subplots(1, 2, figsize=(18, 6.2))
        for ax, (tier, (inst, chosen)) in zip(axs, self.plans.items()):
            h = inst.hexes
            ax.scatter(h.x_km, h.y_km, s=2, c=np.where(inst.served_now, "#cfe0f3", "#e6e6e6"))
            covered = inst.hex_reach[:, chosen]
            for k, j in enumerate(chosen):
                m = covered[:, k] & (covered.sum(1) == 1)
                ax.scatter(h.x_km[m], h.y_km[m], s=3, c=COLORS[k])
            both = covered.sum(1) > 1
            ax.scatter(h.x_km[both], h.y_km[both], s=3, c="k")
            ax.scatter(fac.loc[existing].x_km, fac.loc[existing].y_km, s=8, c="#1f4e8c")
            c = fac.loc[inst.sites]
            ax.scatter(c.x_km, c.y_km, s=50, marker="^", facecolor="none", edgecolor="0.45", lw=0.8)
            s_t = self.sites[self.sites.tier == tier].set_index("site")
            for k, j in enumerate(chosen):
                s = inst.sites[j]
                ax.plot([depot.x_km, c.x_km[s]], [depot.y_km, c.y_km[s]], c="0.45", lw=0.8, ls="--")
                ax.scatter(c.x_km[s], c.y_km[s], s=150, marker="^", color=COLORS[k], edgecolor="k", zorder=4)
                ax.annotate(f"{s}  +{s_t.marginal_gain[s] / 1e3:.1f} k", (c.x_km[s], c.y_km[s]), fontsize=9,
                            xytext=(6, 4), textcoords="offset points", zorder=5,
                            bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.85))
            ax.scatter(depot.x_km, depot.y_km, s=280, marker="*", c="gold", edgecolor="k", zorder=6)
            r = self.summary[self.summary.tier == tier].iloc[0]
            ax.set_title(f"{tier} tier: open {r.n_open} of {inst.n} CRAS → {r.food_insecure_new / 1e3:.1f} k "
                         f"food-insecure residents newly served\nF* = {r.food_insecure_new / 1e3:.1f} k − {r.n_open} × "
                         f"{self.lam / 1e3:.0f} k = {r.objective_F / 1e3:.1f} k", fontsize=11)
            ax.set_aspect("equal")
            ax.set_xticks([])
            ax.set_yticks([])
        fig.suptitle(f"Optimal plans for λ = {self.lam / 1e3:.0f} k. Colour: area served only by that CRAS (label: "
                     "food-insecure residents lost if it is closed); black: served by two; light blue: already served "
                     "by kitchens/restaurants; hollow: CRAS not opened; dashed: delivery from CEASA-RJ", fontsize=10)
        fig.tight_layout()
        fig.savefig(path, dpi=150)
        plt.close(fig)

    def plot_marginal(self, path):
        """Why these CRAS: the gain of every opened CRAS vs the best ones left out, against lam."""
        fig, axs = plt.subplots(1, 2, figsize=(13, 4.6))
        for ax, (tier, (inst, chosen)) in zip(axs, self.plans.items()):
            a = self.sites[self.sites.tier == tier][["site", "marginal_gain"]].rename(columns={"marginal_gain": "g"})
            b = self.left_out[self.left_out.tier == tier].nlargest(4, "gain_if_added")[["site", "gain_if_added"]].rename(
                columns={"gain_if_added": "g"})
            d = pd.concat([a.sort_values("g", ascending=False).assign(open=True), b.assign(open=False)])
            y = np.arange(len(d))[::-1]
            ax.barh(y, d.g / 1e3, color=np.where(d.open, "#257de0", "#c9c9c9"), height=0.7)
            for yi, (_, r) in zip(y, d.iterrows()):
                ax.text(r.g / 1e3 + 0.3, yi, f"{r.g / 1e3:.1f} k", va="center", fontsize=8)
            ax.axvline(self.lam / 1e3, c="#ec4647", ls="--", lw=1.5)
            ax.text(self.lam / 1e3 + 0.3, y.max() + 0.6, f"λ = {self.lam / 1e3:.0f} k", color="#ec4647", fontsize=9)
            ax.set_yticks(y)
            ax.set_yticklabels([f"{s} ({'open' if o else 'left out'})" for s, o in zip(d.site, d.open)], fontsize=9)
            ax.set_xlabel("food-insecure residents (thousands)")
            ax.set_title(f"{tier} tier: loss if an open CRAS is closed (blue)\nvs. gain if a closed one is added (grey)",
                         fontsize=10)
            ax.set_ylim(-0.7, y.max() + 1.2)
            for s in ("top", "right"):
                ax.spines[s].set_visible(False)
        fig.tight_layout()
        fig.savefig(path, dpi=150)
        plt.close(fig)


def main():
    report = LambdaReport(float(sys.argv[1]) if len(sys.argv) > 1 else 10000).analyse()
    report.write()
    report.plot_plans(OUT_F / f"{report.tag}_plans.png")
    report.plot_marginal(OUT_F / f"{report.tag}_marginal.png")
    print(f"saved {OUT_F / report.tag}_*.png")


if __name__ == "__main__":
    main()
