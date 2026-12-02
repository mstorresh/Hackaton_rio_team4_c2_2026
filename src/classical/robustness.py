"""Robustness of the chosen CRAS to the modelling choices (weights and access function).

Five variants of the small and medium tiers (src/core/build.py, docs/qubo_design.md):
    cutoff30_income    food-insecure residents, share by income, within 30 min (default)
    decay20_income     same weights, access decays with time (tau = 20 min)  -> access sensitivity
    cutoff30_insecure  same share in every hexagon of a Planning Area         -> weight sensitivity
    cutoff30_plan      AP share x affordability x food environment            -> weight sensitivity
    cutoff30_pop       every resident counts the same                         -> weight sensitivity
All share the sites, residents and the 30-min "newly served" mask; the weights w and gains G,
and so true_objective, differ. People are always counted with the default variant's
income-adjusted food-insecure residents, so the people columns compare like with like; they
also favour the default variant, which maximises exactly that count, so read the ratios first.
Sensitivity to the cutoff T, the income slope and survey error: src/classical/sensitivity.py.

For each tier, the exact optimum of every variant (results/network/reference_optima.csv) is
scored under every variant: ratio = F_b(S*_a) / F_b(S*_b), using true_objective. It also gets
the people it newly serves (newly_served) and its exact delivery route (src.classical.tsp).

    study = Robustness("medium")
    table = study.cross_scores()          # one row per chosen_under x scored_under

Usage (from the repository root):  python -m src.classical.robustness
Writes results/classical/robustness.csv (one row per tier x chosen_under x scored_under) and
figures/route/robustness_<tier>.png (one map per variant's optimum, same colour per CRAS).
"""
from dataclasses import dataclass

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from src.classical.route_map import PlanMap
from src.core.instance import DEFAULT_VARIANT, load, newly_served, optimum_sites, true_objective
from src.core.maps import INK, INK_2, SITE_COLOURS
from src.core.paths import FIGURES, RESULTS

VARIANTS = {"cutoff30_income": "food-insecure, income-adjusted, 30-min cutoff (default)",
            "decay20_income": "food-insecure, income-adjusted, decaying access (τ = 20 min)",
            "cutoff30_insecure": "food-insecure, even within Planning Area, 30-min cutoff",
            "cutoff30_plan": "× affordability × food environment, 30-min cutoff",
            "cutoff30_pop": "every resident, 30-min cutoff"}
DEFAULT = next(iter(VARIANTS))
assert DEFAULT == DEFAULT_VARIANT, "keep the default variant first"
OTHER = "#8c8c8c"  # a 9th CRAS folds into a neutral colour; its triangle is still labelled by name
TIERS = ("small", "medium")


@dataclass
class Robustness:
    """Every variant's exact optimum on one tier, scored under every other variant."""
    tier: str

    def __post_init__(self):
        self.insts = {v: load(self.tier, v) for v in VARIANTS}
        self.plans = {v: optimum_sites(self.tier, v) for v in VARIANTS}

    def cross_scores(self):
        ref = pd.read_csv(RESULTS / "network" / "reference_optima.csv").set_index(["tier", "variant"])
        rows = []
        for a, sites in self.plans.items():
            for b, inst in self.insts.items():
                S = [inst.sites.index(s) for s in sites]
                F, F_opt = true_objective(inst, S), ref.loc[(self.tier, b), "F_opt"]
                assert F <= F_opt * (1 + 1e-9), (self.tier, a, b, F, F_opt)
                residents, insecure = newly_served(self.insts[DEFAULT], S)  # one people measure for all
                rows.append({"tier": self.tier, "chosen_under": a, "scored_under": b, "sites": " ".join(sites),
                             "F": F, "F_opt": F_opt, "ratio": F / F_opt,
                             "residents_new": residents, "food_insecure_new": insecure})
        df = pd.DataFrame(rows)
        diag = df[df.chosen_under == df.scored_under]
        assert np.allclose(diag.ratio, 1), diag  # each optimum scores F_opt under its own variant
        return df

    def figure(self, df):
        """One map per variant's optimum; returns each plan's route km and the CRAS chosen in every variant."""
        plans, insts = self.plans, self.insts
        union = list(dict.fromkeys(s for v in VARIANTS for s in plans[v]))   # first appearance, default plan first
        colours = dict(zip(union, SITE_COLOURS + [OTHER] * max(0, len(union) - len(SITE_COLOURS))))
        fig, axes = plt.subplots(2, 3, figsize=(22, 10.5))
        axes = axes.ravel()
        for ax in axes[len(VARIANTS):]:
            ax.axis("off")
        kms = {}
        for ax, v in zip(axes, VARIANTS):
            st = PlanMap(insts[DEFAULT], plans[v], colours=colours, detail=False, hex_size=2.2, legend=False).draw(ax)
            kms[v] = st["route"].km
            worst = df[(df.chosen_under == v) & (df.scored_under != v)].ratio.min()
            ax.set_title(f"Optimum under: {VARIANTS[v]}\n"
                         f"+{st['insecure'] / 1e3:,.1f} k food-insecure, +{st['residents'] / 1e3:,.0f} k residents, "
                         f"{kms[v]:.0f} km route\n"
                         f"keeps ≥ {100 * worst:.0f} % of the optimum under the other variants",
                         fontsize=9.5, color=INK, loc="left")
        always = [s for s in union if all(s in plans[v] for v in VARIANTS)]
        fig.suptitle(f"{self.tier} tier: which CRAS survive other weights and access functions?  "
                     f"Chosen in every variant: {', '.join(always) or 'none'}", fontsize=13, color=INK, x=0.01,
                     ha="left", weight="bold")
        fig.text(0.01, 0.01, "Triangles: open CRAS (same colour = same CRAS in every panel), numbered in route order "
                 "from CEASA-RJ (star). Coloured hexagons: residents newly within 30 min of that CRAS.",
                 fontsize=8.5, color=INK_2)
        fig.tight_layout(rect=(0, 0.03, 1, 0.96))
        out = FIGURES / "route"
        out.mkdir(parents=True, exist_ok=True)
        fig.savefig(out / f"robustness_{self.tier}.png", dpi=160)
        plt.close(fig)
        return kms, always


def main():
    tables = []
    for tier in TIERS:
        study = Robustness(tier)
        df = study.cross_scores()
        kms, always = study.figure(df)
        df["route_km"] = df.chosen_under.map(kms)
        tables.append(df)
        m = df.pivot(index="chosen_under", columns="scored_under", values="ratio").loc[list(VARIANTS), list(VARIANTS)]
        default_worst = m.loc[DEFAULT].min()
        print(f"\n{tier}: ratio F_b(S*_a) / F_b(S*_b), rows = chosen under a, columns = scored under b")
        print(m.round(3).to_string())
        print(f"default plan keeps >= {100 * default_worst:.1f} % of the optimum under every variant; "
              f"chosen in every variant: {', '.join(always) or 'none'}")
    out = RESULTS / "classical" / "robustness.csv"
    pd.concat(tables).to_csv(out, index=False, float_format="%.4f")
    print(f"\nwrote {out} and {FIGURES / 'route'}/robustness_<tier>.png")


if __name__ == "__main__":
    main()
