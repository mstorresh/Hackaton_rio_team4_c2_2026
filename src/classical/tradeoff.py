"""Trade-off between site selection (coverage) and the delivery route (km), solved exactly.

For every set S of p open sites (all C(N, p) sets) this computes:
    F(S)   food-insecure residents newly within reach, the true objective
           (src.core.instance.true_objective, via src.core.check.all_scores)
    km(S)  the exact delivery route CEASA -> S -> CEASA on inst.d (detour factor x straight-line km,
           the matrix of src.classical.tsp), by enumerating the (p-1)!/2 orders of each set at once
           (src.core.routes.route_km)
and marks the Pareto front: the sets for which no other set covers at least as many residents with
a route at most as short (one strictly better).

It then sweeps the delivery-cost weight beta of the QUBO (docs/qubo_design.md, decision 10):
    E_beta(S) = -(sum v - sum overlap) / C + beta (sum d0j + sum djk) / D       (penalty-free, |S| = p)
and records the exact minimiser of E_beta for each beta, with its true F and true route km. This
shows whether the QUBO's distance term (a star + pairwise proxy, not a tour) follows the real front.

    front, sweep = Tradeoff(load("medium")).analyse()

Usage (from the repository root):
    python -m src.classical.tradeoff                       # small, medium, all47
    python -m src.classical.tradeoff --tier medium --variant cutoff30_plan

Writes, per tier, results/classical/tradeoff_<tier>.csv (every set: sites, F, km, proxy distance,
pareto flag; only the Pareto front for tiers over 10,000 sets) and results/classical/tradeoff_beta_<tier>.csv (beta -> chosen set, F, km),
figures/classical/tradeoff.png (coverage vs route km, one panel per tier) and figures/route/tradeoff_<tier>.png
(maps of the best plan under route budgets of 100, 50, 40, 30 and 23 % of the S* route, plus the front).
"""
import argparse
from dataclasses import dataclass

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from src.core.check import all_scores
from src.core.instance import DEFAULT_VARIANT, _parts, load
from src.core.paths import FIGURES, RESULTS
from src.core.routes import held_karp, route_km

MAX_ROWS = 10_000    # larger tiers (all47: 178,365 sets) write only their Pareto front
BETAS = np.round(np.concatenate([np.linspace(0, 1, 41), np.linspace(1.1, 5, 40)]), 3)
BUDGETS = (1.0, 0.5, 0.4, 0.3, 0.23)   # route budgets for the maps, as a share of the S* route
FRONT, SWEEP, ALL, INK, INK2 = "#257de0", "#f47230", "#c9c9c9", "#1f1f1f", "#6b6b6b"


@dataclass
class Tradeoff:
    """Coverage vs route length over every set of p sites of one instance."""
    inst: object

    def proxy_parts(self, sets):
        """Coverage approximation (sum v - sum overlap) / C and the QUBO distance term (sum d0 + sum d) / D."""
        lin0, quad0 = _parts(self.inst, 0.0)                          # beta = 0: coverage only (to minimise)
        lin1, quad1 = _parts(self.inst, 1.0)
        cov = np.zeros(len(sets))
        dist = np.zeros(len(sets))
        p = sets.shape[1]
        for a in range(p):
            cov += lin0[sets[:, a]]
            dist += lin1[sets[:, a]] - lin0[sets[:, a]]
            for b in range(a + 1, p):
                cov += quad0[sets[:, a], sets[:, b]]
                dist += quad1[sets[:, a], sets[:, b]] - quad0[sets[:, a], sets[:, b]]
        return cov, dist                                              # E_beta = cov + beta * dist

    @staticmethod
    def pareto(F, km):
        """True where no other set has F >= and km <= with one strict (maximise F, minimise km)."""
        order = np.lexsort((-F, km))                                  # by km, then by F descending
        keep = np.zeros(len(F), bool)
        best_F = -np.inf
        for i in order:
            if F[i] > best_F + 1e-9:
                keep[i], best_F = True, F[i]
        return keep

    def analyse(self):
        """Every set with F, km, QUBO parts and the Pareto flag; and the QUBO optimum for every beta."""
        inst = self.inst
        sets, F = all_scores(inst)
        km = route_km(inst, sets)
        for r in np.random.default_rng(0).choice(len(sets), size=min(20, len(sets)), replace=False):
            nodes = [0] + [int(j) + 1 for j in sets[r]]               # cross-check against Held-Karp
            assert abs(held_karp(inst.d[np.ix_(nodes, nodes)])[1] - km[r]) < 1e-9
        cov, dist = self.proxy_parts(sets)
        front = self.pareto(F, km)
        name = lambda S: "+".join(inst.sites[j] for j in S)
        df = pd.DataFrame(dict(tier=inst.tier, variant=inst.variant, sites=[name(S) for S in sets], F=F, km=km,
                               qubo_coverage=cov, qubo_distance=dist, pareto=front))
        rows = []
        for beta in BETAS:
            i = int(np.argmin(cov + beta * dist))
            rows.append(dict(tier=inst.tier, variant=inst.variant, beta=beta, sites=name(sets[i]), F=F[i], km=km[i],
                             F_ratio=F[i] / F.max(), on_pareto=bool(front[i])))
        return df, pd.DataFrame(rows)

    @staticmethod
    def plans_on_front(df):
        """For each route budget, the front set with the most residents whose route fits the budget."""
        fr = df[df.pareto]
        top = df.loc[df.F.idxmax()]
        plans = []
        for b in BUDGETS:
            cand = fr[fr.km <= b * top.km + 1e-9]
            if len(cand):
                row = cand.loc[cand.F.idxmax()]
                if row.sites not in [r.sites for _, r in plans]:
                    plans.append((b, row))
        return top, plans

    def map_figure(self, df):
        """Maps of the plans along the front (PlanMap), plus the front itself: figures/route/tradeoff_<tier>.png."""
        from src.classical.route_map import PlanMap
        from src.core.maps import INK_2, SITE_COLOURS
        inst = self.inst
        tier = inst.tier
        top, plans = self.plans_on_front(df)
        order = lambda sites: sorted(sites.split("+"), key=inst.sites.index)
        union = list(dict.fromkeys(x for _, r in plans for x in order(r.sites)))
        colours = dict(zip(union, SITE_COLOURS + ["#8c8c8c"] * max(0, len(union) - len(SITE_COLOURS))))
        fig, axes = plt.subplots(2, 3, figsize=(22, 10.5))
        axes = axes.ravel()
        letters = "ABCDE"
        for ax, (b, row), L in zip(axes, plans, letters):
            st = PlanMap(inst, order(row.sites), colours=colours, detail=False, hex_size=2.2, legend=False).draw(ax)
            km = st["route"].km
            what = "coverage optimum S*" if row.sites == top.sites else f"best plan with a route ≤ {100 * b:.0f} % of S*'s"
            ax.set_title(f"{L}. {what}\n+{row.F / 1e3:,.1f} k food-insecure ({100 * row.F / top.F:.0f} % of S*), "
                         f"+{st['residents'] / 1e3:,.0f} k residents\n{km:.0f} km route ({100 * km / top.km:.0f} % of S*)",
                         fontsize=9.5, color=INK, loc="left")
        for ax in axes[len(plans):-1]:
            ax.axis("off")
        ax = axes[-1]
        ax.scatter(df.km, df.F / 1e3, s=4, c=ALL, lw=0, rasterized=True, label="every possible set")
        fr = df[df.pareto].sort_values("km")
        ax.plot(fr.km, fr.F / 1e3, "-", c=FRONT, lw=2, label="Pareto front (exact)")
        for (b, row), L in zip(plans, letters):
            ax.scatter(row.km, row.F / 1e3, s=70, c=INK, zorder=4)
            ax.annotate(L, (row.km, row.F / 1e3), xytext=(6, -12), textcoords="offset points", fontsize=11,
                        weight="bold", color=INK)
        ax.set_xlabel("delivery route from CEASA-RJ (km, road estimate)", color=INK2)
        ax.set_ylabel("food-insecure residents newly within 30 min (k)", color=INK2)
        for side in ["top", "right"]:
            ax.spines[side].set_visible(False)
        ax.grid(alpha=0.25)
        ax.legend(loc="lower right", fontsize=8, frameon=False)
        ax.set_title("The trade-off: residents reached vs route length", fontsize=9.5, color=INK, loc="left")
        knee = plans[1][1] if len(plans) > 1 else top
        fig.suptitle(f"{tier} tier ({inst.p} of {inst.n} CRAS): how much coverage does each km of delivery buy?  "
                     f"Plan B keeps {100 * knee.F / top.F:.0f} % of the residents on {100 * knee.km / top.km:.0f} % of "
                     f"the route", fontsize=13, color=INK, x=0.01, ha="left", weight="bold")
        fig.text(0.01, 0.01, "Triangles: open CRAS (same colour = same CRAS in every panel), numbered in route order "
                 "from CEASA-RJ (star). Coloured hexagons: residents newly within 30 min of that CRAS. Plans A-E are "
                 "exact optima of coverage under a route budget (points on the Pareto front).", fontsize=8.5,
                 color=INK_2)
        fig.tight_layout(rect=(0, 0.03, 1, 0.96))
        out = FIGURES / "route"
        out.mkdir(parents=True, exist_ok=True)
        fig.savefig(out / f"tradeoff_{tier}.png", dpi=160)
        plt.close(fig)

    @staticmethod
    def plot(results, path):
        """Coverage vs route km, one panel per tier: every set, the exact front and the beta sweep."""
        fig, axes = plt.subplots(1, len(results), figsize=(5.6 * len(results), 4.6), squeeze=False)
        for ax, (tier, n, k, df, sw) in zip(axes[0], results):
            ax.scatter(df.km, df.F / 1e3, s=6, c=ALL, lw=0, label=f"all {len(df):,} sets", zorder=1, rasterized=True)
            fr = df[df.pareto].sort_values("km")
            ax.plot(fr.km, fr.F / 1e3, "-", c=FRONT, lw=2, zorder=2)
            ax.scatter(fr.km, fr.F / 1e3, s=40, c=FRONT, edgecolor="white", lw=1.5, zorder=3,
                       label="Pareto front (exact)")
            u = sw.drop_duplicates("sites")
            ax.scatter(u.km, u.F / 1e3, s=90, facecolor="none", edgecolor=SWEEP, lw=2, zorder=4,
                       label=f"QUBO optimum, beta sweep ({len(u)} sets)")
            top = df.loc[df.F.idxmax()]
            ax.scatter(top.km, top.F / 1e3, s=160, marker="*", c=INK, zorder=5, label="S* (coverage only)")
            ax.set_title(f"{tier}: {k} of {n} CRAS open", color=INK, fontsize=11)
            ax.set_xlabel("delivery route from CEASA-RJ (km, road estimate)", color=INK2)
            ax.set_ylabel("food-insecure residents newly within 30 min (k)", color=INK2)
            knee = u.iloc[1] if len(u) > 1 else u.iloc[0]             # first set the beta sweep trades S* for
            ax.annotate(f"{knee.sites.replace('+', ' ')}\n{(knee.km / top.km - 1) * 100:+.0f} % km, "
                        f"{(knee.F / top.F - 1) * 100:+.1f} % residents (beta = {knee.beta:g})",
                        xy=(knee.km, knee.F / 1e3), xytext=(0.45, 0.62), textcoords="axes fraction", fontsize=8.5,
                        color=INK, bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="none", alpha=0.9),
                        arrowprops=dict(arrowstyle="-", color=INK2, lw=1), zorder=6)
            for side in ["top", "right"]:
                ax.spines[side].set_visible(False)
            ax.grid(alpha=0.25)
        handles, labels = axes[0][-1].get_legend_handles_labels()
        labels = ["every possible set" if l.startswith("all ") else "QUBO optimum, beta sweep" if l.startswith("QUBO")
                  else l for l in labels]
        fig.legend(handles, labels, loc="lower center", ncol=4, fontsize=9, frameon=False)
        fig.tight_layout(rect=(0, 0.07, 1, 1))
        fig.savefig(path, dpi=150)
        plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tier", nargs="+", default=["small", "medium", "all47"])
    ap.add_argument("--variant", default=DEFAULT_VARIANT)
    args = ap.parse_args()
    out = RESULTS / "classical"
    out.mkdir(parents=True, exist_ok=True)
    results = []
    for tier in args.tier:
        study = Tradeoff(load(tier, args.variant))
        df, sw = study.analyse()
        (df if len(df) <= MAX_ROWS else df[df.pareto]).to_csv(out / f"tradeoff_{tier}.csv", index=False,
                                                              float_format="%.4f")
        sw.to_csv(out / f"tradeoff_beta_{tier}.csv", index=False, float_format="%.4f")
        results.append((tier, study.inst.n, study.inst.p, df, sw))
        study.map_figure(df)
        fr = df[df.pareto].sort_values("km", ascending=False)
        print(f"\n{tier}: {len(df):,} sets, Pareto front {len(fr)} sets; corr(QUBO distance, route km) = "
              f"{np.corrcoef(df.qubo_distance, df.km)[0, 1]:.3f}")
        print(fr[["sites", "F", "km"]].head(12).to_string(index=False, float_format=lambda x: f"{x:,.1f}"))
        u = sw.drop_duplicates("sites")
        print(f"beta sweep: {len(u)} distinct sets, {u.on_pareto.sum()} on the front")
        print(u[["beta", "sites", "F", "km", "F_ratio", "on_pareto"]].to_string(index=False,
                                                                                float_format=lambda x: f"{x:,.3f}"))
    FIGURES.joinpath("classical").mkdir(parents=True, exist_ok=True)
    Tradeoff.plot(results, FIGURES / "classical" / "tradeoff.png")
    print(f"-> {out}/tradeoff_*.csv, {FIGURES / 'classical' / 'tradeoff.png'}")


if __name__ == "__main__":
    main()
