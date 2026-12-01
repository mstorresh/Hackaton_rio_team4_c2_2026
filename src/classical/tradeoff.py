"""Trade-off between site selection (coverage) and the delivery route (km), solved exactly.

For every set S of p open sites (all C(N, p) sets) this computes:
    F(S)   food-insecure residents newly within reach, the true objective
           (src.model.instance.true_objective, via src.model.check.all_scores)
    km(S)  the exact delivery route CEASA -> S -> CEASA on inst.d (detour factor x straight-line km,
           the matrix of src.classical.tsp), by enumerating the (p-1)!/2 orders of each set at once
and marks the Pareto front: the sets for which no other set covers at least as many residents with
a route at most as short (one strictly better).

It then sweeps the delivery-cost weight beta of the QUBO (docs/qubo_design.md, decision 10):
    E_beta(S) = -(sum v - sum overlap) / C + beta (sum d0j + sum djk) / D       (penalty-free, |S| = p)
and records the exact minimiser of E_beta for each beta, with its true F and true route km. This
shows whether the QUBO's distance term (a star + pairwise proxy, not a tour) follows the real front.

Usage (from the repository root):
    python -m src.classical.tradeoff                       # small, medium, all47
    python -m src.classical.tradeoff --tier medium --variant cutoff30_plan

Writes, per tier, results/classical/tradeoff_<tier>.csv (every set: sites, F, km, proxy distance,
pareto flag; only the Pareto front for tiers over 10,000 sets) and results/classical/tradeoff_beta_<tier>.csv (beta -> chosen set, F, km), and
figures/classical/tradeoff.png (coverage vs route km, one panel per tier).
"""
import argparse
from itertools import permutations

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from src.classical.tsp import held_karp
from src.model.check import all_scores
from src.model.instance import DEFAULT_VARIANT, _parts, load
from src.paths import FIGURES, RESULTS

MAX_ROWS = 10_000    # larger tiers (all47: 178,365 sets) write only their Pareto front
BETAS = np.round(np.concatenate([np.linspace(0, 1, 41), np.linspace(1.1, 5, 40)]), 3)
FRONT, SWEEP, ALL, INK, INK2 = "#257de0", "#f47230", "#c9c9c9", "#1f1f1f", "#6b6b6b"


def route_km(inst, sets):
    """Exact closed-tour length from the depot through each set (rows of site indices), vectorised."""
    nodes = sets.astype(int) + 1                                  # row 0 of inst.d is the depot
    p = nodes.shape[1]
    best = np.full(len(sets), np.inf)
    for perm in permutations(range(p)):
        if p > 2 and perm[0] > perm[-1]:                          # a tour and its reverse are equal
            continue
        o = nodes[:, perm]
        L = inst.d[0, o[:, 0]] + inst.d[o[:, -1], 0]
        for a in range(p - 1):
            L = L + inst.d[o[:, a], o[:, a + 1]]
        best = np.minimum(best, L)
    return best


def proxy_parts(inst, sets):
    """Coverage approximation (sum v - sum overlap) / C and the QUBO distance term (sum d0 + sum d) / D."""
    C, D = inst.meta["coverage_scale"], inst.meta["distance_scale"]
    lin0, quad0 = _parts(inst, 0.0)                               # beta = 0: coverage only (to minimise)
    lin1, quad1 = _parts(inst, 1.0)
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


def pareto(F, km):
    """True where no other set has F >= and km <= with one strict (maximise F, minimise km)."""
    order = np.lexsort((-F, km))                                  # by km, then by F descending
    keep = np.zeros(len(F), bool)
    best_F = -np.inf
    for i in order:
        if F[i] > best_F + 1e-9:
            keep[i], best_F = True, F[i]
    return keep


def analyse(inst):
    sets, F = all_scores(inst)
    km = route_km(inst, sets)
    for r in np.random.default_rng(0).choice(len(sets), size=min(20, len(sets)), replace=False):
        nodes = [0] + [int(j) + 1 for j in sets[r]]               # cross-check against Held-Karp
        assert abs(held_karp(inst.d[np.ix_(nodes, nodes)])[1] - km[r]) < 1e-9
    cov, dist = proxy_parts(inst, sets)
    front = pareto(F, km)
    name = lambda S: "+".join(inst.sites[j] for j in S)
    df = pd.DataFrame(dict(tier=inst.tier, variant=inst.variant, sites=[name(S) for S in sets], F=F, km=km,
                           qubo_coverage=cov, qubo_distance=dist, pareto=front))
    rows = []
    for beta in BETAS:
        i = int(np.argmin(cov + beta * dist))
        rows.append(dict(tier=inst.tier, variant=inst.variant, beta=beta, sites=name(sets[i]), F=F[i], km=km[i],
                         F_ratio=F[i] / F.max(), on_pareto=bool(front[i])))
    return df, pd.DataFrame(rows)


def plot(results, path):
    fig, axes = plt.subplots(1, len(results), figsize=(5.6 * len(results), 4.6), squeeze=False)
    for ax, (tier, n, k, df, sw) in zip(axes[0], results):
        ax.scatter(df.km, df.F / 1e3, s=6, c=ALL, lw=0, label=f"all {len(df):,} sets", zorder=1, rasterized=True)
        fr = df[df.pareto].sort_values("km")
        ax.plot(fr.km, fr.F / 1e3, "-", c=FRONT, lw=2, zorder=2)
        ax.scatter(fr.km, fr.F / 1e3, s=40, c=FRONT, edgecolor="white", lw=1.5, zorder=3, label="Pareto front (exact)")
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
    labels = ["every possible set" if l.startswith("all ") else "QUBO optimum, beta sweep" if l.startswith("QUBO") else l
              for l in labels]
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
        inst = load(tier, args.variant)
        df, sw = analyse(inst)
        (df if len(df) <= MAX_ROWS else df[df.pareto]).to_csv(out / f"tradeoff_{tier}.csv", index=False, float_format="%.4f")
        sw.to_csv(out / f"tradeoff_beta_{tier}.csv", index=False, float_format="%.4f")
        results.append((tier, inst.n, inst.p, df, sw))
        fr = df[df.pareto].sort_values("km", ascending=False)
        print(f"\n{tier}: {len(df):,} sets, Pareto front {len(fr)} sets; corr(QUBO distance, route km) = "
              f"{np.corrcoef(df.qubo_distance, df.km)[0, 1]:.3f}")
        print(fr[["sites", "F", "km"]].head(12).to_string(index=False, float_format=lambda x: f"{x:,.1f}"))
        u = sw.drop_duplicates("sites")
        print(f"beta sweep: {len(u)} distinct sets, {u.on_pareto.sum()} on the front")
        print(u[["beta", "sites", "F", "km", "F_ratio", "on_pareto"]].to_string(index=False, float_format=lambda x: f"{x:,.3f}"))
    FIGURES.joinpath("classical").mkdir(parents=True, exist_ok=True)
    plot(results, FIGURES / "classical" / "tradeoff.png")
    print(f"-> {out}/tradeoff_*.csv, {FIGURES / 'classical' / 'tradeoff.png'}")


if __name__ == "__main__":
    main()
