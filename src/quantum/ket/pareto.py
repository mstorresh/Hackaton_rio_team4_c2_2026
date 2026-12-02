"""Multi-objective QAOA for the coverage vs delivery-route trade-off (after Kotil et al. 2025), with Ket.

Ket port of src.quantum.qiskit.pareto: the same recipe on src.quantum.ket.qaoa (Ket dense statevector).

Two objectives over the sets S of p open CRAS: maximise F(S) (food-insecure residents newly within
reach, the true objective) and minimise km(S) (the exact route from CEASA-RJ). The exact Pareto front
and every set's (F, km) come from src.classical.tradeoff (results/classical/tradeoff_<tier>.csv).

Recipe of Kotil et al. (arXiv 2503.22797), with m = 2 objectives:
  1. draw random weights c ~ U(0, 1) (uniform on the 1-simplex) and form the weighted-sum QUBO
     (1 - c) coverage + c distance, i.e. the QUBO of src.core.instance with beta = c / (1 - c);
  2. run XY-mixer QAOA (Dicke start, every sample has exactly p sites) with angles trained once on the
     small tier (results/quantum/ket/small/<variant>/qaoa_xy_gibbs.json, gamma in units of 1/sigma),
     transferred without re-optimisation; draw --shots shots per c;
  3. pool all samples and keep the non-dominated sets.
Quality: hypervolume (HV) of the non-dominated (F, km) points against the reference point
(min F, max km) over all sets, as a share of the exact front's HV, against the number of samples.

Baselines, same sample budget: uniformly random valid sets (5 seeds), and the weighted-sum method (WSM)
solved exactly (every Pareto point that is optimal for some weight, i.e. the supported points: the
best any weighted-sum solver can reach). Front points are marked supported (on the convex hull of the
front) or non-supported (only the samples, or an exact multi-objective method, can reach them).

Usage (from the repository root, after src.classical.tradeoff and the small-tier XY run of src.quantum.ket.qaoa):
    python -m src.quantum.ket.pareto                          # small and medium, 60 weights x 200 shots, depth 3
    python -m src.quantum.ket.pareto --tier medium --weights 100 --shots 100

Writes results/quantum/ket/<tier>/<variant>/pareto_qaoa.json (parameters, HV curves, front recovery) and
figures/quantum/ket/pareto.png.
"""
import argparse
import json
import time
from math import comb

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from src.core.instance import DEFAULT_VARIANT, load
from src.core.paths import FIGURES, RESULTS
from src.quantum.ket.qaoa import QAOA

FRONT, QPU, RAND, WSM, ALL, INK, INK2 = "#257de0", "#f47230", "#9c9c9c", "#1f1f1f", "#d9d9d9", "#1f1f1f", "#6b6b6b"


def nondominated(F, km):
    """Indices of the points no other point beats on both objectives (max F, min km)."""
    order = np.lexsort((-F, km))
    keep, best = [], -np.inf
    for i in order:
        if F[i] > best + 1e-9:
            keep.append(i)
            best = F[i]
    return np.array(keep, int)


def hypervolume(F, km, ref):
    """Area dominated by the points (max F, min km) above the reference point ref = (F_ref, km_ref)."""
    if len(F) == 0:
        return 0.0
    nd = nondominated(np.asarray(F), np.asarray(km))
    f, k = np.asarray(F)[nd], np.asarray(km)[nd]                 # sorted by km ascending, F ascending
    prev = np.concatenate([[ref[0]], f[:-1]])
    return float(np.sum((f - prev) * (ref[1] - k)))


def supported(F, km, steps=20001):
    """Front points that maximise w F/F_scale - (1 - w) km/km_scale for some w in [0, 1] (the convex hull)."""
    Fs, ks = F / F.max(), km / km.max()
    hit = set()
    for w in np.linspace(0, 1, steps):
        hit.add(int(np.argmax(w * Fs - (1 - w) * ks)))
    return np.array(sorted(hit), int)


def run(tier, args):
    inst = load(tier, args.variant)
    table = pd.read_csv(RESULTS / "classical" / f"tradeoff_{tier}.csv").set_index("sites")
    assert len(table) == comb(inst.n, inst.p), "needs every set in tradeoff_<tier>.csv (small and medium)"
    ref = (float(table.F.min()), float(table.km.max()))
    front = table[table.pareto].sort_values("km")
    hv_front = hypervolume(front.F.values, front.km.values, ref)
    sup = front.iloc[supported(front.F.values, front.km.values)]
    angles_file = RESULTS / "quantum" / "ket" / "small" / args.variant / "qaoa_xy_gibbs.json"
    angles = json.loads(angles_file.read_text())
    row = next(r for r in angles["depths"] if r["depth"] == args.depth)
    u = np.array(row["gammas_scaled"] + row["betas"])
    key = lambda b: "+".join(inst.sites[j] for j in range(inst.n) if b >> j & 1)

    rng = np.random.default_rng(args.seed)
    cs = np.minimum(rng.uniform(0, 1, args.weights), 0.98)       # cap: beta <= 49
    samples, t0 = [], time.time()
    for k, c in enumerate(cs):
        q = QAOA(inst, "xy", args.depth, beta_dist=float(c / (1 - c)))
        P = q.probabilities_scaled(u)
        draws = rng.choice(len(P), size=args.shots, p=P / P.sum())
        samples += [key(b) for b in draws]
        if k % 10 == 0:
            print(f"{tier}: weight {k + 1}/{len(cs)} (c = {c:.2f}), {time.time() - t0:.0f}s", flush=True)
    sF, sk = table.loc[samples, "F"].values, table.loc[samples, "km"].values

    budgets = np.unique(np.round(np.geomspace(1, len(samples), 40)).astype(int))
    hv_q = [hypervolume(sF[:n], sk[:n], ref) / hv_front for n in budgets]
    keys = np.array(table.index)
    hv_r = []
    for s in range(5):
        r = np.random.default_rng(1000 + s).choice(len(keys), size=len(samples))
        rF, rk = table.F.values[r], table.km.values[r]
        hv_r.append([hypervolume(rF[:n], rk[:n], ref) / hv_front for n in budgets])
    hv_wsm = hypervolume(sup.F.values, sup.km.values, ref) / hv_front

    pooled = sorted(set(samples))
    pf, pk = table.loc[pooled, "F"].values, table.loc[pooled, "km"].values
    nd = [pooled[i] for i in nondominated(pf, pk)]
    found = set(nd) & set(front.index)
    out = dict(tier=tier, variant=args.variant, n=inst.n, p=inst.p, sets=len(table),
               method="XY-mixer QAOA (Ket), small-tier angles transferred without re-optimisation, random weights c",
               depth=args.depth, angles_from=str(angles_file),
               weights=args.weights, shots_per_weight=args.shots, samples=len(samples), seed=args.seed,
               c_values=cs.tolist(), reference_point=dict(F=ref[0], km=ref[1]), hv_front=hv_front,
               front=list(front.index), supported=list(sup.index),
               non_supported=[s for s in front.index if s not in set(sup.index)],
               qaoa=dict(hv_share=hv_q[-1], distinct_sets=len(pooled), nondominated=nd,
                         front_points_found=sorted(found),
                         supported_found=sorted(found & set(sup.index)),
                         non_supported_found=sorted(found - set(sup.index))),
               random_hv_share_mean=float(np.mean([h[-1] for h in hv_r])),
               wsm_exact_hv_share=hv_wsm, wsm_exact_points=len(sup),
               curve=dict(samples=budgets.tolist(), qaoa=hv_q, random_mean=np.mean(hv_r, axis=0).tolist(),
                          random_min=np.min(hv_r, axis=0).tolist(), random_max=np.max(hv_r, axis=0).tolist()))
    folder = RESULTS / "quantum" / "ket" / tier / args.variant
    (folder / "pareto_qaoa.json").write_text(json.dumps(out, indent=1))
    print(f"{tier}: front {len(front)} points ({len(sup)} supported); QAOA found {len(found)} "
          f"({len(found & set(sup.index))} supported, {len(found - set(sup.index))} non-supported) in {len(samples):,} "
          f"samples; HV share QAOA {hv_q[-1]:.4f}, random {out['random_hv_share_mean']:.4f}, exact WSM {hv_wsm:.4f}",
          flush=True)
    return out, table, front, sup, (sF, sk)


def figure(results, path):
    fig, axes = plt.subplots(2, len(results), figsize=(7 * len(results), 10), squeeze=False)
    for col, (out, table, front, sup, (sF, sk)) in enumerate(results):
        ax = axes[0][col]
        ax.scatter(table.km, table.F / 1e3, s=5, c=ALL, lw=0, rasterized=True, label="every possible set")
        ax.plot(front.km, front.F / 1e3, "-", c=FRONT, lw=1.5, zorder=2, label="exact Pareto front")
        ns = front.drop(index=sup.index)
        ax.scatter(sup.km, sup.F / 1e3, s=60, c=FRONT, zorder=3, label="supported (a weighted sum reaches it)")
        ax.scatter(ns.km, ns.F / 1e3, s=60, facecolor="white", edgecolor=FRONT, lw=2, zorder=3,
                   label="non-supported (no weighted sum reaches it)")
        nd = table.loc[out["qaoa"]["nondominated"]]
        ax.scatter(nd.km, nd.F / 1e3, s=150, facecolor="none", edgecolor=QPU, lw=2, zorder=4,
                   label="non-dominated QAOA samples")
        ax.set_title(f"{out['tier']}: {out['samples']:,} QAOA samples ({out['weights']} weights x "
                     f"{out['shots_per_weight']} shots, depth {out['depth']})\nfind {len(out['qaoa']['front_points_found'])} "
                     f"of {len(front)} front points", fontsize=10, color=INK, loc="left")
        ax.set_xlabel("delivery route (km)", color=INK2)
        ax.set_ylabel("food-insecure residents newly within 30 min (k)", color=INK2)
        ax.legend(loc="lower right", fontsize=8, frameon=False)
        ax = axes[1][col]
        c = out["curve"]
        ax.plot(c["samples"], c["qaoa"], "-", c=QPU, lw=2, label="QAOA, random weights, transferred angles")
        ax.plot(c["samples"], c["random_mean"], "-", c=RAND, lw=2, label="random valid sets (mean of 5)")
        ax.fill_between(c["samples"], c["random_min"], c["random_max"], color=RAND, alpha=0.25, lw=0)
        ax.axhline(out["wsm_exact_hv_share"], c=WSM, ls="--", lw=1.2,
                   label=f"weighted sum solved exactly ({out['wsm_exact_points']} supported points)")
        ax.axhline(1, c=FRONT, ls=":", lw=1.2, label="exact front")
        ax.set_xscale("log")
        ax.set_xlabel("samples", color=INK2)
        ax.set_ylabel("hypervolume, share of the exact front", color=INK2)
        ax.set_ylim(min(0.5, min(c["random_mean"][3], c["qaoa"][3])), 1.01)
        ax.legend(loc="lower right", fontsize=8, frameon=False)
        for a in axes[:, col]:
            for side in ["top", "right"]:
                a.spines[side].set_visible(False)
            a.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tier", nargs="+", default=["small", "medium"])
    ap.add_argument("--variant", default=DEFAULT_VARIANT)
    ap.add_argument("--depth", type=int, default=3, help="QAOA depth (angles from the small-tier XY run)")
    ap.add_argument("--weights", type=int, default=60, help="random weight vectors c")
    ap.add_argument("--shots", type=int, default=200, help="shots per weight")
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()
    results = [run(t, args) for t in args.tier]
    FIGURES.joinpath("quantum", "ket").mkdir(parents=True, exist_ok=True)
    figure(results, FIGURES / "quantum" / "ket" / "pareto.png")
    print(f"-> {FIGURES / 'quantum' / 'ket' / 'pareto.png'}")


if __name__ == "__main__":
    main()
