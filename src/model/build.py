"""Build the site-selection instances (demand weights, gain matrix, site values, distances).

Usage (from the repository root):
    python -m src.model.build                          # default: 30-min cutoff, food-insecure head-count weights
    python -m src.model.build --weights plan           # previous default: x affordability x food environment
    python -m src.model.build --access decay --tau 20  # smooth decay exp(-t/tau)
    python -m src.model.build --weights pop            # every resident counts the same
    python -m src.model.build --tiers scale all47      # only the scaling series and all 47 CRAS

Writes results/network/<tier>/<variant>/instance.npz and meta.json. Tiers:
    small, medium   the challenge tiers from tiers.json (N = 10, p = 3 and N = 20, p = 4)
    n06 ... n24     scaling series: the first N sites of SCALE_ORDER, p = 3 (--scale-p)
    all47           every CRAS with travel times, p = 4 (--all-p), for decomposition
SCALE_ORDER is the medium tier's 20 sites, then the other CRAS by ID, so each scaling
instance contains the smaller ones and n10 is the small tier. By default the default
variant builds every tier and the other variants only small and medium.

Weights (--weights), see docs/qubo_design.md decision 6:
    insecure  residents x Planning Area food-insecurity share (default since 2026-11-30):
              the objective is then exactly "food-insecure residents newly within T min"
    plan      insecure x affordability x food environment (the approach plan's formula; the
              default before 2026-11-30, kept as a sensitivity variant)
    pop       every resident counts the same
Variant names look like cutoff30_insecure or decay20_pop. Load them with
src.model.instance.load(). The modelling choices are in docs/qubo_design.md.
"""
import argparse
import json
from itertools import combinations

import numpy as np
import pandas as pd

from src.paths import DATA, RESULTS

DETOUR = 1.35        # road km per straight-line km (stated assumption, no road network supplied)
FOOD_RADIUS_KM = 1.0  # outlets counted for the food environment
K_IMPUTE = 6          # neighbours used to fill missing income (one H3 ring)
SCALE_N = range(6, 25)  # sizes of the scaling series
DEFAULT_VARIANT = "cutoff30_insecure"  # keep in step with src/model/instance.py


def load_data():
    hexes = pd.read_csv(DATA / "hexagons.csv")
    tt = pd.read_csv(DATA / "travel_times_bus_rail.csv", index_col="hex_id")
    assert (tt.index == hexes.hex_id).all(), "travel-time rows must follow hexagons.csv"
    return dict(
        hexes=hexes, tt=tt,
        fac=pd.read_csv(DATA / "public_facilities.csv").set_index("facility_id"),
        outlets=pd.read_csv(DATA / "food_outlets.csv"),
        fi=pd.read_csv(DATA / "food_insecurity_by_planning_area.csv").set_index("planning_area"),
        depot=pd.read_csv(DATA / "depot.csv").iloc[0],
        basket=pd.read_csv(DATA / "prices.csv").set_index("item").loc["basic_food_basket", "value"],
        tiers=json.loads((DATA / "tiers.json").read_text()),
    )


def impute_income(hexes):
    """Missing per-capita income -> population-weighted mean of the K nearest hexagons with income.

    The 132 hexagons without income (13 k residents) link only to census tracts that have no
    income either, so the tracts cannot fill them.
    """
    inc = hexes.income_pc_2022.to_numpy().copy()
    miss = np.isnan(inc)
    xy = hexes[["x_km", "y_km"]].to_numpy()
    pop = hexes.population_2022.to_numpy()
    have = np.flatnonzero(~miss)
    for i in np.flatnonzero(miss):
        nn = have[np.argsort(np.hypot(*(xy[have] - xy[i]).T))[:K_IMPUTE]]
        inc[i] = np.average(inc[nn], weights=pop[nn])
    return inc, miss


def food_environment(hexes, outlets):
    """1 - fresh / (fresh + ultra + 1), counting outlets within FOOD_RADIUS_KM. High = desert or swamp."""
    hx, hy = hexes.x_km.to_numpy()[:, None], hexes.y_km.to_numpy()[:, None]
    near = np.hypot(hx - outlets.x_km.to_numpy(), hy - outlets.y_km.to_numpy()) <= FOOD_RADIUS_KM
    fresh = near[:, (outlets.category == "fresh").to_numpy()].sum(axis=1)
    ultra = near[:, (outlets.category == "ultra_processed").to_numpy()].sum(axis=1)
    return 1 - fresh / (fresh + ultra + 1)


def demand_weights(D, scheme):
    """w_i, plus the residents and food-insecure residents of each hexagon."""
    hexes = D["hexes"]
    pop = hexes.population_2022.to_numpy()
    insec = (D["fi"].moderate + D["fi"].severe).loc[hexes.planning_area].to_numpy() / 100
    if scheme == "pop":
        return pop.astype(float), pop, pop * insec, {}
    if scheme == "insecure":     # food-insecure residents: what the headline counts
        return (pop * insec).astype(float), pop, pop * insec, {}
    inc, miss = impute_income(hexes)
    afford = np.minimum(1.0, D["basket"] / inc)
    env = food_environment(hexes, D["outlets"])
    w = pop * insec * afford * env
    stats = dict(imputed_income_hexes=int(miss.sum()), imputed_income_pop=float(pop[miss].sum()),
                 mean_affordability=float(np.average(afford, weights=pop)),
                 mean_food_environment=float(np.average(env, weights=pop)))
    return w, pop, pop * insec, stats


def access(t, kind, T, tau):
    """A(t); blank travel times (not reachable in 60 min) give 0 under both forms."""
    t = np.asarray(t, float)
    A = (t <= T).astype(float) if kind == "cutoff" else np.exp(-t / tau)
    return np.where(np.isnan(t), 0.0, A)


def all_cras(D):
    """Every CRAS with travel times, in SCALE_ORDER: the medium tier's sites, then the rest by ID."""
    fac, medium = D["fac"], D["tiers"]["medium"]["candidate_sites"]
    pool = fac.index[(fac.kind == "social_assistance") & (fac.travel_times_available == 1)]
    assert len(pool) == 47 and set(pool) <= set(D["tt"].columns) and set(medium) <= set(pool)
    return list(medium) + sorted(set(pool) - set(medium))


def tier_specs(D, groups, scale_p, all_p):
    """{tier name: (sites, p)} for the requested groups."""
    specs, order = {}, all_cras(D)
    for g in groups:
        if g in ("small", "medium"):
            specs[g] = (D["tiers"][g]["candidate_sites"], D["tiers"][g]["p"])
        elif g == "scale":
            specs.update({f"n{n:02d}": (order[:n], scale_p) for n in SCALE_N})
        elif g == "all47":
            specs["all47"] = (order, all_p)
    return specs


def build_tier(D, sites, w, pop, insecure, args):
    tt, fac, n = D["tt"], D["fac"], len(sites)
    existing = fac.index[fac.existing_food_facility == 1]

    # gain over the best existing facility
    A_ex = access(tt[existing], args.access, args.T, args.tau).max(axis=1)
    G = np.clip(access(tt[sites], args.access, args.T, args.tau) - A_ex[:, None], 0, None)
    t_ex = tt[existing].min(axis=1).to_numpy()
    new30 = (tt[sites].to_numpy() <= args.T) & ~(t_ex <= args.T)[:, None]

    v = w @ G
    overlap = np.zeros((n, n))
    for j, k in combinations(range(n), 2):
        overlap[j, k] = overlap[k, j] = w @ np.minimum(G[:, j], G[:, k])
    triple = np.zeros((n, n, n))
    for j, k, l in combinations(range(n), 3):
        val = w @ np.minimum(np.minimum(G[:, j], G[:, k]), G[:, l])
        for a, b, c in [(j, k, l), (j, l, k), (k, j, l), (k, l, j), (l, j, k), (l, k, j)]:
            triple[a, b, c] = val

    xy = np.vstack([D["depot"][["x_km", "y_km"]].to_numpy(float), fac.loc[sites, ["x_km", "y_km"]].to_numpy(float)])
    d = DETOUR * np.hypot(*(xy[:, None, :] - xy[None, :, :]).transpose(2, 0, 1))

    return dict(w=w, G=G.astype(np.float32), pop=pop, insecure=insecure, new30=new30,
                v=v, overlap=overlap, triple=triple, d=d)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--access", choices=["cutoff", "decay"], default="cutoff")
    ap.add_argument("--T", type=int, default=30, help="cutoff in minutes (also used for the newly-served count)")
    ap.add_argument("--tau", type=float, default=20.0, help="decay constant in minutes")
    ap.add_argument("--weights", choices=["insecure", "plan", "pop"], default="insecure")
    ap.add_argument("--tiers", nargs="+", choices=["small", "medium", "scale", "all47"],
                    help="tier groups to build (default: all for the default variant, else small medium)")
    ap.add_argument("--scale-p", type=int, default=3, help="sites to open in the scaling series")
    ap.add_argument("--all-p", type=int, default=4, help="sites to open in the all47 instance")
    args = ap.parse_args()
    variant = f"{args.access}{args.T if args.access == 'cutoff' else int(args.tau)}_{args.weights}"
    groups = args.tiers or (["small", "medium", "scale", "all47"] if variant == DEFAULT_VARIANT
                            else ["small", "medium"])

    D = load_data()
    w, pop, insecure, wstats = demand_weights(D, args.weights)
    for tier, (sites, p) in tier_specs(D, groups, args.scale_p, args.all_p).items():
        arrays = build_tier(D, sites, w, pop, insecure, args)
        out = RESULTS / "network" / tier / variant
        out.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(out / "instance.npz", **arrays)
        meta = dict(
            tier=tier, variant=variant, sites=sites, p=p,
            access=dict(kind=args.access, T_min=args.T, tau_min=args.tau if args.access == "decay" else None),
            weights=args.weights, weight_stats=wstats,
            detour_factor=DETOUR, food_radius_km=FOOD_RADIUS_KM,
            coverage_scale=float(arrays["v"].max()), distance_scale=float(arrays["d"].max()),
            site_ap=fac_ap(D, sites),
        )
        (out / "meta.json").write_text(json.dumps(meta, indent=1))
        print(f"{tier}/{variant}: N={len(sites)}, p={p}, max v={meta['coverage_scale']:.4g} -> {out}")


def fac_ap(D, sites):
    return {s: int(D["fac"].loc[s, "planning_area"]) for s in sites}


if __name__ == "__main__":
    main()
