"""Capacitated vehicle routing (CVRP) from CEASA-RJ to every food facility, solved with OR-Tools.

The extension named in the approach plan ("Delivery route"): instead of one truck through the 3-4
new CRAS, a fleet serves the whole network, the 58 existing food facilities (53 community kitchens
and 5 popular restaurants, existing_food_facility = 1) plus the new CRAS of the all-47 exact
optimum (results/network/reference_optima.csv, or --sites). 62 stops by default.

Stated assumptions (the data has no truck, load or demand figures):
  - distance = detour factor (1.35, as the pipeline's inst.d) x straight-line km on x_km, y_km;
  - demand = 1 drop per stop. meals_served is a cumulative count since each kitchen opened and is
    missing for the restaurants, so it is no basis for loads;
  - capacity = --capacity drops per truck (default 14), fleet of --trucks (default 5); unused trucks
    are allowed. Objective: total km.

Solvers, all on the same matrix and scored by total km:
  joint      OR-Tools routing, first solution PATH_CHEAPEST_ARC, then GUIDED_LOCAL_SEARCH stopped after
             --solutions solutions (deterministic: the same routes on every machine; --seconds is only a
             safety cap) (heuristic: good, not proven optimal);
  by_area    the policy "one depot run per Planning Area": each area routed on its own with the same
             solver and ceil(stops / capacity) trucks, to show what the joint optimisation saves.
             RP03 and RP05 lie just outside the municipality (no planning_area in the data); they
             join the Planning Area of their nearest stop;
  one_truck  a single truck with no capacity, same solver. By the triangle inequality any set of
             depot tours can be merged into one tour no longer than their sum, so this (if solved to
             optimality) is a lower bound on the fleet's total; here it is a heuristic reference.

Usage (from the repository root):
    python -m src.classical.vrp
    python -m src.classical.vrp --trucks 4 --capacity 16 --solutions 20000

Writes results/classical/vrp_routes.csv (one row per truck and solver: stops in order, drops, km),
results/classical/vrp_summary.json (totals and every parameter) and figures/route/vrp.png.
"""
import argparse
import json
import math
import time

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from ortools.constraint_solver import pywrapcp, routing_enums_pb2

from src.classical.route_map import INK, INK_2, SITE_COLOURS, planning_areas
from src.classical.tsp import optimum_sites
from src.model.instance import DEFAULT_VARIANT, load
from src.paths import DATA, FIGURES, RESULTS


def stops_table(new_sites):
    fac = pd.read_csv(DATA / "public_facilities.csv").set_index("facility_id")
    existing = fac[fac.existing_food_facility == 1]
    new = fac.loc[new_sites]
    s = pd.concat([existing.assign(role="existing"), new.assign(role="new CRAS")])
    s = s[["kind", "name", "planning_area", "x_km", "y_km", "lat", "lon", "role"]].copy()
    s["area_assigned"] = s.planning_area.isna()          # RP03, RP05 lie just outside the municipality
    known = s[~s.area_assigned]
    for i in s.index[s.area_assigned]:                   # take the Planning Area of the nearest stop that has one
        dist = np.hypot(known.x_km - s.at[i, "x_km"], known.y_km - s.at[i, "y_km"])
        s.at[i, "planning_area"] = known.planning_area[dist.idxmin()]
    return s


def distance_matrix(depot, stops, detour):
    xy = np.vstack([[depot.x_km, depot.y_km], stops[["x_km", "y_km"]].to_numpy()])
    return detour * np.linalg.norm(xy[:, None, :] - xy[None, :, :], axis=2)


def solve(D, trucks, capacity, seconds, solutions):
    """OR-Tools CVRP on km matrix D (node 0 = depot), unit demand. Returns a list of routes (node lists, no depot)."""
    n = len(D)
    M = np.rint(D * 1000).astype(int)                    # metres: the solver works on integers
    man = pywrapcp.RoutingIndexManager(n, trucks, 0)
    rt = pywrapcp.RoutingModel(man)
    cb = rt.RegisterTransitCallback(lambda a, b: int(M[man.IndexToNode(a), man.IndexToNode(b)]))
    rt.SetArcCostEvaluatorOfAllVehicles(cb)
    if capacity is not None:
        dem = rt.RegisterUnaryTransitCallback(lambda a: 0 if man.IndexToNode(a) == 0 else 1)
        rt.AddDimensionWithVehicleCapacity(dem, 0, [capacity] * trucks, True, "load")
    prm = pywrapcp.DefaultRoutingSearchParameters()
    prm.first_solution_strategy = routing_enums_pb2.FirstSolutionStrategy.PATH_CHEAPEST_ARC
    prm.local_search_metaheuristic = routing_enums_pb2.LocalSearchMetaheuristic.GUIDED_LOCAL_SEARCH
    prm.solution_limit = solutions                       # stop rule that does not depend on machine speed
    prm.time_limit.FromSeconds(seconds)                  # safety cap only
    t0 = time.time()
    sol = rt.SolveWithParameters(prm)
    if time.time() - t0 > seconds - 1:
        print(f"warning: hit the {seconds}s safety cap; raise --seconds for a reproducible result")
    if sol is None:
        raise SystemExit("OR-Tools found no solution: raise --trucks or --capacity")
    routes = []
    for v in range(trucks):
        i, r = sol.Value(rt.NextVar(rt.Start(v))), []
        while not rt.IsEnd(i):
            r.append(man.IndexToNode(i))
            i = sol.Value(rt.NextVar(i))
        if r:
            routes.append(r)
    return routes


def route_km(D, r):
    path = [0, *r, 0]
    return float(sum(D[a, b] for a, b in zip(path[:-1], path[1:])))


def rows_for(solver, routes, D, ids):
    return [dict(solver=solver, truck=k + 1, drops=len(r), km=route_km(D, r),
                 stops=" ".join(ids[i - 1] for i in r)) for k, r in enumerate(routes)]


def plot(stops, depot, routes, D, path, title):
    fig, ax = plt.subplots(figsize=(13, 7.6))
    planning_areas(ax)
    lon = np.concatenate([[depot.lon], stops.lon.to_numpy()])
    lat = np.concatenate([[depot.lat], stops.lat.to_numpy()])
    handles = []
    for k, r in enumerate(routes):
        c = SITE_COLOURS[k % len(SITE_COLOURS)]
        p = [0, *r, 0]
        ax.plot(lon[p], lat[p], color=c, lw=2, zorder=3)
        handles.append(Line2D([], [], color=c, lw=2, label=f"truck {k + 1}: {len(r)} drops, {route_km(D, r):.0f} km"))
    ex = stops.role.to_numpy() == "existing"
    ax.scatter(lon[1:][ex], lat[1:][ex], s=28, c="white", edgecolor=INK, zorder=4)
    ax.scatter(lon[1:][~ex], lat[1:][~ex], s=150, marker="^", c="#ec4647", edgecolor="white", linewidth=1.5, zorder=5)
    ax.scatter(depot.lon, depot.lat, s=380, marker="*", c="gold", edgecolor=INK, zorder=6)
    handles += [Line2D([], [], ls="", marker="o", mfc="white", mec=INK, label="existing kitchen / restaurant"),
                Line2D([], [], ls="", marker="^", color="#ec4647", ms=10, label="new CRAS (all-47 optimum)"),
                Line2D([], [], ls="", marker="*", color="gold", mec=INK, ms=15, label="CEASA-RJ depot")]
    ax.legend(handles=handles, loc="lower left", fontsize=9, frameon=False)
    ax.set_title(title, fontsize=14, color=INK, loc="left", weight="bold")
    fig.text(0.01, 0.01, "Distances: 1.35 x straight line. One drop per stop (assumption). OR-Tools, guided local search.",
             fontsize=9, color=INK_2)
    fig.tight_layout()
    fig.savefig(path, dpi=170)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--variant", default=DEFAULT_VARIANT)
    ap.add_argument("--sites", nargs="+", help="new CRAS to add as stops (default: the all-47 exact optimum)")
    ap.add_argument("--trucks", type=int, default=5)
    ap.add_argument("--capacity", type=int, default=14, help="drops per truck")
    ap.add_argument("--solutions", type=int, default=5000, help="OR-Tools stops after this many solutions (deterministic)")
    ap.add_argument("--seconds", type=int, default=300, help="safety time cap per solve; a run that hits it is not reproducible")
    args = ap.parse_args()

    sites = args.sites or optimum_sites("all47", args.variant)
    detour = load("all47", args.variant).meta["detour_factor"]
    depot = pd.read_csv(DATA / "depot.csv").iloc[0]
    stops = stops_table(sites)
    ids = stops.index.tolist()
    D = distance_matrix(depot, stops, detour)
    n = len(stops)
    if args.trucks * args.capacity < n:
        raise SystemExit(f"{n} stops need trucks x capacity >= {n}")

    t = time.time()
    joint = solve(D, args.trucks, args.capacity, args.seconds, args.solutions)
    t_joint = time.time() - t
    by_area = []
    for a, grp in stops.groupby("planning_area"):
        nodes = [ids.index(i) + 1 for i in grp.index]
        sub = D[np.ix_([0, *nodes], [0, *nodes])]
        k = math.ceil(len(nodes) / args.capacity)
        by_area += [[nodes[i - 1] for i in r] for r in solve(sub, k, args.capacity, args.seconds, args.solutions)]
    one = solve(D, 1, None, args.seconds, args.solutions)

    rows = rows_for("joint", joint, D, ids) + rows_for("by_area", by_area, D, ids) + rows_for("one_truck", one, D, ids)
    df = pd.DataFrame(rows)
    df.to_csv(RESULTS / "classical" / "vrp_routes.csv", index=False)
    tot = df.groupby("solver", sort=False).agg(trucks=("truck", "size"), km=("km", "sum"), max_drops=("drops", "max"))
    summary = dict(stops=n, existing=int((stops.role == "existing").sum()), new_cras=sites,
                   km={s: float(r.km) for s, r in tot.iterrows()}, trucks_used={s: int(r.trucks) for s, r in tot.iterrows()},
                   joint_saves_vs_by_area_km=float(tot.km["by_area"] - tot.km["joint"]),
                   joint_over_one_truck=float(tot.km["joint"] / tot.km["one_truck"]),
                   joint_seconds=round(t_joint, 1),
                   params=dict(trucks=args.trucks, capacity=args.capacity, demand="1 drop per stop",
                               detour_factor=detour, distance="detour x straight-line km on x_km, y_km",
                               solver="OR-Tools routing, PATH_CHEAPEST_ARC + GUIDED_LOCAL_SEARCH",
                               solution_limit=args.solutions, time_cap_s=args.seconds,
                               note="stopped by solution count, so the routes are the same on every run"))
    (RESULTS / "classical" / "vrp_summary.json").write_text(json.dumps(summary, indent=1))
    print(tot.round(1).to_string())
    print(f"joint saves {summary['joint_saves_vs_by_area_km']:.1f} km against one run per Planning Area")
    out = FIGURES / "route"
    out.mkdir(parents=True, exist_ok=True)
    plot(stops, depot, joint, D, out / "vrp.png",
         f"{len(joint)} trucks from CEASA-RJ serve {n} food sites in {tot.km['joint']:.0f} km")
    print(f"-> {RESULTS / 'classical' / 'vrp_routes.csv'}, vrp_summary.json, {out / 'vrp.png'}")


if __name__ == "__main__":
    main()
