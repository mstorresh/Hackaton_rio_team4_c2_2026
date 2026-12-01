"""BF-DCQO on a 4-stop window of each truck route of the vehicle-routing plan (src.classical.vrp).

The plan's quantum part of the VRP extension: "solved by quantum on a subset and classically with
OR-Tools at full size". A whole truck route (10-14 stops) needs 100-196 qubits in the position
encoding, so each route is cut into a window that fits: its first 4 stops after the depot, as an
open path from CEASA-RJ to the 5th stop (fixed ends). The window is the 16-qubit route problem of
src.quantum.qiskit.tsp_bfdcqo with an asymmetric "depot" row: d[0, i] = km from the start to stop i,
d[i, 0] = km from stop i to the end. Its exact optimum (Held-Karp) grades both OR-Tools' order
of those 4 stops and BF-DCQO's answer.

BF-DCQO as tsp_bfdcqo.py: penalty A = 1.0 x the longest valid path, h_x 0.5 (route-tuned), 3 Trotter steps,
alpha 0.1, 1,024 shots per round, at most 25 rounds, stop when the bias field repeats, answer =
lowest-energy shot (the exact order is never used to choose).

Usage (from the repository root, after python -m src.classical.vrp):
    python -m src.quantum.qiskit.vrp_bfdcqo
    python -m src.quantum.qiskit.vrp_bfdcqo --window 4 --seed 1

Writes results/quantum/vrp/<variant>/vrp_bfdcqo.json: per truck the window, its start and end,
OR-Tools' order and km, the exact order and km, BF-DCQO's answer, rounds, shots, gate counts, and
every parameter used.
"""
import argparse
import json
from types import SimpleNamespace

import numpy as np
import pandas as pd

from src.classical.tsp import held_karp, tour_length
from src.classical.vrp import distance_matrix, stops_table
from src.model.instance import DEFAULT_VARIANT, load
from src.paths import DATA, RESULTS
from src.quantum.qiskit.tsp_bfdcqo import solve as tsp_bfdcqo_solve


def window_matrix(D, start, stops, end):
    """(k+1) x (k+1) matrix, node 0 = the fixed ends: d[0, i] from start, d[i, 0] to end."""
    nodes = list(stops)
    d = D[np.ix_([start, *nodes], [start, *nodes])].copy()
    d[1:, 0] = D[nodes, end]
    d[0, 0] = 0.0
    return d


def truck_windows(variant=DEFAULT_VARIANT, k=4):
    """One window per joint truck route: dict(truck, drops, sites, end, d), d with node 0 = the fixed ends."""
    routes = pd.read_csv(RESULTS / "classical" / "vrp_routes.csv")
    summary = json.loads((RESULTS / "classical" / "vrp_summary.json").read_text())
    stops = stops_table(summary["new_cras"])
    ids = stops.index.tolist()
    depot = pd.read_csv(DATA / "depot.csv").iloc[0]
    D = distance_matrix(depot, stops, load("all47", variant).meta["detour_factor"])
    node = {s: ids.index(s) + 1 for s in ids}
    name = lambda i: "CEASA" if i == 0 else ids[i - 1]
    out = []
    for r in routes[routes.solver == "joint"].itertuples():
        seq = [node[s] for s in r.stops.split()]
        if len(seq) < k:
            continue
        win, end = seq[:k], (seq[k] if len(seq) > k else 0)
        out.append(dict(truck=int(r.truck), drops=int(r.drops), sites=[name(i) for i in win], end=name(end),
                        d=window_matrix(D, 0, win, end)))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--variant", default=DEFAULT_VARIANT)
    ap.add_argument("--window", type=int, default=4, help="stops per window (qubits = window^2)")
    ap.add_argument("--penalty-scale", type=float, default=1.0)
    ap.add_argument("--hx", type=float, default=0.5)
    ap.add_argument("--n-trot", type=int, default=3)
    ap.add_argument("--rounds", type=int, default=25)
    ap.add_argument("--alpha", type=float, default=0.1)
    ap.add_argument("--shots", type=int, default=1024)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()
    args.stop, args.no_cd = True, False

    out = []
    for w in truck_windows(args.variant, args.window):
        k, d, sites, end = args.window, w["d"], w["sites"], w["end"]
        ort_km = tour_length(d, [0, *range(1, k + 1), 0])          # OR-Tools' order of the window
        hk, hk_km = held_karp(d)
        res = tsp_bfdcqo_solve(args, SimpleNamespace(sites=sites, d=d, tier=f"vrp truck {w['truck']}",
                                                     variant=args.variant), sites)
        ans = res["answer"]
        relabel = lambda path: None if path is None else ["CEASA", *path[1:-1], end]
        rec = dict(truck=w["truck"], route_drops=w["drops"], window=sites, start="CEASA", end=end,
                   qubits=res["qubits"], ortools_order=["CEASA", *sites, end], ortools_km=ort_km,
                   exact_order=relabel(res["optimal_route"]), exact_km=hk_km,
                   ortools_is_optimal=bool(ort_km <= hk_km + 1e-9),
                   bfdcqo_order=relabel(ans["route"]), bfdcqo_km=ans["km"], bfdcqo_is_optimal=ans["is_optimal"],
                   found_in_round=ans["found_in_round"], stop_round=ans["stop_round"], shots_used=ans["shots_used"],
                   first_round_opt_in_shots=res["first_round_opt_in_shots"],
                   p_opt_last_round=res["round_results"][-1]["p_opt"],
                   p_valid_last_round=res["round_results"][-1]["p_valid"],
                   cx=res["round_results"][-1]["gates"]["cx"], penalty_A=res["penalty_A"])
        out.append(rec)
        print(f"truck {w['truck']}: window {sites} -> {end}: OR-Tools {ort_km:.2f} km, exact {hk_km:.2f} km, "
              f"BF-DCQO {ans['km']} km (optimal {ans['is_optimal']}, round {ans['found_in_round']}, "
              f"{ans['shots_used']} shots)")
    folder = RESULTS / "quantum" / "vrp" / args.variant
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / "vrp_bfdcqo.json"
    path.write_text(json.dumps(dict(
        windows=out, all_bfdcqo_optimal=all(w["bfdcqo_is_optimal"] for w in out),
        all_ortools_optimal=all(w["ortools_is_optimal"] for w in out),
        source="results/classical/vrp_routes.csv (solver = joint)",
        window_rule=f"first {args.window} stops after the depot, open path from CEASA-RJ to the next stop",
        params=dict(window=args.window, penalty_scale=args.penalty_scale, hx=args.hx, n_trot=args.n_trot,
                    rounds=args.rounds, alpha_cvar=args.alpha, shots=args.shots, seed=args.seed,
                    stop="when the bias field repeats", answer="lowest-energy shot")), indent=1, default=float))
    print(f"-> {path}")


if __name__ == "__main__":
    main()
