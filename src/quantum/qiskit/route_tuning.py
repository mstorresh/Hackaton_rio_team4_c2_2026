"""Tune BF-DCQO for the delivery route: sweep the transverse field h_x and the penalty scale A.

The route BF-DCQO (src.quantum.qiskit.tsp_bfdcqo, src.quantum.qiskit.vrp_bfdcqo) reuses h_x = 0.25 from the
site-selection tuning and A = 0.5 x the longest valid tour; neither was tuned for routes, and on
one truck window (truck 4) it never samples the optimum. This script runs the same BF-DCQO over a
grid of (h_x, A scale) and seeds on every route instance we have:
    small, medium   the depot-fixed tour through the tier's exact optimum (9 and 16 qubits)
    truck 1..5      the 4-stop window of each joint truck route of src.classical.vrp (16 qubits)
Everything else as tsp_bfdcqo.py: 3 Trotter steps, alpha 0.1, 1,024 shots per round, at most 25
rounds, stop when the bias field repeats, answer = lowest-energy shot (Held-Karp only grades it).

Usage (from the repository root, after python -m src.classical.vrp):
    python -m src.quantum.qiskit.route_tuning
    python -m src.quantum.qiskit.route_tuning --hx 0.25 0.5 1.0 --scale 0.5 1.0 1.5 --seeds 0 1 2

Writes results/quantum/route_tuning_<variant>.csv (one row per instance, h_x, A scale and seed: answer
optimal?, km ratio to the optimum, round the optimum was first sampled, stop round, shots, final
P(opt) and valid share) and prints a summary per (h_x, A scale).
"""
import argparse
import contextlib
import io
from argparse import Namespace
from types import SimpleNamespace

import pandas as pd

from src.classical.tsp import optimum_sites
from src.model.instance import DEFAULT_VARIANT, load
from src.paths import RESULTS
from src.quantum.qiskit.tsp_bfdcqo import solve as tsp_bfdcqo_solve
from src.quantum.qiskit.vrp_bfdcqo import truck_windows


def instances(variant):
    out = []
    for tier in ["small", "medium"]:
        inst = load(tier, variant)
        out.append((tier, inst, optimum_sites(tier, variant)))
    for w in truck_windows(variant):
        sites = w["sites"]
        out.append((f"truck {w['truck']}", SimpleNamespace(sites=sites, d=w["d"], tier=f"truck {w['truck']}",
                                                         variant=variant), sites))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--variant", default=DEFAULT_VARIANT)
    ap.add_argument("--hx", type=float, nargs="+", default=[0.25, 0.5, 1.0])
    ap.add_argument("--scale", type=float, nargs="+", default=[0.5, 1.0, 1.5], help="A = scale x longest valid tour")
    ap.add_argument("--seeds", type=int, nargs="+", default=[0, 1, 2])
    ap.add_argument("--rounds", type=int, default=25)
    ap.add_argument("--shots", type=int, default=1024)
    args = ap.parse_args()

    rows = []
    for name, inst, sites in instances(args.variant):
        for hx in args.hx:
            for scale in args.scale:
                for seed in args.seeds:
                    run = Namespace(penalty_scale=scale, hx=hx, n_trot=3, rounds=args.rounds, alpha=0.1,
                                    shots=args.shots, seed=seed, stop=True, no_cd=False)
                    with contextlib.redirect_stdout(io.StringIO()):
                        res = tsp_bfdcqo_solve(run, inst, sites)
                    ans, last = res["answer"], res["round_results"][-1]
                    rows.append(dict(instance=name, qubits=res["qubits"], hx=hx, A_scale=scale, seed=seed,
                                     optimal=bool(ans["is_optimal"]),
                                     km_ratio=(ans["km"] / res["optimal_km"]) if ans["km"] else None,
                                     first_round_opt_sampled=res["first_round_opt_in_shots"],
                                     stop_round=ans["stop_round"], shots=ans["shots_used"],
                                     p_opt_last=last["p_opt"], p_valid_last=last["p_valid"]))
                    r = rows[-1]
                    print(f"{name:8s} h_x {hx:<4} A {scale:<4} seed {seed}: optimal {r['optimal']!s:5s} "
                          f"ratio {r['km_ratio'] or float('nan'):.3f}, stop {r['stop_round']}, {r['shots']} shots",
                          flush=True)
    df = pd.DataFrame(rows)
    path = RESULTS / "quantum" / f"route_tuning_{args.variant}.csv"
    df.to_csv(path, index=False)
    summ = df.groupby(["hx", "A_scale"]).agg(optimal=("optimal", "mean"), worst_ratio=("km_ratio", "max"),
                                             mean_shots=("shots", "mean"), runs=("optimal", "size"))
    print(summ.round(3).to_string())
    print(f"-> {path}")


if __name__ == "__main__":
    main()
