"""Fair benchmark on the instances where greedy fails: all 47 CRAS at p = 7-8 (two sensitivity weightings).

Success rate = share of independent runs whose final plan is the exact optimum (ILP, in decompose*.json).
Evaluations per run = candidate plans (or moves) looked at in one run, the common unit for "budget":
    greedy              deterministic: one answer; evaluations = 47 + 46 + ... over p steps
    sa_<k>              simulated annealing on the penalty-free QUBO with swap moves (src.quantum.compare.sa_swap),
                        k sweeps of 47 moves, RUNS runs, seed 0; wall time per run; evaluations = 47 k moves
    decomposition       src.quantum.qiskit.decompose --keep auto, one run per seed (0-4): split by Planning Area,
                        BF-DCQO on every stage (at most 20 qubits); evaluations = shots (one plan each)
    decomposition, exact sub-solves   the same split with every stage enumerated (classical control):
                        evaluations = the number of combinations enumerated, sum over stages of C(n, k)
    ilp                 the exact integer program (reference), solve time
The decomposition's runs must exist: python -m src.quantum.qiskit.decompose --variant <v> --p <p> --keep auto
[--seed s --tag _s<s>].

Usage (from the repository root):
    python -m src.quantum.greedy_fails_benchmark

Writes results/quantum/greedy_fails_benchmark.csv (instance, method, runs, success rate, mean and worst ratio
to the optimum, cost per run) and prints it.
"""
import json
import time
from math import comb

import numpy as np
import pandas as pd

from src.model.instance import load, qubo, true_objective
from src.paths import RESULTS
from src.quantum.compare import sa_swap

CASES = [("cutoff30_insecure", 7), ("cutoff30_insecure", 8), ("cutoff30_plan", 8)]
SWEEPS = [20, 200, 1000]
RUNS = 100
SEEDS = [0, 1, 2, 3, 4]
Q = RESULTS / "quantum" / "all47"


def main():
    rows = []
    for var, p in CASES:
        base = json.loads((Q / var / f"decompose_p{p}_kauto.json").read_text())
        opt = sorted(base["optimum"]["sites"])
        F_opt = base["optimum"]["F"]
        inst = load("all47", var)
        inst.p = p
        name = f"{var}, p = {p}"
        g = base["greedy"]
        rows.append(dict(instance=name, method="ilp (exact)", runs=1, success_rate=1.0, mean_ratio=1.0,
                         worst_ratio=1.0, evaluations_per_run=None,
                         cost_per_run=f"{base['optimum']['seconds']:.2f} s"))
        rows.append(dict(instance=name, method="greedy", runs=1, success_rate=float(g["is_optimum"]),
                         mean_ratio=g["ratio"], worst_ratio=g["ratio"],
                         evaluations_per_run=sum(inst.n - k for k in range(p)), cost_per_run="ms"))
        Q_, _ = qubo(inst, penalty=False)
        for k in SWEEPS:
            rng = np.random.default_rng(0)
            t0 = time.time()
            sets = [sa_swap(Q_, inst.n, p, k, rng) for _ in range(RUNS)]
            ms = 1000 * (time.time() - t0) / RUNS
            ratios = np.array([true_objective(inst, S) / F_opt for S in sets])
            hit = np.mean([sorted(inst.sites[j] for j in S) == opt for S in sets])
            rows.append(dict(instance=name, method=f"sa_{k}", runs=RUNS, success_rate=float(hit),
                             mean_ratio=float(ratios.mean()), worst_ratio=float(ratios.min()),
                             evaluations_per_run=k * inst.n, cost_per_run=f"{ms:.0f} ms"))
        dec = []
        for s in SEEDS:
            f = Q / var / f"decompose_p{p}_kauto{'' if s == 0 else f'_s{s}'}.json"
            if f.exists():
                dec.append(json.loads(f.read_text())["bfdcqo"])
        if dec:
            shots = [d["shots_total"] for d in dec]
            rows.append(dict(instance=name, method="decomposition + BF-DCQO", runs=len(dec),
                             success_rate=float(np.mean([d["is_optimum"] for d in dec])),
                             mean_ratio=float(np.mean([d["ratio"] for d in dec])),
                             worst_ratio=float(min(d["ratio"] for d in dec)),
                             evaluations_per_run=f"{min(shots)}-{max(shots)}",
                             cost_per_run=f"{min(shots):,}-{max(shots):,} shots, <= 20 qubits"))
        ctl = base["exact_control"]
        n_enum = sum(comb(r["n"], r["p"]) for r in ctl["stage1"] if r["n"] > r["p"]) + comb(ctl["stage2"]["n"], p)
        rows.append(dict(instance=name, method="decomposition, exact sub-solves", runs=1,
                         success_rate=float(ctl["is_optimum"]), mean_ratio=ctl["ratio"], worst_ratio=ctl["ratio"],
                         evaluations_per_run=n_enum, cost_per_run="deterministic"))
    df = pd.DataFrame(rows)
    path = RESULTS / "quantum" / "greedy_fails_benchmark.csv"
    df.to_csv(path, index=False)
    with pd.option_context("display.width", 200, "display.max_colwidth", 40):
        print(df.round(4).to_string(index=False))
    print(f"-> {path}")


if __name__ == "__main__":
    main()
