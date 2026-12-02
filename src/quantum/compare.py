"""Compare the QAOA results with simple classical references, on the same instances and metrics.

Usage (from the repository root, after src.quantum.qiskit.qaoa, src.quantum.qiskit.scaling and src.quantum.figures):
    python -m src.quantum.compare

Every method is scored with the true objective F(S) (src.model.instance.true_objective) against
the exact optimum S*, with the same metrics as the QAOA runs:
    p_opt        probability that one run / shot returns S*
    runs_99      runs (or shots) needed to see S* at least once with 99 % probability
    mean_ratio   mean F / F(S*) (QAOA: over valid samples only; see p_valid)
    ms_per_run   wall time of one classical run (QAOA: not comparable, see the README)
    training_evals  statevector evaluations spent tuning QAOA angles (up to this depth, plus the tier they
                 were transferred from); 0 for methods with nothing to tune. Each one would cost ~10^3
                 shots on hardware, which runs_99 does not include.
    BF-DCQO over seeds (if src.quantum.qiskit.bfdcqo_seeds has been run): seeds, seeds_answer_opt
                 (runs whose answer is S*), shots_until_seen_median, shots_used_median and
                 p_random_valid_same_shots (random valid sets with the same shots). The p_opt of a
                 BF-DCQO row is its last round, after the bias field has converged on the incumbent.

Classical references, kept minimal on purpose: the proper classical baselines (greedy,
interchange, simulated annealing, ILP on this model) belong to the classical workstream
(src/classical/); these are only quick yardsticks for the QAOA numbers.
    exhaustive   every C(N, p) set (exact)
    greedy       add the site with the largest gain in F, p times
    sa_<k>       simulated annealing on the same penalty-free QUBO as XY-QAOA, swap moves (always
                 p open), k sweeps, linear temperature schedule from max|Q| to 0; RUNS runs, seed 0
    random       a uniformly random valid set

Quantum rows: QAOA at depth QAOA_DEPTH (from summary_<variant>.csv and the scaling run), and the
last round of BF-DCQO and of its no-CD ablation (src.quantum.qiskit.bfdcqo), small, medium and n22;
on all47, the two-stage decomposition (src.quantum.qiskit.decompose) with BF-DCQO and with exact sub-solves.

Writes results/quantum/compare_<variant>.csv.
"""
import json
import time
from math import comb

import numpy as np
import pandas as pd

from src.model.check import all_scores
from src.model.instance import DEFAULT_VARIANT, load, qubo, true_objective
from src.paths import RESULTS
from src.quantum.qiskit.qaoa import shots_to_99

TIERS = ["small", "medium", "n22", "all47"]
SWEEPS = [1, 5, 20]
SEED = 0
QAOA_DEPTH = 4  # depth reported for the small and medium tiers (n22: the scaling run's depth)


def greedy(inst):
    S = []
    for _ in range(inst.p):
        S.append(max((j for j in range(inst.n) if j not in S), key=lambda j: true_objective(inst, S + [j])))
    return S


def sa_swap(Q, n, p, sweeps, rng):
    """Simulated annealing on x^T Q x with swap moves, so exactly p sites stay open."""
    Qs = np.triu(Q, 1)
    Qs = Qs + Qs.T
    d = np.diag(Q)
    energy = lambda x: d[x].sum() + Qs[np.ix_(x, x)].sum() / 2
    x = np.zeros(n, bool)
    x[rng.choice(n, p, replace=False)] = True
    e, T0, steps = energy(x), np.abs(Q).max(), sweeps * n
    for s in range(steps):
        T = T0 * (1 - s / steps) + 1e-9
        y = x.copy()
        y[rng.choice(np.flatnonzero(x))] = False
        y[rng.choice(np.flatnonzero(~x))] = True
        f = energy(y)
        if f < e or rng.random() < np.exp(-(f - e) / T):
            x, e = y, f
    return np.flatnonzero(x)


def classical_rows(inst, rng):
    t = time.time()
    sets, F = all_scores(inst)
    t_ex = time.time() - t
    F_opt, opt = F.max(), tuple(sets[F.argmax()])
    base = dict(tier=inst.tier, n=inst.n, p=inst.p)
    rows = [dict(base, method="exhaustive", p_opt=1.0, runs_99=1.0, mean_ratio=1.0, p_valid=1.0,
                 ms_per_run=1000 * t_ex, params=f"{len(F)} sets")]
    t = time.time()
    g = greedy(inst)
    rows.append(dict(base, method="greedy", p_opt=float(tuple(sorted(g)) == opt), runs_99=1.0,
                     mean_ratio=true_objective(inst, g) / F_opt, p_valid=1.0,
                     ms_per_run=1000 * (time.time() - t), params="deterministic"))
    Q, _ = qubo(inst, penalty=False)
    runs = 300 if inst.n <= 22 else 100
    for k in SWEEPS:
        t = time.time()
        res = [sa_swap(Q, inst.n, inst.p, k, rng) for _ in range(runs)]
        ms = 1000 * (time.time() - t) / runs
        hit = np.mean([tuple(sorted(S)) == opt for S in res])
        rows.append(dict(base, method=f"sa_{k}", p_opt=hit, runs_99=shots_to_99(hit),
                         mean_ratio=np.mean([true_objective(inst, S) for S in res]) / F_opt, p_valid=1.0,
                         ms_per_run=ms, params=f"{k} sweeps, {runs} runs, seed {SEED}"))
    rows.append(dict(base, method="random", p_opt=1 / len(F), runs_99=shots_to_99(1 / len(F)),
                     mean_ratio=F.mean() / F_opt, p_valid=1.0, ms_per_run=np.nan, params="uniform valid set"))
    return rows


def training_evals(tier, mixer, depth, variant):
    """Statevector evaluations spent tuning the angles up to `depth` (each depth starts from the one below),
    plus those of the tier the angles were transferred from. On hardware each one costs ~10^3 shots."""
    path = RESULTS / "quantum" / tier / variant / f"qaoa_{mixer}_gibbs.json"
    if not path.exists():
        return np.nan
    run = json.loads(path.read_text())
    n = sum(d["evaluations"] for d in run["depths"] if d["depth"] <= depth)
    src = run.get("angles_from")
    if src:
        n += training_evals(src.split("/")[2], mixer, depth, variant)
    return n


def bfdcqo_seed_stats(variant):
    """{(tier, cd): row} from src.quantum.qiskit.bfdcqo_seeds, if it has been run."""
    path = RESULTS / "quantum" / f"bfdcqo_seeds_summary_{variant}.csv"
    if not path.exists():
        return {}
    return {(r.tier, bool(r.cd)): r for r in pd.read_csv(path).itertuples()}


def qaoa_rows(variant):
    rows = []
    seeds = bfdcqo_seed_stats(variant)
    summ = RESULTS / "quantum" / f"summary_{variant}.csv"
    if summ.exists():
        s = pd.read_csv(summ)
        s = s[s.depth == QAOA_DEPTH]
        for r in s.itertuples():
            rows.append(dict(tier=r.tier, n=r.n, p=r.p, method=f"qaoa_{r.mixer}_d{r.depth}", p_opt=r.p_opt,
                             runs_99=r.shots_99, mean_ratio=r.expected_ratio_feasible, p_valid=r.p_feasible,
                             ms_per_run=np.nan, training_evals=training_evals(r.tier, r.mixer, r.depth, variant),
                             params=f"{r.objective}, eta {r.eta}, {r.angles}"))
    sc = RESULTS / "quantum" / f"scaling_{variant}.csv"
    if sc.exists():
        s = pd.read_csv(sc)
        s = s[(s.n == 22) & (s.depth == s.depth.max())]
        for r in s.itertuples():
            rows.append(dict(tier="n22", n=22, p=r.p, method=f"qaoa_{r.mixer}_d{r.depth}", p_opt=r.p_opt,
                             runs_99=r.shots_99, mean_ratio=r.expected_ratio_feasible, p_valid=r.p_feasible,
                             ms_per_run=np.nan, training_evals=training_evals("small", r.mixer, r.depth, variant),
                             params=f"angles transferred from {r.angles_from}"))
    for tier in ["small", "medium", "n22"]:                # BF-DCQO and its no-CD ablation: last round
        for name in ["bfdcqo", "bfdcqo_nocd"]:
            path = RESULTS / "quantum" / tier / variant / f"{name}.json"
            if not path.exists():
                continue
            run = json.loads(path.read_text())
            r = run["round_results"][-1]
            s = seeds.get((tier, name == "bfdcqo"))
            extra = {} if s is None else dict(
                seeds=s.seeds, seeds_answer_opt=s.answer_is_opt, shots_until_seen_median=s.shots_until_seen_median,
                shots_used_median=s.shots_used_median, p_random_valid_same_shots=s.p_random_valid_same_shots)
            rows.append(dict(tier=tier, n=run["n"], p=run["p"], method=f"{name}_r{r['round']}", p_opt=r["p_opt"],
                             runs_99=r["shots_99"], mean_ratio=r["expected_ratio_feasible"], p_valid=r["p_feasible"],
                             ms_per_run=np.nan, training_evals=0, **extra,
                             params=f"h_x {run['hx']}, n_trot {run['n_trot']}, {run['rounds']} rounds x "
                                    f"{run['shots']} shots, optimum first seen in round {run['first_round_opt_in_shots']}; "
                                    f"run's answer (lowest-energy shot) = optimum: {run['answer']['is_target']}, "
                                    f"found in round {run['answer']['found_in_round']}; p_opt is the last round only"))
    folder = RESULTS / "quantum" / "all47" / variant          # all47: two-stage decomposition (src.quantum.qiskit.decompose)
    for label, key, pattern in [("decomp_bfdcqo", "bfdcqo", "decompose.json decompose_s*.json"),
                                ("decomp_bfdcqo_nocd", "bfdcqo", "decompose_nocd.json"),
                                ("decomp_exact", "exact_control", "decompose.json")]:
        runs = [json.loads(f.read_text()) for pat in pattern.split() for f in sorted(folder.glob(pat))]
        if not runs:
            continue
        r = [run[key] for run in runs]
        hit = float(np.mean([x["is_optimum"] for x in r]))
        shots = [x["shots_total"] for x in r]
        cost = f"{min(shots)}-{max(shots)} shots per run" if max(shots) else "no shots (enumeration)"
        rows.append(dict(tier="all47", n=runs[0]["n"], p=runs[0]["p"], method=label, p_opt=hit,
                         runs_99=shots_to_99(hit), mean_ratio=float(np.mean([x["ratio"] for x in r])), p_valid=1.0,
                         ms_per_run=np.nan,
                         params=f"by Planning Area, pool of {r[0]['pool_size']}, at most {r[0]['max_qubits']} qubits; "
                                f"{len(r)} run(s) (seeds), one run = the whole pipeline, {cost}"))
    return rows


def main(variant=DEFAULT_VARIANT):
    rng = np.random.default_rng(SEED)
    rows = []
    for tier in TIERS:
        rows += classical_rows(load(tier, variant), rng)
    rows += qaoa_rows(variant)
    df = pd.DataFrame(rows)
    df["training_evals"] = df.training_evals.fillna(0)  # classical rows and BF-DCQO tune nothing
    df = df[[c for c in df.columns if c != "params"] + ["params"]]
    df["tier"] = pd.Categorical(df.tier, TIERS, ordered=True)
    df = df.sort_values(["tier", "p_opt"], ascending=[True, False])
    df.to_csv(RESULTS / "quantum" / f"compare_{variant}.csv", index=False)
    with pd.option_context("display.width", 200, "display.max_columns", 20):
        print(df.drop(columns="params").round(4).to_string(index=False))
    print(f"-> {RESULTS / 'quantum' / f'compare_{variant}.csv'}")


if __name__ == "__main__":
    main()
