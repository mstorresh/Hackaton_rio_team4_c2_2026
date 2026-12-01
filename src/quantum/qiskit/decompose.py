"""Decomposition of the all-47 CRAS instance (47 qubits, too many to simulate) into simulable sub-QUBOs.

Two stages, both solved with BF-DCQO (src.quantum.qiskit.bfdcqo, same defaults: h_x 0.25, 3 Trotter steps,
alpha 0.1, 1,024 shots per round, at most 10 rounds, stop when the bias field repeats, answer =
lowest-energy shot; the exact optimum is never used to choose):

  1. Split the 47 candidates by Planning Area (meta['site_ap']): AP1 5, AP2 6, AP3 17, AP4 5, AP5 14.
     Each area is a sub-instance with the same hexagons, weights and gains, only its own columns,
     and keeps k_a = min(--keep, n_a) sites (an area with n_a <= keep keeps all its sites without a
     solve). --keep defaults to min(p, 4), so the pool never exceeds 5 x 4 = 20 qubits. --keep auto
     keeps sites in proportion to the area's size, 20 in all (AP1 2, AP2 3, AP3 7, AP4 2, AP5 6): an
     area's best sites on their own can miss the ones that are best together with other areas.
  2. Pool the stage-1 picks (at most 20 sites) into one sub-instance with the global p (default 4,
     --p to change it) and solve it again. The 20-qubit pool has the size of the medium tier.

The answer is repaired to exactly p sites if needed (greedy on the true objective: drop the site
whose removal costs least, or add the one that gains most) and scored with true_objective() on the
full all47 instance, against its exact optimum: enumeration when there are at most 200,000 sets
(C(47,4) = 178,365), otherwise an integer program (max coverage with exactly p sites, CBC via PuLP).
Baselines on the full instance: greedy, and simulated annealing on the same penalty-free QUBO with
swap moves (src.classical.site_selection.SimulatedAnnealing; 100 runs of 20 sweeps, seed 0).

Control: the same two stages with every sub-problem solved exactly (enumeration). If the control
misses the global optimum, the loss comes from the decomposition; if only BF-DCQO misses it, from
the solver. Also reported: greedy and the exact optimum on all 47.

Sub-instances are slices of the loaded all47 instance (columns of G, new30, v, overlap, triple, d);
the model is never rebuilt. Their QUBO normalisation follows src.core.build (coverage_scale =
max v, distance_scale = max d of the slice), and lambda = 1.05 lambda_min of the slice.

Usage (from the repository root):
    python -m src.quantum.qiskit.decompose                    # BF-DCQO, default variant
    python -m src.quantum.qiskit.decompose --no-cd            # ablation: bias-field loop without the CD evolution
    python -m src.quantum.qiskit.decompose --seed 1 --tag _s1
    python -m src.quantum.qiskit.decompose --three-body       # HUBO sub-problems (3-body coverage terms)
    python -m src.quantum.qiskit.decompose --variant cutoff30_insecure --p 8   # an instance where greedy misses the optimum
    python -m src.quantum.qiskit.decompose --variant cutoff30_plan --p 8 --keep auto

Writes results/quantum/all47/<variant>/decompose[_p<p>][_k<keep>][_nocd][_3body]<tag>.json (_p, _k only when not the default): every stage with its sites,
area, qubits, picks, BF-DCQO answer and rounds, gate counts, shots; the final plan, its true
objective, ratio to the optimum, newly served residents; the exact control; and every parameter.
"""
import argparse
import json
import time
from dataclasses import replace
from itertools import combinations
from math import comb

import numpy as np
import pulp

from src.core.instance import DEFAULT_VARIANT, load, newly_served, true_objective
from src.core.paths import RESULTS
from src.quantum.qiskit.bfdcqo import solve as bfdcqo_solve


def subinstance(inst, idx, p, tier):
    """Slice inst to the candidate columns idx (qubit order = idx order), with p sites to open."""
    idx = np.asarray(idx, int)
    di = np.concatenate([[0], idx + 1])                       # row/column 0 of d is the depot
    v = inst.v[idx]
    d = inst.d[np.ix_(di, di)]
    sites = [inst.sites[j] for j in idx]
    meta = dict(inst.meta, tier=tier, sites=sites, p=int(p), parent=inst.tier, parent_index=idx.tolist(),
                coverage_scale=float(v.max()), distance_scale=float(d.max()))
    return replace(inst, tier=tier, sites=sites, p=int(p), meta=meta, G=inst.G[:, idx], new30=inst.new30[:, idx],
                   v=v, overlap=inst.overlap[np.ix_(idx, idx)], triple=inst.triple[np.ix_(idx, idx, idx)], d=d)


def exact_ilp(inst):
    """Best p-set by an integer program: max sum w_i G_ij y_ij, sum_j y_ij <= 1, y_ij <= x_j, sum x = p."""
    w, G = inst.w, inst.G
    rows = np.flatnonzero((w > 0) & (G.max(axis=1) > 0))
    m = pulp.LpProblem("max_coverage", pulp.LpMaximize)
    x = [pulp.LpVariable(f"x{j}", cat="Binary") for j in range(inst.n)]
    y = {}
    for i in rows:
        js = np.flatnonzero(G[i] > 0)
        for j in js:
            y[i, j] = pulp.LpVariable(f"y{i}_{j}", 0, 1)
            m += y[i, j] <= x[j]
        m += pulp.lpSum(y[i, j] for j in js) <= 1
    m += pulp.lpSum(float(w[i] * G[i, j]) * v for (i, j), v in y.items())
    m += pulp.lpSum(x) == inst.p
    m.solve(pulp.PULP_CBC_CMD(msg=0))
    assert pulp.LpStatus[m.status] == "Optimal", pulp.LpStatus[m.status]
    S = [j for j in range(inst.n) if x[j].value() > 0.5]
    return S, true_objective(inst, S)


def exact(inst):
    """Best p-set of the true objective (sub-instance indices): enumeration, or the ILP past 200,000 sets."""
    if comb(inst.n, inst.p) > 200_000:
        return exact_ilp(inst)
    G = inst.G.astype(np.float64)
    best, best_F = None, -np.inf
    for S in combinations(range(inst.n), inst.p):
        F = float(inst.w @ G[:, list(S)].max(axis=1))
        if F > best_F + 1e-9:
            best, best_F = list(S), F
    return best, best_F


def greedy(inst, p):
    S = []
    for _ in range(p):
        S.append(max((j for j in range(inst.n) if j not in S), key=lambda j: true_objective(inst, S + [j])))
    return sorted(S)


def repair(inst, S, p):
    """Make |S| = p with greedy moves on the true objective. Returns (sites, list of moves)."""
    S, moves = list(S), []
    while len(S) > p:
        j = max(S, key=lambda j: true_objective(inst, [k for k in S if k != j]))
        S.remove(j)
        moves.append(f"drop {inst.sites[j]}")
    while len(S) < p:
        j = max((j for j in range(inst.n) if j not in S), key=lambda j: true_objective(inst, S + [j]))
        S.append(j)
        moves.append(f"add {inst.sites[j]}")
    return sorted(S), moves


def run_stage(sub, args, solver):
    """Solve one sub-instance; return (picked sub-indices, record)."""
    t0 = time.time()
    ex, ex_F = exact(sub)
    rec = dict(tier=sub.tier, n=sub.n, p=sub.p, sites=sub.sites, exact_sites=[sub.sites[j] for j in ex],
               exact_F=ex_F)
    if sub.n <= sub.p:                                        # nothing to choose
        rec.update(solver="none (keeps every site)", picked=sub.sites, seconds=0.0)
        return list(range(sub.n)), rec
    if solver == "exact":
        rec.update(solver="exact enumeration", picked=rec["exact_sites"], picked_F=ex_F,
                   seconds=round(time.time() - t0, 2))
        return ex, rec
    out = bfdcqo_solve(args, sub)
    ans = out["answer"]
    raw = [sub.sites.index(s) for s in ans["sites"]]
    S, moves = repair(sub, raw, sub.p)
    last = out["round_results"][ans["stop_round"] - 1]
    rec.update(solver="BF-DCQO" + (" (no CD)" if args.no_cd else ""), answer=ans, repair=moves,
               picked=[sub.sites[j] for j in S], picked_F=true_objective(sub, S),
               ratio_to_stage_exact=true_objective(sub, S) / ex_F, is_stage_exact=sorted(S) == sorted(ex),
               shots_used=ans["shots_used"], rounds_run=len(out["round_results"]), lam=out["lam"],
               hamiltonian_scale=out["hamiltonian_scale"], gates=last["gates"],
               p_opt_by_round=[r["p_opt"] for r in out["round_results"]],
               p_feasible_by_round=[r["p_feasible"] for r in out["round_results"]],
               seconds=round(time.time() - t0, 2))
    return S, rec


def keep_per_area(inst, keep, pool=20):
    """{area: sites to keep}: keep for every area, or 'auto' = in proportion to area size, pool in all."""
    ap = inst.meta["site_ap"]
    size = {a: sum(1 for s in inst.sites if ap[s] == a) for a in sorted(set(ap.values()))}
    if keep != "auto":
        return {a: min(int(keep), n) for a, n in size.items()}
    k = {a: max(2, min(n, round(pool * n / inst.n))) for a, n in size.items()}
    while sum(k.values()) > pool:                             # trim the largest share first
        a = max(k, key=lambda a: k[a] / size[a])
        k[a] -= 1
    return k


def decompose(inst, args, solver):
    ap = inst.meta["site_ap"]
    areas = sorted(set(ap.values()))
    keep = keep_per_area(inst, args.keep)
    stage1, pool = [], []
    for a in areas:
        idx = [j for j, s in enumerate(inst.sites) if ap[s] == a]
        sub = subinstance(inst, idx, keep[a], f"all47_AP{a}")
        S, rec = run_stage(sub, args, solver)
        rec["planning_area"] = a
        stage1.append(rec)
        pool += [idx[j] for j in S]
        print(f"[{solver}] AP{a}: {len(idx)} sites -> {rec['picked']}")
    pool = sorted(pool)
    sub = subinstance(inst, pool, inst.p, "all47_pool")
    S, stage2 = run_stage(sub, args, solver)
    final = sorted(pool[j] for j in S)
    F = true_objective(inst, final)
    res, ins = newly_served(inst, final)
    print(f"[{solver}] pool {len(pool)} sites -> {[inst.sites[j] for j in final]}, F = {F:,.1f}")
    return dict(solver=stage2["solver"], stage1=stage1, pool=[inst.sites[j] for j in pool], pool_size=len(pool),
                stage2=stage2, final_sites=[inst.sites[j] for j in final], F=F,
                newly_served_residents=res, newly_served_food_insecure=ins,
                max_qubits=max([r["n"] for r in stage1] + [stage2["n"]]),
                shots_total=sum(r.get("shots_used", 0) for r in stage1 + [stage2]))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--variant", default=DEFAULT_VARIANT)
    ap.add_argument("--hx", type=float, default=0.25)
    ap.add_argument("--n-trot", type=int, default=3)
    ap.add_argument("--rounds", type=int, default=10)
    ap.add_argument("--alpha", type=float, default=0.1)
    ap.add_argument("--shots", type=int, default=1024)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--no-cd", action="store_true", help="ablation: bias-field loop without the CD evolution")
    ap.add_argument("--three-body", action="store_true", help="HUBO sub-problems: add the 3-body coverage terms")
    ap.add_argument("--p", type=int, default=None, help="sites to open on all 47 (default: the instance's p = 4)")
    ap.add_argument("--keep", default=None,
                    help="sites kept per Planning Area: a number (default min(p, 4)) or 'auto' (by area size, 20 in all)")
    ap.add_argument("--tag", default="")
    args = ap.parse_args()
    args.lam, args.beta, args.stop = None, 0.0, True             # as src.quantum.qiskit.bfdcqo: lam = 1.05 lambda_min

    inst = load("all47", args.variant)
    p_default = inst.p
    if args.p:
        inst = replace(inst, p=args.p, meta=dict(inst.meta, p=args.p))
    keep_default = str(min(inst.p, 4))
    args.keep = str(args.keep or keep_default)
    t0 = time.time()
    opt, F_opt = exact(inst)
    t_exact = time.time() - t0
    print(f"all47 p={inst.p} exact optimum {[inst.sites[j] for j in opt]}: F = {F_opt:,.1f} ({t_exact:.1f}s)")
    g = greedy(inst, inst.p)
    from src.core.instance import qubo
    from src.classical.site_selection import SimulatedAnnealing
    rng = np.random.default_rng(0)
    Q, _ = qubo(inst, penalty=False)
    sa = [SimulatedAnnealing.anneal(Q, inst.n, inst.p, 20, rng) for _ in range(100)]
    sa_F = np.array([true_objective(inst, S) for S in sa])
    sa_hit = float(np.mean([sorted(S) == sorted(opt) for S in sa]))
    print(f"greedy ratio {true_objective(inst, g) / F_opt:.4f}; SA (20 sweeps) P(opt) {sa_hit:.2f}, "
          f"mean ratio {sa_F.mean() / F_opt:.4f}")
    control = decompose(inst, args, "exact")
    quantum = decompose(inst, args, "bfdcqo")
    for r in (control, quantum):
        r.update(ratio=r["F"] / F_opt, is_optimum=sorted(r["final_sites"]) == sorted(inst.sites[j] for j in opt))
    out = dict(tier="all47", variant=args.variant, n=inst.n, p=inst.p, keep_rule=args.keep,
               keep_per_area={f"AP{a}": k for a, k in keep_per_area(inst, args.keep).items()},
               method="two-stage decomposition by Planning Area, then a pooled stage, repaired to p sites",
               optimum=dict(sites=[inst.sites[j] for j in opt], F=F_opt, seconds=round(t_exact, 2),
                            method=(f"enumeration of C(47,{inst.p}) sets" if comb(inst.n, inst.p) <= 200_000
                                    else "integer program (max coverage, exactly p sites), CBC via PuLP")),
               greedy=dict(sites=[inst.sites[j] for j in g], F=true_objective(inst, g),
                           ratio=true_objective(inst, g) / F_opt,
                           is_optimum=sorted(g) == sorted(opt)),
               simulated_annealing=dict(runs=100, sweeps=20, seed=0, p_opt=sa_hit,
                                        mean_ratio=float(sa_F.mean() / F_opt), best_ratio=float(sa_F.max() / F_opt),
                                        method="src.classical.site_selection.SimulatedAnnealing on the penalty-free QUBO, swap moves"),
               bfdcqo=quantum, exact_control=control,
               params=dict(hx=args.hx, n_trot=args.n_trot, rounds=args.rounds, alpha_cvar=args.alpha,
                           shots=args.shots, seed=args.seed, cd=not args.no_cd, three_body=args.three_body,
                           lam="1.05 lambda_min of each sub-QUBO (with the 3-body bound if three_body)",
                           beta_distance=0.0, stop="when the bias field repeats", answer="lowest-energy shot",
                           repair="greedy on the true objective"),
               note=("The all-47 optimum is also the medium-tier optimum (same four sites); decomposition "
                     "recovering it is weaker evidence than on an instance whose optimum lies outside the medium tier."
                     if inst.p == p_default and args.variant == DEFAULT_VARIANT else ""))
    folder = RESULTS / "quantum" / "all47" / args.variant
    folder.mkdir(parents=True, exist_ok=True)
    tags = (f"{f'_p{inst.p}' if inst.p != p_default else ''}{f'_k{args.keep}' if args.keep != keep_default else ''}"
            f"{'_nocd' if args.no_cd else ''}{'_3body' if args.three_body else ''}{args.tag}")
    path = folder / f"decompose{tags}.json"
    path.write_text(json.dumps(out, indent=1, default=float))
    print(f"BF-DCQO decomposition: ratio {quantum['ratio']:.4f}, optimum {quantum['is_optimum']}, "
          f"max {quantum['max_qubits']} qubits, {quantum['shots_total']} shots; exact control ratio {control['ratio']:.4f}")
    print(f"-> {path}")


if __name__ == "__main__":
    main()
