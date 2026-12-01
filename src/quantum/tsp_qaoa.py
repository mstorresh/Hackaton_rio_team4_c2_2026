"""QAOA for the delivery route (TSP) from the CEASA-RJ depot through the open CRAS.

The stops and distances are the ones the exact classical route uses (src.classical.tsp):
the tier's exact optimum from results/network/reference_optima.csv (or --sites) and the
pipeline's inst.d (detour factor x straight-line km, row 0 = depot). The exact tour from
Held-Karp is the reference every QAOA result is scored against.

Encoding (position encoding, Lucas 2014): x[i, t] = 1 if stop i is visited t-th, for
n stops and n positions, so n^2 qubits (qubit i * n + t). The depot is fixed at the start
and the end and needs no qubit; it already removes the rotation symmetry, so a tour and its
reverse are the two optimal bit strings.
    E(x) = sum_i d[0,i] x[i,0] + sum_t sum_{i != j} d[i,j] x[i,t] x[j,t+1] + sum_i d[i,0] x[i,n-1]
         + A sum_i (1 - sum_t x[i,t])^2 + A sum_t (1 - sum_i x[i,t])^2
in km. Default A = the longest valid tour: dropping or doubling one assignment costs at
least 2A, more than any saving in distance. The script checks that the ground state of E is
an optimal tour before running.

QAOA: penalty QAOA as in src.quantum.qaoa (--mixer x): |+>^N start, X mixer, the same cost
layer, Gibbs objective (eta = 5) and angle search (depth 1: 16 x 16 grid, then COBYLA from the
3 best points; depth d+1: COBYLA from INTERP and from the padded depth d). gamma is in units of
1/sigma, sigma = spread of E over the valid tours. Exact statevector with Qiskit Aer.

Usage (from the repository root):
    python -m src.quantum.tsp_qaoa                              # small (9 qubits) and medium (16 qubits)
    python -m src.quantum.tsp_qaoa --tier small --depth 5
    python -m src.quantum.tsp_qaoa --tier small --sites SA026 SA054 SA149

Writes results/quantum/<tier>/<variant>/tsp_qaoa.json: one entry per depth with angles,
P(optimal tour), share of valid samples, expected and best-shot tour length against the
Held-Karp optimum, shots to 99 %, gate counts, and every parameter used (A, eta, depth,
shots, seeds, versions).
"""
import argparse
import json
import time
from itertools import combinations, permutations
from math import factorial

import numpy as np
import qiskit
import qiskit_aer
from qiskit import QuantumCircuit, transpile
from qiskit_aer import AerSimulator
from scipy.optimize import minimize

from src.classical.tsp import held_karp, optimum_sites, tour_length
from src.model.instance import DEFAULT_VARIANT, load
from src.paths import RESULTS
from src.quantum.qaoa import QAOA, energy_table, gate_counts, grid_depth1, interp, qaoa_body, shots_to_99


def tsp_qubo(d, A):
    """Upper-triangular QUBO Q and constant for the depot-fixed TSP on matrix d (node 0 = depot)."""
    n = len(d) - 1
    idx = lambda i, t: i * n + t                      # stop i (0-based, node i + 1), position t
    Q = np.zeros((n * n, n * n))
    const = 0.0
    for i in range(n):
        Q[idx(i, 0), idx(i, 0)] += d[0, i + 1]
        Q[idx(i, n - 1), idx(i, n - 1)] += d[i + 1, 0]
    for t in range(n - 1):
        for i in range(n):
            for j in range(n):
                if i != j:
                    a, b = sorted((idx(i, t), idx(j, t + 1)))
                    Q[a, b] += d[i + 1, j + 1]
    groups = [[idx(i, t) for t in range(n)] for i in range(n)] + [[idx(i, t) for i in range(n)] for t in range(n)]
    for g in groups:                                  # A (1 - sum x)^2 = A - A sum x + 2A sum_{k<l} x_k x_l
        const += A
        for k in g:
            Q[k, k] -= A
        for k, l in combinations(g, 2):
            Q[k, l] += 2 * A
    return Q, const


def qubo_terms(Q, const):
    """{qubit tuple: coefficient} of x^T Q x + const in Z products, x = (1 - z) / 2 (as pauli_terms)."""
    terms = {(): const}
    add = lambda U, c: terms.__setitem__(U, terms.get(U, 0.0) + c)
    N = len(Q)
    for k in range(N):
        add((), Q[k, k] / 2)
        add((k,), -Q[k, k] / 2)
        for l in range(k + 1, N):
            if Q[k, l]:
                add((), Q[k, l] / 4)
                add((k,), -Q[k, l] / 4)
                add((l,), -Q[k, l] / 4)
                add((k, l), Q[k, l] / 4)
    return {U: float(c) for U, c in terms.items() if abs(c) > 1e-12}


def tour_index(perm, n):
    """Qiskit basis index of the visit order perm (stop indices 0..n-1, position = place in perm)."""
    return int(sum(1 << (i * n + t) for t, i in enumerate(perm)))


class TSPQAOA(QAOA):
    """Penalty QAOA on the TSP QUBO; reuses QAOA's simulation, loss and angle scaling."""

    def __init__(self, d, depth, A, eta):
        self.mixer, self.depth, self.eta, self.evals = "x", depth, eta, 0
        self.n_stops = n = len(d) - 1
        self.nq = N = n * n
        self.A = A
        Q, const = tsp_qubo(d, A)
        self.terms = qubo_terms(Q, const)
        self.E = energy_table(self.terms, N)
        self.tours = {tour_index(p, n): tour_length(d, [0, *(i + 1 for i in p), 0]) for p in permutations(range(n))}
        self.L = np.full(2 ** N, np.nan)                          # tour length (km) of every valid state
        self.L[list(self.tours)] = list(self.tours.values())
        self.valid = ~np.isnan(self.L)
        assert np.allclose(self.E[self.valid], self.L[self.valid]), "E != tour length on valid tours"
        self.L_opt = float(np.nanmin(self.L))
        self.opt = np.flatnonzero(self.valid & (self.L <= self.L_opt + 1e-9))
        assert self.E.argmin() in self.opt, f"A = {A:.1f}: ground state of E is not an optimal tour"
        self.order = np.argsort(self.E, kind="stable")
        self.sigma = float(self.E[self.valid].std())
        body, self.params = qaoa_body(N, self.terms, depth, "x")
        qc = QuantumCircuit(N)
        qc.h(range(N))
        qc.compose(body, inplace=True)
        qc.save_statevector()
        self.sim = AerSimulator(method="statevector", precision="double")
        self.circuit = transpile(qc, self.sim, optimization_level=0)
        self.counts = gate_counts(body, self.params, N, "x", 0)

    def decode(self, b):
        n = self.n_stops
        return [next(i for i in range(n) if b >> (i * n + t) & 1) for t in range(n)]

    def metrics(self, P, shots, seed, names):
        L, valid, n = self.L, self.valid, self.n_stops
        p_valid = float(P[valid].sum())
        p_opt = float(P[self.opt].sum())
        rng = np.random.default_rng(seed)
        draws = rng.choice(len(P), size=shots, p=P / P.sum())
        good = draws[valid[draws]]
        route = lambda b: ["CEASA", *(names[i] for i in self.decode(b)), "CEASA"]
        out = dict(
            energy=float(P @ self.E),
            p_opt=p_opt,
            p_opt_random=len(self.opt) / 2 ** self.nq,
            p_opt_random_valid=len(self.opt) / factorial(n),
            shots_99=shots_to_99(p_opt),
            shots_99_random_valid=shots_to_99(len(self.opt) / factorial(n)),
            p_valid=p_valid,
            p_valid_random=factorial(n) / 2 ** self.nq,
            expected_km_valid=float(np.nansum(P * L) / p_valid) if p_valid > 0 else None,
            mean_km_random_valid=float(np.nanmean(L)),
            shots=shots, shot_seed=seed,
            shots_valid=int(len(good)),
            shots_opt=int(np.isin(draws, self.opt).sum()),
        )
        if len(good):
            best = good[np.argmin(L[good])]
            out.update(best_shot_route=route(best), best_shot_km=float(L[best]),
                       best_shot_ratio=float(L[best] / self.L_opt))
        top = int(np.argmax(np.where(valid, P, -1)))
        out.update(most_likely_route=route(top), most_likely_km=float(L[top]))
        return out


def solve(args, inst, sites):
    nodes = [0] + [inst.sites.index(s) + 1 for s in sites]
    d = inst.d[np.ix_(nodes, nodes)]
    hk_tour, hk_km = held_karp(d)
    names = list(sites)
    A = args.penalty or max(tour_length(d, [0, *(i + 1 for i in p), 0]) for p in permutations(range(len(sites))))
    rows, prev = [], None
    for depth in range(1, args.depth + 1):
        t0 = time.time()
        q = TSPQAOA(d, depth, A, args.eta)
        f = lambda u: q.loss(q.probabilities_scaled(u), "gibbs", None)
        if prev is None:
            starts = grid_depth1(q, "gibbs", None, args.grid)
            labels = ["grid"] * len(starts)
        else:
            g, b = prev[:depth - 1], prev[depth - 1:]
            starts = [np.concatenate([interp(g), interp(b)]), np.concatenate([g, [0.0], b, [0.0]])]
            labels = ["INTERP", "padded"]
        runs = [(minimize(f, x0, method="COBYLA", options=dict(maxiter=args.maxiter, rhobeg=0.3)), lab)
                for x0, lab in zip(starts, labels)]
        res, lab = min(runs, key=lambda r: r[0].fun)
        u = prev = res.x
        x = np.concatenate([u[:depth] / q.sigma, u[depth:]])
        P = q.probabilities(x)
        m = q.metrics(P, args.shots, args.seed, names)
        rows.append(dict(depth=depth, gammas=x[:depth].tolist(), betas=x[depth:].tolist(),
                         gammas_scaled=u[:depth].tolist(), sigma=q.sigma, loss=float(res.fun),
                         note=f"COBYLA from {len(starts)} starts, best from {lab} ({res.nfev} evals)",
                         evaluations=q.evals, seconds=round(time.time() - t0, 2), gates=q.counts, **m))
        print(f"{inst.tier} TSP {q.nq} qubits p={depth}: P(opt tour)={m['p_opt']:.4f} "
              f"(random bits {m['p_opt_random']:.4f}), valid={m['p_valid']:.3f} (random {m['p_valid_random']:.4f}), "
              f"E[km|valid]={m['expected_km_valid'] or float('nan'):.1f} vs opt {hk_km:.1f}, "
              f"best shot {m.get('best_shot_km', float('nan')):.1f} km, {q.evals} evals, {time.time() - t0:.1f}s")
    return dict(tier=inst.tier, variant=inst.variant, stops=names, n_stops=len(names), qubits=len(names) ** 2,
                distance="inst.d (detour factor x straight-line km)", detour_factor=inst.meta["detour_factor"],
                optimal_route=["CEASA", *(names[i - 1] for i in hk_tour[1:-1]), "CEASA"], optimal_km=hk_km,
                exact_solver="Held-Karp (src.classical.tsp)", optimal_bitstrings=len(q.opt),
                encoding="position encoding x[i,t], depot fixed, n^2 qubits", penalty_A=A,
                penalty_rule="given" if args.penalty else "longest valid tour (km)",
                mixer="x", objective="gibbs", eta=args.eta, optimizer="COBYLA", maxiter=args.maxiter,
                grid=args.grid, shots=args.shots, seed=args.seed, pauli_terms=len(q.terms) - 1,
                simulator="qiskit-aer statevector, double precision", qiskit=qiskit.__version__,
                qiskit_aer=qiskit_aer.__version__, depths=rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tier", nargs="+", default=["small", "medium"])
    ap.add_argument("--variant", default=DEFAULT_VARIANT)
    ap.add_argument("--sites", nargs="+", help="facility ids to visit (default: the tier's exact optimum)")
    ap.add_argument("--depth", type=int, default=4, help="largest QAOA depth; every depth 1..depth is run")
    ap.add_argument("--penalty", type=float, default=None, help="A in km; default the longest valid tour")
    ap.add_argument("--eta", type=float, default=5.0, help="Gibbs inverse temperature, in units of 1/sigma")
    ap.add_argument("--maxiter", type=int, default=300, help="COBYLA iterations per start")
    ap.add_argument("--grid", type=int, default=16, help="grid points per angle at depth 1")
    ap.add_argument("--shots", type=int, default=1024)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    for tier in args.tier:
        inst = load(tier, args.variant)
        sites = args.sites or optimum_sites(tier, args.variant)
        if len(sites) > 5:
            raise SystemExit(f"{len(sites)} stops = {len(sites) ** 2} qubits: too many for a statevector")
        out = solve(args, inst, sites)
        folder = RESULTS / "quantum" / tier / args.variant
        folder.mkdir(parents=True, exist_ok=True)
        (folder / "tsp_qaoa.json").write_text(json.dumps(out, indent=1))
        print(f"-> {folder / 'tsp_qaoa.json'}")


if __name__ == "__main__":
    main()
