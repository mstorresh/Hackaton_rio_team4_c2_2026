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

Two QAOA variants, both with the cost layer, Gibbs objective (eta = 5) and angle search of
src.quantum.qiskit.qaoa (depth 1: 16 x 16 grid, then COBYLA from the 3 best points; depth d+1: COBYLA
from INTERP and from the padded depth d); gamma is in units of 1/sigma, sigma = spread of E over
the valid tours. Exact statevector with Qiskit Aer.
    x     penalty QAOA: |+>^N start, X mixer, E with the penalty A (--penalty-scale s: A = s x
          the longest valid tour; the ground-state check rejects too small an A)
    perm  constraint-preserving QAOA (Hadfield et al. 2019): start in the equal superposition of
          the n! tours (loaded exactly, as the Dicke state in qaoa.py), no penalty, and a swap
          mixer: for adjacent positions (t, t+1) and stops i < j, exp(-i beta (S + S^dag)) with
          S = |j at t, i at t+1><i at t, j at t+1|, a 4-qubit term whose 8 Pauli strings commute.
          Swaps are applied for even t, then odd t. Every sample is a valid tour.

Usage (from the repository root):
    python -m src.quantum.qiskit.tsp_qaoa                              # small (9 qubits) and medium (16 qubits)
    python -m src.quantum.qiskit.tsp_qaoa --tier small --depth 5
    python -m src.quantum.qiskit.tsp_qaoa --tier small --sites SA026 SA054 SA149
    python -m src.quantum.qiskit.tsp_qaoa --mixer perm --tier small --depth 6
    python -m src.quantum.qiskit.tsp_qaoa --tier medium --depth 6 --penalty-scale 0.5

Writes results/quantum/<tier>/<variant>/tsp_qaoa[_perm][_A<s>][_<sites>].json (sites only with --sites): one entry per depth with angles,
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
from qiskit.circuit import ParameterVector
from qiskit.circuit.library import PauliEvolutionGate
from qiskit.quantum_info import SparsePauliOp
from qiskit_aer.library import SetStatevector
from qiskit_aer import AerSimulator
from scipy.optimize import minimize

from src.core.instance import DEFAULT_VARIANT, load, optimum_sites
from src.core.paths import RESULTS
from src.core.routes import held_karp, tour_length
from src.quantum.qiskit.qaoa import QAOA, cost_layer, energy_table, gate_counts, grid_depth1, interp, qaoa_body, shots_to_99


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


def swap_operator(a, b, c, e, N):
    """S + S^dag, S = |0><1|_a |1><0|_b |1><0|_c |0><1|_e on N qubits (Qiskit order)."""
    low = SparsePauliOp(["X", "Y"], [0.5, 0.5j])                # |0><1| = (X + iY) / 2
    up = SparsePauliOp(["X", "Y"], [0.5, -0.5j])                # |1><0| = (X - iY) / 2
    S = None
    for q, op in sorted([(a, low), (b, up), (c, up), (e, low)]):
        S = op if S is None else op ^ S                         # tensor: qubit q to the left of the lower ones
    order = sorted([a, b, c, e])
    S = (S + S.adjoint()).simplify()
    return SparsePauliOp.from_sparse_list([(lbl.to_label()[::-1], order, co) for lbl, co in zip(S.paulis, S.coeffs)], N).simplify()


def perm_swaps(n):
    """Swap terms (one per adjacent position pair t, t+1 and stop pair i < j), even t first, then odd t."""
    N = n * n
    idx = lambda i, t: i * n + t
    ts = [t for t in range(0, n - 1, 2)] + [t for t in range(1, n - 1, 2)]
    ops = []
    for t in ts:
        for i, j in combinations(range(n), 2):
            H = swap_operator(idx(i, t), idx(j, t), idx(i, t + 1), idx(j, t + 1), N)
            assert np.allclose(H.coeffs.imag, 0) and len(H) == 8
            ops.append(SparsePauliOp(H.paulis, H.coeffs.real))
    return ops


def perm_body(N, terms, depth, swaps):
    """QAOA layers with the cost layer of qaoa.py and the swap mixer."""
    g, b = ParameterVector("g", depth), ParameterVector("b", depth)
    qc = QuantumCircuit(N)
    for layer in range(depth):
        cost_layer(qc, terms, g[layer])
        for H in swaps:                                         # the 8 strings commute: exact exponential
            qc.append(PauliEvolutionGate(H, time=b[layer]), range(N))
    return qc, list(g) + list(b)


class TSPQAOA(QAOA):
    """Penalty (x) or swap-mixer (perm) QAOA on the TSP; reuses QAOA's simulation, loss and angle scaling."""

    def __init__(self, d, depth, A, eta, mixer="x"):
        self.mixer, self.depth, self.eta, self.evals = mixer, depth, eta, 0
        A = A if mixer == "x" else 0.0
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
        if mixer == "x":
            assert self.E.argmin() in self.opt, f"A = {A:.1f}: ground state of E is not an optimal tour"
        else:                                                     # invalid states are never reached;
            self.E[~self.valid] = self.E[self.valid].max()       # keep E.min() = the optimal tour for Gibbs
        self.order = np.argsort(self.E, kind="stable")
        self.sigma = float(self.E[self.valid].std())
        qc = QuantumCircuit(N)
        if mixer == "x":
            body, self.params = qaoa_body(N, self.terms, depth, "x")
            qc.h(range(N))
        else:
            body, self.params = perm_body(N, self.terms, depth, perm_swaps(n))
            psi = np.zeros(2 ** N)
            psi[list(self.tours)] = 1 / np.sqrt(len(self.tours))
            qc.append(SetStatevector(psi), range(N))
        qc.compose(body, inplace=True)
        qc.save_statevector()
        self.sim = AerSimulator(method="statevector", precision="double")
        self.circuit = transpile(qc, self.sim, optimization_level=0)
        self.counts = gate_counts(body, self.params, N, "x", 0)
        if mixer == "perm":
            self.counts["initial_state"] = (f"equal superposition of the {len(self.tours)} tours (simulated as an "
                                            "exact initial state; on hardware a permutation-state preparation)")

    def decode(self, b):
        n = self.n_stops
        return [next(i for i in range(n) if b >> (i * n + t) & 1) for t in range(n)]

    def metrics(self, P, shots, seed, names):
        L, valid, n = self.L, self.valid, self.n_stops
        p_valid = float(P[valid].sum())
        if self.mixer == "perm":
            assert abs(p_valid - 1) < 1e-9, f"swap mixer left the valid tours: P(valid) = {p_valid}"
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
    longest = max(tour_length(d, [0, *(i + 1 for i in p), 0]) for p in permutations(range(len(sites))))
    A = args.penalty or args.penalty_scale * longest
    rows, prev = [], None
    for depth in range(1, args.depth + 1):
        t0 = time.time()
        q = TSPQAOA(d, depth, A, args.eta, args.mixer)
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
        print(f"{inst.tier} TSP {args.mixer} {q.nq} qubits p={depth}: P(opt tour)={m['p_opt']:.4f} "
              f"(random bits {m['p_opt_random']:.4f}), valid={m['p_valid']:.3f} (random {m['p_valid_random']:.4f}), "
              f"E[km|valid]={m['expected_km_valid'] or float('nan'):.1f} vs opt {hk_km:.1f}, "
              f"best shot {m.get('best_shot_km', float('nan')):.1f} km, {q.evals} evals, {time.time() - t0:.1f}s")
    return dict(tier=inst.tier, variant=inst.variant, stops=names, n_stops=len(names), qubits=len(names) ** 2,
                distance="inst.d (detour factor x straight-line km)", detour_factor=inst.meta["detour_factor"],
                optimal_route=["CEASA", *(names[i - 1] for i in hk_tour[1:-1]), "CEASA"], optimal_km=hk_km,
                exact_solver="Held-Karp (src.core.routes)", optimal_bitstrings=len(q.opt),
                encoding="position encoding x[i,t], depot fixed, n^2 qubits",
                penalty_A=A if args.mixer == "x" else None, longest_tour_km=longest,
                penalty_rule=None if args.mixer == "perm" else "given" if args.penalty
                else f"{args.penalty_scale} x longest valid tour (km)",
                mixer=args.mixer, objective="gibbs", eta=args.eta, optimizer="COBYLA", maxiter=args.maxiter,
                grid=args.grid, shots=args.shots, seed=args.seed, pauli_terms=len(q.terms) - 1,
                simulator="qiskit-aer statevector, double precision", qiskit=qiskit.__version__,
                qiskit_aer=qiskit_aer.__version__, depths=rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tier", nargs="+", default=["small", "medium"])
    ap.add_argument("--variant", default=DEFAULT_VARIANT)
    ap.add_argument("--sites", nargs="+", help="facility ids to visit (default: the tier's exact optimum)")
    ap.add_argument("--depth", type=int, default=4, help="largest QAOA depth; every depth 1..depth is run")
    ap.add_argument("--mixer", choices=["x", "perm"], default="x", help="x: penalty QAOA; perm: swap mixer, no penalty")
    ap.add_argument("--penalty", type=float, default=None, help="A in km (x mixer); overrides --penalty-scale")
    ap.add_argument("--penalty-scale", type=float, default=1.0, help="A = scale x the longest valid tour (x mixer)")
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
        name = ("tsp_qaoa_perm" if args.mixer == "perm" else
                "tsp_qaoa" + ("" if args.penalty is None and args.penalty_scale == 1 else
                              f"_A{args.penalty:g}km" if args.penalty is not None else f"_A{args.penalty_scale:g}"))
        if args.sites:                                    # never overwrite the S* route with another set
            name += "_" + "-".join(args.sites)
        (folder / f"{name}.json").write_text(json.dumps(out, indent=1))
        print(f"-> {folder / name}.json")


if __name__ == "__main__":
    main()
