"""QAOA for CRAS site selection, simulated exactly with Qiskit Aer (statevector).

Two variants, both on the QUBO from src.core.instance (one qubit per candidate site):
    x   penalty QAOA: |+>^N start, X mixer, the cardinality sum x = p is the penalty lam (sum x - p)^2
    xy  constraint-preserving QAOA: Dicke state |D^N_p> start, XY ring mixer, no penalty;
        every sample has exactly p sites open

Usage (from the repository root):
    python -m src.quantum.qiskit.qaoa --tier small --mixer x --depth 5           # Gibbs objective, eta = 5
    python -m src.quantum.qiskit.qaoa --tier medium --mixer xy --depth 3 --objective cvar --alpha 0.1
    python -m src.quantum.qiskit.qaoa --tier medium --mixer xy --depth 4 --angles results/quantum/small/cutoff30_plan/qaoa_xy_gibbs.json --refine --maxiter 120
    python -m src.quantum.qiskit.qaoa --tier n14 --mixer xy --depth 3 --angles results/quantum/small/cutoff30_plan/qaoa_xy_gibbs.json

Angles: gamma is measured in units of 1/sigma, sigma = spread (std) of the energy over the
feasible sets, so the cost phases are O(1) whatever the instance (and angles transfer between
instances). Depth 1: a grid over (gamma, beta), then COBYLA from the best few grid points.
Depth d+1: COBYLA from two starts, the INTERP extrapolation of depth d (Zhou et al. 2020) and
depth d padded with an empty layer, so the loss never gets worse with depth. With --angles the
scaled angles of an earlier result are reused without optimising (parameter transfer); with
--angles --refine they are the start for COBYLA (plus the padded previous depth).

Every evaluation is one exact statevector run; energy, CVaR, P(optimum), feasible share and
approximation ratio all come from the same probabilities. The reported shots are drawn from
the final distribution with a fixed seed. Solutions are scored with the true objective
F(S) = sum_i w_i max_{j in S} G_ij (src.core.instance.true_objective), never with the energy.

Writes results/quantum/<tier>/<variant>/qaoa_<mixer>_<objective>.json: one entry per depth with
angles, metrics, gate counts and every parameter used (lam, beta, alpha, shots, seeds, versions).
"""
import argparse
import json
import time
from itertools import combinations
from math import comb

import numpy as np
import qiskit
import qiskit_aer
from qiskit import QuantumCircuit, transpile
from qiskit.circuit import ParameterVector
from qiskit.circuit.library import XXPlusYYGate
from qiskit_aer import AerSimulator
from qiskit_aer.library import SetStatevector
from scipy.optimize import minimize

from src.core.instance import DEFAULT_VARIANT, lambda_min, load, pauli_terms
from src.core.paths import RESULTS

BASIS = ["cx", "rz", "sx", "x"]  # gate set for the reported gate counts


# ---------------------------------------------------------------- problem tables (Qiskit order)

def shots_to_99(p):
    """Time to solution: shots needed to see the optimum at least once with 99 % probability."""
    return float("inf") if p <= 0 else 1.0 if p >= 1 else float(np.log(0.01) / np.log1p(-p))


def basis_index(S):
    """Qiskit basis-state index of the set S: bit j (little-endian) = site j open."""
    return int(sum(1 << int(j) for j in S))


def energy_table(terms, n):
    """E[b] for every basis state b, term by term: prod_{j in U} z_j = 1 - 2 * parity of the bits in U.

    Only E (8 bytes per state) and two int32 work arrays are held, ~260 MB at n = 24.
    """
    idx = np.arange(2 ** n, dtype=np.int32)
    E = np.full(2 ** n, terms.get((), 0.0))
    for U, c in terms.items():
        if U:
            par = idx >> U[0]
            for j in U[1:]:
                par ^= idx >> j
            par &= 1
            E += c * (1 - 2 * par)
    return E


def objective_table(inst):
    """F[b] = true objective for every feasible b (|S| = p), NaN otherwise; plus the sorted feasible values."""
    sets = list(combinations(range(inst.n), inst.p))
    Gs = inst.G.astype(np.float32)
    vals = np.array([inst.w @ Gs[:, list(S)].max(axis=1) for S in sets])
    F = np.full(2 ** inst.n, np.nan)
    F[[basis_index(S) for S in sets]] = vals
    return F, np.sort(vals)[::-1]


def dicke_vector(n, p):
    v = np.zeros(2 ** n)
    v[[basis_index(S) for S in combinations(range(n), p)]] = 1 / np.sqrt(comb(n, p))
    return v


# ---------------------------------------------------------------- circuit

def ring_edges(n):
    """Ring edges ordered even, odd, closing edge: two-layer brickwork, every edge once."""
    even = [(j, j + 1) for j in range(0, n - 1, 2)]
    odd = [(j, j + 1) for j in range(1, n - 1, 2)]
    return even + odd + ([(n - 1, 0)] if n > 2 else [])


def cost_layer(qc, terms, gamma):
    """exp(-i gamma H_C) for H_C = sum c_U prod Z (all terms commute, so this is exact)."""
    for U, c in terms.items():
        if len(U) == 1:
            qc.rz(2 * c * gamma, U[0])
        elif len(U) == 2:
            qc.rzz(2 * c * gamma, U[0], U[1])
        elif len(U) == 3:
            a, b, d = U
            qc.cx(a, b); qc.cx(b, d); qc.rz(2 * c * gamma, d); qc.cx(b, d); qc.cx(a, b)


def mixer_layer(qc, mixer, beta, n):
    if mixer == "x":
        qc.rx(2 * beta, range(n))                     # exp(-i beta sum X)
    else:
        for a, b in ring_edges(n):                    # exp(-i beta (XX + YY) / 2) per edge
            qc.append(XXPlusYYGate(2 * beta), [a, b])


def qaoa_body(n, terms, depth, mixer):
    """Parameterised QAOA layers without the initial state (gamma_l, beta_l, l = 1..depth)."""
    g, b = ParameterVector("g", depth), ParameterVector("b", depth)
    qc = QuantumCircuit(n)
    for layer in range(depth):
        cost_layer(qc, terms, g[layer])
        mixer_layer(qc, mixer, b[layer], n)
    return qc, list(g) + list(b)


def gate_counts(body, params, n, mixer, p):
    """Transpiled counts of the QAOA layers, plus the initial state's cost."""
    bound = body.assign_parameters(dict(zip(params, np.linspace(0.1, 0.9, len(params)))))
    t = transpile(bound, basis_gates=BASIS, optimization_level=1, seed_transpiler=0)
    ops = dict(t.count_ops())
    init = (f"Hadamard on {n} qubits" if mixer == "x" else
            f"Dicke |D^{n}_{p}> (simulated as an exact initial state; "
            f"Bartschi-Eidenbenz needs O(N p) = ~{5 * n * p} CX)")
    return dict(depth=t.depth(), cx=int(ops.get("cx", 0)), total=int(sum(ops.values())), ops=ops, initial_state=init)


class QAOA:
    """Exact statevector QAOA for one instance and mixer."""

    def __init__(self, inst, mixer, depth, lam=None, beta_dist=0.0, three_body=False):
        self.inst, self.mixer, self.depth, n = inst, mixer, depth, inst.n
        penalty = mixer == "x"
        self.lam = (1.05 * lambda_min(inst, beta_dist) if lam is None else lam) if penalty else None
        self.terms = pauli_terms(inst, beta=beta_dist, lam=self.lam, penalty=penalty, three_body=three_body)
        self.E = energy_table(self.terms, n)
        self.F, self.F_sorted = objective_table(inst)
        self.feasible = ~np.isnan(self.F)
        self.opt = int(np.nanargmax(self.F))
        self.order = np.argsort(self.E, kind="stable")          # for CVaR
        self.sigma = float(self.E[self.feasible].std())         # gamma unit
        body, self.params = qaoa_body(n, self.terms, depth, mixer)
        qc = QuantumCircuit(n)
        if mixer == "x":
            qc.h(range(n))
        else:
            qc.append(SetStatevector(dicke_vector(n, inst.p)), range(n))
        qc.compose(body, inplace=True)
        qc.save_statevector()
        self.sim = AerSimulator(method="statevector", precision="double")
        self.circuit = transpile(qc, self.sim, optimization_level=0)
        self.counts = gate_counts(body, self.params, n, mixer, inst.p)
        self.evals = 0
        self.eta = 5.0

    def probabilities_scaled(self, u):
        """u = (gamma * sigma for each layer, beta for each layer)."""
        u = np.asarray(u, float)
        return self.probabilities(np.concatenate([u[:self.depth] / self.sigma, u[self.depth:]]))

    def probabilities(self, angles):
        bound = self.circuit.assign_parameters(dict(zip(self.params, angles)))
        sv = self.sim.run(bound).result().get_statevector()
        self.evals += 1
        return np.abs(np.asarray(sv)) ** 2

    def loss(self, P, objective, alpha):
        if objective == "energy":
            return float(P @ self.E)
        if objective == "gibbs":                                   # -log <exp(-eta (E - E_min) / sigma)>
            return float(-np.log(P @ np.exp(-self.eta * (self.E - self.E.min()) / self.sigma)))
        p_sorted = P[self.order]                                   # CVaR_alpha: mean of the best alpha mass
        cum = np.cumsum(p_sorted)
        take = np.clip(alpha - (cum - p_sorted), 0, p_sorted)
        return float(take @ self.E[self.order] / alpha)

    def metrics(self, P, shots, seed):
        inst, F, feas = self.inst, self.F, self.feasible
        p_feas = float(P[feas].sum())
        exp_ratio = float(np.nansum(P * F) / p_feas / self.F_sorted[0]) if p_feas > 0 else 0.0
        rng = np.random.default_rng(seed)
        draws = rng.choice(len(P), size=shots, p=P / P.sum())
        good = draws[feas[draws]]
        out = dict(
            energy=float(P @ self.E),
            p_opt=float(P[self.opt]),
            p_opt_random=1 / comb(inst.n, inst.p) if self.mixer == "xy" else 1 / 2 ** inst.n,
            shots_99=shots_to_99(float(P[self.opt])),
            shots_99_random=shots_to_99(1 / comb(inst.n, inst.p)),   # random valid set
            p_feasible=p_feas,
            p_feasible_random=1.0 if self.mixer == "xy" else comb(inst.n, inst.p) / 2 ** inst.n,
            expected_ratio_feasible=exp_ratio,
            shots=shots, shot_seed=seed,
            shots_feasible=int(len(good)),
            shots_opt=int((draws == self.opt).sum()),
        )
        if len(good):
            best = good[np.argmax(F[good])]
            out.update(best_set=[inst.sites[j] for j in range(inst.n) if best >> j & 1],
                       best_ratio=float(F[best] / self.F_sorted[0]),
                       best_rank=int((self.F_sorted > F[best] + 1e-9).sum()) + 1,
                       mean_ratio_feasible_shots=float(F[good].mean() / self.F_sorted[0]))
        top = int(np.argmax(np.where(feas, P, -1)))
        out.update(most_likely_set=[inst.sites[j] for j in range(inst.n) if top >> j & 1],
                   most_likely_ratio=float(F[top] / self.F_sorted[0]))
        return out


# ---------------------------------------------------------------- angle search

def grid_depth1(q, objective, alpha, steps, keep=3):
    """Grid over scaled gamma in (0, 2 pi] and beta in (0, beta_max) at depth 1; the best `keep` points."""
    beta_max = np.pi / 2 if q.mixer == "x" else np.pi
    pts = [(q.loss(q.probabilities_scaled([g, b]), objective, alpha), g, b)
           for g in np.linspace(2 * np.pi / steps, 2 * np.pi, steps)
           for b in np.linspace(beta_max / steps, beta_max, steps, endpoint=False)]
    return [np.array([g, b]) for _, g, b in sorted(pts)[:keep]]


def interp(x):
    """INTERP: depth-p angles -> depth-(p+1) start (Zhou et al., PRX 10, 021067, 2020)."""
    p = len(x)
    return np.array([(i / p) * (x[i - 1] if i >= 1 else 0) + ((p - i) / p) * (x[i] if i < p else 0)
                     for i in range(p + 1)])


def solve(args, inst):
    rows, prev = [], None
    transfer = json.loads(open(args.angles).read()) if args.angles else None
    for depth in range(1, args.depth + 1):
        t0 = time.time()
        q = QAOA(inst, args.mixer, depth, lam=args.lam, beta_dist=args.beta, three_body=args.three_body)
        q.eta = args.eta
        f = lambda u: q.loss(q.probabilities_scaled(u), args.objective, args.alpha)
        if transfer and not args.refine:
            row_t = next(r for r in transfer["depths"] if r["depth"] == depth)
            u = np.array(row_t["gammas_scaled"] + row_t["betas"])
            note = f"transferred from {args.angles}"
        else:
            if transfer:
                row_t = next(r for r in transfer["depths"] if r["depth"] == depth)
                starts, labels = [np.array(row_t["gammas_scaled"] + row_t["betas"])], ["transfer"]
                if prev is not None:
                    g, b = prev[:depth - 1], prev[depth - 1:]
                    starts.append(np.concatenate([g, [0.0], b, [0.0]]))
                    labels.append("padded")
            elif prev is None:
                starts = grid_depth1(q, args.objective, args.alpha, args.grid)
                labels = ["grid"] * len(starts)
            else:
                g, b = prev[:depth - 1], prev[depth - 1:]
                starts = [np.concatenate([interp(g), interp(b)]),
                          np.concatenate([g, [0.0], b, [0.0]])]
                labels = ["INTERP", "padded"]
            runs = [(minimize(f, x0, method="COBYLA", options=dict(maxiter=args.maxiter, rhobeg=0.3)), lab)
                    for x0, lab in zip(starts, labels)]
            res, lab = min(runs, key=lambda r: r[0].fun)
            u, note = res.x, f"COBYLA from {len(starts)} starts, best from {lab} ({res.nfev} evals)"
        prev = u
        x = np.concatenate([u[:depth] / q.sigma, u[depth:]])
        P = q.probabilities(x)
        m = q.metrics(P, args.shots, args.seed)
        rows.append(dict(depth=depth, gammas=x[:depth].tolist(), betas=x[depth:].tolist(),
                         gammas_scaled=u[:depth].tolist(), sigma=q.sigma,
                         loss=f(u), note=note, evaluations=q.evals, seconds=round(time.time() - t0, 2),
                         gates=q.counts, **m))
        print(f"{inst.tier} {args.mixer} p={depth}: P(opt)={m['p_opt']:.4f} (random {m['p_opt_random']:.4f}), "
              f"feasible={m['p_feasible']:.3f}, E[ratio|feasible]={m['expected_ratio_feasible']:.4f}, "
              f"best-shot ratio={m.get('best_ratio', 0):.4f} rank {m.get('best_rank')}, "
              f"{q.evals} evals, {time.time() - t0:.1f}s")
    return dict(tier=inst.tier, variant=inst.variant, n=inst.n, p=inst.p, sites=inst.sites,
                F_opt=float(q.F_sorted[0]), opt_set=[inst.sites[j] for j in range(inst.n) if q.opt >> j & 1],
                mixer=args.mixer, objective=args.objective, alpha=args.alpha if args.objective == "cvar" else None,
                eta=args.eta if args.objective == "gibbs" else None,
                lam=q.lam, beta_distance=args.beta, three_body=args.three_body,
                optimizer="COBYLA", maxiter=args.maxiter, angles_from=args.angles, refine=args.refine, grid=args.grid, shots=args.shots, seed=args.seed,
                simulator="qiskit-aer statevector, double precision", qiskit=qiskit.__version__,
                qiskit_aer=qiskit_aer.__version__, depths=rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tier", default="small")
    ap.add_argument("--variant", default=DEFAULT_VARIANT)
    ap.add_argument("--mixer", choices=["x", "xy"], default="x")
    ap.add_argument("--depth", type=int, default=3, help="largest QAOA depth; every depth 1..depth is run")
    ap.add_argument("--objective", choices=["energy", "cvar", "gibbs"], default="gibbs",
                    help="energy: <E>; cvar: mean of the best alpha mass (Barkoutsos 2020); "
                         "gibbs: -log <exp(-eta (E - E_min) / sigma)> (Li et al. 2020)")
    ap.add_argument("--alpha", type=float, default=0.1, help="CVaR fraction")
    ap.add_argument("--eta", type=float, default=5.0, help="Gibbs inverse temperature, in units of 1/sigma")
    ap.add_argument("--lam", type=float, default=None, help="penalty (x mixer); default 1.05 lambda_min")
    ap.add_argument("--beta", type=float, default=0.0, help="delivery-cost weight in the QUBO")
    ap.add_argument("--three-body", action="store_true", help="add the 3-body coverage terms (HUBO)")
    ap.add_argument("--maxiter", type=int, default=300, help="COBYLA iterations per start")
    ap.add_argument("--grid", type=int, default=16, help="grid points per angle at depth 1")
    ap.add_argument("--shots", type=int, default=1024)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--angles", help="JSON result to take the angles from (parameter transfer)")
    ap.add_argument("--refine", action="store_true",
                    help="with --angles: run COBYLA from the transferred angles (and the padded previous depth)")
    ap.add_argument("--tag", default="", help="suffix for the output file name")
    args = ap.parse_args()

    inst = load(args.tier, args.variant)
    out = solve(args, inst)
    folder = RESULTS / "quantum" / args.tier / args.variant
    folder.mkdir(parents=True, exist_ok=True)
    name = f"qaoa_{args.mixer}_{args.objective}{'_3body' if args.three_body else ''}{args.tag}.json"
    (folder / name).write_text(json.dumps(out, indent=1))
    print(f"-> {folder / name}")


if __name__ == "__main__":
    main()
