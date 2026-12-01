"""QAOA for CRAS site selection, simulated exactly with Ket (dense statevector).

Ket port of src.quantum.qiskit.qaoa: same QUBO, angles, losses, angle search and metrics; only the
circuit and the simulator change. Ket numbers basis states with the first qubit as the most
significant bit, so logical qubit j is placed on q[n - 1 - j]: Ket's basis index is then the same
integer as in the tables below (bit j = site j open), and the results match the Qiskit version.

Two variants, both on the QUBO from src.core.instance (one qubit per candidate site):
    x   penalty QAOA: |+>^N start, X mixer, the cardinality sum x = p is the penalty lam (sum x - p)^2
    xy  constraint-preserving QAOA: Dicke state |D^N_p> start (ket.qulib.prepare.dicke, a real
        circuit), XY ring mixer, no penalty; every sample has exactly p sites open

Usage (from the repository root, Python >= 3.10 for Ket):
    python -m src.quantum.ket.qaoa --tier small --mixer x --depth 5           # Gibbs objective, eta = 5
    python -m src.quantum.ket.qaoa --tier medium --mixer xy --depth 3 --objective cvar --alpha 0.1
    python -m src.quantum.ket.qaoa --tier medium --mixer xy --depth 4 --angles results/quantum/ket/small/cutoff30_income/qaoa_xy_gibbs.json --refine --maxiter 120
    python -m src.quantum.ket.qaoa --tier n14 --mixer xy --depth 3 --angles results/quantum/ket/small/cutoff30_income/qaoa_xy_gibbs.json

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

Gate counts come from ket.qulib.gate_count (Ket's decomposition into CNOT and one-qubit gates, and
the CNOT depth), so they are not the Qiskit transpiler's numbers.

Writes results/quantum/ket/<tier>/<variant>/qaoa_<mixer>_<objective>.json: one entry per depth with
angles, metrics, gate counts and every parameter used (lam, beta, alpha, shots, seeds, versions).
"""
import argparse
import json
import time
from itertools import combinations
from math import comb

import ket
import numpy as np
from ket import CNOT, RX, RXX, RYY, RZ, RZZ, H, Process, dump
from ket.qulib import gate_count, prepare
from scipy.optimize import minimize

from src.core.instance import DEFAULT_VARIANT, lambda_min, load, pauli_terms
from src.core.paths import RESULTS

SIMULATOR = "ket dense statevector, double precision"
KET_VERSION = ket.ket_version()


# ---------------------------------------------------------------- problem tables (bit j = qubit j)

def shots_to_99(p):
    """Time to solution: shots needed to see the optimum at least once with 99 % probability."""
    return float("inf") if p <= 0 else 1.0 if p >= 1 else float(np.log(0.01) / np.log1p(-p))


def basis_index(S):
    """Basis-state index of the set S: bit j = site j open (Ket's index with qubit j on q[n - 1 - j])."""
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


# ---------------------------------------------------------------- circuit (Ket)
# Gates act on a register r in logical order: r[j] is qubit j (see probabilities_of).

def ring_edges(n):
    """Ring edges ordered even, odd, closing edge: two-layer brickwork, every edge once."""
    even = [(j, j + 1) for j in range(0, n - 1, 2)]
    odd = [(j, j + 1) for j in range(1, n - 1, 2)]
    return even + odd + ([(n - 1, 0)] if n > 2 else [])


def cost_layer(r, terms, gamma):
    """exp(-i gamma H_C) for H_C = sum c_U prod Z (all terms commute, so this is exact)."""
    for U, c in terms.items():
        if len(U) == 1:
            RZ(2 * c * gamma, r[U[0]])
        elif len(U) == 2:
            RZZ(2 * c * gamma, r[U[0]], r[U[1]])
        elif len(U) == 3:
            a, b, d = U
            CNOT(r[a], r[b]); CNOT(r[b], r[d]); RZ(2 * c * gamma, r[d]); CNOT(r[b], r[d]); CNOT(r[a], r[b])


def mixer_layer(r, mixer, beta):
    if mixer == "x":
        RX(2 * beta, r)                               # exp(-i beta sum X)
    else:
        for a, b in ring_edges(len(r)):               # exp(-i beta (XX + YY) / 2) per edge (XX and YY commute)
            RXX(beta, r[a], r[b])
            RYY(beta, r[a], r[b])


def qaoa_body(terms, depth, mixer):
    """QAOA layers without the initial state, as a gate body(r, angles), angles = (gamma_l..., beta_l...)."""
    def body(r, angles):
        for layer in range(depth):
            cost_layer(r, terms, angles[layer])
            mixer_layer(r, mixer, angles[depth + layer])
    return body


def initial_state(mixer, p):
    """|+>^n for the X mixer, the Dicke state |D^n_p> for the XY mixer, as a gate on the register."""
    if mixer == "x":
        return lambda r: H(r)
    return lambda r: prepare.dicke(p, r)


def probabilities_of(n, gates):
    """Exact output distribution of the gates applied to |0...0>, indexed with bit j = qubit j.

    Ket's basis index has the first allocated qubit as the most significant bit, so the gates get the
    reversed register r = q[::-1] (qubit j = q[n - 1 - j]) and Ket's index needs no reordering.
    """
    process = Process(simulator="dense", num_qubits=n, precision="double")
    q = process.alloc(n)
    r = q[::-1]
    for gate in gates:
        gate(r)
    states = dump(q).states
    P = np.zeros(2 ** n)
    P[np.fromiter(states.keys(), np.int64, len(states))] = np.abs(np.fromiter(states.values(), complex, len(states))) ** 2
    return P


def gate_counts(body, depth, n, init, init_name):
    """Ket's counts (ket.qulib.gate_count: CNOT and one-qubit gates, CNOT depth) of the layers and of the initial state."""
    ops, cnot_depth = gate_count(lambda r: body(r, np.linspace(0.1, 0.9, 2 * depth)), n)
    init_ops, _ = gate_count(init, n)
    return dict(cx=int(ops.get("cnot", 0)), cnot_depth=int(cnot_depth), total=int(sum(ops.values())), ops=dict(ops),
                initial_state=init_name, initial_state_cx=int(init_ops.get("cnot", 0)), initial_state_ops=dict(init_ops))


class QAOA:
    """Exact statevector QAOA for one instance and mixer."""

    def __init__(self, inst, mixer, depth, lam=None, beta_dist=0.0, three_body=False):
        self.inst, self.mixer, self.depth, n = inst, mixer, depth, inst.n
        self.nq = n
        penalty = mixer == "x"
        self.lam = (1.05 * lambda_min(inst, beta_dist) if lam is None else lam) if penalty else None
        self.terms = pauli_terms(inst, beta=beta_dist, lam=self.lam, penalty=penalty, three_body=three_body)
        self.E = energy_table(self.terms, n)
        self.F, self.F_sorted = objective_table(inst)
        self.feasible = ~np.isnan(self.F)
        self.opt = int(np.nanargmax(self.F))
        self.order = np.argsort(self.E, kind="stable")          # for CVaR
        self.sigma = float(self.E[self.feasible].std())         # gamma unit
        self.body = qaoa_body(self.terms, depth, mixer)
        self.init = initial_state(mixer, inst.p)
        name = (f"Hadamard on {n} qubits" if mixer == "x" else
                f"Dicke |D^{n}_{inst.p}> by ket.qulib.prepare.dicke (Bartschi-Eidenbenz, arXiv:1904.07358)")
        self.counts = gate_counts(self.body, depth, n, self.init, name)
        self.evals = 0
        self.eta = 5.0

    def probabilities_scaled(self, u):
        """u = (gamma * sigma for each layer, beta for each layer)."""
        u = np.asarray(u, float)
        return self.probabilities(np.concatenate([u[:self.depth] / self.sigma, u[self.depth:]]))

    def probabilities(self, angles):
        self.evals += 1
        return probabilities_of(self.nq, [self.init, lambda r: self.body(r, angles)])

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
                simulator=SIMULATOR, ket=KET_VERSION, depths=rows)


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
    folder = RESULTS / "quantum" / "ket" / args.tier / args.variant
    folder.mkdir(parents=True, exist_ok=True)
    name = f"qaoa_{args.mixer}_{args.objective}{'_3body' if args.three_body else ''}{args.tag}.json"
    (folder / name).write_text(json.dumps(out, indent=1))
    print(f"-> {folder / name}")


if __name__ == "__main__":
    main()
