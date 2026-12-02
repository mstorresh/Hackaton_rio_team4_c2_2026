"""Load a site-selection instance and evaluate solutions (Challenge 2).

The instance files are written by `python -m src.core.build` to
results/network/<tier>/<variant>/instance.npz (+ meta.json). Solvers import this
module instead of rebuilding the model:

    from src.core.instance import load, true_objective, qubo, ising
    inst = load("small")                     # default variant
    Q, offset = qubo(inst, beta=0.0)         # minimise x^T Q x + offset
    h, J, c = ising(Q, offset)               # x = (1 - z) / 2

Site j (qubit j) is the j-th entry of inst.sites, which follows tiers.json.
Hamiltonians for circuits (z = +1 is |0>, the site closed; x = (1 - z) / 2):

    terms = pauli_terms(inst)                # {(j, k, ...): coeff} of Z products, () = constant
    with ket.obs(): H = to_ket(terms, q)     # Ket, q = process.alloc(inst.n)
    op = to_qiskit(terms, inst.n)            # Qiskit SparsePauliOp

Decode samples with x_from_ket (Ket integers: q[0] is the most significant bit) or
x_from_qiskit (Qiskit bitstrings are little-endian: x[j] is the j-th character from the right).
"""
import json
from dataclasses import dataclass
from itertools import combinations

import numpy as np
import pandas as pd

from src.core.paths import RESULTS

DEFAULT_VARIANT = "cutoff30_income"  # income-adjusted food-insecure residents (was cutoff30_plan until 2026-11-30)


@dataclass
class Instance:
    tier: str
    variant: str
    sites: list          # facility ids, qubit order
    p: int               # number of sites to open
    w: np.ndarray        # (H,) demand weight per hexagon
    G: np.ndarray        # (H, N) access gain of site j for hexagon i
    pop: np.ndarray      # (H,) residents per hexagon
    insecure: np.ndarray  # (H,) moderately or severely food-insecure residents
    new30: np.ndarray    # (H, N) bool: within T min of site j and of no existing facility
    v: np.ndarray        # (N,) site values  sum_i w_i G_ij
    overlap: np.ndarray  # (N, N) sum_i w_i min(G_ij, G_ik), zero diagonal
    triple: np.ndarray   # (N, N, N) sum_i w_i min(G_ij, G_ik, G_il), zero unless j, k, l distinct
    d: np.ndarray        # (N+1, N+1) road-distance estimate in km; index 0 = depot, site j = j+1
    meta: dict

    @property
    def n(self):
        return len(self.sites)


def load(tier="small", variant=DEFAULT_VARIANT):
    folder = RESULTS / "network" / tier / variant
    z = np.load(folder / "instance.npz")
    meta = json.loads((folder / "meta.json").read_text())
    return Instance(tier=tier, variant=variant, sites=meta["sites"], p=meta["p"], meta=meta,
                    **{k: z[k] for k in ["w", "G", "pop", "insecure", "new30", "v", "overlap", "triple", "d"]})


def reference_optimum(inst):
    """The exact optimum of the instance's tier and variant (results/network/reference_optima.csv, from
    src.core.check): {"opt": "SA..+SA..", "F_opt": ..., "F_second": ..., ...}."""
    ref = pd.read_csv(RESULTS / "network" / "reference_optima.csv")
    row = ref[(ref.tier == inst.tier) & (ref.variant == inst.variant)]
    if row.empty:
        raise SystemExit(f"no reference optimum for {inst.tier}/{inst.variant}; run python -m src.core.check")
    return row.iloc[0].to_dict()


def optimum_sites(tier, variant):
    """Facility ids of the exact optimum S* of a tier and variant."""
    ref = pd.read_csv(RESULTS / "network" / "reference_optima.csv")
    row = ref[(ref.tier == tier) & (ref.variant == variant)]
    if row.empty:
        raise SystemExit(f"no reference optimum for {tier}/{variant}; pass --sites")
    return row.opt.iloc[0].split("+")


def _as_set(inst, x):
    """Accept a 0/1 vector or an iterable of site indices."""
    x = np.asarray(x)
    if x.ndim == 1 and len(x) == inst.n and set(np.unique(x)) <= {0, 1}:
        return np.flatnonzero(x)
    return np.asarray(sorted(set(x.tolist())), dtype=int)


def true_objective(inst, x):
    """Weighted access gain of the open set: sum_i w_i max_{j in S} G_ij. Use this to score solvers."""
    S = _as_set(inst, x)
    return float(inst.w @ inst.G[:, S].max(axis=1)) if len(S) else 0.0


def newly_served(inst, x):
    """People newly within T minutes of a facility: (residents, food-insecure residents)."""
    S = _as_set(inst, x)
    hit = inst.new30[:, S].any(axis=1) if len(S) else np.zeros(len(inst.pop), bool)
    return float(inst.pop[hit].sum()), float(inst.insecure[hit].sum())


def lambda_min(inst, beta=0.0):
    """Smallest penalty that makes every QUBO minimiser feasible (see docs/qubo_design.md)."""
    lin, quad = _parts(inst, beta)
    return float((np.abs(lin) + np.abs(quad).sum(axis=1)).max())


def _parts(inst, beta):
    """Normalised objective (to minimise) without the penalty: linear terms and a symmetric pair matrix."""
    C, D = inst.meta["coverage_scale"], inst.meta["distance_scale"]
    lin = -inst.v / C + beta * inst.d[0, 1:] / D
    quad = inst.overlap / C + beta * inst.d[1:, 1:] / D
    np.fill_diagonal(quad, 0.0)
    return lin, quad


def qubo(inst, beta=0.0, lam=None, penalty=True):
    """Upper-triangular Q and offset; minimise x^T Q x + offset.

    E(x) = -(sum v x - sum overlap x x) / C + beta (sum d0 x + sum d x x) / D + lam (sum x - p)^2
    C = max v and D = max d, so the coverage and distance terms are both O(1).
    lam defaults to 1.05 * lambda_min. penalty=False drops it (for XY-mixer QAOA, which keeps sum x = p).
    """
    lin, quad = _parts(inst, beta)
    Q = np.triu(quad, 1) + np.diag(lin)
    offset = 0.0
    if penalty:
        lam = 1.05 * lambda_min(inst, beta) if lam is None else lam
        Q += lam * (np.diag(np.full(inst.n, 1 - 2 * inst.p)) + 2 * np.triu(np.ones((inst.n, inst.n)), 1))
        offset += lam * inst.p ** 2
    return Q, offset


def ising(Q, offset=0.0):
    """Upper-triangular QUBO -> Ising with x = (1 - z) / 2: E = sum h z + sum_{i<j} J z z + c."""
    Q = np.triu(Q)
    diag, U = np.diag(Q), np.triu(Q, 1)
    h = -diag / 2 - (U.sum(axis=1) + U.sum(axis=0)) / 4
    J = U / 4
    c = offset + diag.sum() / 2 + U.sum() / 4
    return h, J, c


def hubo3(inst, beta=0.0):
    """Third-order terms to add to qubo(): +sum_{j<k<l} triple x x x / C (minimisation sign).

    Returns {(j, k, l): coefficient}. With them the coverage part is exact up to 3 open sites.
    """
    C = inst.meta["coverage_scale"]
    return {t: -inst.triple[t] / C for t in combinations(range(inst.n), 3) if inst.triple[t] != 0}


def energy(Q, offset, x):
    x = np.asarray(x, float)
    return float(x @ np.triu(Q) @ x + offset)


def pauli_terms(inst, beta=0.0, lam=None, penalty=True, three_body=False):
    """Energy of qubo() (plus hubo3() if three_body) as a sum of Z products.

    Returns {qubit tuple: coefficient}; () is the constant. Uses x = (1 - z) / 2, so
    prod_{j in T} x_j = 2^-|T| sum_{U subset of T} (-1)^|U| prod_{j in U} z_j.
    """
    Q, offset = qubo(inst, beta, lam, penalty)
    poly = {(): offset}
    for j in range(inst.n):
        poly[(j,)] = Q[j, j]
        for k in range(j + 1, inst.n):
            if Q[j, k] != 0:
                poly[(j, k)] = Q[j, k]
    if three_body:
        poly.update(hubo3(inst, beta))
    terms = {}
    for T, a in poly.items():
        for r in range(len(T) + 1):
            for U in combinations(T, r):
                terms[U] = terms.get(U, 0.0) + a * (-1) ** r / 2 ** len(T)
    return {U: float(c) for U, c in terms.items() if abs(c) > 1e-12}


def to_ket(terms, q):
    """Ket Hamiltonian from pauli_terms(); q is the register (process.alloc(n)). Pass it to ket.exp_value."""
    from ket import Pauli
    H = 0.0
    for U, c in terms.items():
        if not U:
            H = H + c
            continue
        P = Pauli("Z", q[U[0]])
        for j in U[1:]:
            P = P * Pauli("Z", q[j])
        H = H + c * P
    return H


def to_qiskit(terms, n):
    """Qiskit SparsePauliOp from pauli_terms() on n qubits (qubit j = site j)."""
    from qiskit.quantum_info import SparsePauliOp
    return SparsePauliOp.from_sparse_list([("Z" * len(U), list(U), c) for U, c in terms.items()], num_qubits=n)


def x_from_ket(k, n):
    """0/1 site vector from a Ket sample integer: q[0] is the most significant bit."""
    return np.array([(int(k) >> (n - 1 - j)) & 1 for j in range(n)], dtype=int)


def x_from_qiskit(bits):
    """0/1 site vector from a Qiskit bitstring (little-endian: x[j] = bits[-1 - j])."""
    return np.array([int(b) for b in reversed(bits.replace(" ", ""))], dtype=int)
