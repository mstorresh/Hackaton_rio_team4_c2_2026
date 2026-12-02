"""Consistency checks for the quantum simulations, and Qiskit vs Ket (small tier, default variant).

Usage (from the repository root, with Qiskit and Ket installed, Python >= 3.10):  python -m src.quantum.analysis.check

1. The energy table E[b] equals the diagonal of the Qiskit operator to_qiskit(pauli_terms).
2. F at the optimum's basis index equals F_opt from results/network/reference_optima.csv.
3. XY mixer: after the circuit, all probability is on states with exactly p sites open.
4. The Ket port (src.quantum.ket) gives the same output distribution as the Qiskit code
   (src.quantum.qiskit, Aer) for the same angles or bias field, for every method:
   site QAOA (X and XY mixers), BF-DCQO (one round with a non-zero bias field, same CD angles;
   also with the 3-body coverage terms, on the medium tier since the small tier has none),
   route QAOA (X and swap mixers) and route BF-DCQO, on the small tier and its optimal route
   (3 stops, 9 qubits). Both use the same basis index (bit j = qubit j): the Ket code places
   qubit j on q[n - 1 - j], since Ket's first qubit is the most significant bit.
"""
from itertools import permutations

import numpy as np
import pandas as pd

from src.core.instance import load, optimum_sites, to_qiskit
from src.core.paths import RESULTS
from src.core.routes import tour_length
from src.quantum.ket import bfdcqo as ket_bfdcqo
from src.quantum.ket import qaoa as ket_qaoa
from src.quantum.ket import tsp_bfdcqo as ket_tsp_bfdcqo
from src.quantum.ket import tsp_qaoa as ket_tsp_qaoa
from src.quantum.qiskit import bfdcqo as qk_bfdcqo
from src.quantum.qiskit import qaoa as qk_qaoa
from src.quantum.qiskit import tsp_bfdcqo as qk_tsp_bfdcqo
from src.quantum.qiskit import tsp_qaoa as qk_tsp_qaoa

ANGLES = np.array([0.31, 0.17, 0.52, 0.29])  # depth 2: gammas, betas
TOL = 1e-10


def same(P_qiskit, P_ket, what):
    """Largest difference between the two distributions; fails above TOL."""
    err = float(np.abs(P_qiskit - P_ket).max())
    assert err < TOL, f"{what}: Qiskit and Ket differ by {err}"
    return err


def main():
    inst = load("small")
    ref = pd.read_csv(RESULTS / "network" / "reference_optima.csv").set_index(["tier", "variant"])
    for mixer in ["x", "xy"]:
        q = qk_qaoa.QAOA(inst, mixer, depth=2)
        diag = to_qiskit(q.terms, inst.n).to_matrix(sparse=True).diagonal().real
        assert np.allclose(diag, q.E), "energy table != Qiskit operator"
        assert np.isclose(q.F[q.opt], ref.loc[("small", inst.variant), "F_opt"]), "F(S*) != reference"
        P = q.probabilities(ANGLES)
        weight = np.array([bin(b).count("1") for b in range(2 ** inst.n)])
        off = P[weight != inst.p].sum()
        if mixer == "xy":
            assert off < 1e-12, f"XY mixer leaks {off} out of the feasible subspace"
        err = same(P, ket_qaoa.QAOA(inst, mixer, depth=2).probabilities(ANGLES), f"QAOA {mixer}")
        print(f"[QAOA {mixer}] E table = Qiskit operator; F(S*) = reference; P(|x| != p) = {off:.2e}; "
              f"max |P_Qiskit - P_Ket| = {err:.1e}")

    bias = np.round(np.linspace(-0.6, 0.8, inst.n) * (np.arange(inst.n) % 3 != 0), 3)
    Pq, angles_q, _ = qk_bfdcqo.BFDCQO(inst, None, 0.25, 3).run_round(bias)
    Pk, angles_k, _ = ket_bfdcqo.BFDCQO(inst, None, 0.25, 3).run_round(bias)
    assert np.allclose(angles_q, angles_k, rtol=0, atol=1e-12), "BF-DCQO: CD angles differ"
    print(f"[BF-DCQO] same CD angles; max |P_Qiskit - P_Ket| = {same(Pq, Pk, 'BF-DCQO'):.1e}")
    med = load("medium")                                  # the small tier has no 3-body terms
    bias_m = np.round(np.linspace(-0.6, 0.8, med.n) * (np.arange(med.n) % 3 != 0), 3)
    Pq, angles_q, _ = qk_bfdcqo.BFDCQO(med, None, 0.25, 3, three_body=True).run_round(bias_m)
    Pk, angles_k, _ = ket_bfdcqo.BFDCQO(med, None, 0.25, 3, three_body=True).run_round(bias_m)
    assert np.allclose(angles_q, angles_k, rtol=0, atol=1e-12), "BF-DCQO 3-body: CD angles differ"
    print(f"[BF-DCQO, 3-body terms, medium tier] same CD angles; "
          f"max |P_Qiskit - P_Ket| = {same(Pq, Pk, 'BF-DCQO 3-body'):.1e}")

    sites = optimum_sites("small", inst.variant)
    nodes = [0] + [inst.sites.index(s) + 1 for s in sites]
    d = inst.d[np.ix_(nodes, nodes)]
    longest = max(tour_length(d, [0, *(i + 1 for i in p), 0]) for p in permutations(range(len(sites))))
    for mixer in ["x", "perm"]:
        Pq = qk_tsp_qaoa.TSPQAOA(d, 2, longest, 5.0, mixer).probabilities(ANGLES)
        Pk = ket_tsp_qaoa.TSPQAOA(d, 2, longest, 5.0, mixer).probabilities(ANGLES)
        print(f"[route QAOA {mixer}] max |P_Qiskit - P_Ket| = {same(Pq, Pk, f'route QAOA {mixer}'):.1e}")

    bias = np.round(np.linspace(-0.5, 0.7, len(sites) ** 2) * (np.arange(len(sites) ** 2) % 2 == 0), 3)
    Pq, angles_q, _ = qk_tsp_bfdcqo.TSPBFDCQO(d, 0.5 * longest, 0.25, 3, list(sites)).run_round(bias)
    Pk, angles_k, _ = ket_tsp_bfdcqo.TSPBFDCQO(d, 0.5 * longest, 0.25, 3, list(sites)).run_round(bias)
    assert np.allclose(angles_q, angles_k, rtol=0, atol=1e-12), "route BF-DCQO: CD angles differ"
    print(f"[route BF-DCQO] same CD angles; max |P_Qiskit - P_Ket| = {same(Pq, Pk, 'route BF-DCQO'):.1e}")


if __name__ == "__main__":
    main()
