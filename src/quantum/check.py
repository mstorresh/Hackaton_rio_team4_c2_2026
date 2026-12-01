"""Consistency checks for the QAOA simulation (small tier, default variant).

Usage (from the repository root):  python -m src.quantum.check

1. The energy table E[b] equals the diagonal of the Qiskit operator to_qiskit(pauli_terms).
2. F at the optimum's basis index equals F_opt from results/network/reference_optima.csv.
3. XY mixer: after the circuit, all probability is on states with exactly p sites open.
4. Aer and Ket give the same output distribution for the same angles, for both mixers
   (Ket: q[0] is the most significant bit, so its index is the bit-reverse of Qiskit's).
"""
import numpy as np
import pandas as pd
from ket import RX, RXX, RYY, RZ, RZZ, H, Process, dump
from ket.qulib import prepare

from src.model.instance import load, to_qiskit
from src.paths import RESULTS
from src.quantum.qiskit.qaoa import QAOA, ring_edges

ANGLES = np.array([0.31, 0.17, 0.52, 0.29])  # depth 2: gammas, betas


def ket_probabilities(q_obj, angles):
    """The same QAOA circuit in Ket, returned in Qiskit's basis order."""
    n, d = q_obj.inst.n, q_obj.depth
    pr = Process(simulator="dense", num_qubits=n, precision="double")
    q = pr.alloc(n)
    if q_obj.mixer == "x":
        H(q)
    else:
        prepare.dicke(q_obj.inst.p, q)
    for layer in range(d):
        g, b = angles[layer], angles[d + layer]
        for U, c in q_obj.terms.items():
            if len(U) == 1:
                RZ(2 * c * g, q[U[0]])
            elif len(U) == 2:
                RZZ(2 * c * g, q[U[0]], q[U[1]])
        if q_obj.mixer == "x":
            RX(2 * b, q)
        else:
            for a, e in ring_edges(n):
                RXX(b, q[a], q[e])
                RYY(b, q[a], q[e])
    P = np.zeros(2 ** n)
    for k, amp in dump(q).get().items():
        P[int(format(k, f"0{n}b")[::-1], 2)] = abs(amp) ** 2  # Ket big-endian -> Qiskit little-endian
    return P


def main():
    inst = load("small")
    ref = pd.read_csv(RESULTS / "network" / "reference_optima.csv").set_index(["tier", "variant"])
    for mixer in ["x", "xy"]:
        q = QAOA(inst, mixer, depth=2)
        diag = to_qiskit(q.terms, inst.n).to_matrix(sparse=True).diagonal().real
        assert np.allclose(diag, q.E), "energy table != Qiskit operator"
        assert np.isclose(q.F[q.opt], ref.loc[("small", inst.variant), "F_opt"]), "F(S*) != reference"
        P = q.probabilities(ANGLES)
        weight = np.array([bin(b).count("1") for b in range(2 ** inst.n)])
        off = P[weight != inst.p].sum()
        if mixer == "xy":
            assert off < 1e-12, f"XY mixer leaks {off} out of the feasible subspace"
        Pk = ket_probabilities(q, ANGLES)
        err = np.abs(P - Pk).max()
        assert err < 1e-10, f"Aer and Ket differ by {err}"
        print(f"[{mixer}] E table = Qiskit operator; F(S*) = reference; P(|x| != p) = {off:.2e}; "
              f"max |P_Aer - P_Ket| = {err:.1e}")


if __name__ == "__main__":
    main()
