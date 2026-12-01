"""BF-DCQO for CRAS site selection: bias-field digitized counterdiabatic optimisation, no classical optimiser.

Cadavid, Hegade et al. 2025 (docs/papers/README.md). Same Ising Hamiltonian as penalty QAOA
(src.model.instance.pauli_terms with lam = 1.05 lambda_min), normalised so max |coefficient| = 1:
    H_f = sum_j h_j Z_j + sum_{j<k} J_jk Z_j Z_k
    H_i = -sum_j (h_x X_j + b_j Z_j)                       b = bias field, 0 in the first round
    H(lam) = (1 - lam) H_i + lam H_f,    lam(t) = sin^2(pi t / 2T)

Impulse regime: only the counterdiabatic term is applied. First-order nested commutator:
    A(lam) = alpha(lam) O,   O = i [H, dH/dlam] = i [H_i, H_f]   (independent of lam)
           = -2 h_x (sum h_j Y_j + sum J_jk (Y_j Z_k + Z_j Y_k)), computed here in Pauli algebra
    alpha(lam) minimises || dH/dlam + i [A, H] || (Frobenius): alpha = -<B, C> / <C, C>,
    B = dH/dlam, C = i [O, H(lam)], inner product = sum of Pauli coefficient products.
The evolution exp(-i int A dlam) is digitised into n_trot steps (midpoint lam, first-order
Trotter over the terms of O).

Stopping rule and answer (no knowledge of the optimum): the loop stops when the bias field repeats,
since every later round would be identical (or after --rounds); the run's answer is the lowest-energy
shot seen up to then. The exact optimum is used only to score the run (P(opt), answer.is_target).

Bias-field loop (no variational parameters): start in the ground state of H_i, the product state
Ry(theta_j)|0>, theta_j = atan2(h_x, b_j) (|+> when b = 0); evolve; draw shots; set b_j = <z_j>
over the best alpha_cvar fraction of the shots by energy; repeat for --rounds rounds.

Exact statevector with Qiskit Aer; shots drawn from the exact distribution (seed + round).
Metrics as src.quantum.qiskit.qaoa (same E table, true objective F(S), P(opt), valid share, shots to
99 %), so the results sit in the same tables as QAOA.

Usage (from the repository root):
    python -m src.quantum.qiskit.bfdcqo                         # small and medium, 10 rounds
    python -m src.quantum.qiskit.bfdcqo --tier small --n-trot 5 --rounds 15
    python -m src.quantum.qiskit.bfdcqo --no-cd                 # ablation: same loop without the CD evolution
    python -m src.quantum.qiskit.bfdcqo --tier medium --beta 0.1   # a point on the coverage vs route trade-off
    python -m src.quantum.qiskit.bfdcqo --three-body            # HUBO: with the 3-body coverage terms (Romero et al. 2025)

Writes results/quantum/<tier>/<variant>/bfdcqo[_nocd][_3body][_beta<b>].json: one entry per round with the bias field,
metrics, gate counts, and every parameter used (lam, h_x, n_trot, alpha_cvar, shots, seeds).
"""
import argparse
import json
import time

import numpy as np
import qiskit
import qiskit_aer
from qiskit import QuantumCircuit, transpile
from qiskit.circuit.library import PauliEvolutionGate
from qiskit.quantum_info import SparsePauliOp
from qiskit_aer import AerSimulator

from src.classical.tradeoff import route_km
from src.model.instance import DEFAULT_VARIANT, lambda_min, load
from src.paths import RESULTS
from src.quantum.qiskit.qaoa import BASIS, QAOA


def ising_op(terms, n, scale):
    """H_f as a SparsePauliOp (constant dropped), divided by scale."""
    return SparsePauliOp.from_sparse_list([("Z" * len(U), list(U), c / scale) for U, c in terms.items() if U], n)


def inner(a, b):
    """<a, b> = Tr(a^dag b) / 2^n for Pauli sums."""
    a, b = a.simplify(), b.simplify()
    lb = {p.to_label(): c for p, c in zip(b.paulis, b.coeffs)}
    return float(np.real(sum(np.conj(c) * lb.get(p.to_label(), 0) for p, c in zip(a.paulis, a.coeffs))))


def commutator(a, b):
    return (a.dot(b) - b.dot(a)).simplify()            # dot = matrix product a @ b (compose is b @ a)


def cd_operator(Hi, Hf):
    """O = i [H_i, H_f], Hermitian, real coefficients."""
    O = (1j * commutator(Hi, Hf)).simplify()
    assert np.allclose(O.coeffs.imag, 0)
    return SparsePauliOp(O.paulis, O.coeffs.real)


def alpha(lam, Hi, Hf, O):
    """Variational first-order coefficient at lam: argmin_a || B + a i[O, H(lam)] ||."""
    H = ((1 - lam) * Hi + lam * Hf).simplify()
    B = (Hf - Hi).simplify()
    C = (1j * commutator(O, H)).simplify()
    return -inner(B, C) / inner(C, C)


def bias_state(qc, b, hx):
    """Ground state of -sum (h_x X_j + b_j Z_j): Bloch vector along (h_x, 0, b_j)."""
    for j, bj in enumerate(b):
        qc.ry(float(np.arctan2(hx, bj)), j)


def lambda_min_3body(inst, beta=0.0):
    """lambda_min plus the largest sum of |three-body terms| through one site (hubo3 coefficients are -triple / C).

    Same argument as lambda_min (flipping one bit changes the objective by at most this much), so with
    lam >= this bound every minimiser of the HUBO is still feasible.
    """
    C = inst.meta["coverage_scale"]
    T = np.abs(inst.triple) / C                      # symmetric, zero unless j, k, l distinct
    return lambda_min(inst, beta) + float(T.sum(axis=(1, 2)).max() / 2)   # each unordered pair {k, l} counted twice


class BFDCQO:
    def __init__(self, inst, lam_pen, hx, n_trot, cd=True, beta=0.0, three_body=False):
        if three_body and lam_pen is None:
            lam_pen = 1.05 * lambda_min_3body(inst, beta)
        self.q = QAOA(inst, "x", 1, lam=lam_pen, beta_dist=beta,       # E table, F table, metrics, lam = 1.05 lambda_min
                      three_body=three_body)
        self.three_body = three_body
        if beta:                                                    # target = the QUBO optimum at this beta,
            E = np.where(self.q.feasible, self.q.E, np.inf)         # not the coverage-only S*
            self.q.opt = int(np.argmin(E))
        self.inst, self.n, self.hx, self.n_trot, self.cd = inst, inst.n, hx, n_trot, cd
        self.scale = max(abs(c) for U, c in self.q.terms.items() if U)
        self.Hf = ising_op(self.q.terms, self.n, self.scale)
        self.sim = AerSimulator(method="statevector", precision="double")

    def schedule(self, b):
        """(angle_k) per Trotter step: alpha(lam_mid) * dlam, with H_i holding the bias b."""
        n = self.n
        Hi = SparsePauliOp.from_sparse_list([("X", [j], -self.hx) for j in range(n)]
                                            + [("Z", [j], -float(bj)) for j, bj in enumerate(b) if bj], n)
        O = cd_operator(Hi, self.Hf)
        lam = np.sin(np.pi * np.linspace(0, 1, self.n_trot + 1) / 2) ** 2
        mid = np.sin(np.pi * (np.arange(self.n_trot) + 0.5) / self.n_trot / 2) ** 2
        return O, [alpha(m, Hi, self.Hf, O) * dl for m, dl in zip(mid, np.diff(lam))]

    def circuit(self, b):
        O, angles = self.schedule(b)
        qc = QuantumCircuit(self.n)
        bias_state(qc, b, self.hx)
        for a in angles if self.cd else []:                       # --no-cd: bias-field loop only (ablation)
            qc.append(PauliEvolutionGate(O, time=a), range(self.n))   # Lie-Trotter over the terms of O
        return qc, O, angles

    def run_round(self, b):
        qc, O, angles = self.circuit(b)
        t = transpile(qc, basis_gates=BASIS, optimization_level=1, seed_transpiler=0)
        ops = dict(t.count_ops())
        sv_qc = qc.copy()
        sv_qc.save_statevector()
        sv = self.sim.run(transpile(sv_qc, self.sim, optimization_level=0)).result().get_statevector()
        P = np.abs(np.asarray(sv)) ** 2
        gates = dict(depth=t.depth(), cx=int(ops.get("cx", 0)), total=int(sum(ops.values())), ops=ops,
                     cd_terms=len(O), initial_state="Ry product state (no entangling gates)")
        return P, angles, gates

    def new_bias(self, P, shots, seed, alpha_cvar):
        """b_j = <z_j> over the best alpha_cvar fraction of the shots (z = 1 - 2x); also the lowest-energy shot.

        Same seed as QAOA.metrics, so these are the same shots the metrics report.
        """
        rng = np.random.default_rng(seed)
        draws = rng.choice(len(P), size=shots, p=P / P.sum())
        best = draws[np.argsort(self.q.E[draws], kind="stable")[:max(1, int(alpha_cvar * shots))]]
        bits = (best[:, None] >> np.arange(self.n)) & 1
        return (1 - 2 * bits).mean(axis=0), int(best[0])

    def describe(self, state):
        S = [j for j in range(self.n) if state >> j & 1]
        return dict(sites=[self.inst.sites[j] for j in S], energy=float(self.q.E[state]),
                    feasible=bool(self.q.feasible[state]),
                    F=float(self.q.F[state]) if self.q.feasible[state] else None,
                    route_km=float(route_km(self.inst, np.array([S]))[0]) if self.q.feasible[state] else None)


def solve(args, inst):
    m = BFDCQO(inst, args.lam, args.hx, args.n_trot, cd=not args.no_cd, beta=args.beta,
               three_body=getattr(args, "three_body", False))
    b = np.zeros(inst.n)
    rows, first_seen = [], None
    best_state, best_round, stop_round = None, None, None
    for r in range(args.rounds):
        t0 = time.time()
        P, angles, gates = m.run_round(b)
        seed = args.seed + r
        met = m.q.metrics(P, args.shots, seed)
        if first_seen is None and met["shots_opt"] > 0:
            first_seen = r + 1
        b_next, low = m.new_bias(P, args.shots, seed, args.alpha)
        if best_state is None or m.q.E[low] < m.q.E[best_state] - 1e-12:   # lowest energy seen so far (no answer key)
            best_state, best_round = low, r + 1
        if stop_round is None and (np.array_equal(b_next, b) or r + 1 == args.rounds):
            stop_round = r + 1                                     # the next round would repeat this one exactly
            answer = dict(m.describe(best_state), found_in_round=best_round, stop_round=stop_round,
                          shots_used=stop_round * args.shots, is_target=best_state == m.q.opt)
        rows.append(dict(round=r + 1, bias=b.tolist(), cd_angles=angles, seconds=round(time.time() - t0, 2),
                         gates=gates, lowest_energy_shot=m.describe(low)["sites"],
                         best_so_far=m.describe(best_state)["sites"], **met))
        print(f"{inst.tier} BF-DCQO{' (no CD)' if args.no_cd else ''} round {r + 1}: P(opt)={met['p_opt']:.4f} (random {met['p_opt_random']:.5f}), "
              f"feasible={met['p_feasible']:.3f}, E[ratio|feasible]={met['expected_ratio_feasible']:.4f}, "
              f"best-shot ratio={met.get('best_ratio', 0):.4f} rank {met.get('best_rank')}, "
              f"{gates['cx']} CX, {time.time() - t0:.1f}s")
        b = b_next
        if args.stop and stop_round is not None:
            break
    q = m.q
    return dict(tier=inst.tier, variant=inst.variant, n=inst.n, p=inst.p, sites=inst.sites,
                F_opt=float(q.F_sorted[0]), beta_distance=args.beta,
                opt_set=[inst.sites[j] for j in range(inst.n) if q.opt >> j & 1],
                opt_set_note="the coverage optimum S*" if not args.beta else
                "the exact QUBO optimum at this beta (coverage vs delivery cost, src.classical.tradeoff)",
                opt_set_F=float(q.F[q.opt]), opt_set_route_km=float(route_km(inst, np.array([[j for j in range(inst.n) if q.opt >> j & 1]]))[0]),
                method="BF-DCQO, impulse regime, first-order nested commutator" if not args.no_cd
                else "ablation: bias-field loop with the CD evolution switched off (product states only)",
                cd=not args.no_cd, first_round_opt_in_shots=first_seen,
                answer=answer,
                answer_rule="stop when the bias field repeats (the next round would be identical) or after --rounds; "
                            "answer = lowest-energy shot seen up to then (uses only the energy, never the exact optimum)",
                shots_until_opt_seen=None if first_seen is None else first_seen * args.shots,
                three_body=m.three_body, qubo_optimum=m.describe(int(np.argmin(q.E)))["sites"],
                lam=q.lam, hamiltonian_scale=m.scale, hx=args.hx, n_trot=args.n_trot,
                schedule="lam = sin^2(pi t / 2T), midpoint per Trotter step", rounds=args.rounds,
                alpha_cvar=args.alpha, shots=args.shots, seed=args.seed,
                simulator="qiskit-aer statevector, double precision", qiskit=qiskit.__version__,
                qiskit_aer=qiskit_aer.__version__, round_results=rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tier", nargs="+", default=["small", "medium"])
    ap.add_argument("--variant", default=DEFAULT_VARIANT)
    ap.add_argument("--lam", type=float, default=None, help="penalty; default 1.05 lambda_min")
    ap.add_argument("--beta", type=float, default=0.0,
                    help="delivery-cost weight in the QUBO; P(opt) then refers to the QUBO optimum at this beta")
    ap.add_argument("--hx", type=float, default=0.25,
                    help="transverse field of H_i (swept 1, 0.5, 0.25 on the small tier; 0.25 best)")
    ap.add_argument("--n-trot", type=int, default=3, help="Trotter steps")
    ap.add_argument("--rounds", type=int, default=10, help="bias-field iterations")
    ap.add_argument("--alpha", type=float, default=0.1, help="CVaR fraction for the bias field")
    ap.add_argument("--shots", type=int, default=1024)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--stop", action="store_true",
                    help="stop at the stopping round instead of running all --rounds (the answer is the same)")
    ap.add_argument("--no-cd", action="store_true", help="ablation: skip the CD evolution, keep the bias loop")
    ap.add_argument("--three-body", action="store_true",
                    help="HUBO: add the 3-body coverage terms (hubo3); lam defaults to 1.05 x a bound that includes them")
    ap.add_argument("--tag", default="", help="suffix for the output file name")
    args = ap.parse_args()
    for tier in args.tier:
        inst = load(tier, args.variant)
        out = solve(args, inst)
        folder = RESULTS / "quantum" / tier / args.variant
        folder.mkdir(parents=True, exist_ok=True)
        name = (f"bfdcqo{'_nocd' if args.no_cd else ''}{'_3body' if args.three_body else ''}"
                f"{f'_beta{args.beta:g}' if args.beta else ''}{args.tag}.json")
        (folder / name).write_text(json.dumps(out, indent=1))
        print(f"-> {folder / name}")


if __name__ == "__main__":
    main()
