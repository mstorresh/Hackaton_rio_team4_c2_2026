"""BF-DCQO for the delivery route (TSP) from CEASA-RJ through the open CRAS, no classical optimiser.

Same method as src.quantum.qiskit.bfdcqo (impulse-regime first-order counterdiabatic term, bias-field loop,
energy-only stopping rule and answer), on the route Hamiltonian of src.quantum.qiskit.tsp_qaoa: position
encoding x[i, t], n stops -> n^2 qubits, depot fixed, penalty A (each stop once, each position once)
= --penalty-scale x the longest valid tour (default 1.0; the ground-state check rejects too small
an A). Stops and distances as src.classical.tsp: the tier's
coverage optimum S* (or --sites) and inst.d.

Loop: start in the product state Ry(atan2(h_x, b_j))|0> (|+> in round 1), apply the counterdiabatic
evolution, draw --shots shots, set b_j = <z_j> over the best 10 % by energy, repeat. It stops when the
bias field repeats (or at --rounds) and answers with the lowest-energy shot seen up to then; both use
only the energy of the sampled bit strings. The exact Held-Karp tour only grades the run (P(optimal
tour), answer.is_optimal). --no-cd: the same loop without the counterdiabatic evolution (ablation).
Defaults h_x = 0.5 and A = 1.0 x the longest tour come from src.quantum.qiskit.route_tuning (every run
optimal on the 7 route instances x 3 seeds, fewest shots); until 2026-12-01 they were the
site-selection values h_x = 0.25, A = 0.5, which missed 2 of 21 runs.

Usage (from the repository root):
    python -m src.quantum.qiskit.tsp_bfdcqo                       # small (9 qubits) and medium (16 qubits)
    python -m src.quantum.qiskit.tsp_bfdcqo --no-cd               # ablation
    python -m src.quantum.qiskit.tsp_bfdcqo --tier medium --sites SA027 SA026 SA013 SA003

Writes results/quantum/<tier>/<variant>/tsp_bfdcqo[_nocd][_<sites>].json: one entry per round with the
bias field and route metrics, the answer, and every parameter used (A, h_x, n_trot, shots, seeds).
"""
import argparse
import json
import time
from itertools import permutations

import numpy as np
import qiskit
import qiskit_aer
from qiskit_aer import AerSimulator

from src.core.instance import DEFAULT_VARIANT, load, optimum_sites
from src.core.paths import RESULTS
from src.core.routes import held_karp, tour_length
from src.quantum.qiskit.bfdcqo import BFDCQO, ising_op
from src.quantum.qiskit.tsp_qaoa import TSPQAOA


class TSPBFDCQO(BFDCQO):
    """BF-DCQO on the TSP QUBO; schedule, circuit, round and bias update come from BFDCQO."""

    def __init__(self, d, A, hx, n_trot, names, cd=True):
        self.q = TSPQAOA(d, 1, A, 5.0, "x")          # E table (with penalty), valid tours, optimal tours, metrics
        self.n, self.hx, self.n_trot, self.cd, self.names = self.q.nq, hx, n_trot, cd, names
        self.scale = max(abs(c) for U, c in self.q.terms.items() if U)
        self.Hf = ising_op(self.q.terms, self.n, self.scale)
        self.sim = AerSimulator(method="statevector", precision="double")

    def describe(self, state):
        valid = bool(self.q.valid[state])
        return dict(route=["CEASA", *(self.names[i] for i in self.q.decode(state)), "CEASA"] if valid else None,
                    km=float(self.q.L[state]) if valid else None, energy=float(self.q.E[state]), valid=valid)


def solve(args, inst, sites):
    nodes = [0] + [inst.sites.index(s) + 1 for s in sites]
    d = inst.d[np.ix_(nodes, nodes)]
    hk_tour, hk_km = held_karp(d)
    longest = max(tour_length(d, [0, *(i + 1 for i in p), 0]) for p in permutations(range(len(sites))))
    A = args.penalty_scale * longest
    m = TSPBFDCQO(d, A, args.hx, args.n_trot, list(sites), cd=not args.no_cd)
    b = np.zeros(m.n)
    rows, first_seen, best, best_round, stop_round, answer = [], None, None, None, None, None
    for r in range(args.rounds):
        t0 = time.time()
        P, angles, gates = m.run_round(b)
        seed = args.seed + r
        met = m.q.metrics(P, args.shots, seed, list(sites))
        if first_seen is None and met["shots_opt"] > 0:
            first_seen = r + 1
        b_next, low = m.new_bias(P, args.shots, seed, args.alpha)
        if best is None or m.q.E[low] < m.q.E[best] - 1e-12:      # lowest energy seen so far (no answer key)
            best, best_round = low, r + 1
        if stop_round is None and (np.array_equal(b_next, b) or r + 1 == args.rounds):
            stop_round = r + 1                                    # the next round would repeat this one exactly
            answer = dict(m.describe(best), found_in_round=best_round, stop_round=stop_round,
                          shots_used=stop_round * args.shots, is_optimal=bool(best in m.q.opt))
        rows.append(dict(round=r + 1, bias=b.tolist(), cd_angles=angles, seconds=round(time.time() - t0, 2),
                         gates=gates, lowest_energy_shot=m.describe(low)["route"],
                         best_so_far=m.describe(best)["route"], **met))
        print(f"{inst.tier} route BF-DCQO{' (no CD)' if args.no_cd else ''} round {r + 1}: "
              f"P(opt tour)={met['p_opt']:.4f} (random bits {met['p_opt_random']:.5f}), valid={met['p_valid']:.3f}, "
              f"best shot {met.get('best_shot_km', float('nan')):.1f} km vs opt {hk_km:.1f}, {gates['cx']} CX, "
              f"{time.time() - t0:.1f}s", flush=True)
        b = b_next
        if args.stop and stop_round is not None:
            break
    return dict(tier=inst.tier, variant=inst.variant, stops=list(sites), n_stops=len(sites), qubits=m.n,
                distance="inst.d (detour factor x straight-line km)",
                optimal_route=["CEASA", *(sites[i - 1] for i in hk_tour[1:-1]), "CEASA"], optimal_km=hk_km,
                exact_solver="Held-Karp (src.core.routes)", optimal_bitstrings=len(m.q.opt),
                method="BF-DCQO, impulse regime, first-order nested commutator" if not args.no_cd
                else "ablation: bias-field loop with the CD evolution switched off (product states only)",
                cd=not args.no_cd, first_round_opt_in_shots=first_seen, answer=answer,
                answer_rule="stop when the bias field repeats (the next round would be identical) or after --rounds; "
                            "answer = lowest-energy shot seen up to then (uses only the energy, never the exact tour)",
                penalty_A=A, penalty_rule=f"{args.penalty_scale} x longest valid tour (km)", longest_tour_km=longest,
                hamiltonian_scale=m.scale, hx=args.hx, n_trot=args.n_trot,
                schedule="lam = sin^2(pi t / 2T), midpoint per Trotter step", rounds=args.rounds,
                alpha_cvar=args.alpha, shots=args.shots, seed=args.seed,
                simulator="qiskit-aer statevector, double precision", qiskit=qiskit.__version__,
                qiskit_aer=qiskit_aer.__version__, round_results=rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tier", nargs="+", default=["small", "medium"])
    ap.add_argument("--variant", default=DEFAULT_VARIANT)
    ap.add_argument("--sites", nargs="+", help="facility ids to visit (default: the tier's exact optimum)")
    ap.add_argument("--penalty-scale", type=float, default=1.0,
                    help="A = scale x the longest valid tour (tuned by src.quantum.qiskit.route_tuning)")
    ap.add_argument("--hx", type=float, default=0.5,
                    help="transverse field of H_i (tuned for routes by src.quantum.qiskit.route_tuning)")
    ap.add_argument("--n-trot", type=int, default=3, help="Trotter steps")
    ap.add_argument("--rounds", type=int, default=25, help="bias-field iterations (cap; the stopping rule usually ends sooner)")
    ap.add_argument("--alpha", type=float, default=0.1, help="CVaR fraction for the bias field")
    ap.add_argument("--shots", type=int, default=1024)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--stop", action="store_true", help="stop at the stopping round instead of running all rounds")
    ap.add_argument("--no-cd", action="store_true", help="ablation: skip the CD evolution, keep the bias loop")
    ap.add_argument("--tag", default="", help="optional suffix appended to the output filename (e.g. _ntrot1)")
    args = ap.parse_args()
    for tier in args.tier:
        inst = load(tier, args.variant)
        sites = args.sites or optimum_sites(tier, args.variant)
        if len(sites) > 5:
            raise SystemExit(f"{len(sites)} stops = {len(sites) ** 2} qubits: too many for a statevector")
        out = solve(args, inst, sites)
        folder = RESULTS / "quantum" / tier / args.variant
        folder.mkdir(parents=True, exist_ok=True)
        name = f"tsp_bfdcqo{'_nocd' if args.no_cd else ''}" + ("_" + "-".join(args.sites) if args.sites else "") + args.tag
        (folder / f"{name}.json").write_text(json.dumps(out, indent=1))
        a = out["answer"]
        print(f"-> {folder / name}.json  answer: {' -> '.join(a['route'] or ['invalid'])} "
              f"{a['km'] or float('nan'):.1f} km (optimal {out['optimal_km']:.1f}), found in round "
              f"{a['found_in_round']}, stopped at {a['stop_round']}", flush=True)


if __name__ == "__main__":
    main()
