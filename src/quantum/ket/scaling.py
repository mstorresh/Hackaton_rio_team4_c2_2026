"""Scaling study: QAOA on the nested instances n06 ... n24 (p = 3) with transferred angles, with Ket.

Ket port of src.quantum.qiskit.scaling, on src.quantum.ket.qaoa.

Usage (from the repository root, after the small-tier runs of src.quantum.ket.qaoa):
    python -m src.quantum.ket.scaling                    # both mixers, depths 1-3, N = 6..22
    python -m src.quantum.ket.scaling --max-n 24         # slower than Aer: Ket's dump returns a Python dict of
                                                         # every non-zero amplitude (~4 s at N = 20 with the X mixer)

The angles come from results/quantum/ket/small/<variant>/qaoa_<mixer>_gibbs.json (the small tier is
n10, so N = 10 is the training point). gamma is in units of the feasible-energy spread, so the
same scaled angles are reused at every N with no further optimisation: one statevector run per
(N, mixer, depth). Metrics as in src.quantum.ket.qaoa, including the uniform-random baseline.

Writes results/quantum/ket/scaling_<variant>.csv (one row per N, mixer and depth, with the angles file).
Gate counts are Ket's (ket.qulib.gate_count): CNOT count and CNOT depth.
"""
import argparse
from argparse import Namespace

import pandas as pd

from src.core.instance import DEFAULT_VARIANT, load
from src.core.paths import RESULTS
from math import comb

from src.quantum.ket.qaoa import shots_to_99, solve


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--variant", default=DEFAULT_VARIANT)
    ap.add_argument("--depth", type=int, default=3)
    ap.add_argument("--min-n", type=int, default=6)
    ap.add_argument("--max-n", type=int, default=22)
    ap.add_argument("--shots", type=int, default=1024)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    rows = []
    for mixer in ["xy", "x"]:
        angles = RESULTS / "quantum" / "ket" / "small" / args.variant / f"qaoa_{mixer}_gibbs.json"
        for n in range(args.min_n, args.max_n + 1):
            inst = load(f"n{n:02d}", args.variant)
            run = Namespace(mixer=mixer, depth=args.depth, objective="gibbs", alpha=0.1, eta=5.0, lam=None,
                            beta=0.0, three_body=False, maxiter=0, grid=0, shots=args.shots, seed=args.seed,
                            angles=str(angles), refine=False)
            out = solve(run, inst)
            for r in out["depths"]:
                rows.append(dict(n=n, p=inst.p, mixer=mixer, depth=r["depth"], p_opt=r["p_opt"],
                                 p_opt_random=r["p_opt_random"], gain_over_random=r["p_opt"] / r["p_opt_random"],
                                 shots_99=shots_to_99(r["p_opt"]),
                                 shots_99_random_valid=shots_to_99(1 / comb(n, inst.p)),
                                 p_feasible=r["p_feasible"], expected_ratio_feasible=r["expected_ratio_feasible"],
                                 best_ratio=r.get("best_ratio"), best_rank=r.get("best_rank"),
                                 cx=r["gates"]["cx"], cnot_depth=r["gates"]["cnot_depth"],
                                 lam=out["lam"], angles_from=str(angles.relative_to(RESULTS.parent)),
                                 shots=args.shots, seed=args.seed))
            pd.DataFrame(rows).to_csv(RESULTS / "quantum" / "ket" / f"scaling_{args.variant}.csv", index=False)
    print(f"-> {RESULTS / 'quantum' / 'ket' / f'scaling_{args.variant}.csv'}")


if __name__ == "__main__":
    main()
