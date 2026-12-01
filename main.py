"""Team 4, Rio Quantum Hack 2026, Challenge 2: which CRAS of Rio de Janeiro should become food-access
facilities, and how to supply them from the CEASA-RJ depot.

Runs the whole workflow on one tier (src/pipeline.py), in order:
    1. model      the instance and its exact optimum
    2. classical  exhaustive search, greedy, simulated annealing
    3. quantum    XY-mixer QAOA and BF-DCQO, in Qiskit (default) or Ket
    4. route      the delivery route through the chosen CRAS: exact Held-Karp and BF-DCQO
    5. summary    result tables scored against the exact optimum, and the map of the plan

Usage (from the repository root):
    python main.py                               # small tier (10 candidates, open 3), Qiskit, about a minute
    python main.py --tier medium                 # 20 candidates, open 4 (QAOA angles transferred from small)
    python main.py --sdk ket                     # the same with Ket (Python >= 3.10), about two minutes
    python main.py --stages classical route      # only some stages
    python main.py --quiet                       # tables only, no solver progress

Writes results/main/<tier>_<sdk>/{sites.csv, route.csv, parameters.json} and figures/main/<tier>_plan.png
(the map needs the challenge data in data/; everything else runs on the committed model in results/network/).
Every other experiment (depth sweeps, scaling, ablations, the coverage vs route trade-off) has its own
script, listed in README.md; demo.ipynb runs the same stages step by step.
"""
import argparse

from src.core.instance import DEFAULT_VARIANT
from src.pipeline import SDKS, STAGES, Pipeline


def parse_args(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tier", choices=["small", "medium"], default="small",
                    help="small: 10 candidate CRAS, open 3; medium: 20 candidates, open 4")
    ap.add_argument("--variant", default=DEFAULT_VARIANT, help="demand weighting and access model (docs/qubo_design.md)")
    ap.add_argument("--sdk", choices=SDKS, default="qiskit", help="quantum SDK for the quantum stages")
    ap.add_argument("--stages", nargs="+", choices=STAGES, default=list(STAGES), help="stages to run, in order")
    ap.add_argument("--depth", type=int, default=3, help="QAOA depth")
    ap.add_argument("--shots", type=int, default=1024)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--quiet", action="store_true", help="hide the solvers' progress lines")
    return ap.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    pipeline = Pipeline(tier=args.tier, variant=args.variant, sdk=args.sdk, qaoa_depth=args.depth,
                        shots=args.shots, seed=args.seed, verbose=not args.quiet)
    return pipeline.run([s for s in STAGES if s in args.stages])


if __name__ == "__main__":
    main()
