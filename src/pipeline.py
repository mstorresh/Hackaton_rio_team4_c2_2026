"""The whole workflow on one tier, in the order of the challenge.

    1. model      the instance (results/network/<tier>/<variant>/, built by src.core.build) and its exact optimum
    2. classical  exhaustive search, greedy and simulated annealing (src.classical.site_selection)
    3. quantum    XY-mixer QAOA and BF-DCQO, in Qiskit or in Ket (src.quantum.qiskit, src.quantum.ket)
    4. route      the delivery route from CEASA-RJ through the chosen CRAS: exact Held-Karp
                  (src.classical.tsp) and BF-DCQO on the route QUBO (src.quantum.<sdk>.tsp_bfdcqo)
    5. summary    one table per problem, every answer scored against the exact optimum (the true objective
                  F(S) for the sites, km for the route), and the map of the chosen plan (needs data/)

Used by main.py and demo.ipynb:

    run = Pipeline(tier="small", sdk="qiskit")
    run.classical()            # list of SiteSolution
    run.quantum()
    run.route()                # list of RouteSolution, through the best sites found
    sites, route = run.summary()

Writes results/main/<tier>_<sdk>/{sites.csv, route.csv, parameters.json} and figures/main/<tier>_plan.png.
The long experiments (depth sweeps, scaling, ablations, the coverage vs route trade-off) are separate
scripts, listed in README.md.
"""
import io
import json
import platform
import time
from argparse import Namespace
from contextlib import redirect_stdout
from dataclasses import asdict, dataclass, field
from importlib import import_module
from math import comb
from pathlib import Path

import numpy as np
import pandas as pd

from src.classical.site_selection import Exhaustive, Greedy, SimulatedAnnealing
from src.classical.tsp import ExactRoute
from src.core.instance import DEFAULT_VARIANT, load, reference_optimum
from src.core.paths import DATA, FIGURES, RESULTS, ROOT
from src.core.solution import RouteSolution, SiteSolution

STAGES = ("model", "classical", "quantum", "route", "summary")
SDKS = ("qiskit", "ket")
MAX_QUBITS = 22          # exact statevector simulation on a laptop


@dataclass
class Pipeline:
    """One tier, one SDK: every stage of the workflow, with fixed seeds and the parameters of the main runs."""
    tier: str = "small"
    variant: str = DEFAULT_VARIANT
    sdk: str = "qiskit"           # "qiskit" (Aer) or "ket"
    qaoa_depth: int = 3
    shots: int = 1024
    seed: int = 0
    verbose: bool = True          # print each quantum solver's progress (depths, rounds)
    site_solutions: list = field(default_factory=list, init=False)
    route_solutions: list = field(default_factory=list, init=False)

    def __post_init__(self):
        if self.sdk not in SDKS:
            raise ValueError(f"sdk must be one of {SDKS}, got {self.sdk!r}")
        self.inst = load(self.tier, self.variant)
        self.optimum = reference_optimum(self.inst)

    @property
    def out_dir(self):
        return RESULTS / "main" / f"{self.tier}_{self.sdk}"

    def _quantum(self, module):
        """A solver module of the chosen SDK (src.quantum.qiskit.<module> or src.quantum.ket.<module>)."""
        return import_module(f"src.quantum.{self.sdk}.{module}")

    def _call(self, fn, *args):
        """Run fn(*args), hiding its progress lines unless verbose."""
        if self.verbose:
            return fn(*args)
        with redirect_stdout(io.StringIO()):
            return fn(*args)

    # ------------------------------------------------------------------ 1. model
    def model(self):
        """What is being solved: candidates, sites to open, search space and the exact optimum."""
        inst = self.inst
        return {"tier": inst.tier, "variant": inst.variant, "candidates": inst.n, "open": inst.p,
                "feasible_sets": comb(inst.n, inst.p), "qubits_sites": inst.n, "qubits_route": inst.p ** 2,
                "optimum": self.optimum["opt"].replace("+", " + "), "F_opt": self.optimum["F_opt"],
                "F_second": self.optimum["F_second"]}

    # ------------------------------------------------------------------ 2. classical site selection
    def classical(self):
        """Exhaustive search (the exact optimum), greedy and simulated annealing."""
        solvers = (Exhaustive(), Greedy(), SimulatedAnnealing(sweeps=20, seed=self.seed))
        solutions = [solver.solve(self.inst) for solver in solvers]
        self.site_solutions += solutions
        return solutions

    # ------------------------------------------------------------------ 3. quantum site selection
    def qaoa_angles(self):
        """Small tier: None (optimise with COBYLA). Larger tiers: the small-tier angles of the same SDK (transfer)."""
        if self.tier == "small":
            return None
        sdk_folder = ["ket"] if self.sdk == "ket" else []
        path = RESULTS.joinpath("quantum", *sdk_folder, "small", self.variant, "qaoa_xy_gibbs.json")
        return str(path) if path.exists() else None

    def quantum(self):
        """XY-mixer QAOA (every sample opens exactly p sites) and BF-DCQO (no classical optimiser)."""
        if self.inst.n > MAX_QUBITS:
            raise SystemExit(f"{self.inst.n} qubits: too many for exact simulation (at most {MAX_QUBITS})")
        solutions = [self._run_qaoa(), self._run_bfdcqo()]
        self.site_solutions += solutions
        return solutions

    def _run_qaoa(self):
        angles = self.qaoa_angles()
        args = Namespace(mixer="xy", depth=self.qaoa_depth, objective="gibbs", alpha=0.1, eta=5.0, lam=None,
                         beta=0.0, three_body=False, maxiter=300, grid=16, shots=self.shots, seed=self.seed,
                         angles=angles, refine=False)
        t0 = time.perf_counter()
        out = self._call(self._quantum("qaoa").solve, args, self.inst)
        last = out["depths"][-1]
        how = "angles optimised with COBYLA" if angles is None else "angles transferred from the small tier"
        return SiteSolution.score(
            f"XY-QAOA, depth {self.qaoa_depth}", "quantum", self.inst,
            [self.inst.sites.index(s) for s in last["best_set"]], time.perf_counter() - t0,
            f"best of {self.shots} shots; P(optimum) = {last['p_opt']:.3f} "
            f"(random valid set: {1 / comb(self.inst.n, self.inst.p):.3f}); {how}")

    def _run_bfdcqo(self):
        args = Namespace(lam=None, beta=0.0, hx=0.25, n_trot=3, rounds=10, alpha=0.1, shots=self.shots,
                         seed=self.seed, stop=True, no_cd=False, three_body=False)
        t0 = time.perf_counter()
        out = self._call(self._quantum("bfdcqo").solve, args, self.inst)
        a = out["answer"]
        return SiteSolution.score(
            "BF-DCQO", "quantum", self.inst, [self.inst.sites.index(s) for s in a["sites"]],
            time.perf_counter() - t0,
            f"lowest-energy shot, first seen in round {a['found_in_round']}, stopped in round {a['stop_round']} "
            f"({a['shots_used']} shots)")

    # ------------------------------------------------------------------ 4. route
    def best_sites(self):
        """The best site set found so far (highest F); the exact optimum if no solver has run."""
        if not self.site_solutions:
            return self.optimum["opt"].split("+")
        return list(max(self.site_solutions, key=lambda s: s.F).sites)

    def route(self, sites=None):
        """Delivery route through `sites` (default: the best sites found): exact Held-Karp, then route BF-DCQO."""
        sites = list(sites or self.best_sites())
        exact = ExactRoute.solve(self.inst, sites)
        solutions = [RouteSolution("Held-Karp (exact)", "classical", tuple(exact.stops), exact.km, 1.0,
                                   exact.hk_seconds, "dynamic programming, cross-checked by brute force")]
        args = Namespace(penalty_scale=1.0, hx=0.5, n_trot=3, rounds=25, alpha=0.1, shots=self.shots,
                         seed=self.seed, stop=True, no_cd=False)
        t0 = time.perf_counter()
        out = self._call(self._quantum("tsp_bfdcqo").solve, args, self.inst, sites)
        a = out["answer"]
        km = a["km"] if a["valid"] else np.nan
        solutions.append(RouteSolution(
            "BF-DCQO on the route QUBO", "quantum", tuple(a["route"] or ()), km, km / exact.km,
            time.perf_counter() - t0,
            f"{out['qubits']} qubits; lowest-energy shot, first seen in round {a['found_in_round']}, "
            f"stopped in round {a['stop_round']} ({a['shots_used']} shots)"))
        self.route_solutions += solutions
        return solutions

    # ------------------------------------------------------------------ 5. summary
    @staticmethod
    def table(solutions):
        """SiteSolution or RouteSolution objects as a DataFrame, one row each."""
        return pd.DataFrame([s.as_row() for s in solutions])

    def summary(self):
        """The two result tables; also written to results/main/<tier>_<sdk>/ with the parameters used."""
        sites, route = self.table(self.site_solutions), self.table(self.route_solutions)
        self.out_dir.mkdir(parents=True, exist_ok=True)
        sites.to_csv(self.out_dir / "sites.csv", index=False, float_format="%.6g")
        route.to_csv(self.out_dir / "route.csv", index=False, float_format="%.6g")
        angles = self.qaoa_angles()
        params = {k: v for k, v in asdict(self).items() if k not in ("site_solutions", "route_solutions")}
        params.update(python=platform.python_version(),
                      qaoa=dict(mixer="xy", objective="gibbs", eta=5.0, optimizer="COBYLA", maxiter=300,
                                angles_from=Path(angles).relative_to(ROOT).as_posix() if angles else None),
                      bfdcqo=dict(hx=0.25, n_trot=3, rounds=10, alpha_cvar=0.1, stop="bias field repeats"),
                      route_bfdcqo=dict(hx=0.5, penalty_scale=1.0, n_trot=3, rounds=25, alpha_cvar=0.1),
                      simulated_annealing=dict(sweeps=20, seed=self.seed))
        (self.out_dir / "parameters.json").write_text(json.dumps(params, indent=1))
        return sites, route

    def plan_map(self, sites=None):
        """Map of the chosen plan and its route (figures/main/<tier>_plan.png); None without data/."""
        if not (DATA / "hexagons.csv").exists():
            return None
        from src.classical.route_map import PlanMap
        path = FIGURES / "main" / f"{self.tier}_plan.png"
        self._call(PlanMap.final_figure, self.tier, self.variant, list(sites or self.best_sites()), path)
        return path

    # ------------------------------------------------------------------ everything
    def run(self, stages=STAGES):
        """Run the chosen stages in order and print their tables."""
        formats = {"F": "{:,.0f}".format, "km": "{:.1f}".format, "ratio": "{:.3f}".format,
                   "seconds": "{:.3g}".format}
        show = lambda rows: print(self.table(rows).drop(columns=["family", "note"])
                                  .to_string(index=False, formatters=formats))
        if "model" in stages:
            print("\n== 1. Model ==")
            print("\n".join(f"  {k:15s} {v:,.1f}" if isinstance(v, float) else f"  {k:15s} {v}"
                            for k, v in self.model().items()))
        if "classical" in stages:
            print("\n== 2. Classical site selection ==")
            show(self.classical())
        if "quantum" in stages:
            print(f"\n== 3. Quantum site selection ({self.sdk}) ==")
            show(self.quantum())
        if "route" in stages:
            print(f"\n== 4. Delivery route through {' + '.join(self.best_sites())} ==")
            show(self.route())
        if "summary" in stages:
            sites, route = self.summary()
            print(f"\n== 5. Summary: {len(sites)} site answers, {len(route)} routes -> {self.out_dir} ==")
            path = self.plan_map()
            print(f"map: {path}" if path else "map skipped: data/ is missing (see data/read-data.md)")
        return self
