"""Tests of the classical classes and of the main workflow (src/pipeline.py, main.py).

Run from the repository root:  python -m pytest
They read only committed files (results/), except the formulation-C test, which needs data/ and is
skipped without it.
"""
import numpy as np
import pandas as pd
import pytest

from src.classical.site_selection import Exhaustive, Greedy, SimulatedAnnealing
from src.classical.tsp import ExactRoute
from src.core.instance import load, optimum_sites, reference_optimum
from src.core.paths import DATA, RESULTS
from src.core.routes import route_km, route_matrix
from src.core.solution import SiteSolution


@pytest.mark.parametrize("tier", ["small", "medium"])
def test_site_selectors_find_the_reference_optimum(tier):
    inst = load(tier)
    best = set(optimum_sites(tier, inst.variant))
    for solver in (Exhaustive(), Greedy(), SimulatedAnnealing(sweeps=20, seed=0)):
        s = solver.solve(inst)
        assert isinstance(s, SiteSolution) and s.family == "classical"
        assert set(s.sites) == best and s.is_optimal, (solver.name, s)
        assert np.isclose(s.F, reference_optimum(inst)["F_opt"])


def test_site_solution_ratio_of_a_worse_set_is_below_one():
    inst = load("small")
    s = SiteSolution.score("any", "classical", inst, [0, 1, 2], 0.0)
    assert 0 < s.ratio < 1 and not s.is_optimal


@pytest.mark.parametrize("tier", ["small", "medium"])
def test_exact_route_matches_the_committed_routes_and_route_km(tier):
    inst = load(tier)
    sites = optimum_sites(tier, inst.variant)
    r = ExactRoute.solve(inst, sites)
    assert r.stops[0] == r.stops[-1] == "CEASA" and sorted(r.stops[1:-1]) == sorted(sites)
    assert np.isclose(r.km, sum(r.legs_km))
    committed = pd.read_csv(RESULTS / "classical" / "tsp_routes.csv").set_index("tier")
    assert np.isclose(r.km, committed.loc[tier, "km"], atol=1e-3)
    S = np.array([[inst.sites.index(s) for s in sites]])
    assert np.isclose(route_km(inst, S)[0], r.km)                     # vectorised exact length agrees
    assert route_matrix(inst, sites).shape == (len(sites) + 1,) * 2


@pytest.mark.skipif(not (DATA / "hexagons.csv").exists(), reason="needs the challenge data in data/")
def test_formulation_c_brute_force_equals_ilp():
    from src.classical.brute_force import BruteForce
    from src.classical.coverage import CoverageInstance
    from src.classical.ilp import ILP
    inst = CoverageInstance.build("small")
    bf = BruteForce(inst)
    for lam in (0, 5000, 10000, 20000):
        a, b = bf.solve(lam), ILP().solve(inst, lam)
        assert np.isclose(a.objective, b.objective) and (a.x == b.x).all() and b.status == "Optimal"
    assert [r["p"] for r in bf.best_per_size()] == list(range(inst.n + 1))


def test_pipeline_classical_and_route_stages():
    from src.pipeline import Pipeline
    run = Pipeline(tier="small", verbose=False)
    assert all(s.is_optimal for s in run.classical())
    exact, quantum = run.route()
    assert exact.is_optimal and quantum.family == "quantum" and quantum.km >= exact.km - 1e-9
    sites, route = Pipeline.table(run.site_solutions), Pipeline.table(run.route_solutions)
    assert len(sites) == 3 and len(route) == 2 and sites.optimal.all()


def test_main_parses_and_runs_the_model_stage(capsys):
    import main
    args = main.parse_args(["--tier", "medium", "--stages", "model", "--quiet"])
    assert args.tier == "medium" and args.stages == ["model"] and args.sdk == "qiskit"
    main.main(["--stages", "model", "--quiet"])
    assert "SA149 + SA054 + SA026" in capsys.readouterr().out
