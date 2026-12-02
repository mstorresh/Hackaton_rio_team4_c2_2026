"""Tests of the shared model (src/core/): scoring, QUBO and Ising forms, penalty, reference optima.

Run from the repository root:  python -m pytest
They read only committed files (results/network/), so they run without the organiser data in data/.
"""
from itertools import combinations

import numpy as np
import pandas as pd
import pytest

from src.core.instance import (energy, hubo3, ising, lambda_min, load, newly_served, pauli_terms, qubo,
                                true_objective)
from src.core.paths import DATA, RESULTS

REF = pd.read_csv(RESULTS / "network" / "reference_optima.csv").set_index(["tier", "variant"])


def all_scores(inst):
    sets = list(combinations(range(inst.n), inst.p))
    G = inst.G.astype(np.float64)
    return sets, np.array([inst.w @ G[:, list(S)].max(axis=1) for S in sets])


@pytest.mark.parametrize("tier", ["small", "medium"])
def test_reference_optimum_is_the_best_set(tier):
    inst = load(tier)
    sets, F = all_scores(inst)
    best = sets[int(F.argmax())]
    ref = REF.loc[(tier, inst.variant)]
    assert "+".join(inst.sites[j] for j in best) == ref.opt
    assert np.isclose(F.max(), ref.F_opt)


def test_all47_reference_optimum_scores_as_recorded():
    inst = load("all47")
    ref = REF.loc[("all47", inst.variant)]
    S = [inst.sites.index(s) for s in ref.opt.split("+")]
    assert np.isclose(true_objective(inst, S), ref.F_opt)


def test_true_objective_accepts_indices_and_vectors():
    inst = load("small")
    x = np.zeros(inst.n, int)
    x[[1, 5, 8]] = 1
    assert true_objective(inst, [1, 5, 8]) == true_objective(inst, x)
    assert true_objective(inst, []) == 0.0


def test_objective_is_monotone_and_submodular():
    """Adding a site never lowers coverage, and gains shrink as the set grows (max-coverage structure)."""
    inst = load("small")
    rng = np.random.default_rng(0)
    for _ in range(50):
        A = list(rng.choice(inst.n, 2, replace=False))
        B = A + [int(j) for j in rng.choice([k for k in range(inst.n) if k not in A], 2, replace=False)]
        j = int(rng.choice([k for k in range(inst.n) if k not in B]))
        gain_A = true_objective(inst, A + [j]) - true_objective(inst, A)
        gain_B = true_objective(inst, B + [j]) - true_objective(inst, B)
        assert gain_A >= -1e-9 and gain_B >= -1e-9
        assert gain_A >= gain_B - 1e-6


def test_food_insecure_served_never_exceeds_residents_served():
    inst = load("medium")
    res, ins = newly_served(inst, range(inst.n))
    assert 0 < ins <= res


def test_ising_matches_qubo_energy():
    inst = load("small")
    Q, c = qubo(inst, beta=0.5)
    h, J, c0 = ising(Q, c)
    rng = np.random.default_rng(1)
    for _ in range(50):
        x = rng.integers(0, 2, inst.n)
        z = 1 - 2 * x
        assert np.isclose(energy(Q, c, x), h @ z + z @ J @ z + c0)


@pytest.mark.parametrize("three_body", [False, True])
def test_pauli_terms_match_the_polynomial(three_body):
    inst = load("medium")
    Q, c = qubo(inst)
    T3 = hubo3(inst) if three_body else {}
    terms = pauli_terms(inst, three_body=three_body)
    rng = np.random.default_rng(2)
    for _ in range(30):
        x = rng.integers(0, 2, inst.n)
        z = 1 - 2 * x
        E = energy(Q, c, x) + sum(a for t, a in T3.items() if all(x[list(t)]))
        Ez = sum(a * np.prod(z[list(U)]) for U, a in terms.items())
        assert np.isclose(E, Ez)


def test_default_penalty_makes_the_minimum_feasible():
    inst = load("small")
    Q, c = qubo(inst)
    X = (np.arange(2 ** inst.n)[:, None] >> np.arange(inst.n)) & 1
    E = np.einsum("bi,ij,bj->b", X, np.triu(Q), X) + c
    assert X[E.argmin()].sum() == inst.p
    assert lambda_min(inst) > 0


def test_scaling_tier_n10_equals_small():
    a, b = load("small"), load("n10")
    assert a.sites == b.sites and np.allclose(a.v, b.v)


needs_data = pytest.mark.skipif(not (DATA / "hexagons.csv").exists(), reason="needs the organiser data in data/")


@needs_data
def test_default_weights_match_the_committed_instance():
    from src.core import build
    D = build.load_data()
    p_h, beta = build.estimate_food_insecurity(D["hexes"], D["fi"].reset_index(), D["basket"])
    assert np.isclose(beta, -1.2814, atol=1e-4)
    w = D["hexes"].population_2022.to_numpy() * p_h
    # the slope fit (scipy least_squares) differs by ~1e-8 between machines and scipy builds
    assert np.allclose(w, load("medium").w, rtol=1e-6, atol=0)


@needs_data
def test_calibration_survives_survey_error():
    from src.classical.sensitivity import Sensitivity
    from src.core import build
    D = build.load_data()
    rng = np.random.default_rng(0)
    for _ in range(50):  # each draw used to raise in brentq about 1 time in 6 before the slope was bounded
        rates = Sensitivity.perturbed(D["fi"], rng).reset_index()
        p_h, beta = build.estimate_food_insecurity(D["hexes"], rates, D["basket"])
        assert build.BETA_BOUNDS[0] <= beta <= build.BETA_BOUNDS[1]
        assert np.isfinite(p_h).all() and (p_h > 0).all() and (p_h < 1).all()


def test_sensitivity_tables_contain_the_default_plan():
    out = RESULTS / "classical"
    T = pd.read_csv(out / "sensitivity_T.csv")
    row = T[(T.tier == "medium") & (T.T_min == 30)].iloc[0]
    assert row.opt == REF.loc[("medium", "cutoff30_income")].opt and np.isclose(row.default_ratio, 1)
    S = pd.read_csv(out / "sensitivity_survey.csv")
    for tier in ("small", "medium"):
        s = S[S.tier == tier]
        assert np.isclose(s.share.sum(), 1) and s.is_default.any()
        assert s.loc[s.is_default, "plan"].iloc[0] == REF.loc[(tier, "cutoff30_income")].opt
