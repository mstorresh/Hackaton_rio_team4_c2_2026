"""Tests of the solvers: exact route, decomposition, three-body penalty, QAOA circuits, BF-DCQO, VRP results.

Run from the repository root:  python -m pytest
They read only committed files (results/), so they run without the organiser data in data/.
"""
import json
from itertools import permutations

import numpy as np
import pandas as pd
import pytest

from src.core.instance import load, true_objective
from src.core.paths import RESULTS
from src.core.routes import held_karp, tour_length


# ------------------------------------------------------------------ route

def test_held_karp_equals_brute_force_on_random_asymmetric_matrices():
    rng = np.random.default_rng(0)
    for k in range(2, 7):
        d = rng.uniform(1, 10, (k + 1, k + 1))
        np.fill_diagonal(d, 0)
        _, hk = held_karp(d)
        brute = min(tour_length(d, [0, *(i + 1 for i in p), 0]) for p in permutations(range(k)))
        assert np.isclose(hk, brute)


def test_tsp_qubo_ground_state_is_an_optimal_tour():
    from src.quantum.qiskit.tsp_qaoa import TSPQAOA          # asserts on construction that argmin E is optimal
    inst = load("small")
    d = inst.d[:4, :4]
    q = TSPQAOA(d, 1, A=max(d.sum(axis=1)) * 2, eta=5.0, mixer="x")
    assert np.isclose(q.L_opt, held_karp(d)[1])


def test_vrp_window_matrix_gives_open_path_lengths():
    from src.quantum.qiskit.vrp_bfdcqo import window_matrix
    rng = np.random.default_rng(1)
    D = rng.uniform(1, 10, (8, 8))
    D = (D + D.T) / 2
    np.fill_diagonal(D, 0)
    d = window_matrix(D, 0, [3, 5, 6], 7)
    # visiting the window in order 3, 5, 6 then ending at 7: d[0,1] + d[1,2] + d[2,3] + d[3,0]
    assert np.isclose(tour_length(d, [0, 1, 2, 3, 0]), D[0, 3] + D[3, 5] + D[5, 6] + D[6, 7])


def test_vrp_routes_visit_every_stop_once_within_capacity():
    routes = pd.read_csv(RESULTS / "classical" / "vrp_routes.csv")
    summary = json.loads((RESULTS / "classical" / "vrp_summary.json").read_text())
    for solver, grp in routes.groupby("solver"):
        stops = " ".join(grp.stops).split()
        assert len(stops) == len(set(stops)) == summary["stops"], solver
        assert np.isclose(grp.km.sum(), summary["km"][solver])
        if solver != "one_truck":
            assert grp.drops.max() <= summary["params"]["capacity"]


# ------------------------------------------------------------------ decomposition

def test_subinstance_scores_like_the_parent():
    from src.quantum.qiskit.decompose import subinstance
    inst = load("all47")
    idx = [3, 8, 10, 13, 20, 30]
    sub = subinstance(inst, idx, 3, "test")
    for S in ([0, 1, 2], [3, 4, 5], [1, 3, 5]):
        assert np.isclose(true_objective(sub, S), true_objective(inst, [idx[j] for j in S]))
    assert np.isclose(sub.d[0, 1], inst.d[0, idx[0] + 1])


def test_decomposition_result_is_the_exact_optimum():
    ref = pd.read_csv(RESULTS / "network" / "reference_optima.csv").set_index(["tier", "variant"])
    run = json.loads((RESULTS / "quantum" / "all47" / "cutoff30_income" / "decompose.json").read_text())
    opt = ref.loc[("all47", "cutoff30_income")]
    for key in ("bfdcqo", "exact_control"):
        assert sorted(run[key]["final_sites"]) == sorted(opt.opt.split("+"))
        assert np.isclose(run[key]["F"], opt.F_opt)
        assert run[key]["max_qubits"] <= 22


def test_ilp_agrees_with_enumeration_on_all47():
    from src.quantum.qiskit.decompose import exact_ilp
    inst = load("all47")
    ref = pd.read_csv(RESULTS / "network" / "reference_optima.csv").set_index(["tier", "variant"])
    S, F = exact_ilp(inst)
    assert np.isclose(F, ref.loc[("all47", inst.variant)].F_opt)


def test_keep_auto_fills_a_20_site_pool():
    from src.quantum.qiskit.decompose import keep_per_area
    inst = load("all47")
    k = keep_per_area(inst, "auto")
    assert sum(k.values()) == 20 and all(v >= 2 for v in k.values())
    assert keep_per_area(inst, "4") == {a: 4 for a in k}


def test_greedy_repair_reaches_p_sites():
    from src.quantum.qiskit.decompose import repair
    inst = load("small")
    assert len(repair(inst, [0, 1, 2, 3, 4], inst.p)[0]) == inst.p
    assert len(repair(inst, [0], inst.p)[0]) == inst.p


@pytest.mark.parametrize("tier", ["small", "medium"])
def test_three_body_penalty_keeps_the_minimum_feasible(tier):
    from src.quantum.qiskit.bfdcqo import BFDCQO
    m = BFDCQO(load(tier), None, 0.25, 3, three_body=True)
    b = int(np.argmin(m.q.E))
    assert m.q.feasible[b] and b == m.q.opt


# ------------------------------------------------------------------ circuits

def test_xy_mixer_stays_in_the_feasible_subspace():
    from src.quantum.qiskit.qaoa import QAOA
    q = QAOA(load("small"), "xy", 2)
    P = q.probabilities(np.array([0.3, 0.7, 0.4, 0.2]))
    assert np.isclose(P.sum(), 1)
    assert P[~q.feasible].sum() < 1e-12


def test_energy_table_matches_the_qiskit_operator():
    from src.core.instance import pauli_terms, to_qiskit
    from src.quantum.qiskit.qaoa import energy_table
    inst = load("small")
    terms = pauli_terms(inst)
    diag = np.real(np.diag(to_qiskit(terms, inst.n).to_matrix()))
    assert np.allclose(diag, energy_table(terms, inst.n))


def test_bfdcqo_round_returns_a_distribution():
    from src.quantum.qiskit.bfdcqo import BFDCQO
    m = BFDCQO(load("small"), None, 0.25, 3)
    P, angles, gates = m.run_round(np.zeros(m.n))
    assert np.isclose(P.sum(), 1) and len(angles) == 3 and gates["cx"] > 0


def test_qaoa_training_cost_adds_the_transfer_source():
    from src.quantum.analysis.compare import training_evals
    small, medium = training_evals("small", "x", 4, "cutoff30_income"), training_evals("medium", "x", 4, "cutoff30_income")
    assert small > 0 and medium > small     # medium angles start from small's, so they include its cost


def test_bfdcqo_seed_runs_are_consistent():
    df = pd.read_csv(RESULTS / "quantum" / "bfdcqo_seeds_cutoff30_income.csv")
    one = json.loads((RESULTS / "quantum" / "medium" / "cutoff30_income" / "bfdcqo.json").read_text())
    s0 = df[(df.tier == "medium") & df.cd & (df.seed == 0)].iloc[0]
    assert s0.first_round == one["first_round_opt_in_shots"] and s0.stop_round == one["answer"]["stop_round"]
    seen = df.shots_until_seen.dropna()     # the loop stops at stop_round, so S* is seen by then or never
    assert (seen <= df.loc[seen.index, "shots_used"]).all()
    assert df.p_random_valid.between(0, 1).all()
