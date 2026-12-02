"""Sanity checks and encoding report for the built instances.

Usage (from the repository root, after src.core.build):  python -m src.core.check [variant ...]
(default: every variant built for the small tier)

1. With population weights, site values must equal the EDA's new_pop_30min.
2. The Ising form must give the same energy as the QUBO on random states.
3. With the default penalty, the minimum over all 2^N states must be feasible.
4. Encoding gap: the QUBO (and QUBO + 3-body) optimum vs. the true optimum over all C(N, p) sets,
   for small/medium and the scaling tiers n06-n24 and all47.
5. Scaling tiers: n10 must equal the small tier; pauli_terms() must match the QUBO energy.
6. Reference optima of every built tier (all C(N, p) sets, never 2^N, so all47 is fine).
Writes results/network/encoding_report.csv and results/network/reference_optima.csv.
"""
import sys
from math import comb
from itertools import combinations, product

import numpy as np
import pandas as pd

from src.core.instance import (DEFAULT_VARIANT, energy, hubo3, ising, load, newly_served, pauli_terms, qubo,
                                true_objective)
from src.core.paths import FIGURES, RESULTS


def check_against_eda():
    eda = pd.read_csv(FIGURES / "eda" / "candidates_summary.csv").set_index("site")
    inst = load("medium", "cutoff30_pop")
    err = np.abs(inst.v - eda.loc[inst.sites, "new_pop_30min"].to_numpy()).max()
    small = load("small", "cutoff30_pop")
    allopen = newly_served(small, range(small.n))[0]
    print(f"[1] max |v - EDA new_pop_30min| = {err:.3g}; all 10 small-tier sites newly serve {allopen:,.0f}")
    assert err < 1, "site values do not reproduce the EDA"


def check_ising(inst, rng):
    Q, c = qubo(inst, beta=0.5)
    h, J, c0 = ising(Q, c)
    for _ in range(50):
        x = rng.integers(0, 2, inst.n)
        z = 1 - 2 * x
        assert np.isclose(energy(Q, c, x), h @ z + z @ J @ z + c0)


def all_states(n):
    return np.array(list(product([0, 1], repeat=n)), dtype=np.int8)


def encoding_row(inst, beta=0.0):
    sets = list(combinations(range(inst.n), inst.p))
    true = np.array([true_objective(inst, S) for S in sets])
    Q0, _ = qubo(inst, beta, penalty=False)
    X = np.zeros((len(sets), inst.n))
    for r, S in enumerate(sets):
        X[r, list(S)] = 1
    eq = np.einsum("ri,ij,rj->r", X, np.triu(Q0), X)
    T3 = hubo3(inst)
    e3 = eq + np.array([sum(T3.get(t, 0.0) for t in combinations(S, 3)) for S in sets])
    best = true.argmax()
    q, q3 = eq.argmin(), e3.argmin()
    name = lambda r: "+".join(inst.sites[j] for j in sets[r])
    rank = lambda r: int((true > true[r] + 1e-9).sum()) + 1
    # how much the pairwise overlap term matters: sum of pair overlaps / sum of site values of a set
    num, den = np.einsum("ri,ij,rj->r", X, inst.overlap, X) / 2, X @ inst.v
    share = np.divide(num, den, out=np.zeros_like(num), where=den > 0)  # a set that reaches nobody: 0
    return dict(tier=inst.tier, variant=inst.variant, beta=beta, feasible_sets=len(sets),
                true_opt=name(best), qubo_opt=name(q), qubo_ratio=true[q] / true[best], qubo_rank=rank(q),
                hubo3_opt=name(q3), hubo3_ratio=true[q3] / true[best],
                newly_served_opt=newly_served(inst, sets[best])[0],
                insecure_served_opt=newly_served(inst, sets[best])[1],
                overlap_share_opt=share[best], overlap_share_mean=share.mean())


def check_penalty(inst):
    Q, c = qubo(inst)
    X = all_states(inst.n)
    E = np.einsum("ri,ij,rj->r", X, np.triu(Q), X, optimize=True) + c
    return int(X[E.argmin()].sum()) == inst.p


def check_scaling(variant):
    small, n10 = load("small", variant), load("n10", variant)
    assert small.sites == n10.sites and small.p == n10.p
    assert all(np.allclose(getattr(small, k), getattr(n10, k)) for k in ["w", "G", "v", "overlap", "triple", "d"])
    Q, c = qubo(small, beta=0.5)
    terms = pauli_terms(small, beta=0.5)
    for x in all_states(small.n):
        z = 1 - 2 * x
        e = sum(cf * np.prod(z[list(U)]) for U, cf in terms.items())
        assert np.isclose(e, energy(Q, c, x))
    print(f"[5] n10 == small; pauli_terms matches the QUBO on all 2^{small.n} states")


def all_scores(inst, chunk=2000):
    """True objective of every C(N, p) set, in combinations() order, in chunks to bound memory."""
    sets = np.array(list(combinations(range(inst.n), inst.p)), dtype=np.int16)
    wG = inst.G.astype(np.float32)
    out = np.empty(len(sets))
    for a in range(0, len(sets), chunk):
        S = sets[a:a + chunk]
        out[a:a + chunk] = inst.w @ wG[:, S].max(axis=2)
    return sets, out


def reference_row(inst):
    sets, F = all_scores(inst)
    order = np.argsort(-F)
    name = lambda r: "+".join(inst.sites[j] for j in sets[r])
    return dict(tier=inst.tier, variant=inst.variant, n=inst.n, p=inst.p, feasible_sets=comb(inst.n, inst.p),
                opt=name(order[0]), F_opt=F[order[0]], F_second=F[order[1]], F_median=F[order[len(F) // 2]],  # a real set (lower middle)
                F_worst=F[order[-1]], newly_served_opt=newly_served(inst, sets[order[0]])[0])


def main():
    variants = sys.argv[1:] or sorted(v.name for v in (RESULTS / "network" / "small").iterdir() if v.is_dir())
    rng = np.random.default_rng(0)
    check_against_eda()
    rows = []
    for variant in variants:
        for tier in ["small", "medium"]:
            inst = load(tier, variant)
            check_ising(inst, rng)
            ok = check_penalty(inst)
            print(f"[2,3] {tier}/{variant}: Ising matches QUBO; minimiser over 2^{inst.n} states feasible: {ok}")
            assert ok
            rows.append(encoding_row(inst))
    for variant in [DEFAULT_VARIANT] + [v for v in variants if v != DEFAULT_VARIANT]:  # every variant with a scaling series
        for tier in [f"n{n:02d}" for n in range(6, 25)] + ["all47"]:
            if (RESULTS / "network" / tier / variant).exists():
                rows.append(encoding_row(load(tier, variant)))  # C(N, p) sets only, never 2^N
    df = pd.DataFrame(rows)
    df.to_csv(RESULTS / "network" / "encoding_report.csv", index=False)
    with pd.option_context("display.width", 200, "display.max_columns", 20):
        print("[4] encoding report\n", df.round(4).to_string(index=False))

    folder = RESULTS / "network"
    if (folder / "n10" / DEFAULT_VARIANT).exists():
        check_scaling(DEFAULT_VARIANT)
    refs = [reference_row(load(t.name, v.name)) for t in sorted(folder.iterdir()) if t.is_dir()
            for v in sorted(t.iterdir()) if (v / "instance.npz").exists()]
    ref = pd.DataFrame(refs).sort_values(["variant", "n", "tier"])
    ref.to_csv(folder / "reference_optima.csv", index=False)
    with pd.option_context("display.width", 200, "display.max_columns", 20):
        print("[6] reference optima\n", ref.round(1).to_string(index=False))


if __name__ == "__main__":
    main()
