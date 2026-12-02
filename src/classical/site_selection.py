"""Classical solvers for the shared site-selection model: open exactly p of the N candidate CRAS.

They work on the same instance as the quantum solvers (src.core.instance) and are scored the same way,
with the true objective F(S) = sum_i w_i max_{j in S} G_ij against the exact optimum S*:

    Exhaustive           every C(N, p) set (exact; 4,845 sets on the medium tier, 178,365 on all 47 CRAS)
    Greedy               add the site with the largest gain in F, p times
    SimulatedAnnealing   anneal the penalty-free QUBO of XY-QAOA with swap moves (always p open),
                         linear temperature schedule from max|Q| to 0

    inst = load("small")
    for solver in (Exhaustive(), Greedy(), SimulatedAnnealing(sweeps=20, seed=0)):
        print(solver.solve(inst))                  # SiteSolution(method, sites, F, ratio, seconds, ...)
"""
import time
from abc import ABC, abstractmethod
from dataclasses import dataclass

import numpy as np

from src.core.check import all_scores
from src.core.instance import qubo, true_objective
from src.core.solution import SiteSolution


class SiteSelector(ABC):
    """A classical method that returns the indices of the p sites to open."""

    @property
    @abstractmethod
    def name(self):
        """Label of the method in result tables."""

    @abstractmethod
    def select(self, inst):
        """Indices (into inst.sites) of the p open sites."""

    def solve(self, inst):
        """Run the method once, time it and score its answer with the true objective."""
        t0 = time.perf_counter()
        S = self.select(inst)
        return SiteSolution.score(self.name, "classical", inst, S, time.perf_counter() - t0)


@dataclass
class Exhaustive(SiteSelector):
    """The exact optimum: score every set of p sites and keep the best."""
    chunk: int = 2000             # sets scored per vectorised batch

    @property
    def name(self):
        return "exhaustive search (exact)"

    def select(self, inst):
        sets, F = all_scores(inst, self.chunk)
        return sets[int(np.argmax(F))]


@dataclass
class Greedy(SiteSelector):
    """Add, p times, the site that raises F(S) the most."""

    @property
    def name(self):
        return "greedy"

    def select(self, inst):
        S = []
        for _ in range(inst.p):
            S.append(max((j for j in range(inst.n) if j not in S), key=lambda j: true_objective(inst, S + [j])))
        return S


@dataclass
class SimulatedAnnealing(SiteSelector):
    """Simulated annealing on the penalty-free QUBO x^T Q x with swap moves, so exactly p sites stay open."""
    sweeps: int = 20              # steps = sweeps x N
    seed: int = 0

    @property
    def name(self):
        return f"simulated annealing ({self.sweeps} sweeps)"

    @staticmethod
    def anneal(Q, n, p, sweeps, rng):
        """One annealing run from a random set of p sites; returns the indices of the final set."""
        Qs = np.triu(Q, 1)
        Qs = Qs + Qs.T
        d = np.diag(Q)
        energy = lambda x: d[x].sum() + Qs[np.ix_(x, x)].sum() / 2
        x = np.zeros(n, bool)
        x[rng.choice(n, p, replace=False)] = True
        e, T0, steps = energy(x), np.abs(Q).max(), sweeps * n
        for s in range(steps):
            T = T0 * (1 - s / steps) + 1e-9
            y = x.copy()
            y[rng.choice(np.flatnonzero(x))] = False
            y[rng.choice(np.flatnonzero(~x))] = True
            f = energy(y)
            if f < e or rng.random() < np.exp(-(f - e) / T):
                x, e = y, f
        return np.flatnonzero(x)

    def select(self, inst):
        Q, _ = qubo(inst, penalty=False)
        return self.anneal(Q, inst.n, inst.p, self.sweeps, np.random.default_rng(self.seed))
