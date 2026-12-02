"""Exact solution of formulation C by enumerating all 2^N subsets of candidate CRAS.

The covered value V(mask) of every subset is computed once, when the solver is built; then, for any
cost lam, F = V - lam * |mask| and the optimum is an argmax. 2^10 = 1,024 subsets (small tier),
2^20 = 1,048,576 (medium tier).

    bf = BruteForce(CoverageInstance.build("small"))
    plan = bf.solve(lam=10_000)          # Plan(x, objective, seconds)
    curve = bf.best_per_size()           # the best subset for every number of open sites
"""
import time
from dataclasses import dataclass, field

import numpy as np

from src.classical.coverage import CoverageInstance, Plan


@dataclass
class BruteForce:
    inst: CoverageInstance
    V: np.ndarray = field(init=False, repr=False)      # covered value of every bitmask
    size: np.ndarray = field(init=False, repr=False)   # number of open sites of every bitmask

    def __post_init__(self):
        self.V, self.size = self.enumerate_values(self.inst)

    @staticmethod
    def enumerate_values(inst):
        """Return (V, size): covered value and number of open sites for every bitmask."""
        masks = np.arange(2 ** inst.n, dtype=np.int64)
        V = np.zeros(masks.size)
        for s_c, w_c in zip(inst.S, inst.W):  # a community is covered if any of its sites is open
            m_c = int(sum(1 << j for j in np.flatnonzero(s_c)))
            V += w_c * ((masks & m_c) != 0)
        size = np.zeros(masks.size, dtype=np.int64)
        for j in range(inst.n):
            size += (masks >> j) & 1
        return V, size

    @staticmethod
    def mask_to_x(mask, n):
        return np.array([(mask >> j) & 1 for j in range(n)], dtype=int)

    def solve(self, lam):
        """Optimal plan for cost lam (ties: the smallest mask)."""
        t0 = time.perf_counter()
        F = self.V - lam * self.size
        best = int(np.argmax(F))
        return Plan(self.mask_to_x(best, self.inst.n), float(F[best]), time.perf_counter() - t0)

    def best_per_size(self):
        """Exact curve: the best subset for every number of open sites p = 0..N."""
        rows = []
        for p in range(self.inst.n + 1):
            idx = np.flatnonzero(self.size == p)
            b = idx[np.argmax(self.V[idx])]
            rows.append({"p": p, "value": float(self.V[b]), "x": self.mask_to_x(int(b), self.inst.n)})
        return rows
