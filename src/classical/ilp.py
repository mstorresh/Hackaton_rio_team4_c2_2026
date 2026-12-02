"""Exact solution of formulation C as an integer linear program (maximal covering with a cost per site).

    max   sum_c W_c y_c - lam * sum_j x_j
    s.t.  y_c <= sum_{j in S_c} x_j     for every community c
          0 <= y_c <= 1,  x_j in {0, 1}

y_c can only be 1 if at least one site that reaches c is open; since W_c > 0 the
solver sets y_c = 1 whenever it can, so y_c is the coverage indicator.
Solved with CBC through PuLP.

    plan = ILP().solve(CoverageInstance.build("small"), lam=10_000)
"""
import time
from dataclasses import dataclass

import numpy as np
import pulp

from src.classical.coverage import CoverageInstance, Plan


@dataclass
class ILP:
    msg: bool = False       # print CBC's log

    def solve(self, inst: CoverageInstance, lam):
        t0 = time.perf_counter()
        prob = pulp.LpProblem("cras_selection", pulp.LpMaximize)
        x = [pulp.LpVariable(f"x_{s}", cat="Binary") for s in inst.sites]
        y = [pulp.LpVariable(f"y_{c}", lowBound=0, upBound=1) for c in range(len(inst.W))]
        prob += pulp.lpSum(w * yc for w, yc in zip(inst.W, y)) - lam * pulp.lpSum(x)
        for c, s_c in enumerate(inst.S):
            prob += y[c] <= pulp.lpSum(x[j] for j in np.flatnonzero(s_c))
        prob.solve(pulp.PULP_CBC_CMD(msg=self.msg))
        # a site that reaches nobody new (e.g. next to an existing kitchen) may be left unset: closed
        xs = np.array([int(round(v.value() or 0)) for v in x])
        return Plan(xs, float(pulp.value(prob.objective)), time.perf_counter() - t0, pulp.LpStatus[prob.status])
