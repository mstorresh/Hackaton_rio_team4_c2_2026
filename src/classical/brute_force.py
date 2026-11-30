"""Exact solution by enumerating all 2^N subsets of candidate CRAS.

The covered value V(mask) of every subset is computed once; then, for any cost lam,
F = V - lam * |mask| and the optimum is an argmax. 2^10 = 1,024 subsets (small tier),
2^20 = 1,048,576 (medium tier).
"""
import time

import numpy as np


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


def mask_to_x(mask, n):
    return np.array([(mask >> j) & 1 for j in range(n)], dtype=int)


def solve(inst, lam, table=None):
    """Optimal x for cost lam. `table` = enumerate_values(inst) can be reused across lam."""
    t0 = time.perf_counter()
    V, size = table if table is not None else enumerate_values(inst)
    F = V - lam * size
    best = int(np.argmax(F))  # ties: argmax returns the smallest mask
    return {"x": mask_to_x(best, inst.n), "objective": float(F[best]), "seconds": time.perf_counter() - t0}


def best_per_size(inst, table=None):
    """Exact curve: the best subset for every number of open sites p = 0..N."""
    V, size = table if table is not None else enumerate_values(inst)
    rows = []
    for p in range(inst.n + 1):
        idx = np.flatnonzero(size == p)
        b = idx[np.argmax(V[idx])]
        rows.append({"p": p, "value": float(V[b]), "x": mask_to_x(int(b), inst.n)})
    return rows
