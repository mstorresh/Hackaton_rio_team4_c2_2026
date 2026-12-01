"""Route helpers shared by the classical and quantum code.

Node 0 is always the CEASA-RJ depot and distances are the model's road estimate (detour factor x
straight-line km, the matrix inst.d of src.core.instance), so every route solver, classical or quantum,
works on the same numbers and is graded against the same exact tour.

    tour_length(d, tour)        length of a closed tour on a distance matrix
    held_karp(d)                exact shortest tour (dynamic programming), the reference of every route solver
    route_matrix(inst, sites)   distance matrix of the depot plus the given sites
    route_km(inst, sets)        exact route length of many site sets at once (vectorised over the sets)
    stops_table(new_sites)      every stop of the whole delivery network: existing food facilities + new CRAS
    distance_matrix(...)        road-estimate distances between the depot and a table of stops
"""
from itertools import permutations

import numpy as np
import pandas as pd

from src.core.paths import DATA


def tour_length(d, tour):
    """Length of a closed tour given as node indices that start and end at the depot (0)."""
    return float(sum(d[a, b] for a, b in zip(tour[:-1], tour[1:])))


def held_karp(d):
    """Exact TSP on matrix d (node 0 = depot) by dynamic programming over subsets, O(2^k k^2).

    C[S][j] = shortest path that starts at the depot, visits the set S of stops and ends at j.
    Returns (tour as node indices from and back to 0, its length).
    """
    k = len(d)
    if k <= 2:
        return list(range(k)) + [0], tour_length(d, list(range(k)) + [0])
    m = k - 1                                    # stops 1..m, bit j-1 for stop j
    full = (1 << m) - 1
    C = np.full((1 << m, k), np.inf)
    parent = np.full((1 << m, k), -1, dtype=int)
    for j in range(1, k):
        C[1 << (j - 1), j] = d[0, j]
    for S in range(1, full + 1):
        for j in range(1, k):
            if not S >> (j - 1) & 1 or not np.isfinite(C[S, j]):
                continue
            for nxt in range(1, k):
                if S >> (nxt - 1) & 1:
                    continue
                T = S | 1 << (nxt - 1)
                cand = C[S, j] + d[j, nxt]
                if cand < C[T, nxt]:
                    C[T, nxt], parent[T, nxt] = cand, j
    last = int(np.argmin(C[full, 1:] + d[1:, 0])) + 1
    tour, S, j = [0], full, last
    while j > 0:
        tour.append(j)
        S, j = S & ~(1 << (j - 1)), parent[S, j]
    tour = tour + [0]
    tour = [0] + tour[1:-1][::-1] + [0]           # walked backwards; any direction is optimal
    return tour, tour_length(d, tour)


def route_matrix(inst, sites):
    """Distances between the depot (row 0) and the given sites (facility ids), in that order."""
    nodes = [0] + [inst.sites.index(s) + 1 for s in sites]   # +1: row 0 of inst.d is the depot
    return inst.d[np.ix_(nodes, nodes)]


def route_km(inst, sets):
    """Exact closed-tour length from the depot through each set (rows of site indices), vectorised."""
    nodes = sets.astype(int) + 1                                  # row 0 of inst.d is the depot
    p = nodes.shape[1]
    best = np.full(len(sets), np.inf)
    for perm in permutations(range(p)):
        if p > 2 and perm[0] > perm[-1]:                          # a tour and its reverse are equal
            continue
        o = nodes[:, perm]
        L = inst.d[0, o[:, 0]] + inst.d[o[:, -1], 0]
        for a in range(p - 1):
            L = L + inst.d[o[:, a], o[:, a + 1]]
        best = np.minimum(best, L)
    return best


def stops_table(new_sites):
    """Every stop of the delivery network: the existing food facilities plus the new CRAS `new_sites`.

    RP03 and RP05 lie just outside the municipality (no planning_area in the data); they take the
    Planning Area of their nearest stop that has one (column area_assigned marks them).
    """
    fac = pd.read_csv(DATA / "public_facilities.csv").set_index("facility_id")
    existing = fac[fac.existing_food_facility == 1]
    new = fac.loc[new_sites]
    s = pd.concat([existing.assign(role="existing"), new.assign(role="new CRAS")])
    s = s[["kind", "name", "planning_area", "x_km", "y_km", "lat", "lon", "role"]].copy()
    s["area_assigned"] = s.planning_area.isna()
    known = s[~s.area_assigned]
    for i in s.index[s.area_assigned]:
        dist = np.hypot(known.x_km - s.at[i, "x_km"], known.y_km - s.at[i, "y_km"])
        s.at[i, "planning_area"] = known.planning_area[dist.idxmin()]
    return s


def distance_matrix(depot, stops, detour):
    """Road-estimate km between the depot (node 0) and the stops: detour x straight-line km on x_km, y_km."""
    xy = np.vstack([[depot.x_km, depot.y_km], stops[["x_km", "y_km"]].to_numpy()])
    return detour * np.linalg.norm(xy[:, None, :] - xy[None, :, :], axis=2)
