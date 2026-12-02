"""Delivery route (TSP) from the CEASA-RJ depot through the open CRAS, solved exactly.

Ported from notebooks/tsp problem.ipynb, with three changes:
  - distances are the pipeline's inst.d (DETOUR x straight-line km, index 0 = depot),
    the same matrix as the beta term of the QUBO, instead of plain Euclidean km;
  - the stops are the tier's exact optimum from results/network/reference_optima.csv
    (or --sites), not a hard-coded list;
  - two exact solvers, Held-Karp dynamic programming (O(2^k k^2), up to 18 stops,
    src.core.routes.held_karp) and brute force over (k-1)!/2 orders (up to 9 stops), must give
    the same length.

    route = ExactRoute.solve(inst, ["SA026", "SA054", "SA149"])     # Route(stops, legs_km, km, ...)

Usage (from the repository root):
    python -m src.classical.tsp                                   # small and medium optima
    python -m src.classical.tsp --tier small --sites SA026 SA054 SA149
    python -m src.classical.tsp --variant decay20_plan

Writes results/classical/tsp_routes.csv (one row per tier: stops, route, km per leg,
total km, both solvers' times, detour factor) and figures/classical/tsp_routes.png.
"""
import argparse
import time
from dataclasses import asdict, dataclass
from itertools import permutations
from math import factorial

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from src.core.instance import DEFAULT_VARIANT, load, optimum_sites
from src.core.maps import City
from src.core.paths import FIGURES, RESULTS
from src.core.routes import held_karp, route_matrix, tour_length


@dataclass(frozen=True)
class Route:
    """An exact delivery route: the stops in visiting order (CEASA first and last) and its length."""
    stops: list
    legs_km: list
    km: float
    bf_seconds: float          # brute-force cross-check (nan above MAX_BRUTE_FORCE stops)
    hk_seconds: float
    orders_checked_bf: int


class ExactRoute:
    """Exact TSP through a set of CRAS: Held-Karp, cross-checked by brute force on small sets."""
    MAX_BRUTE_FORCE = 9    # 9 stops = 181,440 orders (~0.5 s); 10 stops already take ~8 s
    MAX_HELD_KARP = 18

    @staticmethod
    def brute_force(d):
        """Exact TSP on matrix d (node 0 = depot): enumerate all orders of nodes 1..k-1.

        A tour and its reverse have the same length on a symmetric d, so only orders whose
        first stop is smaller than the last are checked: (k-1)!/2 tours.
        """
        k = len(d)
        if k <= 2:
            return list(range(k)) + [0], tour_length(d, list(range(k)) + [0])
        best, best_len = None, np.inf
        for perm in permutations(range(1, k)):
            if perm[0] > perm[-1]:
                continue
            tour = (0, *perm, 0)
            length = tour_length(d, tour)
            if length < best_len:
                best, best_len = list(tour), length
        return best, best_len

    @classmethod
    def solve(cls, inst, sites):
        """The depot-fixed TSP through `sites` (facility ids) of instance `inst`."""
        if len(sites) > cls.MAX_HELD_KARP:
            raise SystemExit(f"{len(sites)} stops: Held-Karp needs 2^k memory, use at most {cls.MAX_HELD_KARP}")
        d = route_matrix(inst, sites)
        t0 = time.perf_counter()
        hk_tour, hk_len = held_karp(d)
        t_hk = time.perf_counter() - t0
        t_bf = np.nan
        if len(sites) <= cls.MAX_BRUTE_FORCE:          # cross-check the two exact solvers
            t0 = time.perf_counter()
            _, bf_len = cls.brute_force(d)
            t_bf = time.perf_counter() - t0
            assert abs(bf_len - hk_len) < 1e-9, (bf_len, hk_len)
        names = ["CEASA"] + list(sites)
        return Route(stops=[names[i] for i in hk_tour],
                     legs_km=[float(d[a, b]) for a, b in zip(hk_tour[:-1], hk_tour[1:])],
                     km=hk_len, bf_seconds=t_bf, hk_seconds=t_hk,
                     orders_checked_bf=max(1, factorial(len(sites)) // 2) if np.isfinite(t_bf) else 0)

    @staticmethod
    def plot(rows, path):
        """One panel per tier: the route on the map of all CRAS."""
        city = City.load()
        fac, depot = city.fac, city.depot
        xy = {s: (fac.at[s, "x_km"], fac.at[s, "y_km"]) for r in rows for s in r["stops"] if s != "CEASA"}
        xy["CEASA"] = (depot.x_km, depot.y_km)
        cras = fac[fac.subtype == "CRAS"]
        fig, axes = plt.subplots(1, len(rows), figsize=(6.5 * len(rows), 5.2), squeeze=False)
        for ax, r in zip(axes[0], rows):
            ax.scatter(cras.x_km, cras.y_km, s=10, c="0.8", label="other CRAS", zorder=1)
            path_xy = np.array([xy[s] for s in r["stops"]])
            ax.plot(path_xy[:, 0], path_xy[:, 1], "-", c="tab:blue", lw=2, zorder=2)
            for (x0, y0), (x1, y1) in zip(path_xy[:-1], path_xy[1:]):
                ax.annotate("", xy=((x0 + x1) / 2 + (x1 - x0) * 0.01, (y0 + y1) / 2 + (y1 - y0) * 0.01),
                            xytext=((x0 + x1) / 2, (y0 + y1) / 2),
                            arrowprops=dict(arrowstyle="-|>", color="tab:blue", lw=1.5), zorder=3)
            for s in r["stops"][1:-1]:
                ax.scatter(*xy[s], s=60, c="tab:green", zorder=4)
                ax.annotate(s, xy[s], xytext=(5, 5), textcoords="offset points", fontsize=9)
            ax.scatter(*xy["CEASA"], s=140, marker="s", c="tab:red", zorder=5, label="CEASA-RJ depot")
            ax.set_title(f"{r['tier']} ({r['variant']}): {r['km']:.1f} km road estimate")
            ax.set_xlabel("x (km)")
            ax.set_ylabel("y (km)")
            ax.set_aspect("equal")
            ax.legend(loc="lower left", fontsize=8)
        fig.tight_layout()
        fig.savefig(path, dpi=150)
        plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tier", nargs="+", default=["small", "medium"])
    ap.add_argument("--variant", default=DEFAULT_VARIANT)
    ap.add_argument("--sites", nargs="+", help="facility ids to visit (default: the tier's exact optimum)")
    args = ap.parse_args()

    rows = []
    for tier in args.tier:
        inst = load(tier, args.variant)
        sites = args.sites or optimum_sites(tier, args.variant)
        r = ExactRoute.solve(inst, sites)
        rows.append({"tier": tier, "variant": args.variant, "n_stops": len(sites), **asdict(r),
                     "detour_factor": inst.meta["detour_factor"]})
        print(f"{tier}: {' -> '.join(r.stops)}  {r.km:.2f} km  "
              f"(brute force {r.bf_seconds * 1e3:.2f} ms, Held-Karp {r.hk_seconds * 1e3:.2f} ms)")

    out = RESULTS / "classical"
    out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame([{**r, "stops": " -> ".join(r["stops"]),
                   "legs_km": " ".join(f"{x:.2f}" for x in r["legs_km"])} for r in rows]) \
        .to_csv(out / "tsp_routes.csv", index=False, float_format="%.4f")
    FIGURES.joinpath("classical").mkdir(parents=True, exist_ok=True)
    ExactRoute.plot(rows, FIGURES / "classical" / "tsp_routes.png")
    print(f"wrote {out / 'tsp_routes.csv'} and {FIGURES / 'classical' / 'tsp_routes.png'}")


if __name__ == "__main__":
    main()
