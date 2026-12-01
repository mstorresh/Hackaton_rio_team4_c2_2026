"""Formulation C of the classical report: maximal covering with a cost lam per opened CRAS.

    max F(x) = sum_c W_c * [1 - prod_{j in S_c} (1 - x_j)]  -  lam * sum_j x_j

x_j = 1 if candidate CRAS j is opened. A community c is a group of hexagons that
  - are NOT already within T minutes of an existing community kitchen or popular
    restaurant (those people are already served, so a CRAS next to an existing
    facility gains nothing), and
  - reach exactly the same set S_c of candidate CRAS within T minutes.
W_c is the estimated number of food-insecure residents of the community. Unlike the shared QUBO model
(src.core.instance, exactly p sites), the number of CRAS is free: lam prices each one.

Food insecurity per hexagon (the survey only gives it per Planning Area):
    p_h = sigmoid(alpha_AP + beta * ln(income_h / food_basket))
beta is fitted on the 5 Planning Areas, and alpha_AP is calibrated so that the
population-weighted mean of p_h in each Planning Area equals the survey's
moderate + severe rate exactly (src.core.build.estimate_food_insecurity).

    inst = CoverageInstance.build("small")       # needs data/
    BruteForce(inst).solve(lam=10_000), ILP().solve(inst, lam=10_000)
"""
import json
from dataclasses import dataclass

import numpy as np
import pandas as pd

from src.core.build import estimate_food_insecurity  # shared with the pipeline's default weights
from src.core.paths import DATA


@dataclass(frozen=True, eq=False)
class Plan:
    """A solver's answer for one lam: the open sites x (0/1 per candidate) and the objective F(x)."""
    x: np.ndarray
    objective: float
    seconds: float
    status: str = "Optimal"


@dataclass
class CoverageInstance:
    tier: str
    T: int
    sites: list          # candidate CRAS ids, numbered 0..N-1 in tiers.json order
    S: np.ndarray        # (communities x N) bool: community c reaches site j within T
    W: np.ndarray        # (communities,) weight: estimated food-insecure residents
    pop_c: np.ndarray    # (communities,) residents
    beta: float
    hex_reach: np.ndarray  # (hexagons x N) bool, only for not-yet-served hexagons
    hex_weight: np.ndarray
    hexes: pd.DataFrame
    served_now: np.ndarray

    @classmethod
    def build(cls, tier="small", T=30, beta=None):
        """Communities, weights and reach of one tier from the challenge data (data/)."""
        hexes = pd.read_csv(DATA / "hexagons.csv")
        tt = pd.read_csv(DATA / "travel_times_bus_rail.csv", index_col="hex_id")
        fac = pd.read_csv(DATA / "public_facilities.csv").set_index("facility_id")
        fi = pd.read_csv(DATA / "food_insecurity_by_planning_area.csv")
        basket = pd.read_csv(DATA / "prices.csv").value.iloc[0]
        sites = json.load(open(DATA / "tiers.json"))[tier]["candidate_sites"]

        p_h, beta = estimate_food_insecurity(hexes, fi, basket, beta)
        hexes["food_insecure_share"] = p_h
        weight = hexes.population_2022.to_numpy() * p_h

        existing = fac.index[fac.existing_food_facility == 1]  # 53 kitchens + 5 popular restaurants
        served_now = (tt[existing] <= T).any(axis=1).to_numpy()
        reach = (tt[sites] <= T).to_numpy() & ~served_now[:, None]

        keep = reach.any(1)
        sig = pd.Series([r.tobytes() for r in reach[keep]])
        groups = sig.groupby(sig).indices
        idx = np.flatnonzero(keep)
        S = np.array([reach[idx[g[0]]] for g in groups.values()])
        W = np.array([weight[idx[g]].sum() for g in groups.values()])
        pop_c = np.array([hexes.population_2022.to_numpy()[idx[g]].sum() for g in groups.values()])
        return cls(tier, T, sites, S, W, pop_c, beta, reach, weight, hexes, served_now)

    @property
    def n(self):
        return len(self.sites)

    def value(self, x):
        """Weighted people newly served by the open sites x (0/1 vector)."""
        return float(self.W[(self.S & np.asarray(x, bool)).any(1)].sum())

    def objective(self, x, lam):
        return self.value(x) - lam * int(np.sum(x))

    def plan_metrics(self, x):
        """What a plan means for Rio: people reached and city coverage within T."""
        open_ = np.asarray(x, bool)
        new = self.hex_reach[:, open_].any(1)
        pop = self.hexes.population_2022.to_numpy()
        return {"n_open": int(open_.sum()),
                "sites": " ".join(np.array(self.sites)[open_]),
                "food_insecure_new": self.hex_weight[new].sum(),
                "residents_new": pop[new].sum(),
                "food_insecure_new_pct_of_reachable": 100 * self.hex_weight[new].sum() / self.W.sum(),
                "city_coverage_pct": 100 * pop[self.served_now | new].sum() / pop.sum()}
