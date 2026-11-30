"""Problem instance for the classical solvers (formulation C).

    max F(x) = sum_c W_c * [1 - prod_{j in S_c} (1 - x_j)]  -  lam * sum_j x_j

x_j = 1 if candidate CRAS j is opened. A community c is a group of hexagons that
  - are NOT already within T minutes of an existing community kitchen or popular
    restaurant (those people are already served, so a CRAS next to an existing
    facility gains nothing), and
  - reach exactly the same set S_c of candidate CRAS within T minutes.
W_c is the estimated number of food-insecure residents of the community.

Food insecurity per hexagon (the survey only gives it per Planning Area):
    p_h = sigmoid(alpha_AP + beta * ln(income_h / food_basket))
beta is fitted on the 5 Planning Areas, and alpha_AP is calibrated so that the
population-weighted mean of p_h in each Planning Area equals the survey's
moderate + severe rate exactly.
"""
import json
from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy.optimize import brentq, least_squares

from src.paths import DATA


def sigmoid(z):
    return 1.0 / (1.0 + np.exp(-z))


def estimate_food_insecurity(hexes, fi, basket, beta=None):
    """Return (p_h, beta): estimated share of residents in moderate/severe food insecurity."""
    ap = hexes.planning_area
    pop = hexes.population_2022
    income = hexes.income_pc_2022.fillna(hexes.groupby("planning_area").income_pc_2022.transform("median"))
    r = np.log(income / basket)
    target = (fi.set_index("planning_area")[["moderate", "severe"]].sum(axis=1) / 100)

    def ap_mean(p):
        return (p * pop).groupby(ap).sum() / pop.groupby(ap).sum()

    if beta is None:  # one intercept and one slope for the whole city, fitted on the 5 APs
        fit = least_squares(lambda q: ap_mean(sigmoid(q[0] + q[1] * r)) - target, [-1.5, -1.0])
        beta = fit.x[1]
    alpha = {}
    for k, t in target.items():  # calibrate each AP so it matches the survey exactly
        m = (ap == k).to_numpy()
        alpha[k] = brentq(lambda a: np.average(sigmoid(a + beta * r[m]), weights=pop[m]) - t, -30, 30)
    return sigmoid(ap.map(alpha) + beta * r).to_numpy(), beta


@dataclass
class Instance:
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

    @property
    def n(self):
        return len(self.sites)

    def value(self, x):
        """Weighted people newly served by the open sites x (0/1 vector)."""
        return float(self.W[(self.S & np.asarray(x, bool)).any(1)].sum())

    def objective(self, x, lam):
        return self.value(x) - lam * int(np.sum(x))


def build_instance(tier="small", T=30, beta=None):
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
    return Instance(tier, T, sites, S, W, pop_c, beta, reach, weight, hexes, served_now)
