"""Common result types, so classical and quantum answers sit in one table.

Every site-selection answer is scored with the true objective F(S) (src.core.instance.true_objective) and
compared with the tier's exact optimum; every route with the exact Held-Karp tour (src.core.routes).
"""
from dataclasses import asdict, dataclass

from src.core.instance import reference_optimum, true_objective


@dataclass(frozen=True)
class SiteSolution:
    """One method's answer to the site-selection problem: which CRAS to open."""
    method: str
    family: str                  # "classical" or "quantum"
    sites: tuple                 # facility ids of the open CRAS
    F: float                     # true objective: food-insecure residents newly within reach
    ratio: float                 # F / F(S*), the exact optimum of the tier
    seconds: float               # wall time of the method
    note: str = ""

    @classmethod
    def score(cls, method, family, inst, S, seconds, note=""):
        """Score the site indices S of instance inst with the true objective."""
        S = sorted(int(j) for j in S)
        F = true_objective(inst, S)
        return cls(method, family, tuple(inst.sites[j] for j in S), F, F / reference_optimum(inst)["F_opt"],
                   seconds, note)

    @property
    def is_optimal(self):
        return abs(self.ratio - 1) < 1e-9

    def as_row(self):
        return {**asdict(self), "sites": " + ".join(self.sites), "optimal": self.is_optimal}


@dataclass(frozen=True)
class RouteSolution:
    """One method's delivery route from CEASA-RJ through the open CRAS and back."""
    method: str
    family: str                  # "classical" or "quantum"
    stops: tuple                 # CEASA, the CRAS in visiting order, CEASA
    km: float                    # road estimate (detour factor x straight-line km)
    ratio: float                 # km / km of the exact tour (1 = optimal)
    seconds: float
    note: str = ""

    @property
    def is_optimal(self):
        return abs(self.ratio - 1) < 1e-9

    def as_row(self):
        return {**asdict(self), "stops": " -> ".join(self.stops), "optimal": self.is_optimal}
