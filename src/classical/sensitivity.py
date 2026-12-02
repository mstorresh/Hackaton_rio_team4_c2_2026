"""How stable is the chosen plan? Exact optimum under the access cutoff T, the income slope and survey error.

The default plan (results/network/reference_optima.csv, variant cutoff30_income) rests on three
inputs that are uncertain. For each, this re-solves the small and medium tiers exactly (every
C(N, p) set, true objective F(S) = sum_i w_i max_{j in S} G_ij) and records the winner:

    T       access cutoff in minutes, T in T_LIST (default 30); weights unchanged
    beta    income slope of the food-insecurity estimate (src.core.build.estimate_food_insecurity),
            each Planning Area re-calibrated to its survey rate; beta = 0 is the even-share variant
    survey  each Planning Area's moderate + severe rate shifted by U(-NOISE_PTS, +NOISE_PTS) points
            (about the survey's own margin, ~400 households per area), slope refitted; DRAWS draws

Every plan is also given its exact delivery route from CEASA-RJ (src.core.routes.route_km).

    study = Sensitivity.from_data()
    study.sweep_T(), study.sweep_beta(), study.sweep_survey()

Usage (from the repository root):  python -m src.classical.sensitivity
Writes results/classical/sensitivity_T.csv, sensitivity_beta.csv, sensitivity_survey.csv,
sensitivity_params.json and figures/classical/sensitivity.png. Needs data/ (see data/read-data.md).
"""
import json
from argparse import Namespace
from dataclasses import dataclass, field
from itertools import combinations

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from src.core import build
from src.core.instance import DEFAULT_VARIANT, optimum_sites
from src.core.maps import INK, INK_2, SITE_COLOURS
from src.core.paths import FIGURES, RESULTS
from src.core.routes import route_km

TIERS = ("small", "medium")
T_LIST = (20, 25, 30, 35, 40, 45)
BETA_LIST = (0.0, -0.5, -1.0, None, -2.0, -3.0)  # None = the fitted default
NOISE_PTS = 3.5
DRAWS = 500
SEED = 0


class TierSets:
    """Sites, p, distances and the coverage of every C(N, p) set of one tier at one cutoff T."""

    def __init__(self, data, name, T):
        sites, p = data["tiers"][name]["candidate_sites"], data["tiers"][name]["p"]
        n = len(sites)
        args = Namespace(access="cutoff", T=T, tau=20.0)
        arr = build.build_tier(data, sites, np.zeros(len(data["hexes"])), None, None, args)
        self.name, self.sites, self.p, self.n, self.d = name, sites, p, n, arr["d"]
        self.sets = np.array(list(combinations(range(n), p)), dtype=np.int16)
        G = arr["G"] > 0                                   # cutoff access: gains are 0 or 1
        self.cover = np.empty((len(self.sets), G.shape[0]), dtype=np.float32)
        for a in range(0, len(self.sets), 1000):           # cover[s, i] = 1 if set s newly reaches hexagon i
            self.cover[a:a + 1000] = G[:, self.sets[a:a + 1000]].any(axis=2).T

    def scores(self, w):
        """F of every set under the hexagon weights w."""
        return self.cover @ w.astype(np.float32)

    def label(self, k):
        return "+".join(self.sites[j] for j in self.sets[k])

    def index(self, names):
        """Row of the set made of the sites `names`."""
        idx = sorted(self.sites.index(s) for s in names)
        return int(np.flatnonzero((self.sets == idx).all(axis=1))[0])

    def km(self, k):
        """Exact delivery route of set k (route_km reads only .d)."""
        return float(route_km(self, self.sets[[k]])[0])

    def default_index(self):
        """Row of the default plan S* of this tier."""
        return self.index(optimum_sites(self.name, DEFAULT_VARIANT))


@dataclass
class Sensitivity:
    """Re-solve the tiers exactly when T, the income slope or the survey rates change."""
    data: dict                                     # src.core.build.load_data()
    tiers: dict = field(init=False, repr=False)    # name -> TierSets at T = 30

    def __post_init__(self):
        self.w0, self.beta0 = self.weights()
        self.tiers = {name: TierSets(self.data, name, 30) for name in TIERS}

    @classmethod
    def from_data(cls):
        return cls(build.load_data())

    def weights(self, fi=None, beta=None):
        """Hexagon weights (food-insecure residents) and the income slope used."""
        rates = (self.data["fi"] if fi is None else fi).reset_index()
        p_h, b = build.estimate_food_insecurity(self.data["hexes"], rates, self.data["basket"], beta)
        return self.data["hexes"].population_2022.to_numpy() * p_h, b

    @staticmethod
    def perturbed(fi, rng):
        """Shift each area's moderate + severe total by U(-NOISE_PTS, NOISE_PTS) points, keeping the split."""
        tot = fi.moderate + fi.severe
        new = np.clip(tot + rng.uniform(-NOISE_PTS, NOISE_PTS, len(tot)), 0.5, 99)
        out = fi.copy()
        out["moderate"], out["severe"] = fi.moderate * new / tot, fi.severe * new / tot
        return out

    def sweep_T(self):
        """Optimum, runner-up and the default plan's ratio for every access cutoff T."""
        rows = []
        for name in TIERS:
            star = optimum_sites(name, DEFAULT_VARIANT)
            for T in T_LIST:
                t = TierSets(self.data, name, T)
                F = t.scores(self.w0)
                o = np.argsort(-F)
                rows.append(dict(tier=name, T_min=T, opt=t.label(o[0]), F_opt=F[o[0]], second=t.label(o[1]),
                                 gap_to_second_pct=100 * (F[o[0]] - F[o[1]]) / F[o[0]],
                                 default_opt=" + ".join(star), default_ratio=F[t.index(star)] / F[o[0]],
                                 route_km=t.km(o[0])))
        return pd.DataFrame(rows)

    def sweep_beta(self):
        """Optimum and the default plan's ratio for every income slope in BETA_LIST."""
        rows = []
        for b in BETA_LIST:
            w, beta = self.weights(beta=b)
            for name, t in self.tiers.items():
                F = t.scores(w)
                k, star = int(F.argmax()), t.default_index()
                rows.append(dict(tier=name, beta=beta, fitted=b is None, opt=t.label(k), F_opt=F[k],
                                 default_ratio=F[star] / F[k], route_km=t.km(k)))
        return pd.DataFrame(rows)

    def sweep_survey(self):
        """Winners over DRAWS random shifts of the survey rates; also the spread of the refitted slope."""
        rng = np.random.default_rng(SEED)
        wins = {name: {} for name in self.tiers}
        wins_free = {name: {} for name in self.tiers}       # draws where the slope fit is not pinned at its bound
        ratios = {name: [] for name in self.tiers}
        betas = []
        for _ in range(DRAWS):
            w, beta = self.weights(fi=self.perturbed(self.data["fi"], rng))
            betas.append(beta)
            pinned = np.isclose(beta, build.BETA_BOUNDS[0]) or np.isclose(beta, build.BETA_BOUNDS[1])
            for name, t in self.tiers.items():
                F = t.scores(w)
                k = int(F.argmax())
                wins[name][k] = wins[name].get(k, 0) + 1
                if not pinned:
                    wins_free[name][k] = wins_free[name].get(k, 0) + 1
                ratios[name].append(F / F[k])                # every set's ratio in this draw
        rows = []
        betas = np.array(betas)
        n_free = int(sum(wins_free[next(iter(self.tiers))].values()))
        for name, t in self.tiers.items():
            R = np.array(ratios[name])
            star = t.default_index()
            for k, c in sorted(wins[name].items(), key=lambda kv: -kv[1]):
                cf = wins_free[name].get(k, 0)
                rows.append(dict(tier=name, plan=t.label(k), wins=c, share=c / DRAWS, wins_free_fit=cf,
                                 share_free_fit=cf / n_free, is_default=k == star,
                                 mean_ratio=R[:, k].mean(), worst_ratio=R[:, k].min(), route_km=t.km(k)))
        stats = dict(slope_median=float(np.median(betas)), slope_p05=float(np.percentile(betas, 5)),
                     slope_p95=float(np.percentile(betas, 95)),
                     slope_at_bound=int(DRAWS - n_free), draws_free_fit=n_free)
        return pd.DataFrame(rows), stats

    def params(self, stats):
        """Every setting of the study, written next to its results."""
        return dict(variant=DEFAULT_VARIANT, tiers=TIERS, T_list=T_LIST,
                    beta_list=[b for b in BETA_LIST if b is not None], fitted_beta=self.beta0,
                    beta_bounds_fallback=build.BETA_BOUNDS, noise_pts=NOISE_PTS,
                    noise="uniform shift of each Planning Area's moderate + severe rate, split kept",
                    draws=DRAWS, seed=SEED, survey_slope=stats, detour_factor=build.DETOUR)

    @staticmethod
    def plot(dT, dS, path):
        """Left: medium-tier winners under survey error. Right: medium-tier optimum by cutoff T."""
        fig, axes = plt.subplots(1, 2, figsize=(12, 4.2), gridspec_kw=dict(width_ratios=[1.1, 1]))
        ax = axes[0]
        med = dS[dS.tier == "medium"].sort_values("share_free_fit", ascending=False).head(6).iloc[::-1]
        n_free = int(round(med.wins_free_fit.sum() / med.share_free_fit.sum())) if med.share_free_fit.sum() else 0
        cols = [SITE_COLOURS[0] if d else "#b8b8b8" for d in med.is_default]
        ax.barh(range(len(med)), 100 * med.share_free_fit, color=cols)
        ax.scatter(100 * med.share, range(len(med)), marker="|", s=160, color=INK, zorder=3,
                   label="all draws, incl. those with the slope at its bound")
        ax.set_yticks(range(len(med)), [f"{p}\n{km:.0f} km route" for p, km in zip(med.plan, med.route_km)],
                      fontsize=7.5)
        for y, s in enumerate(med.share_free_fit):
            ax.text(100 * s + 1, y + 0.28, f"{100 * s:.0f}%", va="center", fontsize=8, color=INK)
        ax.set_xlabel("share of survey-noise draws in which the plan is optimal (%)")
        ax.legend(fontsize=7, frameon=False, loc="lower right")
        ax.set_title(f"Medium tier: winner under ±{NOISE_PTS} pts survey error\n"
                     f"({n_free} of {DRAWS} draws with a free slope fit)", fontsize=9.5, color=INK, loc="left")
        ax.spines[["top", "right"]].set_visible(False)
        ax = axes[1]
        ax.axis("off")
        m = dT[dT.tier == "medium"]
        cells = [[f"{r.T_min}", r.opt.replace("+", " + "), f"{r.gap_to_second_pct:.1f}%", f"{r.default_ratio:.3f}"]
                 for r in m.itertuples()]
        tab = ax.table(cellText=cells, colLabels=["T (min)", "optimum", "lead over 2nd", "S*(30) ratio"],
                       loc="center", cellLoc="left", colWidths=[0.12, 0.55, 0.17, 0.17])
        tab.auto_set_font_size(False)
        tab.set_fontsize(7.5)
        tab.scale(1, 1.5)
        for (r, _), c in tab.get_celld().items():
            c.set_edgecolor("#dddddd")
            if r and m.T_min.iloc[r - 1] == 30:
                c.set_facecolor("#eaf2fc")
        ax.set_title("Medium tier: optimum by access cutoff T", fontsize=9.5, color=INK, loc="left")
        fig.text(0.01, -0.02, "Exact enumeration of every set; F = food-insecure residents newly within T min "
                 "(cutoff30_income weights). Blue = the default plan.", fontsize=7.5, color=INK_2)
        fig.tight_layout()
        fig.savefig(path, dpi=160, bbox_inches="tight")
        plt.close(fig)


def main():
    study = Sensitivity.from_data()
    dT, dB = study.sweep_T(), study.sweep_beta()
    dS, stats = study.sweep_survey()
    out = RESULTS / "classical"
    for df, f in [(dT, "sensitivity_T.csv"), (dB, "sensitivity_beta.csv"), (dS, "sensitivity_survey.csv")]:
        df.round(4).to_csv(out / f, index=False)
    (out / "sensitivity_params.json").write_text(json.dumps(study.params(stats), indent=1))
    (FIGURES / "classical").mkdir(parents=True, exist_ok=True)
    study.plot(dT, dS, FIGURES / "classical" / "sensitivity.png")
    pd.set_option("display.width", 200)
    print(dT.round(3).to_string(index=False), "\n")
    print(dB.round(3).to_string(index=False), "\n")
    print(dS.round(3).to_string(index=False), "\n")
    print(stats)


if __name__ == "__main__":
    main()
