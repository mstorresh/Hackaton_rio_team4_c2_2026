"""Three summary figures for the pitch, drawn from committed results only (no quantum runs).

    scaling_overview.png  left: probability of sampling the optimum vs N for depth-3 QAOA with transferred
                          angles (scaling_<variant>.csv) and with re-optimised angles (n12, n16, n20
                          qaoa_x_gibbs_reopt.json), against a random valid set. Right: shots until BF-DCQO
                          has the exact optimum in hand (small, medium, n22 bfdcqo.json) and the shots of the
                          whole all-47 decomposition (decompose*.json), with the qubits each needed.
    hardware.png          CX per circuit compiled for all-to-all and for IBM heavy-hex
                          (hardware_resources.csv), log scale, with the CX count at which a run is error-free
                          about 37 % of the time at 0.1 % CX error.
    greedy_fails.png      F / F(S*) on all 47 CRAS at p = 7-8, where greedy misses: greedy, simulated
                          annealing (mean and best of 100 runs), and the decomposition with BF-DCQO
                          (4 kept per area, and kept by area size).

Colours follow the entity in every figure: XY-mixer QAOA blue, penalty QAOA orange (as in figures.py),
BF-DCQO aqua (reference palette slots 1-3, validated all-pairs); classical baselines in neutral greys.
Orange and aqua sit below 3:1 contrast on white, so every series is also direct-labelled and has its
own marker shape; the numbers are in the tables of src/quantum/README.md.

Usage (from the repository root):
    python -m src.quantum.pitch_figures

Writes figures/quantum/scaling_overview.png, hardware.png and greedy_fails.png.
"""
import json
from math import comb

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from src.model.instance import DEFAULT_VARIANT
from src.paths import FIGURES, RESULTS

V = DEFAULT_VARIANT
Q = RESULTS / "quantum"
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"           # reference palette slots 1-3
GREY_DARK, GREY_MID, GREY_LIGHT = "#4a4a4a", "#8c8c8c", "#c4c4c4"
INK, INK2 = "#1f1f1f", "#6b6b6b"
plt.rcParams.update({"font.size": 10, "axes.titlesize": 11, "axes.titleweight": "bold"})


def style_axes(ax, grid="y"):
    for side in ["top", "right"]:
        ax.spines[side].set_visible(False)
    for side in ["left", "bottom"]:
        ax.spines[side].set_color(INK2)
    ax.tick_params(colors=INK2, labelcolor=INK)
    ax.grid(axis=grid, color="#e6e6e6", linewidth=0.8)
    ax.set_axisbelow(True)


def label_end(ax, x, y, text, color_marker, dy=0):
    """Direct label in text ink next to the last point of a series."""
    ax.annotate(text, (x, y), xytext=(6, dy), textcoords="offset points", va="center", fontsize=9, color=INK)


def scaling_overview():
    sc = pd.read_csv(Q / f"scaling_{V}.csv")
    s = sc[sc.depth == 3]
    fig, (a, b) = plt.subplots(1, 2, figsize=(13, 4.8), gridspec_kw=dict(width_ratios=[1.35, 1]))

    xy, x = s[s.mixer == "xy"], s[s.mixer == "x"]
    a.plot(xy.n, xy.p_opt, color=BLUE, marker="o", lw=2, ms=7, mec="white", mew=1.5)
    a.plot(x.n, x.p_opt, color=ORANGE, marker="s", lw=2, ms=7, mec="white", mew=1.5)
    re = {n: json.loads((Q / f"n{n}" / V / "qaoa_x_gibbs_reopt.json").read_text())["depths"][2]["p_opt"]
          for n in (12, 16, 20)}
    a.plot(list(re), list(re.values()), ls="none", marker="s", ms=9, mfc="white", mec=ORANGE, mew=2.2)
    ns = np.arange(6, 23)
    a.plot(ns, [1 / comb(int(n), 3) for n in ns], color=GREY_MID, ls="--", lw=1.5)
    a.set_yscale("log")
    a.set_ylim(3e-7, 1)
    label_end(a, 22, xy.p_opt.iloc[-1], "XY-mixer QAOA, transferred angles", BLUE, dy=8)
    label_end(a, 22, x.p_opt.iloc[-1], "penalty QAOA, transferred", ORANGE, dy=-6)
    a.annotate("penalty QAOA,\nre-optimised angles", (20, re[20]), xytext=(-8, 26), textcoords="offset points",
               ha="right", fontsize=9, color=INK, arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8))
    label_end(a, 22, 1 / comb(22, 3), "random valid set", GREY_MID, dy=-2)
    a.annotate("transferred angles collapse\nat N = 20 (6×10⁻⁷)", (20, x[x.n == 20].p_opt.iloc[0]),
               xytext=(-40, 0), textcoords="offset points", ha="right", va="center", fontsize=8.5, color=INK2,
               arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8))
    from matplotlib.lines import Line2D
    a.legend(handles=[Line2D([], [], color=BLUE, marker="o", lw=2, mec="white", label="XY-mixer QAOA, transferred"),
                      Line2D([], [], color=ORANGE, marker="s", lw=2, mec="white", label="penalty QAOA, transferred"),
                      Line2D([], [], ls="none", marker="s", ms=8, mfc="white", mec=ORANGE, mew=2,
                             label="penalty QAOA, re-optimised"),
                      Line2D([], [], color=GREY_MID, ls="--", lw=1.5, label="random valid set")],
             loc="lower left", bbox_to_anchor=(0, 0.16), frameon=False, fontsize=8.5)
    a.set_xlim(5.5, 28.5)
    a.set_xticks(range(6, 23, 2))
    a.set_xlabel("candidate sites N (open p = 3)", color=INK)
    a.set_ylabel("probability of sampling the optimum", color=INK)
    a.set_title("QAOA, depth 3: re-optimising the angles rescues the penalty version", loc="left")
    style_axes(a)

    pts = []
    for tier, lab in (("small", "N = 10, p = 3"), ("medium", "N = 20, p = 4"), ("n22", "N = 22, p = 3")):
        r = json.loads((Q / tier / V / "bfdcqo.json").read_text())
        pts.append((r["n"], r["shots_until_opt_seen"], f"{lab}\n{r['n']} qubits"))
    dec = [("cutoff30_income", "decompose.json", "p = 4"),
           ("cutoff30_insecure", "decompose_p7_kauto.json", "p = 7"),
           ("cutoff30_insecure", "decompose_p8_kauto.json", "p = 8"),
           ("cutoff30_plan", "decompose_p8_kauto.json", "p = 8")]
    dshots = []
    for var, f, lab in dec:
        r = json.loads((Q / "all47" / var / f).read_text())
        assert r["bfdcqo"]["is_optimum"]
        dshots.append(r["bfdcqo"]["shots_total"])
    xs, ys, labs = zip(*pts)
    b.plot(xs, ys, color=AQUA, marker="D", lw=2, ms=8, mec="white", mew=1.5)
    offsets = {10: (0, 12, "center"), 20: (8, -22, "left"), 22: (-4, 14, "center")}
    for xx, yy, lab in pts:
        dx, dy, ha = offsets[xx]
        b.annotate(lab, (xx, yy), xytext=(dx, dy), textcoords="offset points", ha=ha, fontsize=8.5, color=INK)
    b.plot([47] * len(dshots), dshots, ls="none", marker="D", ms=9, mfc="white", mec=AQUA, mew=2.2)
    b.annotate(f"all 47 CRAS, decomposed:\n≤ 20 qubits at a time,\n4 instances (p = 4, 7, 8, 8),\n"
               f"{min(dshots):,}–{max(dshots):,} shots in all", (47, min(dshots)), xytext=(-12, -42),
               textcoords="offset points", ha="right", fontsize=8.5, color=INK)
    b.set_yscale("log")
    b.set_ylim(500, 1e5)
    b.set_xlim(5, 52)
    b.set_xticks([10, 20, 30, 40, 47])
    b.legend(handles=[Line2D([], [], color=AQUA, marker="D", lw=2, mec="white", label="BF-DCQO, one circuit"),
                      Line2D([], [], ls="none", marker="D", ms=8, mfc="white", mec=AQUA, mew=2,
                             label="decomposition, all stages")],
             loc="lower right", frameon=False, fontsize=8.5)
    b.set_xlabel("candidate sites N", color=INK)
    b.set_ylabel("shots until the exact optimum is in hand", color=INK)
    b.set_title("BF-DCQO: the optimum every time, no optimiser", loc="left")
    style_axes(b)
    fig.text(0.01, 0.01, "Filled: one circuit on N qubits (shots until the optimum is first sampled). "
             "Hollow: the whole two-stage decomposition. Exact statevector simulation; all answers graded against "
             "the exact optimum.", fontsize=8, color=INK2)
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    return fig


def hardware():
    d = pd.read_csv(Q / "hardware_resources.csv")
    rows = [("qaoa_xy depth 1", "medium", "XY-mixer QAOA, depth 1 (20 q)"),
            ("qaoa_xy depth 4", "medium", "XY-mixer QAOA, depth 4 (20 q)"),
            ("qaoa_x depth 1", "medium", "penalty QAOA, depth 1 (20 q)"),
            ("qaoa_x depth 4", "medium", "penalty QAOA, depth 4 (20 q)"),
            ("bfdcqo_route round", "medium route", "BF-DCQO round, route (16 q)"),
            ("bfdcqo round", "medium", "BF-DCQO round, sites (20 q)")]
    fig, ax = plt.subplots(figsize=(10, 4.6))
    y = np.arange(len(rows))[::-1]
    h = 0.36
    for yy, (circ, inst, lab) in zip(y, rows):
        a2a = d[(d.target == "all_to_all") & (d.circuit == circ) & (d.instance == inst)].iloc[0]
        hh = d[(d.target == "heavy_hex") & (d.circuit == circ) & (d.instance == inst)].iloc[0]
        ax.barh(yy + h / 2 + 0.01, a2a.cx, height=h, color=GREY_LIGHT, edgecolor="white", linewidth=1)
        ax.barh(yy - h / 2 - 0.01, hh.cx, height=h, color=GREY_DARK, edgecolor="white", linewidth=1)
        ax.annotate(f"{a2a.cx:,}", (a2a.cx, yy + h / 2), xytext=(4, 0), textcoords="offset points",
                    va="center", fontsize=8.5, color=INK2,
                    bbox=dict(fc="white", ec="none", pad=0.6))
        ax.annotate(f"{hh.cx:,}  (×{hh.swap_overhead:.1f})", (hh.cx, yy - h / 2), xytext=(4, 0),
                    textcoords="offset points", va="center", fontsize=8.5, color=INK,
                    bbox=dict(fc="white", ec="none", pad=0.6))
    ax.set_yticks(y)
    ax.set_yticklabels([r[2] for r in rows], color=INK)
    ax.set_xscale("log")
    ax.set_xlim(20, 30000)
    budget = 1000
    ax.axvline(budget, color=INK2, lw=1.2, ls="--", zorder=0)
    ax.set_ylim(-0.6, len(rows) + 0.15)
    ax.annotate("1,000 CX: at 0.1 % error per CX,\nonly ~37 % of runs are error-free", (budget, len(rows) - 0.35),
                xytext=(6, 0), textcoords="offset points", fontsize=8.5, color=INK, va="center")
    ax.set_xlabel("two-qubit gates (CX) per circuit, log scale", color=INK)
    ax.set_title("Hardware cost: XY-QAOA is near-term; a BF-DCQO round is not", loc="left", pad=30)
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(color=GREY_LIGHT, label="all-to-all (ions, atoms): no routing"),
                       Patch(color=GREY_DARK, label="IBM heavy-hex: SWAPs added (× = overhead)")],
              loc="lower left", bbox_to_anchor=(0, 1.0), ncol=2, frameon=False, fontsize=9)
    style_axes(ax, grid="x")
    fig.text(0.01, 0.01, "Compiled with Qiskit, optimization level 3, basis CX/RZ/SX/X. XY-QAOA excludes its "
             "Dicke start state (~380 CX on 20 qubits, compiled in the Ket version).", fontsize=8, color=INK2)
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    return fig


def greedy_fails():
    cases = [("cutoff30_insecure", 7, "insecure weights, p = 7"),
             ("cutoff30_insecure", 8, "insecure weights, p = 8"),
             ("cutoff30_plan", 8, "plan weights, p = 8")]
    fig, ax = plt.subplots(figsize=(10, 4.2))
    y = np.arange(len(cases))[::-1]
    for yy, (var, p, lab) in zip(y, cases):
        k4 = json.loads((Q / "all47" / var / f"decompose_p{p}.json").read_text())
        ka = json.loads((Q / "all47" / var / f"decompose_p{p}_kauto.json").read_text())
        sa = ka["simulated_annealing"]
        # (value, vertical offset within the row, style): the two decomposition variants are dodged
        # so that equal values (e.g. greedy = 4-kept decomposition on plan p = 8) never hide each other
        pts = [(sa["mean_ratio"], 0.0, dict(marker="v", color=GREY_LIGHT, mec=GREY_MID)),
               (ka["greedy"]["ratio"], 0.0, dict(marker="s", color=GREY_DARK, mec=GREY_DARK)),
               (k4["bfdcqo"]["ratio"], -0.2, dict(marker="D", color="white", mec=AQUA, mew=2.2)),
               (ka["bfdcqo"]["ratio"], 0.2, dict(marker="D", color=AQUA, mec="white"))]
        ax.plot([min(v for v, _, _ in pts), 1], [yy, yy], color="#e6e6e6", lw=2, zorder=1)
        for v, dy, st in pts:
            ax.plot(v, yy + dy, ls="none", ms=10, zorder=3, **st)
        if abs(k4["bfdcqo"]["ratio"] - ka["greedy"]["ratio"]) < 1e-9:
            ax.annotate("4 kept per area: same plan as greedy", (k4["bfdcqo"]["ratio"], yy - 0.2),
                        xytext=(-10, -2), textcoords="offset points", ha="right", va="center", fontsize=8.5,
                        color=INK2)
    ax.axvline(1.0, color=INK2, lw=1, ls=":")
    ax.set_yticks(y)
    ax.set_yticklabels([c[2] for c in cases], color=INK)
    ax.set_ylim(-0.6, len(cases) - 0.4)
    ax.set_xlim(0.925, 1.004)
    ax.set_xlabel("coverage of the plan / exact optimum (ILP)", color=INK)
    ax.set_title("All 47 CRAS where greedy fails: the decomposition returns the optimum (seed 0 shown)", loc="left")
    from matplotlib.lines import Line2D
    ax.legend(handles=[Line2D([], [], ls="none", marker="v", ms=9, color=GREY_LIGHT, mec=GREY_MID,
                              label="simulated annealing, 20 sweeps (mean of 100 runs)"),
                       Line2D([], [], ls="none", marker="s", ms=9, color=GREY_DARK, label="greedy"),
                       Line2D([], [], ls="none", marker="D", ms=9, mfc="white", mec=AQUA, mew=2.2,
                              label="decomposition + BF-DCQO, 4 kept per area"),
                       Line2D([], [], ls="none", marker="D", ms=9, color=AQUA, mec="white",
                              label="decomposition + BF-DCQO, kept by area size")],
              loc="upper left", bbox_to_anchor=(0, -0.2), ncol=2, frameon=False, fontsize=9)
    style_axes(ax, grid="x")
    fig.text(0.01, 0.01, "Decomposition (kept by area size): optimal in 5 of 5 seeds on each instance, at most 20 qubits.\n"
             "SA with 1,000 sweeps finds the optimum in 44-70 % of runs; the ILP solves each in 0.1-0.2 s.",
             fontsize=8, color=INK2)
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    return fig


def main():
    out = FIGURES / "quantum"
    out.mkdir(parents=True, exist_ok=True)
    for name, f in [("scaling_overview", scaling_overview), ("hardware", hardware), ("greedy_fails", greedy_fails)]:
        fig = f()
        fig.savefig(out / f"{name}.png", dpi=170, facecolor="white")
        plt.close(fig)
        print(f"-> {out / name}.png")


if __name__ == "__main__":
    main()
