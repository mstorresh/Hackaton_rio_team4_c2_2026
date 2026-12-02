"""Qiskit vs Ket: run time, gate counts and results of the two versions of every quantum method.

Usage (from the repository root, with Qiskit and Ket installed, Python >= 3.10):
    python -m src.quantum.analysis.qiskit_vs_ket                   # timing (~10 min) and side-by-side results
    python -m src.quantum.analysis.qiskit_vs_ket --no-timing       # side-by-side results; figure from the saved timing CSV
    python -m src.quantum.analysis.qiskit_vs_ket --max-n 20 --repeats 5

1. Timing. Both versions run on this machine with the same inputs as src.quantum.analysis.check:
   - per method, on the small and medium tiers: site QAOA (X and XY mixer, depth 3), BF-DCQO,
     route QAOA (X and swap mixer, depth 3) and route BF-DCQO on the tier's optimal route.
     Setup = building the method object (energy tables, circuit, gate counts); one simulation =
     one exact statevector run (QAOA: one set of angles; BF-DCQO: one bias-field round), median
     of --repeats runs after one untimed warm-up. Also the largest |P_Qiskit - P_Ket| and the
     CNOT counts of each version (Qiskit: transpiled cx; Ket: ket.qulib.gate_count).
   - site QAOA against the number of qubits: tiers n06, n08, ..., n<max-n>, depth 3.
2. Results. Every result JSON present in both results/quantum/<tier>/<variant>/ (Qiskit) and
   results/quantum/ket/<tier>/<variant>/ (Ket), with its key metric and answer side by side.

Writes results/quantum/qiskit_vs_ket/{timing.csv, scaling_time.csv, results_<variant>.csv,
environment.json} and figures/quantum/qiskit_vs_ket_time.png.
"""
import argparse
import json
import os
import platform
import time
from itertools import permutations

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import qiskit
import qiskit_aer
import scipy

import ket
from src.core.instance import DEFAULT_VARIANT, load, optimum_sites
from src.core.paths import FIGURES, RESULTS
from src.core.routes import tour_length
from src.quantum.ket import bfdcqo as ket_bfdcqo
from src.quantum.ket import qaoa as ket_qaoa
from src.quantum.ket import tsp_bfdcqo as ket_tsp_bfdcqo
from src.quantum.ket import tsp_qaoa as ket_tsp_qaoa
from src.quantum.qiskit import bfdcqo as qk_bfdcqo
from src.quantum.qiskit import qaoa as qk_qaoa
from src.quantum.qiskit import tsp_bfdcqo as qk_tsp_bfdcqo
from src.quantum.qiskit import tsp_qaoa as qk_tsp_qaoa

DEPTH = 3
ANGLES = np.array([0.31, 0.52, 0.17, 0.17, 0.29, 0.41])  # depth 3: gammas, betas
SDK = {"qiskit": dict(qaoa=qk_qaoa, bfdcqo=qk_bfdcqo, tsp_qaoa=qk_tsp_qaoa, tsp_bfdcqo=qk_tsp_bfdcqo),
       "ket": dict(qaoa=ket_qaoa, bfdcqo=ket_bfdcqo, tsp_qaoa=ket_tsp_qaoa, tsp_bfdcqo=ket_tsp_bfdcqo)}
OUT = RESULTS / "quantum" / "qiskit_vs_ket"

# reference palette, categorical slots 1-2 (validated pair, as in src/quantum/analysis/figures.py); markers and
# direct labels as secondary encoding, since the orange is below 3:1 contrast on white
STYLE = {"qiskit": dict(color="#257de0", marker="o", label="Qiskit (Aer statevector)"),
         "ket": dict(color="#f47230", marker="s", label="Ket (dense simulator)")}
INK, INK2 = "#1f1f1f", "#6b6b6b"


def route(inst, tier, variant):
    """Distance matrix of the tier's optimal route (depot + the stops of S*) and its longest tour."""
    sites = optimum_sites(tier, variant)
    nodes = [0] + [inst.sites.index(s) + 1 for s in sites]
    d = inst.d[np.ix_(nodes, nodes)]
    longest = max(tour_length(d, [0, *(i + 1 for i in p), 0]) for p in permutations(range(len(sites))))
    return d, longest, list(sites)


def cases(tier, variant):
    """(method, qubits, make(modules) -> object, run(object) -> (P, gates)) for one tier."""
    inst = load(tier, variant)
    d, longest, sites = route(inst, tier, variant)
    N = len(sites) ** 2
    bias = np.round(np.linspace(-0.6, 0.8, inst.n) * (np.arange(inst.n) % 3 != 0), 3)
    rbias = np.round(np.linspace(-0.5, 0.7, N) * (np.arange(N) % 2 == 0), 3)

    def qaoa_run(o):
        return o.probabilities(ANGLES), o.counts

    def round_run(b):
        def run(o):
            P, _, gates = o.run_round(b)
            return P, gates
        return run

    return [
        ("site QAOA, X mixer", inst.n, lambda m: m["qaoa"].QAOA(inst, "x", depth=DEPTH), qaoa_run),
        ("site QAOA, XY mixer", inst.n, lambda m: m["qaoa"].QAOA(inst, "xy", depth=DEPTH), qaoa_run),
        ("site BF-DCQO", inst.n, lambda m: m["bfdcqo"].BFDCQO(inst, None, 0.25, 3), round_run(bias)),
        ("route QAOA, X mixer", N, lambda m: m["tsp_qaoa"].TSPQAOA(d, DEPTH, longest, 5.0, "x"), qaoa_run),
        ("route QAOA, swap mixer", N, lambda m: m["tsp_qaoa"].TSPQAOA(d, DEPTH, longest, 5.0, "perm"), qaoa_run),
        ("route BF-DCQO", N, lambda m: m["tsp_bfdcqo"].TSPBFDCQO(d, 0.5 * longest, 0.25, 3, sites),
         round_run(rbias)),
    ]


def clock(make, run, repeats):
    """Setup time, median time of one simulation (after an untimed warm-up), last output."""
    t0 = time.perf_counter()
    obj = make()
    setup = time.perf_counter() - t0
    out = run(obj)
    times = []
    for _ in range(repeats):
        t0 = time.perf_counter()
        out = run(obj)
        times.append(time.perf_counter() - t0)
    return setup, float(np.median(times)), out


def time_methods(variant, repeats):
    rows = []
    for tier in ["small", "medium"]:
        for method, qubits, make, run in cases(tier, variant):
            res = {sdk: clock(lambda: make(mods), run, repeats) for sdk, mods in SDK.items()}
            (sq, tq, (Pq, gq)), (sk, tk, (Pk, gk)) = res["qiskit"], res["ket"]
            rows.append(dict(tier=tier, method=method, qubits=qubits,
                             setup_s_qiskit=sq, setup_s_ket=sk, sim_s_qiskit=tq, sim_s_ket=tk,
                             ket_over_qiskit=tk / tq, max_abs_diff_P=float(np.abs(Pq - Pk).max()),
                             cx_qiskit=gq["cx"], cx_ket=gk["cx"], cx_ket_initial_state=gk.get("initial_state_cx", 0),
                             depth_qiskit=gq.get("depth"), cnot_depth_ket=gk.get("cnot_depth")))
            r = rows[-1]
            print(f"[{tier:6s} {method:24s} {qubits:2d} q] sim {tq:7.3f} s Qiskit, {tk:7.3f} s Ket "
                  f"({tk / tq:5.1f}x); |dP| {r['max_abs_diff_P']:.1e}; CNOT {r['cx_qiskit']} vs {r['cx_ket']}"
                  f" (+{r['cx_ket_initial_state']} initial state)")
    return pd.DataFrame(rows)


def time_scaling(variant, repeats, min_n, max_n):
    rows = []
    for n in range(min_n, max_n + 1, 2):
        inst = load(f"n{n:02d}", variant)
        for mixer in ["x", "xy"]:
            res = {sdk: clock(lambda: mods["qaoa"].QAOA(inst, mixer, depth=DEPTH),
                              lambda o: o.probabilities(ANGLES), repeats) for sdk, mods in SDK.items()}
            for sdk, (setup, sim, P) in res.items():
                rows.append(dict(n=n, p=inst.p, mixer=mixer, sdk=sdk, setup_s=setup, sim_s=sim,
                                 max_abs_diff_P=float(np.abs(res["qiskit"][2] - res["ket"][2]).max())))
            print(f"[n = {n:2d}, {mixer:2s}] sim {res['qiskit'][1]:7.3f} s Qiskit, {res['ket'][1]:7.3f} s Ket; "
                  f"|dP| {rows[-1]['max_abs_diff_P']:.1e}")
    return pd.DataFrame(rows)


def style_axes(ax):
    for side in ["top", "right"]:
        ax.spines[side].set_visible(False)
    for side in ["left", "bottom"]:
        ax.spines[side].set_color(INK2)
    ax.tick_params(colors=INK2, labelcolor=INK)
    ax.grid(axis="y", color="#e6e6e6", linewidth=0.8)
    ax.set_axisbelow(True)


def plot_scaling(df, path):
    titles = {"x": "Penalty QAOA (X mixer): all $2^N$ states",
              "xy": "XY-mixer QAOA: only C(N, p) states non-zero"}
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
    for ax, mixer in zip(axes, ["x", "xy"]):
        for sdk, st in STYLE.items():
            s = df[(df.mixer == mixer) & (df.sdk == sdk)].sort_values("n")
            ax.plot(s.n, s.sim_s, color=st["color"], marker=st["marker"], markersize=8, linewidth=2,
                    markeredgecolor="white", markeredgewidth=1.5, label=st["label"])
            ax.annotate(f"{sdk.capitalize()} {s.sim_s.iloc[-1]:.2g} s", (s.n.iloc[-1], s.sim_s.iloc[-1]),
                        xytext=(8, 0), textcoords="offset points", va="center", color=INK, fontsize=9)
        ax.set_yscale("log")
        ax.set_title(titles[mixer], color=INK, fontsize=11, loc="left")
        ax.set_xlabel("qubits N (candidate sites)", color=INK)
        ax.set_xticks(sorted(df.n.unique()))
        ax.set_xlim(df.n.min() - 1, df.n.max() + 4)
        style_axes(ax)
    axes[0].set_ylabel(f"seconds per exact simulation\n(depth-{DEPTH} QAOA, median)", color=INK)
    axes[0].legend(frameon=False, loc="upper left", labelcolor=INK)
    fig.suptitle("Same circuit, same output distribution: time per simulation, Qiskit vs Ket",
                 color=INK, fontsize=12, x=0.01, ha="left")
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def answer(run, last):
    """Short text of a run's answer, comparable between the two versions."""
    if "round_results" in run:
        a = run["answer"]
        what = ("-".join(a["route"]) + f" ({a['km']:.1f} km)") if "route" in a else \
            ("+".join(sorted(a["sites"])) + (f" (F {a['F']:,.0f})" if a.get("F") else ""))
        return f"{what}, seen in round {a['found_in_round']}, stop round {a['stop_round']}"
    if "best_shot_route" in last:
        return "-".join(last["best_shot_route"]) + f" ({last['best_shot_km']:.1f} km)"
    return "+".join(sorted(last["best_set"])) + f" ({last['best_ratio']:.3f} F*)"


def summary(a, b):
    """Key metric of the Qiskit run a and the Ket run b, side by side."""
    if "qaoa" in a and "hv_share" in a["qaoa"]:
        qa, qb = a["qaoa"], b["qaoa"]
        front = len(a["front"])
        return dict(method="multi-objective QAOA (transferred angles)", steps=f"{a['weights']} weights",
                    metric="hypervolume share", qiskit=qa["hv_share"], ket=qb["hv_share"],
                    max_abs_diff=abs(qa["hv_share"] - qb["hv_share"]),
                    answer_qiskit=f"{len(qa['front_points_found'])}/{front} front points, "
                                  f"{len(qa['nondominated'])} non-dominated sets",
                    answer_ket=f"{len(qb['front_points_found'])}/{front} front points, "
                               f"{len(qb['nondominated'])} non-dominated sets")
    key = "round_results" if "round_results" in a else "depths"
    sa, sb = a[key], b[key]
    if key == "round_results":
        method = (("route " if "stops" in a else "site ") + ("BF-DCQO" if a["cd"] else "BF-DCQO without CD")
                  + (" with 3-body terms" if a.get("three_body") else ""))
        steps = f"{len(sa)} vs {len(sb)} rounds"
    else:
        kind = "transferred angles" if a.get("angles_from") and not a.get("refine") else "COBYLA angles"
        mixer = {"x": "X", "xy": "XY", "perm": "swap"}[a["mixer"]]
        method = f"{'route' if 'stops' in a else 'site'} QAOA, {mixer} mixer ({kind})"
        steps = f"depths 1-{len(sa)}"
    diffs = [abs(r["p_opt"] - s["p_opt"]) for r, s in zip(sa, sb)]
    return dict(method=method, steps=steps, metric="P(opt), last " + ("round" if key == "round_results" else "depth"),
                qiskit=sa[-1]["p_opt"], ket=sb[-1]["p_opt"], max_abs_diff=max(diffs),
                answer_qiskit=answer(a, sa[-1]), answer_ket=answer(b, sb[-1]))


def angles_source(run):
    """The result file a run took its angles from (transferred or as COBYLA start), from 'results/' on."""
    src = str(run.get("angles_from") or "").replace("\\", "/")
    return src[src.find("results/"):] if "results/" in src else src


def compare_results(variant):
    rows = []
    for tier in ["small", "medium"]:
        kdir, qdir = RESULTS / "quantum" / "ket" / tier / variant, RESULTS / "quantum" / tier / variant
        for kf in sorted(kdir.glob("*.json")):
            if (qdir / kf.name).exists():
                a, b = json.loads((qdir / kf.name).read_text()), json.loads(kf.read_text())
                rows.append(dict(tier=tier, run=kf.stem, **summary(a, b),
                                 angles_qiskit=angles_source(a), angles_ket=angles_source(b)))
    df = pd.DataFrame(rows)
    df["same_answer"] = df.answer_qiskit == df.answer_ket
    return df


def environment(args):
    return dict(python=platform.python_version(), platform=platform.platform(), processor=platform.processor(),
                cpu_count=os.cpu_count(), qiskit=qiskit.__version__, qiskit_aer=qiskit_aer.__version__,
                ket=ket.ket_version(), numpy=np.__version__, scipy=scipy.__version__,
                depth=DEPTH, angles=ANGLES.tolist(), repeats=args.repeats, min_n=args.min_n, max_n=args.max_n,
                simulators=dict(qiskit="AerSimulator(method='statevector', precision='double'), default threads",
                                ket="Process(simulator='dense', precision='double') + ket.dump"),
                date=time.strftime("%Y-%m-%d %H:%M"))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--variant", default=DEFAULT_VARIANT)
    ap.add_argument("--repeats", type=int, default=3, help="timed simulations per method (median)")
    ap.add_argument("--min-n", type=int, default=6)
    ap.add_argument("--max-n", type=int, default=22)
    ap.add_argument("--no-timing", action="store_true", help="only the side-by-side results")
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    (FIGURES / "quantum").mkdir(parents=True, exist_ok=True)

    if not args.no_timing:
        time_methods(args.variant, args.repeats).to_csv(OUT / "timing.csv", index=False)
        time_scaling(args.variant, args.repeats, args.min_n, args.max_n).to_csv(OUT / "scaling_time.csv", index=False)
        (OUT / "environment.json").write_text(json.dumps(environment(args), indent=1))
    if (OUT / "scaling_time.csv").exists():
        plot_scaling(pd.read_csv(OUT / "scaling_time.csv"), FIGURES / "quantum" / "qiskit_vs_ket_time.png")

    res = compare_results(args.variant)
    res.to_csv(OUT / f"results_{args.variant}.csv", index=False)
    with pd.option_context("display.width", 250, "display.max_colwidth", 70):
        print(res[["tier", "run", "steps", "qiskit", "ket", "max_abs_diff", "same_answer"]].to_string(index=False))
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
