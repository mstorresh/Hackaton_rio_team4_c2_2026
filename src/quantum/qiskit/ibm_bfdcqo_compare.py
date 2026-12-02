"""Compare IBM noisy/QPU BF-DCQO runs against noiseless ideal statevector BF-DCQO and baselines.

Reads:
    results/ibm/<tier>/<variant>/bfdcqo_*.json                (IBM noisy / live-sim / QPU BF-DCQO)
    results/quantum/<tier>/<variant>/bfdcqo.json              (noiseless ideal BF-DCQO, n_trot=3)
    results/quantum/<tier>/<variant>/bfdcqo_ntrot1.json       (noiseless ideal BF-DCQO, n_trot=1)
    results/quantum/<tier>/<variant>/bfdcqo_nocd.json         (ideal --no-cd ablation)
    results/quantum/compare_<variant>.csv                     (ideal quantum + classical baselines)
    results/ibm/small/<variant>/qaoa_x_gibbs_*.json           (IBM noisy/QPU Penalty QAOA for reference)

Writes:
    results/ibm/bfdcqo_round_comparison_<variant>.csv
    results/ibm/bfdcqo_summary_<variant>.csv
    results/ibm/bfdcqo_comparison_<variant>.md
    figures/quantum/ibm/bfdcqo_small_ideal_vs_noisy.png
    figures/quantum/ibm/bfdcqo_medium_ideal_vs_noisy.png
    figures/quantum/ibm/bfdcqo_ideal_vs_noisy_summary.png

Usage (from the repository root):
    python -m src.quantum.qiskit.ibm_bfdcqo_compare
"""
import argparse
import json
from math import comb

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from src.core.instance import DEFAULT_VARIANT
from src.core.paths import FIGURES, RESULTS
from src.quantum.qiskit.qaoa import shots_to_99

INK, INK2 = "#1f1f1f", "#6b6b6b"

BACKEND_STYLE = {
    ("ibm_fez", "qpu"): dict(color="#dc2626", marker="*", markersize=9, linewidth=2.3),
    ("ibm_fez", "live-sim"): dict(color="#16a34a", marker="^", markersize=6.5, linewidth=1.9),
    ("fake_fez", "fake"): dict(color="#f47230", marker="s", markersize=6.0, linewidth=2.0),
    ("fake_torino", "fake"): dict(color="#7c3aed", marker="D", markersize=5.5, linewidth=1.8),
    ("fake_brisbane", "fake"): dict(color="#d97706", marker="v", markersize=6.0, linewidth=1.8),
}

ORDER_HINT = [
    ("ibm_fez", "qpu"),
    ("ibm_fez", "live-sim"),
    ("fake_fez", "fake"),
    ("fake_torino", "fake"),
    ("fake_brisbane", "fake"),
]


def _style_ax(ax):
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(INK2)
    ax.tick_params(colors=INK2, labelcolor=INK)
    ax.grid(axis="y", color="#e6e6e6", linewidth=0.8)
    ax.set_axisbelow(True)


def _run_sort_key(run):
    pair = (run["backend"], run["mode"])
    return (
        run["tier"] != "small",
        run["n_trot"] != 1,
        ORDER_HINT.index(pair) if pair in ORDER_HINT else 99,
        run["backend"],
    )


def load_ibm_bfdcqo_runs(tiers, variant):
    runs = []
    for tier in tiers:
        folder = RESULTS / "ibm" / tier / variant
        if not folder.exists():
            continue
        for path in sorted(folder.glob("bfdcqo_*.json")):
            data = json.loads(path.read_text())
            if not data.get("round_results"):
                continue
            data["_path"] = path
            runs.append(data)
    return sorted(runs, key=_run_sort_key)


def load_ideal_bfdcqo(tier, variant, n_trot):
    folder = RESULTS / "quantum" / tier / variant
    path = folder / ("bfdcqo.json" if n_trot == 3 else f"bfdcqo_ntrot{n_trot}.json")
    if path.is_file():
        return json.loads(path.read_text())
    return None


def build_tables(runs, variant):
    round_rows = []
    summary_rows = []

    for run in runs:
        tier, n, p = run["tier"], run["n"], run["p"]
        n_trot = run["n_trot"]
        rs = run["round_results"]
        g0 = rs[0]["isa_gates"]
        two_q_name = (g0["two_qubit_gate"] or "2Q").upper()
        two_q = g0["two_qubit_count"]
        ideal_cx = rs[0]["ideal"]["cx"]
        overhead = two_q / ideal_cx if ideal_cx > 0 else np.nan

        for r in rs:
            id_r = r["ideal"]
            ret = 100.0 * r["p_opt"] / id_r["p_opt"] if id_r["p_opt"] > 0 else np.nan
            round_rows.append(dict(
                tier=tier,
                n=n,
                p=p,
                backend=run["backend"],
                mode=run["mode"],
                n_trot=n_trot,
                round=r["round"],
                shots=r["shots"],
                p_opt=r["p_opt"],
                p_opt_stderr=r["p_opt_stderr"],
                ideal_p_opt=id_r["p_opt"],
                p_opt_retention_pct=ret,
                p_feasible=r["p_feasible"],
                ideal_p_feasible=id_r["p_feasible"],
                mean_ratio=r["expected_ratio_feasible"],
                ideal_mean_ratio=id_r["expected_ratio_feasible"],
                best_ratio=r.get("best_ratio", 0.0),
                best_so_far_ratio=r["best_so_far_ratio"],
                ideal_best_so_far_ratio=id_r["best_so_far_ratio"],
                isa_2q_gate=two_q_name,
                isa_2q_count=two_q,
                ideal_cx=ideal_cx,
                isa_2q_overhead_x=overhead,
                isa_depth_2q=g0["depth_2q"],
                file=str(run["_path"].relative_to(RESULTS.parent)),
            ))

        peak_r = max(rs, key=lambda x: x["p_opt"])
        last_r = rs[-1]
        ideal_peak_p = max(x["ideal"]["p_opt"] for x in rs)
        ans = run.get("answer") or {}
        summary_rows.append(dict(
            tier=tier,
            n=n,
            p=p,
            source=f"ibm_{run['mode']}",
            backend=run["backend"],
            mode=run["mode"],
            n_trot=n_trot,
            rounds=len(rs),
            shots_per_round=run["shots"],
            total_shots=len(rs) * run["shots"],
            isa_2q_gate=two_q_name,
            isa_2q_count=two_q,
            ideal_cx=ideal_cx,
            isa_2q_overhead_x=overhead,
            isa_depth_2q=g0["depth_2q"],
            peak_round=peak_r["round"],
            peak_p_opt=peak_r["p_opt"],
            peak_p_opt_stderr=peak_r["p_opt_stderr"],
            last_p_opt=last_r["p_opt"],
            ideal_peak_p_opt=ideal_peak_p,
            peak_retention_pct=100.0 * peak_r["p_opt"] / ideal_peak_p if ideal_peak_p > 0 else np.nan,
            peak_shots_99=shots_to_99(peak_r["p_opt"]),
            peak_p_feasible=max(x["p_feasible"] for x in rs),
            last_p_feasible=last_r["p_feasible"],
            last_mean_ratio=last_r["expected_ratio_feasible"],
            best_so_far_ratio=last_r["best_so_far_ratio"],
            answer_is_opt=bool(ans.get("is_target", False)),
            first_round_opt=run.get("first_round_opt_in_shots"),
            file=str(run["_path"].relative_to(RESULTS.parent)),
        ))

    # Add noiseless ideal statevector rows for every (tier, n_trot) present
    seen_pairs = sorted({(r["tier"], r["n_trot"]) for r in runs})
    for tier, n_trot in seen_pairs:
        ideal = load_ideal_bfdcqo(tier, variant, n_trot)
        if not ideal:
            continue
        rs = ideal["round_results"]
        peak_r = max(rs, key=lambda x: x["p_opt"])
        last_r = rs[-1]
        cx = rs[0]["gates"]["cx"]
        best_ratio = max((x.get("best_ratio") or 0.0) for x in rs)
        ans = ideal.get("answer") or {}
        summary_rows.append(dict(
            tier=tier,
            n=ideal["n"],
            p=ideal["p"],
            source="ideal_statevector",
            backend="ideal_statevector",
            mode="ideal",
            n_trot=n_trot,
            rounds=len(rs),
            shots_per_round=ideal["shots"],
            total_shots=len(rs) * ideal["shots"],
            isa_2q_gate="CX",
            isa_2q_count=cx,
            ideal_cx=cx,
            isa_2q_overhead_x=1.0,
            isa_depth_2q=rs[0]["gates"]["depth"],
            peak_round=peak_r["round"],
            peak_p_opt=peak_r["p_opt"],
            peak_p_opt_stderr=0.0,
            last_p_opt=last_r["p_opt"],
            ideal_peak_p_opt=peak_r["p_opt"],
            peak_retention_pct=100.0,
            peak_shots_99=shots_to_99(peak_r["p_opt"]),
            peak_p_feasible=max(x["p_feasible"] for x in rs),
            last_p_feasible=last_r["p_feasible"],
            last_mean_ratio=last_r["expected_ratio_feasible"],
            best_so_far_ratio=best_ratio,
            answer_is_opt=bool(ans.get("is_target", False)),
            first_round_opt=ideal.get("first_round_opt_in_shots"),
            file=f"results/quantum/{tier}/{variant}/{'bfdcqo.json' if n_trot == 3 else f'bfdcqo_ntrot{n_trot}.json'}",
        ))

    round_df = pd.DataFrame(round_rows)
    summary_df = pd.DataFrame(summary_rows).sort_values(
        ["tier", "n_trot", "peak_p_opt"], ascending=[False, True, False]
    ).reset_index(drop=True)
    return round_df, summary_df


def plot_small_ideal_vs_noisy(runs, variant, path):
    """2x3 multi-backend comparison for small tier: n_trot=3 (top) vs n_trot=1 (bottom)."""
    small_runs = [r for r in runs if r["tier"] == "small"]
    if not small_runs:
        return
    trot_levels = [t for t in (3, 1) if any(r["n_trot"] == t for r in small_runs)]
    n_rows = len(trot_levels)
    fig, axes = plt.subplots(n_rows, 3, figsize=(15.5, 4.2 * n_rows + 0.9), squeeze=False)

    legend_handles = {}
    for row_idx, n_trot in enumerate(trot_levels):
        group = [r for r in small_runs if r["n_trot"] == n_trot]
        base = group[0]
        rs_base = base["round_results"]
        rounds = [r["round"] for r in rs_base]
        ideal_cx = rs_base[0]["ideal"]["cx"]

        p_opt_id = [r["ideal"]["p_opt"] for r in rs_base]
        p_feas_id = [r["ideal"]["p_feasible"] for r in rs_base]
        ratio_id = [r["ideal"]["expected_ratio_feasible"] for r in rs_base]

        ax0, ax1, ax2 = axes[row_idx]
        l_id, = ax0.plot(rounds, p_opt_id, color="#257de0", marker="o", linewidth=2.3, markersize=6,
                         label="Noiseless ideal statevector")
        legend_handles["Noiseless ideal statevector"] = l_id
        ax1.plot(rounds, p_feas_id, color="#257de0", marker="o", linewidth=2.3, markersize=6)
        ax2.plot(rounds, ratio_id, color="#257de0", marker="o", linewidth=2.3, markersize=6)

        for run in group:
            st = BACKEND_STYLE.get((run["backend"], run["mode"]),
                                   dict(color="#4b5563", marker="s", markersize=5.5, linewidth=1.8))
            rs = run["round_results"]
            ds = [r["round"] for r in rs]
            p_opt = [r["p_opt"] for r in rs]
            p_se = [r["p_opt_stderr"] for r in rs]
            p_feas = [r["p_feasible"] for r in rs]
            ratio = [r["expected_ratio_feasible"] for r in rs]
            g0 = rs[0]["isa_gates"]
            two_q_name = (g0["two_qubit_gate"] or "2Q").upper()
            mode_tag = "" if run["mode"] == "fake" else f" {run['mode']}"
            lbl = f"IBM {run['backend']}{mode_tag} ({two_q_name})"
            pos = [(d, p, min(se, p * 0.9), se) for d, p, se in zip(ds, p_opt, p_se) if p > 0]
            if pos:
                eb = ax0.errorbar([x[0] for x in pos], [x[1] for x in pos],
                                  yerr=[[x[2] for x in pos], [x[3] for x in pos]],
                                  capsize=2.5, label=lbl, **st)
                if lbl not in legend_handles:
                    legend_handles[lbl] = eb
            ax1.plot(ds, p_feas, **st)
            ax2.plot(ds, ratio, **st)

        # Baselines
        l_rv = ax0.axhline(rs_base[0]["p_opt_random_valid"], color="#9c9c9c", linestyle="--", linewidth=1.3,
                           label=f"Random valid, 1/C({base['n']},{base['p']})")
        l_rb = ax0.axhline(rs_base[0]["p_opt_random"], color="#c4c4c4", linestyle=":", linewidth=1.2,
                           label=f"Random bitstring, 2^-{base['n']}")
        legend_handles[f"Random valid, 1/C({base['n']},{base['p']})"] = l_rv
        legend_handles[f"Random bitstring, 2^-{base['n']}"] = l_rb

        ax0.set_yscale("log")
        ax0.set_ylim(5e-4, 1.5)
        ax0.set_ylabel("P(sampling exact optimum S*)", color=INK)
        two_q_range = sorted({r["round_results"][0]["isa_gates"]["two_qubit_count"] for r in group})
        q_str = f"{two_q_range[0]:,}–{two_q_range[-1]:,}" if len(two_q_range) > 1 else f"{two_q_range[0]:,}"
        tag_desc = "Default CD (n_trot = 3)" if n_trot == 3 else "Shallow CD (n_trot = 1)"
        ax0.set_title(f"{tag_desc}: {ideal_cx} CX -> {q_str} ISA 2Q", loc="left", color=INK, fontsize=9.8)

        ax1.axhline(rs_base[0]["p_feasible_random"], color="#9c9c9c", linestyle="--", linewidth=1.3)
        ax1.set_ylim(0, 1.05)
        ax1.set_ylabel("Feasible share (|S| = p)", color=INK)
        ax1.set_title("Feasibility across rounds", loc="left", color=INK, fontsize=10)

        ax2.set_ylim(0.50, 1.03)
        ax2.set_ylabel("Expected F / F(S*) over feasible shots", color=INK)
        ax2.set_title("Solution quality over feasible shots", loc="left", color=INK, fontsize=10)

        for ax in (ax0, ax1, ax2):
            ax.set_xticks(rounds)
            if row_idx == n_rows - 1:
                ax.set_xlabel("BF-DCQO round", color=INK)
            _style_ax(ax)

    fig.suptitle(
        "BF-DCQO on small tier (N = 10, p = 3, 1,024 shots/round) — Noiseless ideal vs IBM noisy simulators",
        y=0.985, fontsize=12, fontweight="bold", color=INK,
    )
    fig.legend(
        list(legend_handles.values()), list(legend_handles.keys()),
        loc="upper center", bbox_to_anchor=(0.5, 0.945),
        ncol=min(len(legend_handles), 6), frameon=False, fontsize=8.8, labelcolor=INK,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.90))
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150)
    plt.close(fig)


def plot_medium_ideal_vs_noisy(runs, variant, path):
    """1x3 comparison for medium tier (N=20, p=4): ideal statevector vs IBM noisy FakeFez."""
    med_runs = [r for r in runs if r["tier"] == "medium"]
    if not med_runs:
        return

    ideal3 = load_ideal_bfdcqo("medium", variant, 3)
    ideal1 = load_ideal_bfdcqo("medium", variant, 1)

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.7))
    ax0, ax1, ax2 = axes
    max_r = max(len(r["round_results"]) for r in med_runs)
    rounds_all = list(range(1, max(10, max_r) + 1))

    # Plot ideal noiseless curves (n_trot=3 solid blue, n_trot=1 dashed teal)
    if ideal3:
        rs = ideal3["round_results"]
        ds = [r["round"] for r in rs]
        p_opt = [r["p_opt"] for r in rs]
        p_feas = [r["p_feasible"] for r in rs]
        ratio = [r["expected_ratio_feasible"] for r in rs]
        best = np.maximum.accumulate([float(r.get("best_ratio") or 0.0) for r in rs])
        ax0.plot(ds, p_opt, color="#257de0", marker="o", linewidth=2.3, markersize=5.5,
                 label=f"Ideal statevector, n_trot=3 ({rs[0]['gates']['cx']} CX)")
        ax1.plot(ds, p_feas, color="#257de0", marker="o", linewidth=2.3, markersize=5.5)
        ax2.plot(ds, ratio, color="#257de0", marker="o", linewidth=2.3, markersize=5.5, label="Ideal n_trot=3 mean F/F*")
        ax2.plot(ds, best, color="#257de0", linestyle=":", linewidth=1.4, alpha=0.8)

    if ideal1:
        rs = ideal1["round_results"]
        ds = [r["round"] for r in rs]
        p_opt = [r["p_opt"] for r in rs]
        p_feas = [r["p_feasible"] for r in rs]
        ratio = [r["expected_ratio_feasible"] for r in rs]
        best = np.maximum.accumulate([float(r.get("best_ratio") or 0.0) for r in rs])
        pos = [(d, p) for d, p in zip(ds, p_opt) if p > 0]
        ax0.plot([x[0] for x in pos], [x[1] for x in pos], color="#0ea5e9", marker="^", linestyle="--",
                 linewidth=1.9, markersize=5.5, label=f"Ideal statevector, n_trot=1 ({rs[0]['gates']['cx']} CX)")
        ax1.plot(ds, p_feas, color="#0ea5e9", marker="^", linestyle="--", linewidth=1.9, markersize=5.5)
        ax2.plot(ds, ratio, color="#0ea5e9", marker="^", linestyle="--", linewidth=1.9, markersize=5.5)
        ax2.plot(ds, best, color="#0ea5e9", linestyle=":", linewidth=1.3, alpha=0.8)

    noisy_palette = {
        ("qpu", 1): dict(color="#dc2626", marker="*", markersize=9.5, linewidth=2.3),
        ("qpu", 3): dict(color="#991b1b", marker="*", markersize=9.0, linewidth=2.1),
        ("fake", 1): dict(color="#f47230", marker="s", markersize=6.5, linewidth=2.0),
        ("fake", 3): dict(color="#7c3aed", marker="D", markersize=6.0, linewidth=1.9),
    }

    for run in med_runs:
        rs = run["round_results"]
        ds = [r["round"] for r in rs]
        p_opt = [r["p_opt"] for r in rs]
        p_se = [r["p_opt_stderr"] for r in rs]
        p_feas = [r["p_feasible"] for r in rs]
        ratio = [r["expected_ratio_feasible"] for r in rs]
        best = [r["best_so_far_ratio"] for r in rs]
        g0 = rs[0]["isa_gates"]
        two_q = g0["two_qubit_count"]
        two_q_name = (g0["two_qubit_gate"] or "2Q").upper()
        st = noisy_palette.get((run["mode"], run["n_trot"]), dict(color="#4b5563", marker="v", markersize=6, linewidth=1.9))
        mode_lbl = "Real QPU" if run["mode"] == "qpu" else "IBM"
        lbl = f"{mode_lbl} {run['backend']}, n_trot={run['n_trot']} ({two_q:,} {two_q_name}, {run['shots']} shots)"

        pos = [(d, p, min(se, p * 0.9), se) for d, p, se in zip(ds, p_opt, p_se) if p > 0]
        if pos:
            ax0.errorbar([x[0] for x in pos], [x[1] for x in pos],
                         yerr=[[x[2] for x in pos], [x[3] for x in pos]],
                         capsize=3, label=lbl, **st)
        else:
            # Stagger 0-hit markers slightly so qpu, fake nt=1, and fake nt=3 are all distinct
            y_zero_map = {("qpu", 1): 4.5e-6, ("fake", 1): 2.2e-6, ("fake", 3): 1.1e-6}
            y_zero = y_zero_map.get((run["mode"], run["n_trot"]), 1.6e-6)
            ax0.plot([], [], label=f"{lbl} [0 opt hits]", **st)
            ax0.scatter(ds, [y_zero] * len(ds), color=st["color"],
                        marker="*" if run["mode"] == "qpu" else "x",
                        s=75 if run["mode"] == "qpu" else 48, zorder=6)

        ax1.plot(ds, p_feas, **st)
        # Only plot feasible mean ratio on rounds where >=1 feasible shot was observed
        feas_pts = [(d, r_val) for d, r_val, pf in zip(ds, ratio, p_feas) if pf > 0]
        if feas_pts:
            ax2.plot([x[0] for x in feas_pts], [x[1] for x in feas_pts], **st)
        best_pts = [(d, b_val) for d, b_val in zip(ds, best) if b_val > 0]
        if best_pts:
            ax2.plot([x[0] for x in best_pts], [x[1] for x in best_pts],
                     color=st["color"], linestyle=":", linewidth=1.6, alpha=0.85)

    ax0.axhline(1.0 / comb(20, 4), color="#9c9c9c", linestyle="--", linewidth=1.3,
                label="Random valid, 1/C(20,4) = 2.1e-4")
    ax0.axhline(1.0 / (2 ** 20), color="#c4c4c4", linestyle=":", linewidth=1.2,
                label="Random bitstring, 2^-20 = 9.5e-7")
    ax0.set_yscale("log")
    ax0.set_ylim(5e-7, 1.5)
    ax0.set_ylabel("P(sampling exact optimum S*)", color=INK)
    ax0.set_title("Optimum probability (*/x = 0 opt shots)", loc="left", color=INK, fontsize=10)

    ax1.axhline(comb(20, 4) / (2 ** 20), color="#9c9c9c", linestyle="--", linewidth=1.3)
    ax1.set_ylim(0, 0.90)
    ax1.set_ylabel("Feasible share (|S| = 4)", color=INK)
    ax1.set_title("Feasibility under noise (sim vs real QPU)", loc="left", color=INK, fontsize=10)

    ax2.set_ylim(0.0, 1.05)
    ax2.set_ylabel("True objective ratio F / F(S*)", color=INK)
    ax2.set_title("Feasible quality (solid) & best-so-far (dotted)", loc="left", color=INK, fontsize=10)

    for ax in axes:
        ax.set_xticks(rounds_all)
        ax.set_xlabel("BF-DCQO round", color=INK)
        _style_ax(ax)

    handles, labels = ax0.get_legend_handles_labels()
    fig.suptitle(
        "BF-DCQO on medium tier (N = 20, p = 4) — Ideal vs IBM FakeFez simulator vs real ibm_fez QPU",
        y=0.985, fontsize=11.5, fontweight="bold", color=INK,
    )
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, 0.925),
               ncol=2, frameon=False, fontsize=8.4, labelcolor=INK)
    fig.tight_layout(rect=(0, 0, 1, 0.77))
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150)
    plt.close(fig)


def plot_headline_summary(summary_df, variant, path):
    """Headline 2-panel figure comparing Noiseless Ideal vs IBM Noisy/QPU BF-DCQO (small + medium)."""
    fig, axes = plt.subplots(1, 2, figsize=(15.4, 5.7))

    # --- Panel A: Small tier (N=10, p=3) P(opt) bar chart (Ideal vs IBM Noisy BF-DCQO & QAOA) ---
    ax = axes[0]
    entries = []
    sm = summary_df[summary_df["tier"] == "small"]
    for _, row in sm.iterrows():
        if row["mode"] == "ideal":
            lbl = f"Ideal BF-DCQO (n_trot={int(row['n_trot'])}, {int(row['ideal_cx'])} CX)"
            col = "#257de0" if row["n_trot"] == 3 else "#0ea5e9"
        else:
            lbl = f"IBM {row['backend']} BF-DCQO (n_trot={int(row['n_trot'])}, {int(row['isa_2q_count'])} {row['isa_2q_gate']})"
            col = "#f47230" if row["n_trot"] == 1 else "#b91c1c"
        entries.append((lbl, float(row["peak_p_opt"]), float(row["last_mean_ratio"]),
                        float(row["peak_p_feasible"]), col))

    # Add IBM QAOA references on small tier if available
    ibm_qaoa_fez = RESULTS / "ibm" / "small" / variant / "qaoa_x_gibbs_fake_fez.json"
    if ibm_qaoa_fez.is_file():
        qd = json.loads(ibm_qaoa_fez.read_text())
        best_q = max(qd["depths"], key=lambda d: d["p_opt"])
        entries.append((f"IBM fake_fez Penalty QAOA (d={best_q['depth']}, {best_q['isa_gates']['two_qubit_count']} CZ)",
                        float(best_q["p_opt"]), float(best_q["expected_ratio_feasible"]),
                        float(best_q["p_feasible"]), "#16a34a"))
    ibm_qaoa_qpu = RESULTS / "ibm" / "small" / variant / "qaoa_x_gibbs_ibm_fez_qpu.json"
    if ibm_qaoa_qpu.is_file():
        qd = json.loads(ibm_qaoa_qpu.read_text())
        best_q = max(qd["depths"], key=lambda d: d["p_opt"])
        entries.append((f"Real ibm_fez QPU Penalty QAOA (d={best_q['depth']}, {best_q['isa_gates']['two_qubit_count']} CZ)",
                        float(best_q["p_opt"]), float(best_q["expected_ratio_feasible"]),
                        float(best_q["p_feasible"]), "#dc2626"))

    entries.append(("Random valid set, 1/C(10,3)", 1.0 / comb(10, 3), 0.580, 1.0, "#9c9c9c"))
    entries.sort(key=lambda x: x[1])

    y = np.arange(len(entries))
    vals = [e[1] for e in entries]
    cols = [e[4] for e in entries]
    ax.barh(y, vals, color=cols, height=0.68, edgecolor="white")
    ax.set_xscale("log")
    ax.set_xlim(4e-3, 3.5)
    ax.set_yticks(y)
    ax.set_yticklabels([e[0] for e in entries], fontsize=8.4, color=INK)
    ax.set_xlabel("Peak P(exact optimum S*) (log scale)", color=INK)
    ax.set_title("Small tier (N = 10, p = 3): Ideal vs IBM noisy", loc="left", color=INK, fontsize=10.5)
    for yi, (_, v, mr, pf, _) in zip(y, entries):
        ax.text(v * 1.12, yi, f"{v:.3f} (feas {100*pf:.0f}%)", va="center", fontsize=8.0, color=INK)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(INK2)
    ax.tick_params(colors=INK2, labelcolor=INK)
    ax.grid(axis="x", color="#e6e6e6", linewidth=0.8)
    ax.set_axisbelow(True)

    # --- Panel B: ISA 2-qubit gate scaling & noise retention (small + medium) ---
    ax = axes[1]
    noisy_df = summary_df[summary_df["mode"] != "ideal"].copy()
    for tier, mk, sz in [("small", "o", 85), ("medium", "D", 95)]:
        sub = noisy_df[noisy_df["tier"] == tier]
        for _, row in sub.iterrows():
            col = BACKEND_STYLE.get((row["backend"], row["mode"]), dict(color="#4b5563"))["color"]
            x_val = float(row["isa_2q_count"])
            is_zero = float(row["peak_p_opt"]) == 0.0
            nt = int(row["n_trot"])
            is_qpu = row["mode"] == "qpu"
            if is_zero:
                y_val = 5.5e-5 if is_qpu else 1.8e-5
            else:
                y_val = float(row["peak_p_opt"])
            marker_use = "*" if is_qpu else ("x" if is_zero else mk)
            ax.scatter([x_val], [y_val], color=col, marker=marker_use,
                       s=140 if is_qpu else sz, zorder=6 if is_qpu else 5,
                       edgecolors="white" if (not is_zero and not is_qpu) else None, linewidths=1.5)
            bk_txt = f"Real {row['backend']} QPU" if is_qpu else f"{row['tier']} {row['backend']}"
            note = f"{bk_txt} (nt={nt})"
            if is_zero:
                if is_qpu:
                    note = f"Real {row['backend']} QPU\nmedium (nt={nt}) [0 opt, best 0.79 F*]"
                    ha, dx, dy = "center", 0, 11
                elif nt == 1:
                    note = f"medium {row['backend']} (nt=1)\n[0 opt, best 0.69 F*]"
                    ha, dx, dy = "center", 0, -24
                else:
                    note = f"medium {row['backend']} (nt=3)\n[0 opt, 0% feas]"
                    ha, dx, dy = "center", 0, 11
            elif row["backend"] == "fake_fez":
                ha, dx, dy = "left", 7, 4
            elif row["backend"] == "fake_brisbane":
                ha, dx, dy = "left", 7, -8
            else:
                ha, dx, dy = "left", 7, -3
            ax.annotate(note, (x_val, y_val), xytext=(dx, dy), textcoords="offset points",
                        ha=ha, fontsize=7.6, color="#991b1b" if is_qpu else INK,
                        fontweight="bold" if is_qpu else "normal")

    # Reference horizontal lines for ideal BF-DCQO
    ax.axhline(0.9021, color="#257de0", linestyle="-", linewidth=1.6, alpha=0.85,
               label="Ideal BF-DCQO small (P(opt) = 0.902)")
    ax.axhline(0.7736, color="#0ea5e9", linestyle="--", linewidth=1.6, alpha=0.85,
               label="Ideal BF-DCQO medium (P(opt) = 0.774)")
    ax.axhline(1.0 / comb(10, 3), color="#9c9c9c", linestyle=":", linewidth=1.2,
               label="Random valid: small (8.3e-3)")
    ax.axhline(1.0 / comb(20, 4), color="#bdbdbd", linestyle=":", linewidth=1.2,
               label="Random valid: medium (2.1e-4)")

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(250, 11500)
    ax.set_ylim(5e-6, 1.8)
    ax.set_xlabel("Transpiled IBM ISA 2-qubit gate count per BF-DCQO circuit (log scale)", color=INK)
    ax.set_ylabel("Peak P(sampling exact optimum S*) (log scale)", color=INK)
    ax.set_title("Hardware noise wall: P(opt) vs ISA 2Q gate count", loc="left", color=INK, fontsize=10.5)
    ax.legend(loc="upper right", bbox_to_anchor=(0.98, 0.87), frameon=True,
              facecolor="white", edgecolor="#e5e7eb", fontsize=7.8, labelcolor=INK)
    _style_ax(ax)
    ax.grid(axis="x", color="#efefef", linewidth=0.7)

    fig.suptitle(
        "BF-DCQO: Noiseless Ideal vs IBM Noisy Simulators & Real ibm_fez QPU (small & medium tiers)",
        y=0.985, fontsize=12, fontweight="bold", color=INK,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150)
    plt.close(fig)


def write_markdown_report(summary_df, variant, path):
    lines = [
        f"# BF-DCQO: IBM Noisy Simulation & Real QPU vs Noiseless Ideal Statevector (`{variant}`)",
        "",
        "Closed-loop BF-DCQO (impulse regime, first-order nested commutator, $h_x = 0.25$, $\\alpha_{\\mathrm{CVaR}} = 0.1$) "
        "executed on IBM heavy-hex noisy backend simulators (`AerSimulator.from_backend`) and real IBM Quantum hardware (`ibm_fez`, XY4 dynamical decoupling + Pauli twirling), "
        "transpiled with `optimization_level=3` and compared against noiseless ideal statevector results (`src.quantum.qiskit.bfdcqo`). "
        "Every sample is scored with the true coverage objective $F(S)$.",
        "",
        "## 1. Summary across tiers, backends, and Trotter steps",
        "",
        "| Tier | Backend (mode) | n_trot | Rounds × Shots | ISA 2Q (overhead vs ideal CX) | Peak P(opt) (round) | Ideal P(opt) | Retained | Peak Feasible | Final E[F/F*\\|feas] | Best-so-far F/F* | Answer = S*? |",
        "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---:|",
    ]
    for r in summary_df.itertuples():
        ret_str = f"{r.peak_retention_pct:.1f}%" if not np.isnan(r.peak_retention_pct) else "—"
        se_str = f" ± {r.peak_p_opt_stderr:.4f}" if r.mode != "ideal" else ""
        lines.append(
            f"| `{r.tier}` (N={r.n}, p={r.p}) | `{r.backend}` ({r.mode}) | {r.n_trot} | "
            f"{r.rounds} × {r.shots_per_round} | {r.isa_2q_count:,} {r.isa_2q_gate} ({r.isa_2q_overhead_x:.2f}×) | "
            f"{r.peak_p_opt:.4f}{se_str} (r{r.peak_round}) | {r.ideal_peak_p_opt:.4f} | {ret_str} | "
            f"{100*r.peak_p_feasible:.1f}% | {r.last_mean_ratio:.3f} | {r.best_so_far_ratio:.4f} | "
            f"{'yes' if r.answer_is_opt else 'no'} |"
        )

    sm_nt1 = summary_df[(summary_df["tier"] == "small") & (summary_df["mode"] != "ideal") & (summary_df["n_trot"] == 1)]
    sm_nt3 = summary_df[(summary_df["tier"] == "small") & (summary_df["mode"] != "ideal") & (summary_df["n_trot"] == 3)]
    med_noisy = summary_df[(summary_df["tier"] == "medium") & (summary_df["mode"] != "ideal")]
    med_qpu = summary_df[(summary_df["tier"] == "medium") & (summary_df["mode"] == "qpu")]

    lines += [
        "",
        "## 2. Key findings",
        "",
    ]
    if len(sm_nt3) and len(sm_nt1):
        best_nt1 = sm_nt1.loc[sm_nt1["peak_p_opt"].idxmax()]
        best_nt3 = sm_nt3.loc[sm_nt3["peak_p_opt"].idxmax()]
        gain = best_nt1["peak_p_opt"] / best_nt3["peak_p_opt"] if best_nt3["peak_p_opt"] > 0 else np.nan
        lines.append(
            f"- **Small tier (`N=10, p=3`) — Noise flips the optimal Trotter count:** "
            f"under ideal noiseless simulation, `n_trot=3` (540 CX) and `n_trot=1` (180 CX) both converge to `P(opt) = 0.902–0.903` by round 4. "
            f"On IBM heavy-hex noisy backends, routing expands `n_trot=3` to `~{int(best_nt3['isa_2q_count']):,}` 2Q gates, suppressing peak `P(opt)` to "
            f"`{best_nt3['peak_p_opt']:.4f}` on `{best_nt3['backend']}` (`{best_nt3['peak_retention_pct']:.1f}%` of ideal). "
            f"Cutting to **`n_trot=1`** (`{int(best_nt1['isa_2q_count'])}` {best_nt1['isa_2q_gate']}) raises peak `P(opt)` by **{gain:.1f}×** to "
            f"**`{best_nt1['peak_p_opt']:.4f}`** (`{best_nt1['peak_p_opt']*comb(10,3):.1f}×` random valid sets, `{best_nt1['peak_shots_99']:.0f}` shots to 99%), "
            f"beating IBM `fake_fez` Penalty QAOA (`0.0588`) by **{best_nt1['peak_p_opt']/0.0588:.1f}×**."
        )
    if len(sm_nt3):
        opt_found_sm = int(summary_df[(summary_df["tier"] == "small") & (summary_df["mode"] != "ideal")]["answer_is_opt"].sum())
        tot_sm = int(len(summary_df[(summary_df["tier"] == "small") & (summary_df["mode"] != "ideal")]))
        lines.append(
            f"- **Small tier optimum recovery:** `{opt_found_sm}/{tot_sm}` noisy IBM BF-DCQO runs return the exact global optimum `S* = SA149 + SA054 + SA026` (`F* = 53,924`) via the lowest-energy shot rule."
        )
    if len(med_qpu):
        qr = med_qpu.iloc[0]
        lines.append(
            f"- **Real IBM QPU on `medium` (`{qr['backend']}`, `N=20, p=4`, `n_trot={int(qr['n_trot'])}`, XY4 DD + Pauli twirling, `{int(qr['rounds'])} × {int(qr['shots_per_round'])}` = `{int(qr['total_shots']):,}` hardware shots):** "
            f"at `{int(qr['isa_2q_count']):,}` ISA {qr['isa_2q_gate']} gates (`d2q={int(qr['isa_depth_2q'])}`), real hardware coherent/crosstalk decoherence holds feasibility near the uniform random bitstring floor (`0.3%–{100*qr['peak_p_feasible']:.1f}%` vs `0.46%` random and `10.9%` in the local `FakeFez` Markovian simulator), yielding `0` hits on `S*` across 5,120 shots. "
            f"The best feasible hardware sample still reaches **`{qr['best_so_far_ratio']:.4f} F*`** (rank 63 of 4,845 valid sets, top 1.3%)."
        )
    if len(med_noisy):
        m_min_2q = int(med_noisy["isa_2q_count"].min())
        m_max_2q = int(med_noisy["isa_2q_count"].max())
        lines.append(
            f"- **Medium tier (`N=20, p=4`) — The heavy-hex gate-count wall:** "
            f"because the all-to-all CD operator $O = i[H_i, H_f]$ contains 380 two-qubit Pauli terms, transpiling to IBM heavy-hex requires "
            f"**`{m_min_2q:,}` ISA CZ gates at `n_trot=1`** and **`{m_max_2q:,}` ISA CZ gates at `n_trot=3`** (vs 760 and 2,280 ideal CX). "
            f"Even on the newest Heron r2 processor (`ibm_fez`), `1,788–6,045` CZ gates exceed the coherent depth budget, confirming experimentally why shallow XY-QAOA or Planning-Area decomposition (`src/quantum/qiskit/decompose.py`) is needed at 20+ qubits."
        )
    lines.append("")
    path.write_text("\n".join(lines))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tiers", nargs="+", default=["small", "medium"])
    ap.add_argument("--variant", default=DEFAULT_VARIANT)
    args = ap.parse_args()

    runs = load_ibm_bfdcqo_runs(args.tiers, args.variant)
    if not runs:
        raise FileNotFoundError(f"No IBM BF-DCQO JSONs found under {RESULTS / 'ibm'}")

    round_df, summary_df = build_tables(runs, args.variant)

    out_dir = RESULTS / "ibm"
    out_dir.mkdir(parents=True, exist_ok=True)
    round_csv = out_dir / f"bfdcqo_round_comparison_{args.variant}.csv"
    summary_csv = out_dir / f"bfdcqo_summary_{args.variant}.csv"
    md_path = out_dir / f"bfdcqo_comparison_{args.variant}.md"

    round_df.to_csv(round_csv, index=False)
    summary_df.to_csv(summary_csv, index=False)
    write_markdown_report(summary_df, args.variant, md_path)

    fig_dir = FIGURES / "quantum" / "ibm"
    plot_small_ideal_vs_noisy(runs, args.variant, fig_dir / "bfdcqo_small_ideal_vs_noisy.png")
    plot_medium_ideal_vs_noisy(runs, args.variant, fig_dir / "bfdcqo_medium_ideal_vs_noisy.png")
    plot_headline_summary(summary_df, args.variant, fig_dir / "bfdcqo_ideal_vs_noisy_summary.png")

    with pd.option_context("display.width", 220, "display.max_columns", 20):
        print("=== BF-DCQO: Ideal vs IBM Noisy Summary ===")
        cols = ["tier", "backend", "mode", "n_trot", "isa_2q_count", "peak_p_opt",
                "ideal_peak_p_opt", "peak_p_feasible", "best_so_far_ratio", "answer_is_opt"]
        print(summary_df[cols].round(4).to_string(index=False))
    print(f"-> {round_csv}")
    print(f"-> {summary_csv}")
    print(f"-> {md_path}")
    print(f"-> {fig_dir / 'bfdcqo_small_ideal_vs_noisy.png'}")
    print(f"-> {fig_dir / 'bfdcqo_medium_ideal_vs_noisy.png'}")
    print(f"-> {fig_dir / 'bfdcqo_ideal_vs_noisy_summary.png'}")


if __name__ == "__main__":
    main()
