"""Compare ideal statevector vs IBM noisy simulator (and real QPU) BF-DCQO for delivery routes (TSP).

Reads all route JSONs from:
    results/quantum/<tier>/<variant>/tsp_bfdcqo[_ntrot1].json        (ideal noiseless statevector)
    results/ibm/route/<tier>/<variant>/tsp_bfdcqo_*.json             (IBM noisy sims & real QPUs)

Produces:
    results/ibm/route/tsp_bfdcqo_round_comparison_<variant>.csv
    results/ibm/route/tsp_bfdcqo_summary_<variant>.csv
    results/ibm/route/tsp_bfdcqo_comparison_<variant>.md
    figures/quantum/ibm/route/tsp_bfdcqo_small_ideal_vs_noisy.png
    figures/quantum/ibm/route/tsp_bfdcqo_medium_ideal_vs_noisy.png
    figures/quantum/ibm/route/tsp_bfdcqo_ideal_vs_noisy_summary.png

Usage (from the repository root):
    python -m src.quantum.qiskit.ibm_tsp_compare
"""
import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from src.core.instance import DEFAULT_VARIANT
from src.core.paths import FIGURES, RESULTS

BACKEND_STYLE = {
    "ideal_statevector": dict(color="#111111", marker="o", label="Ideal statevector (no noise)"),
    "ibm_fez": dict(color="#b2182b", marker="*", label="ibm_fez QPU (real Heron r2)"),
    "fake_fez": dict(color="#1b9e77", marker="s", label="FakeFez (Heron r2 sim)"),
    "fake_torino": dict(color="#d95f02", marker="^", label="FakeTorino (Heron r1 sim)"),
    "fake_brisbane": dict(color="#7570b3", marker="D", label="FakeBrisbane (Eagle r3 sim)"),
}


def load_route_runs(variant):
    """Collect ideal statevector and IBM noisy/QPU route BF-DCQO JSONs."""
    runs = []
    for tier in ("small", "medium"):
        qdir = RESULTS / "quantum" / tier / variant
        for fname in ("tsp_bfdcqo_ntrot1.json", "tsp_bfdcqo.json"):
            p = qdir / fname
            if p.is_file():
                d = json.loads(p.read_text())
                if not d.get("cd", True):
                    continue
                runs.append((tier, "ideal_statevector", p, d))

        idir = RESULTS / "ibm" / "route" / tier / variant
        if idir.is_dir():
            for p in sorted(idir.glob("tsp_bfdcqo_*.json")):
                d = json.loads(p.read_text())
                if not d.get("cd", True):
                    continue
                src = "ibm_qpu" if d.get("mode") == "qpu" else f"ibm_{d.get('mode', 'fake')}"
                runs.append((tier, src, p, d))
    return runs


def build_tables(runs):
    round_rows = []
    summary_rows = []

    ideal_lookup = {}
    for tier, src, _, d in runs:
        if src == "ideal_statevector":
            ideal_lookup[(tier, int(d["n_trot"]))] = d

    for tier, src, path, d in runs:
        n_trot = int(d["n_trot"])
        n_stops = int(d["n_stops"])
        nq = int(d["qubits"])
        opt_km = float(d["optimal_km"])
        backend = "ideal_statevector" if src == "ideal_statevector" else d["backend"].lower()
        mode = "ideal" if src == "ideal_statevector" else d.get("mode", "fake")
        rlist = d["round_results"]
        id_run = ideal_lookup.get((tier, n_trot))
        id_by_r = {int(r["round"]): r for r in id_run["round_results"]} if id_run else {}

        best_so_far_km = float("inf")
        for r in rlist:
            rn = int(r["round"])
            if r.get("best_shot_km") is not None:
                best_so_far_km = min(best_so_far_km, float(r["best_shot_km"]))
            g = r.get("isa_gates") or d.get("isa_summary") or {}
            cx_ideal = id_by_r[rn]["gates"]["cx"] if rn in id_by_r else r.get("gates", {}).get("cx")
            isa_2q = g.get("two_qubit_count") if src != "ideal_statevector" else cx_ideal
            isa_2q_gate = g.get("two_qubit_gate", "CX") if src != "ideal_statevector" else "CX"
            d2q = g.get("depth_2q") if src != "ideal_statevector" else r.get("gates", {}).get("depth")

            round_rows.append(dict(
                tier=tier,
                n_stops=n_stops,
                qubits=nq,
                source=src,
                backend=backend,
                mode=mode,
                n_trot=n_trot,
                round=rn,
                shots=int(r.get("shots", d.get("shots", 0))),
                p_opt=float(r["p_opt"]),
                p_opt_stderr=float(r.get("p_opt_stderr", 0.0)),
                p_valid=float(r["p_valid"]),
                p_valid_stderr=float(r.get("p_valid_stderr", 0.0)),
                expected_km_valid=r.get("expected_km_valid"),
                best_shot_km=r.get("best_shot_km"),
                best_so_far_km=best_so_far_km if np.isfinite(best_so_far_km) else None,
                optimal_km=opt_km,
                isa_2q_gate=isa_2q_gate,
                isa_2q_count=isa_2q,
                ideal_cx=cx_ideal,
                isa_depth_2q=d2q,
                seconds=r.get("seconds"),
            ))

        peak_r = max(rlist, key=lambda x: x["p_opt"])
        peak_val_r = max(rlist, key=lambda x: x["p_valid"])
        last_r = rlist[-1]
        id_peak = max((id_by_r[int(x["round"])]["p_opt"] for x in rlist if int(x["round"]) in id_by_r), default=np.nan)
        peak_ret = (100.0 * peak_r["p_opt"] / id_peak) if (id_peak and id_peak > 0) else np.nan

        g0 = rlist[0].get("isa_gates") or d.get("isa_summary") or {}
        id_cx0 = id_by_r[1]["gates"]["cx"] if 1 in id_by_r else rlist[0].get("gates", {}).get("cx")
        isa_2q0 = g0.get("two_qubit_count") if src != "ideal_statevector" else id_cx0
        isa_2q_gate0 = g0.get("two_qubit_gate", "CX") if src != "ideal_statevector" else "CX"
        d2q0 = g0.get("depth_2q") if src != "ideal_statevector" else rlist[0].get("gates", {}).get("depth")
        overhead = (isa_2q0 / id_cx0) if (isa_2q0 and id_cx0) else 1.0

        ans = d.get("answer") or {}
        summary_rows.append(dict(
            tier=tier,
            n_stops=n_stops,
            qubits=nq,
            optimal_km=opt_km,
            source=src,
            backend=backend,
            mode=mode,
            n_trot=n_trot,
            rounds=len(rlist),
            shots_per_round=int(d.get("shots", rlist[0].get("shots", 0))),
            total_shots=int(sum(int(x.get("shots", d.get("shots", 0))) for x in rlist)),
            isa_2q_gate=isa_2q_gate0,
            isa_2q_count=isa_2q0,
            ideal_cx=id_cx0,
            isa_2q_overhead_x=overhead,
            isa_depth_2q=d2q0,
            peak_round=int(peak_r["round"]),
            peak_p_opt=float(peak_r["p_opt"]),
            peak_p_opt_stderr=float(peak_r.get("p_opt_stderr", 0.0)),
            last_p_opt=float(last_r["p_opt"]),
            ideal_peak_p_opt=id_peak,
            peak_retention_pct=peak_ret,
            peak_shots_99=float(peak_r["shots_99"]),
            peak_p_valid=float(peak_val_r["p_valid"]),
            last_p_valid=float(last_r["p_valid"]),
            best_so_far_km=best_so_far_km if np.isfinite(best_so_far_km) else np.nan,
            best_km_ratio=(best_so_far_km / opt_km) if np.isfinite(best_so_far_km) else np.nan,
            answer_is_opt=bool(ans.get("is_optimal", False)),
            first_round_opt=d.get("first_round_opt_in_shots"),
            file=str(path.relative_to(RESULTS.parent)),
        ))

    df_round = pd.DataFrame(round_rows)
    df_sum = pd.DataFrame(summary_rows)
    order_map = {"ideal_statevector": 0, "ibm_fez": 1, "fake_fez": 2, "fake_torino": 3, "fake_brisbane": 4}
    df_sum["_ord"] = df_sum["backend"].map(lambda x: order_map.get(x, 9))
    df_sum = df_sum.sort_values(["qubits", "n_trot", "_ord"]).drop(columns=["_ord"]).reset_index(drop=True)
    return df_round, df_sum


def plot_tier_comparison(df_round, tier, out_path):
    """2x2 panel plot comparing Ideal Statevector vs IBM noisy sims for n_trot=1 and n_trot=3."""
    sub = df_round[df_round["tier"] == tier]
    if sub.empty:
        return
    n_stops = int(sub["n_stops"].iloc[0])
    nq = int(sub["qubits"].iloc[0])
    opt_km = float(sub["optimal_km"].iloc[0])
    max_r = int(sub[sub["source"] != "ideal_statevector"]["round"].max()) if (sub["source"] != "ideal_statevector").any() else 10
    sub = sub[sub["round"] <= max_r]

    fig, axes = plt.subplots(2, 2, figsize=(14.0, 9.2), sharex=True)
    fig.suptitle(
        f"Delivery Route (TSP) BF-DCQO — {tier.title()} Tier ({n_stops} stops, {nq} qubits, opt {opt_km:.1f} km)\n"
        f"Noiseless Ideal Statevector vs. IBM Heavy-Hex Noisy Simulators (n_trot = 1 vs. n_trot = 3)",
        fontsize=12.5,
        fontweight="bold",
        y=0.985,
    )

    for col_idx, nt in enumerate((1, 3)):
        s_nt = sub[sub["n_trot"] == nt]
        ax_p = axes[0, col_idx]
        ax_v = axes[1, col_idx]

        backends = [b for b in ("ideal_statevector", "ibm_fez", "fake_fez", "fake_torino", "fake_brisbane")
                    if b in set(s_nt["backend"])]

        for b in backends:
            sb = s_nt[s_nt["backend"] == b].sort_values("round")
            st = BACKEND_STYLE.get(b, dict(color="#333333", marker="o", label=b))
            n2q = int(sb["isa_2q_count"].iloc[0]) if pd.notna(sb["isa_2q_count"].iloc[0]) else 0
            g2 = sb["isa_2q_gate"].iloc[0]
            lbl = f"{st['label']} ({n2q} {g2})"
            lw = 2.5 if b in ("ideal_statevector", "ibm_fez") else 2.0
            ls = "--" if b == "ideal_statevector" else "-"
            ms = 9.0 if b == "ibm_fez" else 5.5

            if b == "ideal_statevector":
                ax_p.plot(sb["round"], sb["p_opt"], ls=ls, marker=st["marker"], color=st["color"], lw=lw, ms=ms, label=lbl)
                ax_v.plot(sb["round"], 100 * sb["p_valid"], ls=ls, marker=st["marker"], color=st["color"], lw=lw, ms=ms, label=lbl)
            else:
                ax_p.errorbar(sb["round"], sb["p_opt"], yerr=sb["p_opt_stderr"], fmt=st["marker"] + ls,
                              color=st["color"], lw=lw, ms=ms, capsize=3, label=lbl)
                ax_v.errorbar(sb["round"], 100 * sb["p_valid"], yerr=100 * sb["p_valid_stderr"], fmt=st["marker"] + ls,
                              color=st["color"], lw=lw, ms=ms, capsize=3, label=lbl)

        ax_p.set_title(f"n_trot = {nt} — Optimal-Tour Probability P(opt)")
        ax_p.set_ylabel("P(optimal tour)")
        ax_p.set_ylim(-0.02, 1.05)
        ax_p.grid(alpha=0.25)
        ax_p.legend(fontsize=8.0, loc="upper left", framealpha=0.92)

        ax_v.set_title(f"n_trot = {nt} — Valid-Tour Rate (%)")
        ax_v.set_xlabel("BF-DCQO round")
        ax_v.set_ylabel("Valid tours (%)")
        ax_v.set_ylim(-2, 105)
        ax_v.set_xticks(sorted(s_nt["round"].unique()))
        ax_v.grid(alpha=0.25)

    fig.tight_layout(rect=[0, 0, 1, 0.935])
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=180)
    plt.close(fig)


def plot_summary(df_sum, out_path):
    """2-panel summary: Peak P(opt) bar chart (small & medium) + P(opt) vs ISA 2Q gate count."""
    fig, axes = plt.subplots(1, 2, figsize=(14.5, 5.6))
    fig.suptitle(
        "Delivery Route (TSP) BF-DCQO: Ideal Statevector vs. IBM Noisy Hardware Summary",
        fontsize=12.5,
        fontweight="bold",
        y=0.98,
    )

    # Panel 1: Grouped bars for small & medium Peak P(opt)
    ax = axes[0]
    short_name = {
        "ideal_statevector": "Ideal",
        "ibm_fez": "QPU Fez",
        "fake_fez": "Fez",
        "fake_torino": "Torino",
        "fake_brisbane": "Brisbane",
    }
    labels = []
    vals = []
    errs = []
    cols = []
    for _, r in df_sum.iterrows():
        t_short = "S" if r["tier"] == "small" else "M"
        labels.append(f"{t_short}·{short_name.get(r['backend'], r['backend'])}\nnt={r['n_trot']}")
        vals.append(r["peak_p_opt"])
        errs.append(r["peak_p_opt_stderr"])
        cols.append(BACKEND_STYLE.get(r["backend"], dict(color="#666666"))["color"])

    x = np.arange(len(labels))
    bars = ax.bar(x, vals, yerr=errs, capsize=3, color=cols, edgecolor="black", linewidth=0.6, alpha=0.9)
    for bar, v in zip(bars, vals):
        ax.text(bar.get_x() + bar.get_width() / 2, v + 0.025, f"{v:.3f}", ha="center", va="bottom", fontsize=7.6)
    n_small = int((df_sum["tier"] == "small").sum())
    if 0 < n_small < len(df_sum):
        ax.axvline(n_small - 0.5, color="#555555", ls="--", lw=1.1, alpha=0.7)
        ax.text((n_small - 1) / 2, 1.01, "Small route (3 stops, 9q)", ha="center", va="top", fontsize=8.8, fontweight="bold")
        ax.text(n_small + (len(df_sum) - n_small - 1) / 2, 1.01, "Medium route (4 stops, 16q)", ha="center", va="top", fontsize=8.8, fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=7.6, rotation=20, ha="right")
    ax.set_ylabel("Peak P(optimal tour)")
    ax.set_ylim(0, 1.09)
    ax.set_title("Peak Optimal-Tour Probability Across Runs")
    ax.grid(axis="y", alpha=0.25)

    # Panel 2: Peak P(opt) vs ISA 2Q gate count (log x-axis)
    ax = axes[1]
    noisy = df_sum[df_sum["source"] != "ideal_statevector"]
    stagger = {
        ("fake_fez", "small", 3): (-22, 14),
        ("fake_torino", "small", 3): (18, 12),
        ("fake_brisbane", "small", 3): (-26, -15),
        ("fake_fez", "medium", 1): (14, 12),
        ("fake_fez", "medium", 3): (-4, 12),
    }
    for b in ("ibm_fez", "fake_fez", "fake_torino", "fake_brisbane"):
        sb = noisy[noisy["backend"] == b].sort_values("isa_2q_count")
        if sb.empty:
            continue
        st = BACKEND_STYLE[b]
        ms = 12 if b == "ibm_fez" else 7
        ax.errorbar(sb["isa_2q_count"], sb["peak_p_opt"], yerr=sb["peak_p_opt_stderr"],
                    fmt=st["marker"] + "-", color=st["color"], lw=1.8, ms=ms, capsize=3, label=st["label"])
        for _, r in sb.iterrows():
            tag = f"{r['tier'][0].upper()}-nt{r['n_trot']}"
            off = stagger.get((b, r["tier"], int(r["n_trot"])), (0, 9))
            ax.annotate(tag, (r["isa_2q_count"], r["peak_p_opt"]),
                        xytext=off, textcoords="offset points",
                        ha="center", fontsize=7.6, color=st["color"], fontweight="bold")

    ax.set_xscale("log")
    ax.set_xlabel("Transpiled ISA 2-qubit gate count (log scale)")
    ax.set_ylabel("Peak P(optimal tour)")
    ax.set_ylim(-0.07, 0.50)
    ax.set_title("Noise Wall: Optimal-Tour Probability vs. Heavy-Hex 2Q Gates")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=8.5, loc="upper right", framealpha=0.92)

    fig.tight_layout(rect=[0, 0, 1, 0.92])
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=180)
    plt.close(fig)


def write_markdown(df_sum, md_path):
    lines = [
        "# Delivery Route (TSP) BF-DCQO: Ideal Statevector vs. IBM Noisy Hardware",
        "",
        "| Tier (stops, qubits) | Backend | Mode | `n_trot` | Rounds × Shots | ISA 2Q (overhead) | d2q | Peak `P(opt)` | Retention | Peak Valid | Best km (ratio) | Exact Opt? |",
        "| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |",
    ]
    for _, r in df_sum.iterrows():
        ret = f"{r['peak_retention_pct']:.1f}%" if pd.notna(r["peak_retention_pct"]) else "—"
        bkm = f"{r['best_so_far_km']:.1f} ({r['best_km_ratio']:.3f}×)" if pd.notna(r["best_so_far_km"]) else "—"
        lines.append(
            f"| {r['tier']} ({r['n_stops']}s, {r['qubits']}q) | `{r['backend']}` | {r['mode']} | {r['n_trot']} | "
            f"{r['rounds']} × {r['shots_per_round']} | {int(r['isa_2q_count'])} {r['isa_2q_gate']} ({r['isa_2q_overhead_x']:.2f}×) | "
            f"{int(r['isa_depth_2q'])} | {r['peak_p_opt']:.4f} | {ret} | {100 * r['peak_p_valid']:.1f}% | "
            f"{bkm} | {'Yes' if r['answer_is_opt'] else 'No'} |"
        )
    lines.append("")
    md_path.write_text("\n".join(lines))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--variant", default=DEFAULT_VARIANT)
    args = ap.parse_args()

    runs = load_route_runs(args.variant)
    if not runs:
        raise SystemExit("No route BF-DCQO JSONs found.")

    df_round, df_sum = build_tables(runs)
    out_dir = RESULTS / "ibm" / "route"
    out_dir.mkdir(parents=True, exist_ok=True)
    fig_dir = FIGURES / "quantum" / "ibm" / "route"
    fig_dir.mkdir(parents=True, exist_ok=True)

    round_csv = out_dir / f"tsp_bfdcqo_round_comparison_{args.variant}.csv"
    sum_csv = out_dir / f"tsp_bfdcqo_summary_{args.variant}.csv"
    md_path = out_dir / f"tsp_bfdcqo_comparison_{args.variant}.md"

    df_round.to_csv(round_csv, index=False)
    df_sum.to_csv(sum_csv, index=False)
    write_markdown(df_sum, md_path)

    for tier in ("small", "medium"):
        if (df_round["tier"] == tier).any():
            plot_tier_comparison(df_round, tier, fig_dir / f"tsp_bfdcqo_{tier}_ideal_vs_noisy.png")
    plot_summary(df_sum, fig_dir / "tsp_bfdcqo_ideal_vs_noisy_summary.png")

    print(f"-> {round_csv}")
    print(f"-> {sum_csv}")
    print(f"-> {md_path}")
    print(f"-> {fig_dir}/tsp_bfdcqo_*_ideal_vs_noisy*.png")


if __name__ == "__main__":
    main()
