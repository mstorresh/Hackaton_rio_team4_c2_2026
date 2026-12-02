"""BF-DCQO for CRAS site selection on IBM Quantum noisy simulators and real QPUs.

Runs the full closed-loop Bias-Field Digitized Counterdiabatic Quantum Optimization
(Cadavid, Hegade et al. 2025; same Ising Hamiltonian, schedule, and CVaR bias update as
src.quantum.qiskit.bfdcqo) on:
    fake      local AerSimulator with an IBM fake-backend noise model (default: FakeFez)
    live-sim  local AerSimulator with the live calibration noise model of an IBM QPU
    qpu       real IBM Quantum hardware via qiskit-ibm-runtime SamplerV2 (--real-hardware)
    ideal     local noiseless AerSimulator shot sampling (sanity check against statevector)

In every round r = 1..rounds:
    1. Build the BF-DCQO circuit from the current bias field b (starting at b = 0).
    2. Transpile to the target IBM backend's native ISA (optimization_level=3).
    3. Execute via AerSimulator (density_matrix for N <= 12, parallel statevector for N > 12)
       or SamplerV2 (on real IBM QPU).
    4. Score all sampled bitstrings with the true objective F(S) = sum_i w_i max_{j in S} G_ij.
    5. Update the bias field b_j = <z_j> over the best alpha_cvar fraction of noisy shots by
       QUBO energy, and track the lowest-energy shot seen so far without using the optimum.

Results are compared round-by-round against the noiseless ideal statevector BF-DCQO baseline
(from results/quantum/<tier>/<variant>/bfdcqo[_ntrot<k>].json, or computed on the fly if
absent). Checkpoints are saved after each round so long 20-qubit noisy runs can use --resume.

Usage (from the repository root):
    python -m src.quantum.qiskit.ibm_bfdcqo --tier small --backend FakeFez --plot
    python -m src.quantum.qiskit.ibm_bfdcqo --tier small --backend FakeFez --n-trot 1 --plot
    python -m src.quantum.qiskit.ibm_bfdcqo --tier medium --backend FakeFez --n-trot 1 --shots 64 --rounds 6 --precision single --plot
    python -m src.quantum.qiskit.ibm_bfdcqo --tier small --mode live-sim --backend ibm_fez --plot
    python -m src.quantum.qiskit.ibm_bfdcqo --tier small --real-hardware --n-trot 1 --dry-run

Writes:
    results/ibm/<tier>/<variant>/bfdcqo_<backend>[_<mode>][_ntrot<k>][_nocd][<tag>].json
    figures/quantum/ibm/bfdcqo_<tier>_<backend>[_<mode>][_ntrot<k>][_nocd][<tag>].png  (with --plot)
"""
import argparse
import json
import os
import time
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import qiskit
import qiskit_aer
import qiskit_ibm_runtime
from qiskit_ibm_runtime import SamplerV2

from src.core.instance import DEFAULT_VARIANT, load
from src.core.paths import FIGURES, RESULTS
from src.quantum.qiskit.bfdcqo import BFDCQO
from src.quantum.qiskit.ibm_qaoa import (
    isa_gate_summary,
    list_live_backends,
    resolve_backend,
    score_counts,
    transpile_to_isa,
)


def bias_from_counts(counts, E, n, alpha_cvar):
    """Compute next bias b_j = <z_j> over best alpha_cvar fraction of shots by QUBO energy."""
    states = np.fromiter((int(b.replace(" ", ""), 2) for b in counts), dtype=np.int64, count=len(counts))
    freqs = np.fromiter(counts.values(), dtype=np.int64, count=len(counts))
    draws = np.repeat(states, freqs)
    k = max(1, int(alpha_cvar * len(draws)))
    best = draws[np.argsort(E[draws], kind="stable")[:k]]
    bits = (best[:, None] >> np.arange(n)) & 1
    return (1 - 2 * bits).mean(axis=0), int(best[0])


def load_or_run_ideal_reference(inst, args):
    """Load matching noiseless ideal statevector BF-DCQO reference JSON, or compute it."""
    folder = RESULTS / "quantum" / inst.tier / inst.variant
    candidates = []
    if args.ideal_ref:
        candidates.append(Path(args.ideal_ref))
    else:
        if args.no_cd:
            candidates.append(folder / "bfdcqo_nocd.json")
        else:
            if args.n_trot == 3 and args.beta == 0.0 and not args.three_body:
                candidates.append(folder / "bfdcqo.json")
            candidates.append(folder / f"bfdcqo_ntrot{args.n_trot}.json")

    for path in candidates:
        if not path.is_file():
            continue
        data = json.loads(path.read_text())
        if (
            data.get("n_trot") == args.n_trot
            and bool(data.get("cd", True)) == (not args.no_cd)
            and abs(float(data.get("hx", 0.25)) - args.hx) < 1e-12
            and abs(float(data.get("beta_distance", 0.0)) - args.beta) < 1e-12
            and bool(data.get("three_body", False)) == bool(args.three_body)
            and len(data.get("round_results", [])) >= args.rounds
        ):
            rel = str(path.relative_to(RESULTS.parent)) if path.is_relative_to(RESULTS.parent) else str(path)
            return data, rel

    # Compute exact noiseless statevector BF-DCQO reference with matching parameters
    m = BFDCQO(inst, args.lam, args.hx, args.n_trot, cd=not args.no_cd, beta=args.beta,
               three_body=args.three_body)
    b = np.zeros(inst.n)
    rows = []
    for r in range(args.rounds):
        P, angles, gates = m.run_round(b)
        met = m.q.metrics(P, args.ideal_shots, args.seed + r)
        b_next, low = m.new_bias(P, args.ideal_shots, args.seed + r, args.alpha)
        rows.append(dict(round=r + 1, bias=b.tolist(), cd_angles=angles, gates=gates,
                         lowest_energy_shot=m.describe(low)["sites"], **met))
        b = b_next
    ref = dict(
        tier=inst.tier,
        variant=inst.variant,
        n=inst.n,
        p=inst.p,
        n_trot=args.n_trot,
        hx=args.hx,
        cd=not args.no_cd,
        shots=args.ideal_shots,
        round_results=rows,
    )
    return ref, "computed_on_the_fly (noiseless statevector)"


def execute_round_counts(exec_backend, isa, mode, shots, seed, sim_method, precision,
                         dd=False, twirling=False):
    """Execute one ISA circuit and return (counts, job_id)."""
    if mode == "qpu":
        sampler = SamplerV2(mode=exec_backend)
        if dd:
            sampler.options.dynamical_decoupling.enable = True
            sampler.options.dynamical_decoupling.sequence_type = "XY4"
        if twirling:
            sampler.options.twirling.enable_gates = True
            sampler.options.twirling.enable_measure = True
        job = sampler.run([isa], shots=shots)
        job_id = job.job_id()
        counts = job.result()[0].data.meas.get_counts()
        return counts, job_id

    ncpu = os.cpu_count() or 4
    opts = dict(
        seed_simulator=seed,
        method=sim_method,
        precision=precision,
        max_parallel_threads=ncpu,
        max_parallel_shots=ncpu if sim_method == "statevector" else 1,
    )
    exec_backend.set_options(**opts)
    res = exec_backend.run(isa, shots=shots).result()
    return res.get_counts(), None


def save_round_plot(out, path):
    """Plot noiseless ideal statevector vs IBM noisy BF-DCQO across rounds."""
    rows = out["round_results"]
    rounds = [r["round"] for r in rows]
    p_opt_ibm = [r["p_opt"] for r in rows]
    p_opt_se = [r["p_opt_stderr"] for r in rows]
    p_opt_id = [r["ideal"]["p_opt"] for r in rows]
    p_feas_ibm = [r["p_feasible"] for r in rows]
    p_feas_id = [r["ideal"]["p_feasible"] for r in rows]
    ratio_ibm = [r["expected_ratio_feasible"] for r in rows]
    ratio_id = [r["ideal"]["expected_ratio_feasible"] for r in rows]
    best_ibm = [r["best_so_far_ratio"] for r in rows]
    best_id = [r["ideal"]["best_so_far_ratio"] for r in rows]

    two_q = rows[0]["isa_gates"]["two_qubit_count"]
    two_q_name = (rows[0]["isa_gates"]["two_qubit_gate"] or "2Q").upper()
    ideal_cx = rows[0]["ideal"]["cx"]

    ink, ink2 = "#1f1f1f", "#6b6b6b"
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.4))

    # Panel 1: P(opt)
    ax = axes[0]
    pos_id = [(rd, p) for rd, p in zip(rounds, p_opt_id) if p > 0]
    if pos_id:
        ax.plot([x[0] for x in pos_id], [x[1] for x in pos_id],
                color="#257de0", marker="o", linewidth=2.2,
                label=f"Ideal statevector ({ideal_cx} CX)")
    pos_ibm = [(rd, p, min(se, p * 0.9), se) for rd, p, se in zip(rounds, p_opt_ibm, p_opt_se) if p > 0]
    if pos_ibm:
        ax.errorbar([x[0] for x in pos_ibm], [x[1] for x in pos_ibm],
                    yerr=[[x[2] for x in pos_ibm], [x[3] for x in pos_ibm]],
                    color="#f47230", marker="s", linewidth=2.0, capsize=3,
                    label=f"IBM {out['backend']} ({out['mode']}, {two_q} {two_q_name})")
    else:
        ax.plot([], [], color="#f47230", marker="s", linewidth=2.0,
                label=f"IBM {out['backend']} (0 opt shots, {two_q} {two_q_name})")
    ax.axhline(rows[0]["p_opt_random_valid"], color="#9c9c9c", linestyle="--", linewidth=1.3,
               label=f"Random valid, 1/C({out['n']},{out['p']})")
    ax.axhline(rows[0]["p_opt_random"], color="#c4c4c4", linestyle=":", linewidth=1.2,
               label=f"Random bitstring, 2^-{out['n']}")
    ax.set_yscale("log")
    ax.set_ylabel("P(sampling exact optimum S*)", color=ink)
    ax.set_title("Optimum probability per round", loc="left", color=ink)

    # Panel 2: Feasibility
    ax = axes[1]
    ax.plot(rounds, p_feas_id, color="#257de0", marker="o", linewidth=2.2)
    ax.plot(rounds, p_feas_ibm, color="#f47230", marker="s", linewidth=2.0)
    ax.axhline(rows[0]["p_feasible_random"], color="#9c9c9c", linestyle="--", linewidth=1.3)
    ax.set_ylim(0, min(1.05, max(0.35, max(p_feas_id + p_feas_ibm) * 1.15)))
    ax.set_ylabel("Share of feasible samples (|S| = p)", color=ink)
    ax.set_title("Feasibility under noise", loc="left", color=ink)

    # Panel 3: Expected F/F* over feasible shots + best-so-far dashed lines
    ax = axes[2]
    ax.plot(rounds, ratio_id, color="#257de0", marker="o", linewidth=2.2, label="Mean F/F* (ideal)")
    ax.plot(rounds, ratio_ibm, color="#f47230", marker="s", linewidth=2.0, label="Mean F/F* (noisy)")
    ax.plot(rounds, best_id, color="#257de0", linestyle=":", linewidth=1.5, alpha=0.85, label="Best-so-far (ideal)")
    ax.plot(rounds, best_ibm, color="#f47230", linestyle=":", linewidth=1.5, alpha=0.85, label="Best-so-far (noisy)")
    ax.set_ylim(0.0, 1.05)
    ax.set_ylabel("True objective ratio F / F(S*)", color=ink)
    ax.set_title("Mean feasible quality & best-so-far", loc="left", color=ink)
    ax.legend(loc="lower right", frameon=False, fontsize=8, labelcolor=ink)

    for ax in axes:
        ax.set_xticks(rounds)
        ax.set_xlabel("BF-DCQO round", color=ink)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        for side in ("left", "bottom"):
            ax.spines[side].set_color(ink2)
        ax.tick_params(colors=ink2, labelcolor=ink)
        ax.grid(axis="y", color="#e6e6e6", linewidth=0.8)
        ax.set_axisbelow(True)

    handles, labels = axes[0].get_legend_handles_labels()
    fig.suptitle(
        f"BF-DCQO on {out['tier']} tier (N={out['n']}, p={out['p']}, n_trot={out['n_trot']}, "
        f"{out['shots']} shots/round) — Ideal vs {out['backend']} ({out['mode']})",
        y=0.98, fontsize=11, color=ink,
    )
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, 0.915),
               ncol=min(len(labels), 4), frameon=False, fontsize=8.8, labelcolor=ink)
    fig.tight_layout(rect=(0, 0, 1, 0.84))
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150)
    plt.close(fig)


def output_stem(backend_label, mode, n_trot, no_cd, tag):
    mode_suffix = "" if mode == "fake" else f"_{mode}"
    trot_suffix = "" if n_trot == 3 else f"_ntrot{n_trot}"
    cd_suffix = "_nocd" if no_cd else ""
    return f"bfdcqo_{backend_label}{mode_suffix}{trot_suffix}{cd_suffix}{tag}"


def run(args):
    inst = load(args.tier, args.variant)
    m = BFDCQO(inst, args.lam, args.hx, args.n_trot, cd=not args.no_cd, beta=args.beta,
               three_body=args.three_body)
    q = m.q
    opt_idx = q.opt
    opt_set = [inst.sites[j] for j in range(inst.n) if (opt_idx >> j) & 1]

    target_backend, exec_backend, backend_label, noise_source = resolve_backend(
        args.mode, args.backend, inst.n, channel=args.channel, instance=args.instance, env_file=args.env_file
    )

    # Pick fast exact simulator method automatically if requested
    sim_method = args.sim_method
    if sim_method == "automatic" and args.mode != "qpu":
        sim_method = "density_matrix" if inst.n <= 12 else "statevector"

    folder = RESULTS / "ibm" / args.tier / args.variant
    folder.mkdir(parents=True, exist_ok=True)
    stem = output_stem(backend_label, args.mode, args.n_trot, args.no_cd, args.tag)
    out_path = folder / f"{stem}.json"

    if args.dry_run:
        qc, O, angles = m.circuit(np.zeros(inst.n))
        qc.measure_all()
        t0 = time.time()
        isa = transpile_to_isa(qc, target_backend, args.opt_level, args.seed)
        tr_sec = round(time.time() - t0, 2)
        g = isa_gate_summary(isa, args.opt_level)
        print(f"[DRY RUN] tier={inst.tier} (N={inst.n}, p={inst.p}) backend={backend_label} mode={args.mode} "
              f"n_trot={args.n_trot} sim_method={sim_method}")
        print(f"  active={g['active_qubits']}/{g['num_qubits']}q, depth={g['depth']}, depth_2q={g['depth_2q']}, "
              f"{g['two_qubit_gate'] or '2q'}={g['two_qubit_count']}, total={g['total']}, transpile={tr_sec}s")
        return None

    ideal_ref, ideal_source = load_or_run_ideal_reference(inst, args)
    ideal_rows = ideal_ref["round_results"]
    ideal_best_so_far_ratio = []
    running_ideal_best = 0.0
    for ir in ideal_rows:
        running_ideal_best = max(running_ideal_best, float(ir.get("best_ratio") or 0.0))
        ideal_best_so_far_ratio.append(running_ideal_best)

    # Resume state if requested and checkpoint exists
    rows = []
    job_ids = []
    b = np.zeros(inst.n)
    first_seen = None
    best_state, best_round, stop_round, answer = None, None, None, None
    start_r = 0

    if args.resume and out_path.is_file():
        prev = json.loads(out_path.read_text())
        rows = prev.get("round_results", [])
        job_ids = prev.get("job_ids", [])
        start_r = len(rows)
        if start_r > 0:
            b = np.array(rows[-1]["bias_next"], dtype=float)
            first_seen = prev.get("first_round_opt_in_shots")
            best_state = prev.get("_best_state")
            best_round = prev.get("_best_round")
            stop_round = prev.get("_stop_round")
            answer = prev.get("answer")
            print(f"[RESUME] Loaded {start_r}/{args.rounds} completed rounds from {out_path}", flush=True)

    def _build_payload():
        ans = answer
        if ans is None and best_state is not None:
            ans = dict(
                m.describe(best_state),
                found_in_round=best_round,
                stop_round=len(rows),
                shots_used=len(rows) * args.shots,
                is_target=(best_state == opt_idx),
            )
        return dict(
            tier=inst.tier,
            variant=inst.variant,
            n=inst.n,
            p=inst.p,
            sites=inst.sites,
            F_opt=float(q.F_sorted[0]),
            opt_set=opt_set,
            opt_set_F=float(q.F[opt_idx]),
            method="BF-DCQO, impulse regime, first-order nested commutator" if not args.no_cd
            else "ablation: bias-field loop with CD evolution switched off",
            cd=not args.no_cd,
            lam=float(q.lam),
            beta_distance=float(args.beta),
            three_body=bool(args.three_body),
            hamiltonian_scale=float(m.scale),
            hx=float(args.hx),
            n_trot=int(args.n_trot),
            rounds=int(args.rounds),
            completed_rounds=len(rows),
            alpha_cvar=float(args.alpha),
            shots=int(args.shots),
            seed=int(args.seed),
            mode=args.mode,
            backend=backend_label,
            noise_source=noise_source,
            ideal_reference=ideal_source,
            ideal_shots=int(ideal_ref.get("shots", args.ideal_shots)),
            job_ids=job_ids,
            dynamical_decoupling=bool(args.dd) if args.mode == "qpu" else False,
            twirling=bool(args.twirling) if args.mode == "qpu" else False,
            sim_method=sim_method if args.mode != "qpu" else None,
            precision=args.precision if args.mode != "qpu" else None,
            optimization_level=int(args.opt_level),
            first_round_opt_in_shots=first_seen,
            shots_until_opt_seen=None if first_seen is None else first_seen * args.shots,
            answer=ans,
            _best_state=best_state,
            _best_round=best_round,
            _stop_round=stop_round,
            qiskit=qiskit.__version__,
            qiskit_aer=qiskit_aer.__version__,
            qiskit_ibm_runtime=qiskit_ibm_runtime.__version__,
            round_results=rows,
        )

    end_r = min(args.rounds, start_r + args.max_rounds_this_call) if args.max_rounds_this_call else args.rounds

    for r in range(start_r, end_r):
        t0 = time.time()
        qc, O, angles = m.circuit(b)
        qc.measure_all()
        t_tr0 = time.time()
        isa = transpile_to_isa(qc, target_backend, args.opt_level, args.seed)
        tr_sec = round(time.time() - t_tr0, 2)
        gates = isa_gate_summary(isa, args.opt_level)

        t_ex0 = time.time()
        counts, job_id = execute_round_counts(
            exec_backend, isa, args.mode, args.shots, args.seed + r,
            sim_method=sim_method, precision=args.precision,
            dd=args.dd, twirling=args.twirling,
        )
        ex_sec = round(time.time() - t_ex0, 2)
        if job_id is not None:
            job_ids.append(job_id)

        met = score_counts(inst, counts, q.E, q.F, q.F_sorted, opt_idx)
        if first_seen is None and met["shots_opt"] > 0:
            first_seen = r + 1

        b_next, low = bias_from_counts(counts, q.E, inst.n, args.alpha)
        if best_state is None or q.E[low] < q.E[best_state] - 1e-12:
            best_state, best_round = low, r + 1

        best_so_far_desc = m.describe(best_state)
        best_so_far_ratio = float(best_so_far_desc["F"] / q.F_sorted[0]) if best_so_far_desc["feasible"] else 0.0

        if stop_round is None and (np.array_equal(b_next, b) or r + 1 == args.rounds):
            stop_round = r + 1
            answer = dict(
                best_so_far_desc,
                found_in_round=best_round,
                stop_round=stop_round,
                shots_used=stop_round * args.shots,
                is_target=(best_state == opt_idx),
            )

        ir = ideal_rows[r] if r < len(ideal_rows) else ideal_rows[-1]
        ideal_entry = dict(
            p_opt=float(ir["p_opt"]),
            p_feasible=float(ir["p_feasible"]),
            expected_ratio_feasible=float(ir["expected_ratio_feasible"]),
            shots_99=float(ir["shots_99"]),
            energy=float(ir["energy"]),
            cx=int(ir["gates"]["cx"]),
            depth=int(ir["gates"]["depth"]),
            best_ratio=float(ir.get("best_ratio") or 0.0),
            best_so_far_ratio=float(ideal_best_so_far_ratio[r] if r < len(ideal_best_so_far_ratio) else ideal_best_so_far_ratio[-1]),
        )

        entry = dict(
            round=r + 1,
            bias=b.tolist(),
            bias_next=b_next.tolist(),
            cd_angles=[float(a) for a in angles],
            transpile_seconds=tr_sec,
            exec_seconds=ex_sec,
            total_seconds=round(time.time() - t0, 2),
            isa_gates=gates,
            ideal=ideal_entry,
            lowest_energy_shot=m.describe(low),
            best_so_far=best_so_far_desc,
            best_so_far_ratio=best_so_far_ratio,
            **met,
        )
        rows.append(entry)

        print(
            f"{inst.tier} BF-DCQO [{backend_label}/{args.mode} ntrot={args.n_trot}] r={r + 1}/{args.rounds}: "
            f"P(opt)={met['p_opt']:.4f}+/-{met['p_opt_stderr']:.4f} (ideal {ideal_entry['p_opt']:.4f}), "
            f"feas={met['p_feasible']:.3f} (ideal {ideal_entry['p_feasible']:.3f}), "
            f"E[F/F*|f]={met['expected_ratio_feasible']:.4f} (ideal {ideal_entry['expected_ratio_feasible']:.4f}), "
            f"best_so_far={best_so_far_ratio:.4f} (opt={best_state == opt_idx}), "
            f"2Q={gates['two_qubit_count']} (d2q={gates['depth_2q']}), {ex_sec:.1f}s",
            flush=True,
        )

        b = b_next
        out = _build_payload()
        out_path.write_text(json.dumps(out, indent=1))

        if args.stop and stop_round is not None:
            break

    out = _build_payload()
    out_path.write_text(json.dumps(out, indent=1))
    print(f"-> {out_path}", flush=True)

    if args.plot and rows:
        fig_path = FIGURES / "quantum" / "ibm" / f"bfdcqo_{args.tier}_{stem.removeprefix('bfdcqo_')}.png"
        save_round_plot(out, fig_path)
        print(f"-> {fig_path}", flush=True)

    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tier", default="small", help="instance tier (small, medium, n06..n24)")
    ap.add_argument("--variant", default=DEFAULT_VARIANT, help="model variant")
    ap.add_argument("--mode", choices=["fake", "live-sim", "qpu", "ideal"], default="fake",
                    help="fake: IBM fake-backend noisy Aer; live-sim: live QPU noise model in Aer; "
                         "qpu: real IBM QPU via SamplerV2; ideal: noiseless Aer shot sampling")
    ap.add_argument("--real-hardware", action="store_true",
                    help="run on a real IBM Quantum QPU (alias for --mode qpu)")
    ap.add_argument("--backend", default=None,
                    help="backend name (default FakeFez for fake; least_busy for live-sim/qpu)")
    ap.add_argument("--lam", type=float, default=None, help="penalty; default 1.05 lambda_min")
    ap.add_argument("--beta", type=float, default=0.0, help="delivery-cost weight in the QUBO")
    ap.add_argument("--hx", type=float, default=0.25, help="transverse field of H_i")
    ap.add_argument("--n-trot", type=int, default=3, help="Trotter steps (3 = default ideal; 1 = shallow hardware)")
    ap.add_argument("--rounds", type=int, default=10, help="bias-field iterations")
    ap.add_argument("--alpha", type=float, default=0.1, help="CVaR fraction for bias update")
    ap.add_argument("--shots", type=int, default=1024, help="measurement shots per round")
    ap.add_argument("--ideal-shots", type=int, default=1024, help="shots for on-the-fly ideal reference")
    ap.add_argument("--ideal-ref", default=None, help="optional path to ideal statevector BF-DCQO JSON")
    ap.add_argument("--opt-level", type=int, default=3, choices=[0, 1, 2, 3], help="transpiler opt level")
    ap.add_argument("--sim-method", default="automatic",
                    choices=["automatic", "statevector", "density_matrix", "matrix_product_state"],
                    help="Aer simulation method (automatic: density_matrix for N<=12, statevector for N>12)")
    ap.add_argument("--precision", default="double", choices=["single", "double"],
                    help="Aer floating-point precision (use 'single' for 20-qubit noisy runs)")
    ap.add_argument("--seed", type=int, default=0, help="seed for transpiler and simulator")
    ap.add_argument("--stop", action="store_true", help="stop when bias field repeats")
    ap.add_argument("--no-cd", action="store_true", help="ablation: skip CD evolution")
    ap.add_argument("--three-body", action="store_true", help="HUBO: add 3-body coverage terms")
    ap.add_argument("--dd", action="store_true", help="enable XY4 dynamical decoupling (qpu mode)")
    ap.add_argument("--twirling", action="store_true", help="enable gate + measurement Pauli twirling (qpu mode)")
    ap.add_argument("--env-file", default=None, help="path to .env file with QISKIT_IBM_* vars")
    ap.add_argument("--channel", default=None, help="IBM Runtime channel override")
    ap.add_argument("--instance", default=None, help="IBM Runtime instance/CRN override")
    ap.add_argument("--list-backends", action="store_true", help="list available real IBM QPUs and exit")
    ap.add_argument("--dry-run", action="store_true", help="transpile and print ISA circuit stats without running")
    ap.add_argument("--resume", action="store_true", help="resume from existing checkpoint JSON if present")
    ap.add_argument("--max-rounds-this-call", type=int, default=None,
                    help="optional cap on rounds executed in one invocation (for chunked --resume runs)")
    ap.add_argument("--plot", action="store_true", help="save comparison plot in figures/quantum/ibm/")
    ap.add_argument("--tag", default="", help="optional suffix for output files")
    args = ap.parse_args()
    if args.real_hardware:
        args.mode = "qpu"
    if args.list_backends:
        list_live_backends(channel=args.channel, instance=args.instance, env_file=args.env_file)
        return
    run(args)


if __name__ == "__main__":
    main()
