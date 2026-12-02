"""BF-DCQO for the delivery route (TSP) on IBM Quantum noisy simulators and real QPUs.

Separate from CRAS site placement (src.quantum.qiskit.ibm_bfdcqo). Solves the delivery tour
CEASA-RJ -> the p open CRAS -> CEASA-RJ using the position encoding (p stops -> p^2 qubits,
depot fixed) and impulse-regime first-order counterdiabatic evolution of
src.quantum.qiskit.tsp_bfdcqo on:
    fake      local AerSimulator with an IBM fake-backend noise model (default: FakeFez)
    live-sim  local AerSimulator with the live calibration noise model of an IBM QPU
    qpu       real IBM Quantum hardware via qiskit-ibm-runtime SamplerV2 (--real-hardware)
    ideal     local noiseless AerSimulator shot sampling

In every round r = 1..rounds:
    1. Build the route BF-DCQO circuit from the current bias field b (starting at b = 0).
    2. Transpile to the target IBM backend's native ISA (optimization_level=3).
    3. Execute via AerSimulator (density_matrix for nq <= 12, parallel statevector for nq > 12)
       or SamplerV2 (on real IBM QPU).
    4. Score all sampled bitstrings against exact Held-Karp tour length L(x) and validity.
    5. Update the bias field b_j = <z_j> over the best alpha_cvar fraction of noisy shots by
       route QUBO energy, tracking the lowest-energy shot seen without using the answer key.

Usage (from the repository root):
    python -m src.quantum.qiskit.ibm_tsp_bfdcqo --tier small --backend FakeFez --n-trot 1 --plot
    python -m src.quantum.qiskit.ibm_tsp_bfdcqo --tier small --backend FakeFez --n-trot 3 --plot
    python -m src.quantum.qiskit.ibm_tsp_bfdcqo --tier medium --backend FakeFez --n-trot 1 --shots 256 --rounds 10 --precision single --plot
    python -m src.quantum.qiskit.ibm_tsp_bfdcqo --tier medium --real-hardware --backend ibm_fez --n-trot 1 --dry-run

Writes:
    results/ibm/route/<tier>/<variant>/tsp_bfdcqo_<backend>[_<mode>][_ntrot<k>][_nocd][_<sites>][<tag>].json
    figures/quantum/ibm/route/tsp_bfdcqo_<tier>_<backend>[_<mode>][_ntrot<k>][_nocd][_<sites>][<tag>].png
"""
import argparse
import json
import time
from itertools import permutations
from math import factorial
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import qiskit
import qiskit_aer
import qiskit_ibm_runtime

from src.classical.tsp import held_karp, optimum_sites, tour_length
from src.model.instance import DEFAULT_VARIANT, load
from src.paths import FIGURES, RESULTS
from src.quantum.qiskit.ibm_bfdcqo import bias_from_counts, execute_round_counts
from src.quantum.qiskit.ibm_qaoa import (
    isa_gate_summary,
    list_live_backends,
    resolve_backend,
    transpile_to_isa,
)
from src.quantum.qiskit.qaoa import shots_to_99
from src.quantum.qiskit.tsp_bfdcqo import TSPBFDCQO


def score_route_counts(tsp_qaoa, counts, names):
    """Score Qiskit measurement counts against exact TSP tour lengths and validity."""
    total = int(sum(counts.values()))
    if total == 0:
        raise ValueError("Empty counts dictionary")

    L, E, valid, opt_set = tsp_qaoa.L, tsp_qaoa.E, tsp_qaoa.valid, set(int(i) for i in tsp_qaoa.opt)
    n_stops, nq = tsp_qaoa.n_stops, tsp_qaoa.nq
    route_of = lambda b: ["CEASA", *(names[i] for i in tsp_qaoa.decode(b)), "CEASA"]

    shots_valid = 0
    shots_opt = 0
    sum_energy = 0.0
    sum_km_valid = 0.0
    best_valid_state = None
    best_valid_km = float("inf")
    most_likely_valid_state = None
    most_likely_valid_cnt = -1

    for bstr, cnt in counts.items():
        s = int(bstr.replace(" ", ""), 2)
        cnt = int(cnt)
        sum_energy += float(E[s]) * cnt
        if valid[s]:
            shots_valid += cnt
            km = float(L[s])
            sum_km_valid += km * cnt
            if s in opt_set:
                shots_opt += cnt
            if km < best_valid_km - 1e-12:
                best_valid_km = km
                best_valid_state = s
            if cnt > most_likely_valid_cnt:
                most_likely_valid_cnt = cnt
                most_likely_valid_state = s

    p_valid = shots_valid / total
    p_opt = shots_opt / total
    p_opt_se = float(np.sqrt(p_opt * (1.0 - p_opt) / total))
    p_valid_se = float(np.sqrt(p_valid * (1.0 - p_valid) / total))

    out = dict(
        energy=sum_energy / total,
        p_opt=p_opt,
        p_opt_stderr=p_opt_se,
        p_opt_random=len(opt_set) / (2 ** nq),
        p_opt_random_valid=len(opt_set) / factorial(n_stops),
        shots_99=shots_to_99(p_opt),
        shots_99_random_valid=shots_to_99(len(opt_set) / factorial(n_stops)),
        p_valid=p_valid,
        p_valid_stderr=p_valid_se,
        p_valid_random=factorial(n_stops) / (2 ** nq),
        expected_km_valid=(sum_km_valid / shots_valid) if shots_valid > 0 else None,
        mean_km_random_valid=float(np.nanmean(L)),
        shots=total,
        shots_valid=shots_valid,
        shots_opt=shots_opt,
        unique_bitstrings=len(counts),
    )
    if best_valid_state is not None:
        out.update(
            best_shot_route=route_of(best_valid_state),
            best_shot_km=float(best_valid_km),
            best_shot_ratio=float(best_valid_km / tsp_qaoa.L_opt),
        )
    if most_likely_valid_state is not None:
        out.update(
            most_likely_route=route_of(most_likely_valid_state),
            most_likely_km=float(L[most_likely_valid_state]),
        )
    return out


def load_or_run_ideal_route_reference(inst, sites, d, A, args):
    """Load matching noiseless ideal statevector route BF-DCQO JSON, or compute on the fly."""
    folder = RESULTS / "quantum" / inst.tier / inst.variant
    candidates = []
    if args.ideal_ref:
        candidates.append(Path(args.ideal_ref))
    elif not args.sites:
        if args.no_cd:
            candidates.append(folder / "tsp_bfdcqo_nocd.json")
        else:
            if args.n_trot == 3:
                candidates.append(folder / "tsp_bfdcqo.json")
            candidates.append(folder / f"tsp_bfdcqo_ntrot{args.n_trot}.json")

    for path in candidates:
        if not path.is_file():
            continue
        data = json.loads(path.read_text())
        if (
            data.get("n_trot") == args.n_trot
            and bool(data.get("cd", True)) == (not args.no_cd)
            and abs(float(data.get("hx", 0.5)) - args.hx) < 1e-12
            and abs(float(data.get("penalty_A", A)) - A) < 1e-6
            and list(data.get("stops", [])) == list(sites)
            and len(data.get("round_results", [])) >= args.rounds
        ):
            rel = str(path.relative_to(RESULTS.parent)) if path.is_relative_to(RESULTS.parent) else str(path)
            return data, rel

    m = TSPBFDCQO(d, A, args.hx, args.n_trot, list(sites), cd=not args.no_cd)
    b = np.zeros(m.n)
    rows = []
    for r in range(args.rounds):
        P, angles, gates = m.run_round(b)
        met = m.q.metrics(P, args.ideal_shots, args.seed + r, list(sites))
        b_next, low = m.new_bias(P, args.ideal_shots, args.seed + r, args.alpha)
        rows.append(dict(round=r + 1, bias=b.tolist(), cd_angles=angles, gates=gates,
                         lowest_energy_shot=m.describe(low)["route"], **met))
        b = b_next
    ref = dict(
        tier=inst.tier,
        variant=inst.variant,
        stops=list(sites),
        n_stops=len(sites),
        qubits=m.n,
        n_trot=args.n_trot,
        hx=args.hx,
        cd=not args.no_cd,
        shots=args.ideal_shots,
        round_results=rows,
    )
    return ref, "computed_on_the_fly (noiseless statevector)"


def save_route_round_plot(out, path):
    """Plot noiseless ideal statevector vs IBM noisy route BF-DCQO across rounds."""
    rows = out["round_results"]
    rounds = [r["round"] for r in rows]
    p_opt_ibm = [r["p_opt"] for r in rows]
    p_opt_se = [r["p_opt_stderr"] for r in rows]
    p_val_ibm = [r["p_valid"] for r in rows]
    p_val_se = [r["p_valid_stderr"] for r in rows]
    km_ibm = [r.get("expected_km_valid") for r in rows]

    p_opt_id = [r["ideal_reference"]["p_opt"] for r in rows]
    p_val_id = [r["ideal_reference"]["p_valid"] for r in rows]
    km_id = [r["ideal_reference"].get("expected_km_valid") for r in rows]

    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.4))
    title_mode = "Real QPU" if out["mode"] == "qpu" else f"Noisy Sim ({out['mode']})"
    fig.suptitle(
        f"Delivery Route BF-DCQO: Ideal Statevector vs {out['backend']} [{title_mode}] — "
        f"{out['tier']} ({out['n_stops']} stops, {out['qubits']}q, n_trot={out['n_trot']}, "
        f"ISA {out['isa_summary']['two_qubit_count']} {out['isa_summary']['two_qubit_gate']})",
        fontsize=11.5,
        fontweight="bold",
        y=0.98,
    )

    # Panel 1: P(optimal tour)
    ax = axes[0]
    ax.plot(rounds, p_opt_id, "o-", color="#1b9e77", lw=2.2, ms=6, label="Ideal statevector (no noise)")
    ax.errorbar(rounds, p_opt_ibm, yerr=p_opt_se, fmt="s-", color="#d95f02", lw=2.0, ms=5.5,
                capsize=3, label=f"{out['backend']} ({out['shots']} shots/r)")
    ax.axhline(rows[0]["p_opt_random_valid"], color="#7570b3", ls=":", lw=1.3,
               label=f"Random valid tour ({rows[0]['p_opt_random_valid']:.3f})")
    ax.set_xlabel("BF-DCQO round")
    ax.set_ylabel("P(optimal tour)")
    ax.set_title("Optimal-tour probability")
    ax.set_xticks(rounds)
    ax.set_ylim(0, max(max(p_opt_id), max(p_opt_ibm), 0.1) * 1.12)
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8.2, loc="best")

    # Panel 2: P(valid tour)
    ax = axes[1]
    ax.plot(rounds, [100 * v for v in p_val_id], "o-", color="#1b9e77", lw=2.2, ms=6, label="Ideal statevector")
    ax.errorbar(rounds, [100 * v for v in p_val_ibm], yerr=[100 * v for v in p_val_se],
                fmt="s-", color="#d95f02", lw=2.0, ms=5.5, capsize=3, label=out["backend"])
    ax.axhline(100 * rows[0]["p_valid_random"], color="#7570b3", ls=":", lw=1.3,
               label=f"Uniform random bits ({100 * rows[0]['p_valid_random']:.2f}%)")
    ax.set_xlabel("BF-DCQO round")
    ax.set_ylabel("Valid tours (%)")
    ax.set_title("Valid-tour rate (every stop once)")
    ax.set_xticks(rounds)
    ax.set_ylim(0, 105)
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8.2, loc="best")

    # Panel 3: Expected valid tour length (km)
    ax = axes[2]
    opt_km = out["optimal_km"]
    mean_rand = rows[0]["mean_km_random_valid"]
    ax.plot(rounds, km_id, "o-", color="#1b9e77", lw=2.2, ms=6, label="Ideal statevector")
    valid_r = [r for r, k in zip(rounds, km_ibm) if k is not None]
    valid_k = [k for k in km_ibm if k is not None]
    if valid_r:
        ax.plot(valid_r, valid_k, "s-", color="#d95f02", lw=2.0, ms=5.5, label=f"{out['backend']} (mean valid)")
    ax.axhline(opt_km, color="#2b8cbe", ls="--", lw=1.3, label=f"Held-Karp optimum ({opt_km:.1f} km)")
    ax.axhline(mean_rand, color="#7570b3", ls=":", lw=1.3, label=f"Random valid mean ({mean_rand:.1f} km)")
    ax.set_xlabel("BF-DCQO round")
    ax.set_ylabel("Tour length (km)")
    ax.set_title("Expected valid tour length (lower is better)")
    ax.set_xticks(rounds)
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8.0, loc="best")

    fig.tight_layout(rect=[0, 0, 1, 0.92])
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=180)
    plt.close(fig)


def output_paths(args, tier, backend_name, mode, sites):
    mode_tag = f"_{mode}" if mode != "fake" else ""
    ntrot_tag = f"_ntrot{args.n_trot}" if args.n_trot != 3 else ""
    nocd_tag = "_nocd" if args.no_cd else ""
    sites_tag = ("_" + "-".join(sites)) if args.sites else ""
    stem = f"tsp_bfdcqo_{backend_name.lower()}{mode_tag}{ntrot_tag}{nocd_tag}{sites_tag}{args.tag}"
    out_json = RESULTS / "ibm" / "route" / tier / args.variant / f"{stem}.json"
    out_fig = FIGURES / "quantum" / "ibm" / "route" / f"tsp_bfdcqo_{tier}_{backend_name.lower()}{mode_tag}{ntrot_tag}{nocd_tag}{sites_tag}{args.tag}.png"
    return out_json, out_fig


def run_route_ibm_bfdcqo(args, tier):
    inst = load(tier, args.variant)
    sites = list(args.sites) if args.sites else list(optimum_sites(tier, args.variant))
    if len(sites) > 5:
        raise SystemExit(f"{len(sites)} stops = {len(sites) ** 2} qubits: too large for exact statevector")

    nodes = [0] + [inst.sites.index(s) + 1 for s in sites]
    d = inst.d[np.ix_(nodes, nodes)]
    hk_tour, hk_km = held_karp(d)
    longest = max(tour_length(d, [0, *(i + 1 for i in p), 0]) for p in permutations(range(len(sites))))
    A = args.penalty_scale * longest

    mode = "qpu" if args.real_hardware else args.mode
    if mode == "qpu" and not args.dry_run:
        print(f"WARNING: --real-hardware enabled. Submitting route jobs to real IBM QPU ({args.backend or 'least_busy'}).",
              flush=True)

    target_backend, exec_backend, backend_name, backend_info = resolve_backend(
        mode, args.backend, len(sites) ** 2
    )
    m = TSPBFDCQO(d, A, args.hx, args.n_trot, sites, cd=not args.no_cd)
    ideal_ref, ideal_ref_src = load_or_run_ideal_route_reference(inst, sites, d, A, args)
    ideal_rows = {r["round"]: r for r in ideal_ref["round_results"]}

    sim_method = args.sim_method
    if sim_method == "auto":
        sim_method = "density_matrix" if m.n <= 12 else "statevector"

    out_json, out_fig = output_paths(args, tier, backend_name, mode, sites)
    out_json.parent.mkdir(parents=True, exist_ok=True)

    # Probe round-1 transpilation for ISA summary / dry-run
    qc0, _, _ = m.circuit(np.zeros(m.n))
    qc0.measure_all()
    isa0 = transpile_to_isa(qc0, target_backend, args.opt_level, args.transpile_seed)
    isa_sum = isa_gate_summary(isa0, args.opt_level)
    print(f"[{tier} route | {m.n}q ({len(sites)} stops) | {backend_name} | {mode} | n_trot={args.n_trot}] "
          f"ISA: {isa_sum['two_qubit_count']} {isa_sum['two_qubit_gate']} (d2q={isa_sum['depth_2q']}, "
          f"depth={isa_sum['depth']}, active_q={isa_sum['active_qubits']})", flush=True)

    if args.dry_run:
        print("Dry-run complete (no circuit executed).", flush=True)
        return None

    rows = []
    b = np.zeros(m.n)
    first_seen, best, best_round, stop_round, answer = None, None, None, None, None
    job_ids = []

    if args.resume and out_json.is_file():
        prev = json.loads(out_json.read_text())
        rows = prev.get("round_results", [])
        if rows:
            b = np.array(rows[-1]["next_bias"], dtype=float)
            first_seen = prev.get("first_round_opt_in_shots")
            best = prev.get("best_state_index")
            best_round = prev.get("best_state_round")
            stop_round = prev.get("stop_round")
            answer = prev.get("answer")
            job_ids = prev.get("job_ids", [])
            print(f"Resuming from {out_json} after round {len(rows)}/{args.rounds}", flush=True)

    start_round = len(rows)
    end_round = args.rounds
    if args.max_rounds_this_call is not None:
        end_round = min(args.rounds, start_round + args.max_rounds_this_call)

    for r in range(start_round, end_round):
        t0 = time.time()
        qc, _, angles = m.circuit(b)
        qc.measure_all()
        isa = transpile_to_isa(qc, target_backend, args.opt_level, args.transpile_seed)
        isa_r = isa_gate_summary(isa, args.opt_level)
        t_transpile = time.time() - t0

        t_exec0 = time.time()
        seed = args.seed + r
        counts, job_id = execute_round_counts(
            exec_backend, isa, mode, args.shots, seed, sim_method, args.precision,
            dd=args.dd, twirling=args.twirling,
        )
        t_exec = time.time() - t_exec0
        if job_id:
            job_ids.append(job_id)

        met = score_route_counts(m.q, counts, sites)
        if first_seen is None and met["shots_opt"] > 0:
            first_seen = r + 1

        b_next, low = bias_from_counts(counts, m.q.E, m.n, args.alpha)
        if best is None or m.q.E[low] < m.q.E[best] - 1e-12:
            best, best_round = low, r + 1

        if stop_round is None and (np.allclose(b_next, b, atol=1e-12) or r + 1 == args.rounds):
            stop_round = r + 1
            answer = dict(
                m.describe(best),
                found_in_round=best_round,
                stop_round=stop_round,
                shots_used=stop_round * args.shots,
                is_optimal=bool(best in set(int(i) for i in m.q.opt)),
            )

        id_r = ideal_rows.get(r + 1)
        ideal_cmp = None
        if id_r is not None:
            ideal_cmp = dict(
                p_opt=id_r["p_opt"],
                p_valid=id_r["p_valid"],
                expected_km_valid=id_r.get("expected_km_valid"),
                ideal_cx=id_r["gates"]["cx"],
                p_opt_delta=met["p_opt"] - id_r["p_opt"],
                p_opt_retention=(met["p_opt"] / id_r["p_opt"]) if id_r["p_opt"] > 0 else None,
            )

        row = dict(
            round=r + 1,
            bias=b.tolist(),
            next_bias=b_next.tolist(),
            cd_angles=angles,
            isa_gates=isa_r,
            transpile_s=round(t_transpile, 2),
            exec_s=round(t_exec, 2),
            seconds=round(time.time() - t0, 2),
            job_id=job_id,
            lowest_energy_shot=m.describe(low)["route"],
            best_so_far=m.describe(best)["route"],
            best_so_far_km=m.describe(best)["km"],
            ideal_reference=ideal_cmp,
            **met,
        )
        rows.append(row)

        id_str = f" (ideal {id_r['p_opt']:.4f})" if id_r is not None else ""
        km_str = f"{met['best_shot_km']:.1f}" if "best_shot_km" in met else "n/a"
        print(
            f"{tier} route {backend_name} ({mode}) r{r + 1:2d}/{args.rounds}: "
            f"P(opt)={met['p_opt']:.4f}+/-{met['p_opt_stderr']:.4f}{id_str}, "
            f"valid={100 * met['p_valid']:5.1f}%, best={km_str} km (opt {hk_km:.1f}), "
            f"{isa_r['two_qubit_count']} {isa_r['two_qubit_gate']}, {row['seconds']:.1f}s",
            flush=True,
        )

        # Checkpoint after every round
        out = dict(
            problem="delivery_route_tsp",
            tier=tier,
            variant=args.variant,
            stops=sites,
            n_stops=len(sites),
            qubits=m.n,
            distance="inst.d (detour factor x straight-line km)",
            optimal_route=["CEASA", *(sites[i - 1] for i in hk_tour[1:-1]), "CEASA"],
            optimal_km=hk_km,
            exact_solver="Held-Karp (src.classical.tsp)",
            optimal_bitstrings=len(m.q.opt),
            backend=backend_name,
            mode=mode,
            backend_info=backend_info,
            sim_method=sim_method if mode != "qpu" else "hardware",
            precision=args.precision if mode != "qpu" else "hardware",
            optimization_level=args.opt_level,
            transpile_seed=args.transpile_seed,
            dynamical_decoupling="XY4" if (mode == "qpu" and args.dd) else None,
            pauli_twirling=bool(mode == "qpu" and args.twirling),
            isa_summary=isa_sum,
            method="BF-DCQO (route TSP), impulse regime, first-order nested commutator" if not args.no_cd
            else "ablation: route bias-field loop with CD off",
            cd=not args.no_cd,
            penalty_A=A,
            penalty_scale=args.penalty_scale,
            longest_tour_km=longest,
            hamiltonian_scale=m.scale,
            hx=args.hx,
            n_trot=args.n_trot,
            rounds=args.rounds,
            rounds_completed=len(rows),
            alpha_cvar=args.alpha,
            shots=args.shots,
            seed=args.seed,
            ideal_reference_source=ideal_ref_src,
            first_round_opt_in_shots=first_seen,
            best_state_index=best,
            best_state_round=best_round,
            stop_round=stop_round,
            answer=answer,
            job_ids=job_ids,
            qiskit=qiskit.__version__,
            qiskit_aer=qiskit_aer.__version__,
            qiskit_ibm_runtime=qiskit_ibm_runtime.__version__,
            round_results=rows,
        )
        out_json.write_text(json.dumps(out, indent=1))
        b = b_next
        if args.stop and stop_round is not None:
            break

    if args.plot and rows:
        save_route_round_plot(out, out_fig)
        print(f"-> {out_fig}", flush=True)
    print(f"-> {out_json}", flush=True)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tier", nargs="+", default=["small"])
    ap.add_argument("--variant", default=DEFAULT_VARIANT)
    ap.add_argument("--sites", nargs="+", help="facility ids to visit (default: the tier's exact optimum)")
    ap.add_argument("--mode", choices=["fake", "live-sim", "ideal"], default="fake")
    ap.add_argument("--real-hardware", action="store_true", help="run on a real IBM QPU via SamplerV2")
    ap.add_argument("--backend", default=None, help="IBM backend name (default: FakeFez for fake)")
    ap.add_argument("--list-backends", action="store_true")
    ap.add_argument("--penalty-scale", type=float, default=1.0)
    ap.add_argument("--hx", type=float, default=0.5)
    ap.add_argument("--n-trot", type=int, default=3)
    ap.add_argument("--rounds", type=int, default=10)
    ap.add_argument("--alpha", type=float, default=0.1)
    ap.add_argument("--shots", type=int, default=1024)
    ap.add_argument("--ideal-shots", type=int, default=1024)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--transpile-seed", type=int, default=0)
    ap.add_argument("--opt-level", type=int, default=3, choices=[0, 1, 2, 3])
    ap.add_argument("--sim-method", default="auto", choices=["auto", "density_matrix", "statevector"])
    ap.add_argument("--precision", default="double", choices=["single", "double"])
    ap.add_argument("--no-cd", action="store_true")
    ap.add_argument("--stop", action="store_true")
    ap.add_argument("--dd", action="store_true", help="enable XY4 dynamical decoupling on real QPU")
    ap.add_argument("--twirling", action="store_true", help="enable Pauli twirling on real QPU")
    ap.add_argument("--resume", action="store_true", help="resume from existing checkpoint JSON")
    ap.add_argument("--max-rounds-this-call", type=int, default=None)
    ap.add_argument("--ideal-ref", default=None)
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--plot", action="store_true")
    ap.add_argument("--tag", default="")
    args = ap.parse_args()

    if args.list_backends:
        list_live_backends()
        return

    for tier in args.tier:
        run_route_ibm_bfdcqo(args, tier)


if __name__ == "__main__":
    main()
