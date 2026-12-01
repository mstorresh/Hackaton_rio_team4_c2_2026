"""Penalty QAOA for CRAS site selection on IBM Quantum noisy simulators and real QPUs.

Evaluates the pre-optimised Penalty QAOA circuits (from src.quantum.qiskit.qaoa) on:
    fake      local AerSimulator with an IBM fake-backend noise model (default: FakeFez, 0 QPU min)
    live-sim  local AerSimulator with the live calibration noise model of an IBM QPU (0 QPU min)
    qpu       real IBM Quantum hardware via qiskit-ibm-runtime SamplerV2 (consumes QPU time;
              can also be enabled with --real-hardware)
    ideal     local noiseless AerSimulator shot sampling (sanity check against statevector)

IBM Quantum credentials for live-sim / --real-hardware are loaded from a local `.env` file
(see `.env.example`; NEVER commit `.env` to git). Supported variables:
    QISKIT_IBM_TOKEN     IBM Cloud API key (required when not using a saved account)
    QISKIT_IBM_CHANNEL   e.g. ibm_quantum_platform (default if token is set)
    QISKIT_IBM_INSTANCE  IBM Cloud CRN / instance name
    QISKIT_IBM_URL       optional custom endpoint URL

The loader checks `--env-file`, then `<repo>/.env`, then `<repo>/../.env`, without overriding
already-exported environment variables and without ever writing secrets to logs or outputs.

Circuits are built with the exact same QUBO terms, penalty lambda and angles loaded from
results/quantum/<tier>/<variant>/qaoa_x_gibbs.json, transpiled to the target backend's ISA with
generate_preset_pass_manager, and executed via SamplerV2. Every sampled bitstring is scored with
the true objective F(S) = sum_i w_i max_{j in S} G_ij (never with the QUBO energy alone).

Usage (from the repository root):
    python -m src.quantum.qiskit.ibm_qaoa --tier small --backend FakeFez --plot
    python -m src.quantum.qiskit.ibm_qaoa --list-backends
    python -m src.quantum.qiskit.ibm_qaoa --tier small --mode live-sim --backend ibm_fez --plot
    python -m src.quantum.qiskit.ibm_qaoa --tier small --real-hardware --depths 1 2 --dry-run
    python -m src.quantum.qiskit.ibm_qaoa --tier small --real-hardware --depths 1 2 --dd --twirling --plot

Writes:
    results/ibm/<tier>/<variant>/qaoa_x_gibbs_<backend>[_<mode>][<tag>].json
    figures/quantum/ibm/qaoa_x_<tier>_<backend>[_<mode>][<tag>].png  (with --plot)
"""
import argparse
import json
import os
import time
from math import comb
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import qiskit
import qiskit_aer
import qiskit_ibm_runtime
from qiskit import QuantumCircuit
from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager
from qiskit_aer import AerSimulator
from qiskit_ibm_runtime import QiskitRuntimeService, SamplerV2, fake_provider

from src.core.instance import DEFAULT_VARIANT, load, newly_served, pauli_terms
from src.core.paths import FIGURES, RESULTS, ROOT
from src.quantum.qiskit.qaoa import energy_table, objective_table, qaoa_body, shots_to_99

TWO_QUBIT_GATES = ("cz", "ecr", "cx")


def load_dotenv(env_file=None):
    """Load KEY=VALUE pairs from `.env` into os.environ (never overwrites existing env vars).

    Searches: explicit `env_file` (if given), `<repo>/.env`, and `<repo>/../.env`.
    Returns the loaded Path or None. Secret values are never logged.
    """
    candidates = [Path(env_file)] if env_file else [ROOT / ".env", ROOT.parent / ".env"]
    for path in candidates:
        if not path.is_file():
            continue
        for raw in path.read_text().splitlines():
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            if line.startswith("export "):
                line = line[len("export "):].strip()
            if "=" not in line:
                continue
            key, val = line.split("=", 1)
            key = key.strip()
            val = val.strip()
            if len(val) >= 2 and val[0] == val[-1] and val[0] in ("'", '"'):
                val = val[1:-1]
            if key and val:
                os.environ.setdefault(key, val)
        return path
    return None


def build_runtime_service(channel=None, instance=None, env_file=None):
    """Initialise QiskitRuntimeService from `.env` / environment variables (or saved account)."""
    load_dotenv(env_file)
    token = os.environ.get("QISKIT_IBM_TOKEN")
    chan = channel or os.environ.get("QISKIT_IBM_CHANNEL")
    inst = instance or os.environ.get("QISKIT_IBM_INSTANCE")
    url = os.environ.get("QISKIT_IBM_URL")

    svc_kwargs = {}
    if token:
        svc_kwargs["token"] = token
        svc_kwargs["channel"] = chan or "ibm_quantum_platform"
    elif chan:
        svc_kwargs["channel"] = chan
    if inst:
        svc_kwargs["instance"] = inst
    if url:
        svc_kwargs["url"] = url

    try:
        return QiskitRuntimeService(**svc_kwargs)
    except Exception as exc:
        raise RuntimeError(
            f"Failed to connect to IBM Quantum Runtime ({type(exc).__name__}: {exc}). "
            "Check QISKIT_IBM_TOKEN / QISKIT_IBM_CHANNEL / QISKIT_IBM_INSTANCE in your local .env "
            "(see .env.example; never commit .env)."
        ) from exc


def resolve_backend(mode, backend_name, min_qubits, channel=None, instance=None, env_file=None):
    """Return (target_backend, execution_backend, backend_label, noise_source)."""
    if mode == "ideal":
        sim = AerSimulator()
        return None, sim, "ideal_aer", "none (noiseless AerSimulator)"

    if mode == "fake":
        name = backend_name or "FakeFez"
        cls = getattr(fake_provider, name, None)
        if cls is None:
            avail = sorted(k for k in dir(fake_provider) if k.startswith("Fake") and "Provider" not in k)
            raise ValueError(f"Unknown fake backend '{name}'. Available examples: {avail[:10]} ...")
        backend = cls()
        if backend.num_qubits < min_qubits:
            raise ValueError(f"{backend.name} has {backend.num_qubits} qubits, need >= {min_qubits}")
        sim = AerSimulator.from_backend(backend)
        return backend, sim, backend.name, f"AerSimulator.from_backend({name})"

    service = build_runtime_service(channel=channel, instance=instance, env_file=env_file)
    if backend_name and backend_name != "least_busy":
        backend = service.backend(backend_name)
    else:
        backend = service.least_busy(operational=True, simulator=False, min_num_qubits=min_qubits)

    if mode == "live-sim":
        sim = AerSimulator.from_backend(backend)
        return backend, sim, backend.name, f"AerSimulator.from_backend(live {backend.name})"
    if mode == "qpu":
        return backend, backend, backend.name, f"real IBM QPU ({backend.name})"
    raise ValueError(f"Unsupported mode: {mode}")


def build_penalty_qaoa_circuit(n, terms, depth, gammas, betas):
    """Build bound Penalty QAOA circuit (|+>^n -> cost/mixer layers -> measure_all)."""
    body, params = qaoa_body(n, terms, depth, "x")
    qc = QuantumCircuit(n)
    qc.h(range(n))
    qc.compose(body, inplace=True)
    qc.measure_all()
    angles = list(gammas) + list(betas)
    return qc.assign_parameters(dict(zip(params, angles)))


def transpile_to_isa(qc, target_backend, opt_level, seed):
    """Transpile circuit to target backend ISA (or return circuit for ideal Aer)."""
    if target_backend is None:
        return qc
    pm = generate_preset_pass_manager(
        backend=target_backend,
        optimization_level=opt_level,
        seed_transpiler=seed,
    )
    return pm.run(qc)


def isa_gate_summary(qc, opt_level):
    """Gate counts and two-qubit depth of a transpiled ISA circuit."""
    ops = {k: int(v) for k, v in qc.count_ops().items()}
    two_q_name = next((g for g in (*TWO_QUBIT_GATES, "rzz") if g in ops), None)
    two_q_count = int(sum(1 for instr in qc.data if instr.operation.num_qubits == 2))
    depth_2q = int(qc.depth(lambda instr: instr.operation.num_qubits == 2))
    active = len({qc.find_bit(q).index for instr in qc.data if instr.operation.name != "barrier"
                  for q in instr.qubits})
    return dict(
        num_qubits=int(qc.num_qubits),
        active_qubits=int(active),
        depth=int(qc.depth()),
        depth_2q=depth_2q,
        two_qubit_gate=two_q_name,
        two_qubit_count=two_q_count,
        total=int(sum(ops.values())),
        ops=ops,
        optimization_level=int(opt_level),
    )


def score_counts(inst, counts, E, F, F_sorted, opt_idx):
    """Score Qiskit little-endian measurement counts with the true objective F(S)."""
    feas = ~np.isnan(F)
    total_shots = int(sum(counts.values()))
    if total_shots == 0:
        raise RuntimeError("Sampler returned zero shots.")

    # Decode Qiskit bitstrings (little-endian: bit j = site j, so int(bits, 2) == basis_index(S)).
    states = np.fromiter((int(b.replace(" ", ""), 2) for b in counts), dtype=np.int64, count=len(counts))
    freqs = np.fromiter(counts.values(), dtype=np.int64, count=len(counts))

    energy = float((freqs @ E[states]) / total_shots)
    shots_opt = int(freqs[states == opt_idx].sum())
    p_opt = float(shots_opt / total_shots)
    p_opt_se = float(np.sqrt(p_opt * (1.0 - p_opt) / total_shots))

    good_mask = feas[states]
    good_states = states[good_mask]
    good_freqs = freqs[good_mask]
    shots_feasible = int(good_freqs.sum())
    p_feasible = float(shots_feasible / total_shots)
    p_feasible_se = float(np.sqrt(p_feasible * (1.0 - p_feasible) / total_shots))

    out = dict(
        energy=energy,
        p_opt=p_opt,
        p_opt_stderr=p_opt_se,
        p_opt_random=1.0 / (2 ** inst.n),
        p_opt_random_valid=1.0 / comb(inst.n, inst.p),
        shots_99=shots_to_99(p_opt),
        shots_99_random=shots_to_99(1.0 / comb(inst.n, inst.p)),
        p_feasible=p_feasible,
        p_feasible_stderr=p_feasible_se,
        p_feasible_random=comb(inst.n, inst.p) / (2 ** inst.n),
        expected_ratio_feasible=0.0,
        shots=total_shots,
        unique_bitstrings=int(len(counts)),
        shots_feasible=shots_feasible,
        shots_opt=shots_opt,
    )

    if shots_feasible > 0:
        good_F = F[good_states]
        out["expected_ratio_feasible"] = float((good_freqs @ good_F) / shots_feasible / F_sorted[0])

        best_i = int(np.argmax(good_F))
        best_state = int(good_states[best_i])
        best_indices = [j for j in range(inst.n) if (best_state >> j) & 1]
        res_new, insec_new = newly_served(inst, best_indices)
        out.update(
            best_set=[inst.sites[j] for j in best_indices],
            best_F=float(F[best_state]),
            best_ratio=float(F[best_state] / F_sorted[0]),
            best_rank=int((F_sorted > F[best_state] + 1e-9).sum()) + 1,
            best_newly_served_residents=res_new,
            best_newly_served_insecure=insec_new,
        )

        # Most likely feasible bitstring (break ties by higher F)
        order = np.lexsort((-good_F, -good_freqs))
        top_i = int(order[0])
        top_state = int(good_states[top_i])
        top_indices = [j for j in range(inst.n) if (top_state >> j) & 1]
        out.update(
            most_likely_set=[inst.sites[j] for j in top_indices],
            most_likely_ratio=float(F[top_state] / F_sorted[0]),
            most_likely_count=int(good_freqs[top_i]),
            most_likely_rank=int((F_sorted > F[top_state] + 1e-9).sum()) + 1,
        )

    return out


def configure_sampler(execution_backend, mode, seed, dd=False, twirling=False,
                      sim_method="automatic", precision="double"):
    """Build SamplerV2 for AerSimulator or real IBM QPU."""
    if mode in ("ideal", "fake", "live-sim"):
        execution_backend.set_options(
            seed_simulator=seed,
            method=sim_method,
            precision=precision,
            max_parallel_threads=0,
            max_parallel_shots=0,
        )
        return SamplerV2(mode=execution_backend)

    sampler = SamplerV2(mode=execution_backend)
    if dd:
        sampler.options.dynamical_decoupling.enable = True
        sampler.options.dynamical_decoupling.sequence_type = "XY4"
    if twirling:
        sampler.options.twirling.enable_gates = True
        sampler.options.twirling.enable_measure = True
    return sampler


def save_comparison_plot(out, path):
    """Plot ideal vs IBM noisy/QPU Penalty QAOA across depths."""
    rows = out["depths"]
    depths = [r["depth"] for r in rows]
    p_opt_ibm = [r["p_opt"] for r in rows]
    p_opt_se = [r["p_opt_stderr"] for r in rows]
    p_opt_id = [r["ideal"]["p_opt"] for r in rows]
    p_feas_ibm = [r["p_feasible"] for r in rows]
    p_feas_id = [r["ideal"]["p_feasible"] for r in rows]
    ratio_ibm = [r["expected_ratio_feasible"] for r in rows]
    ratio_id = [r["ideal"]["expected_ratio_feasible"] for r in rows]
    two_q = [r["isa_gates"]["two_qubit_count"] for r in rows]
    two_q_name = (rows[0]["isa_gates"]["two_qubit_gate"] or "2Q").upper()

    ink, ink2 = "#1f1f1f", "#6b6b6b"
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.3))

    # Panel 1: P(opt)
    ax = axes[0]
    ax.plot(depths, p_opt_id, color="#257de0", marker="o", linewidth=2, label="Ideal statevector")
    yerr_lo = [min(se, p * 0.9) if p > 0 else 0.0 for p, se in zip(p_opt_ibm, p_opt_se)]
    pos = [(d, p, lo, se) for d, p, lo, se in zip(depths, p_opt_ibm, yerr_lo, p_opt_se) if p > 0]
    if pos:
        ax.errorbar([x[0] for x in pos], [x[1] for x in pos],
                    yerr=[[x[2] for x in pos], [x[3] for x in pos]],
                    color="#f47230", marker="s", linewidth=2,
                    capsize=3, label=f"IBM {out['backend']} ({out['mode']})")
    ax.axhline(rows[0]["p_opt_random_valid"], color="#9c9c9c", linestyle="--", linewidth=1.4,
               label=f"Random valid set, 1/C({out['n']},{out['p']})")
    ax.axhline(rows[0]["p_opt_random"], color="#c4c4c4", linestyle=":", linewidth=1.3,
               label=f"Random bitstring, 2^-{out['n']}")
    ax.set_yscale("log")
    ax.set_ylabel("P(sampling exact optimum S*)", color=ink)
    ax.set_title("Optimum probability", loc="left", color=ink)

    # Panel 2: Feasible share
    ax = axes[1]
    ax.plot(depths, p_feas_id, color="#257de0", marker="o", linewidth=2)
    ax.plot(depths, p_feas_ibm, color="#f47230", marker="s", linewidth=2)
    ax.axhline(rows[0]["p_feasible_random"], color="#9c9c9c", linestyle="--", linewidth=1.4,
               label="Random bitstring")
    ax.set_ylim(0, max(0.7, max(p_feas_id + p_feas_ibm) * 1.15))
    ax.set_ylabel("Share of feasible samples (|S| = p)", color=ink)
    ax.set_title("Feasibility under noise", loc="left", color=ink)

    # Panel 3: Expected F / F* over feasible samples + 2Q gate annotations
    ax = axes[2]
    ax.plot(depths, ratio_id, color="#257de0", marker="o", linewidth=2)
    ax.plot(depths, ratio_ibm, color="#f47230", marker="s", linewidth=2)
    for d, y, g in zip(depths, ratio_ibm, two_q):
        ax.annotate(f"{g} {two_q_name}", (d, y), xytext=(0, -14), textcoords="offset points",
                    ha="center", fontsize=8, color=ink2)
    ax.set_ylim(0.35, 1.02)
    ax.set_ylabel("Expected F / F(S*) over feasible shots", color=ink)
    ax.set_title(f"Solution quality & ISA {two_q_name} count", loc="left", color=ink)

    for ax in axes:
        ax.set_xticks(depths)
        ax.set_xlabel("QAOA depth (layers)", color=ink)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        for side in ("left", "bottom"):
            ax.spines[side].set_color(ink2)
        ax.tick_params(colors=ink2, labelcolor=ink)
        ax.grid(axis="y", color="#e6e6e6", linewidth=0.8)
        ax.set_axisbelow(True)

    handles, labels = axes[0].get_legend_handles_labels()
    fig.suptitle(
        f"Penalty QAOA on {out['tier']} tier (N={out['n']}, p={out['p']}, {out['shots']} shots) — "
        f"Ideal vs {out['backend']} ({out['mode']})",
        y=0.98, fontsize=11, color=ink,
    )
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, 0.915),
               ncol=4, frameon=False, fontsize=9, labelcolor=ink)
    fig.tight_layout(rect=(0, 0, 1, 0.84))
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150)
    plt.close(fig)


def save_multi_backend_plot(result_paths, path):
    """Overlay ideal statevector and multiple IBM backend runs from saved JSON files."""
    runs = [json.loads(Path(p).read_text()) for p in result_paths]
    if not runs:
        return
    base = max(runs, key=lambda r: len(r["depths"]))
    depths = [r["depth"] for r in base["depths"]]
    ink, ink2 = "#1f1f1f", "#6b6b6b"
    sim_palette = ["#16a34a", "#f47230", "#7c3aed", "#d97706"]
    sim_markers = ["^", "s", "D", "v"]

    fig, axes = plt.subplots(1, 3, figsize=(15, 4.5))
    p_opt_id = [r["ideal"]["p_opt"] for r in base["depths"]]
    p_feas_id = [r["ideal"]["p_feasible"] for r in base["depths"]]
    ratio_id = [r["ideal"]["expected_ratio_feasible"] for r in base["depths"]]

    axes[0].plot(depths, p_opt_id, color="#257de0", marker="o", linewidth=2.2, label="Ideal statevector")
    axes[1].plot(depths, p_feas_id, color="#257de0", marker="o", linewidth=2.2)
    axes[2].plot(depths, ratio_id, color="#257de0", marker="o", linewidth=2.2)

    sim_idx = 0
    for run in runs:
        ds = [r["depth"] for r in run["depths"]]
        p_opt = [r["p_opt"] for r in run["depths"]]
        p_se = [r["p_opt_stderr"] for r in run["depths"]]
        p_feas = [r["p_feasible"] for r in run["depths"]]
        ratio = [r["expected_ratio_feasible"] for r in run["depths"]]
        if run["mode"] == "qpu":
            col, mk, lw, ms = "#dc2626", "*", 2.4, 9
        else:
            col, mk, lw, ms = sim_palette[sim_idx % len(sim_palette)], sim_markers[sim_idx % len(sim_markers)], 1.8, 6
            sim_idx += 1
        two_q_name = (run["depths"][0]["isa_gates"]["two_qubit_gate"] or "2Q").upper()
        mode_tag = "" if run["mode"] == "fake" else f" {run['mode']}"
        lbl = f"{run['backend']}{mode_tag} ({two_q_name})"
        yerr_lo = [min(se, p * 0.9) if p > 0 else 0.0 for p, se in zip(p_opt, p_se)]
        axes[0].errorbar(ds, p_opt, yerr=[yerr_lo, p_se], color=col, marker=mk, markersize=ms,
                         linewidth=lw, capsize=3, label=lbl)
        axes[1].plot(ds, p_feas, color=col, marker=mk, markersize=ms, linewidth=lw)
        axes[2].plot(ds, ratio, color=col, marker=mk, markersize=ms, linewidth=lw)

    axes[0].axhline(base["depths"][0]["p_opt_random_valid"], color="#9c9c9c", linestyle="--", linewidth=1.3,
                    label=f"Random valid, 1/C({base['n']},{base['p']})")
    axes[0].axhline(base["depths"][0]["p_opt_random"], color="#c4c4c4", linestyle=":", linewidth=1.2,
                    label=f"Random bitstring, 2^-{base['n']}")
    axes[0].set_yscale("log")
    axes[0].set_ylabel("P(sampling exact optimum S*)", color=ink)
    axes[0].set_title("Optimum probability", loc="left", color=ink)

    axes[1].axhline(base["depths"][0]["p_feasible_random"], color="#9c9c9c", linestyle="--", linewidth=1.3)
    axes[1].set_ylim(0, max(0.7, max(p_feas_id) * 1.15))
    axes[1].set_ylabel("Share of feasible samples (|S| = p)", color=ink)
    axes[1].set_title("Feasibility under noise", loc="left", color=ink)

    axes[2].set_ylim(0.55, 1.0)
    axes[2].set_ylabel("Expected F / F(S*) over feasible shots", color=ink)
    axes[2].set_title("Solution quality over feasible shots", loc="left", color=ink)

    for ax in axes:
        ax.set_xticks(depths)
        ax.set_xlabel("QAOA depth (layers)", color=ink)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        for side in ("left", "bottom"):
            ax.spines[side].set_color(ink2)
        ax.tick_params(colors=ink2, labelcolor=ink)
        ax.grid(axis="y", color="#e6e6e6", linewidth=0.8)
        ax.set_axisbelow(True)

    handles, labels = axes[0].get_legend_handles_labels()
    fig.suptitle(
        f"Penalty QAOA on {base['tier']} tier (N={base['n']}, p={base['p']}, {base['shots']} shots) — "
        f"IBM Quantum hardware noise comparison",
        y=0.98, fontsize=11, color=ink,
    )
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, 0.915),
               ncol=min(len(labels), 6), frameon=False, fontsize=8.8, labelcolor=ink)
    fig.tight_layout(rect=(0, 0, 1, 0.84))
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150)
    plt.close(fig)


def run(args):
    inst = load(args.tier, args.variant)
    angles_path = Path(args.angles) if args.angles else (
        RESULTS / "quantum" / args.tier / args.variant / "qaoa_x_gibbs.json"
    )
    ref = json.loads(angles_path.read_text())
    if ref["mixer"] != "x":
        raise ValueError(f"Expected Penalty QAOA angles (mixer='x'), got mixer='{ref['mixer']}' in {angles_path}")
    if ref["tier"] != args.tier or ref["variant"] != args.variant:
        raise ValueError(f"Angles file is for {ref['tier']}/{ref['variant']}, requested {args.tier}/{args.variant}")

    terms = pauli_terms(
        inst,
        beta=ref["beta_distance"],
        lam=ref["lam"],
        penalty=True,
        three_body=ref["three_body"],
    )
    E = energy_table(terms, inst.n)
    F, F_sorted = objective_table(inst)
    opt_idx = int(np.nanargmax(F))
    opt_set = [inst.sites[j] for j in range(inst.n) if (opt_idx >> j) & 1]
    assert np.isclose(F_sorted[0], ref["F_opt"]), f"F_opt mismatch: {F_sorted[0]} vs {ref['F_opt']}"

    selected_rows = ref["depths"]
    if args.depths:
        wanted = set(args.depths)
        selected_rows = [r for r in ref["depths"] if r["depth"] in wanted]
        if not selected_rows:
            raise ValueError(f"None of requested depths {args.depths} found in {angles_path}")

    target_backend, exec_backend, backend_label, noise_source = resolve_backend(
        args.mode, args.backend, inst.n, channel=args.channel, instance=args.instance, env_file=args.env_file
    )

    isa_circuits = []
    transpile_info = []
    for row in selected_rows:
        t0 = time.time()
        qc = build_penalty_qaoa_circuit(inst.n, terms, row["depth"], row["gammas"], row["betas"])
        isa = transpile_to_isa(qc, target_backend, args.opt_level, args.seed)
        tr_sec = round(time.time() - t0, 2)
        gates = isa_gate_summary(isa, args.opt_level)
        isa_circuits.append(isa)
        transpile_info.append((tr_sec, gates))

    if args.dry_run:
        print(f"[DRY RUN] tier={inst.tier} (N={inst.n}, p={inst.p}) backend={backend_label} mode={args.mode}")
        for row, (tr_sec, g) in zip(selected_rows, transpile_info):
            print(f"  depth={row['depth']}: active={g['active_qubits']}/{g['num_qubits']}q, "
                  f"depth={g['depth']}, depth_2q={g['depth_2q']}, "
                  f"{g['two_qubit_gate'] or '2q'}={g['two_qubit_count']}, total={g['total']}, "
                  f"transpile={tr_sec}s")
        return None

    sampler = configure_sampler(
        exec_backend, args.mode, args.seed,
        dd=args.dd, twirling=args.twirling,
        sim_method=args.sim_method, precision=args.precision,
    )

    def _record_depth(row, tr_sec, gates, counts, ex_sec):
        m = score_counts(inst, counts, E, F, F_sorted, opt_idx)
        ideal_ref = dict(
            p_opt=row["p_opt"],
            p_feasible=row["p_feasible"],
            expected_ratio_feasible=row["expected_ratio_feasible"],
            shots_99=row["shots_99"],
            energy=row["energy"],
            cx=row["gates"]["cx"],
            depth=row["gates"]["depth"],
        )
        entry = dict(
            depth=row["depth"],
            gammas=row["gammas"],
            betas=row["betas"],
            gammas_scaled=row["gammas_scaled"],
            sigma=row["sigma"],
            transpile_seconds=tr_sec,
            exec_seconds=ex_sec,
            isa_gates=gates,
            ideal=ideal_ref,
            **m,
        )
        print(
            f"{inst.tier} [{backend_label}/{args.mode}] p={row['depth']}: "
            f"P(opt)={m['p_opt']:.4f}+/-{m['p_opt_stderr']:.4f} (ideal {ideal_ref['p_opt']:.4f}, "
            f"rand_valid {m['p_opt_random_valid']:.4f}), "
            f"feas={m['p_feasible']:.3f} (ideal {ideal_ref['p_feasible']:.3f}), "
            f"E[F/F*|feas]={m['expected_ratio_feasible']:.4f} (ideal {ideal_ref['expected_ratio_feasible']:.4f}), "
            f"best_rank={m.get('best_rank')}, top={m.get('most_likely_set')} ({m.get('most_likely_ratio', 0):.3f}), "
            f"2Q={gates['two_qubit_count']} (d2q={gates['depth_2q']}), {ex_sec:.1f}s",
            flush=True,
        )
        return entry

    # Batch all depths in one SamplerV2 job on real QPU (saves queue overhead);
    # run per-circuit locally so progress and per-depth timings stream immediately.
    depth_results = []
    job_id = None
    if args.mode == "qpu":
        t0 = time.time()
        job = sampler.run(isa_circuits, shots=args.shots)
        job_id = job.job_id()
        print(f"Submitted IBM QPU job {job_id} on {backend_label} ({len(isa_circuits)} circuits, {args.shots} shots)...",
              flush=True)
        result = job.result()
        total_exec_sec = round(time.time() - t0, 2)
        avg_sec = round(total_exec_sec / len(isa_circuits), 2)
        for i, (row, (tr_sec, gates)) in enumerate(zip(selected_rows, transpile_info)):
            counts = result[i].data.meas.get_counts()
            depth_results.append(_record_depth(row, tr_sec, gates, counts, avg_sec))
    else:
        for row, (tr_sec, gates), isa in zip(selected_rows, transpile_info, isa_circuits):
            t0 = time.time()
            counts = sampler.run([isa], shots=args.shots).result()[0].data.meas.get_counts()
            ex_sec = round(time.time() - t0, 2)
            depth_results.append(_record_depth(row, tr_sec, gates, counts, ex_sec))

    out = dict(
        tier=inst.tier,
        variant=inst.variant,
        n=inst.n,
        p=inst.p,
        sites=inst.sites,
        F_opt=float(F_sorted[0]),
        opt_set=opt_set,
        mixer="x",
        objective=ref["objective"],
        eta=ref["eta"],
        lam=ref["lam"],
        beta_distance=ref["beta_distance"],
        three_body=ref["three_body"],
        angles_from=str(angles_path.relative_to(RESULTS.parent)) if angles_path.is_relative_to(RESULTS.parent) else str(angles_path),
        mode=args.mode,
        backend=backend_label,
        noise_source=noise_source,
        job_id=job_id,
        dynamical_decoupling=bool(args.dd) if args.mode == "qpu" else False,
        twirling=bool(args.twirling) if args.mode == "qpu" else False,
        sim_method=args.sim_method if args.mode != "qpu" else None,
        precision=args.precision if args.mode != "qpu" else None,
        optimization_level=args.opt_level,
        shots=args.shots,
        seed=args.seed,
        qiskit=qiskit.__version__,
        qiskit_aer=qiskit_aer.__version__,
        qiskit_ibm_runtime=qiskit_ibm_runtime.__version__,
        depths=depth_results,
    )

    folder = RESULTS / "ibm" / args.tier / args.variant
    folder.mkdir(parents=True, exist_ok=True)
    mode_suffix = "" if args.mode == "fake" else f"_{args.mode}"
    stem = f"qaoa_x_gibbs_{backend_label}{mode_suffix}{args.tag}"
    out_path = folder / f"{stem}.json"
    out_path.write_text(json.dumps(out, indent=1))
    print(f"-> {out_path}", flush=True)

    if args.plot:
        fig_path = FIGURES / "quantum" / "ibm" / f"qaoa_x_{args.tier}_{backend_label}{mode_suffix}{args.tag}.png"
        save_comparison_plot(out, fig_path)
        print(f"-> {fig_path}", flush=True)

    return out


def list_live_backends(channel=None, instance=None, env_file=None):
    """List operational real IBM QPUs accessible with the `.env` credentials."""
    service = build_runtime_service(channel=channel, instance=instance, env_file=env_file)
    backends = sorted(service.backends(operational=True, simulator=False), key=lambda b: b.status().pending_jobs)
    if not backends:
        print("No operational real IBM QPU backends returned for this account/instance.")
        return
    print(f"Operational IBM QPUs ({len(backends)}):")
    for b in backends:
        st = b.status()
        two_q = [g for g in TWO_QUBIT_GATES if g in b.operation_names]
        print(f"  {b.name:20s}  qubits={b.num_qubits:3d}  2q={','.join(two_q):4s}  pending_jobs={st.pending_jobs}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tier", default="small", help="instance tier (small, medium, n06..n24)")
    ap.add_argument("--variant", default=DEFAULT_VARIANT, help="model variant")
    ap.add_argument("--angles", default=None, help="path to saved qaoa_x_gibbs.json")
    ap.add_argument("--depths", type=int, nargs="+", default=None, help="subset of depths to run (default: all)")
    ap.add_argument("--mode", choices=["fake", "live-sim", "qpu", "ideal"], default="fake",
                    help="fake: IBM fake-backend noisy Aer; live-sim: live QPU noise model in Aer; "
                         "qpu: real IBM QPU via SamplerV2; ideal: noiseless Aer shot sampling")
    ap.add_argument("--real-hardware", action="store_true",
                    help="run on a real IBM Quantum QPU (alias for --mode qpu; uses .env credentials)")
    ap.add_argument("--backend", default=None,
                    help="backend name (default FakeFez for fake; least_busy for live-sim/qpu)")
    ap.add_argument("--shots", type=int, default=4096, help="measurement shots per depth")
    ap.add_argument("--opt-level", type=int, default=3, choices=[0, 1, 2, 3], help="transpiler optimization level")
    ap.add_argument("--sim-method", default="automatic",
                    choices=["automatic", "statevector", "density_matrix", "matrix_product_state"],
                    help="Aer simulation method for local modes")
    ap.add_argument("--precision", default="double", choices=["single", "double"],
                    help="Aer floating-point precision (use 'single' to speed up 20-qubit noisy runs)")
    ap.add_argument("--seed", type=int, default=0, help="seed for transpiler and simulator")
    ap.add_argument("--dd", action="store_true", help="enable XY4 dynamical decoupling (qpu/--real-hardware mode)")
    ap.add_argument("--twirling", action="store_true",
                    help="enable gate + measurement Pauli twirling (qpu/--real-hardware mode)")
    ap.add_argument("--env-file", default=None,
                    help="path to .env file with QISKIT_IBM_* vars (default: auto-detect .env; never commit)")
    ap.add_argument("--channel", default=None, help="IBM Runtime channel override (default: QISKIT_IBM_CHANNEL)")
    ap.add_argument("--instance", default=None, help="IBM Runtime instance/CRN override (default: QISKIT_IBM_INSTANCE)")
    ap.add_argument("--list-backends", action="store_true",
                    help="list available real IBM QPUs using .env credentials and exit")
    ap.add_argument("--dry-run", action="store_true", help="transpile and print ISA circuit stats without running")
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
