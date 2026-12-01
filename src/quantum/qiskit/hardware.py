"""Hardware resource estimate: the main circuits compiled for a real device layout.

Every circuit we report is simulated exactly, with all-to-all connectivity. This script compiles the
same circuits, with the committed angles and bias fields, for two targets and counts what hardware
would execute:
    all_to_all   any pair of qubits can interact (trapped ions, neutral atoms): no SWAPs
    heavy_hex    IBM's heavy-hex lattice (57-qubit patch, CouplingMap.from_heavy_hex(5)): two-qubit
                 gates only between neighbours, so Qiskit's router inserts SWAPs (3 CX each)
Both use the basis {CX, RZ, SX, X} and Qiskit's transpiler at optimization_level 3, seed 0.

Circuits (one per row):
    qaoa_x   penalty QAOA, |+> start, X mixer, depths 1 and 4 (results/quantum/<tier>/.../qaoa_x_gibbs.json)
    qaoa_xy  XY-mixer QAOA layers, depths 1 and 4 (qaoa_xy_gibbs.json). The Dicke start state is loaded
             exactly in simulation and is not compiled here; a Bartschi-Eidenbenz circuit adds about
             5 N p CX (column dicke_cx_estimate)
    bfdcqo   one BF-DCQO round for site selection, with the last round's bias field (bfdcqo.json);
             the CD term grows with the bias, so this is the largest round
    bfdcqo_route  one route BF-DCQO round (tsp_bfdcqo.json, route-tuned h_x and A), last bias field
Instances: small (10 qubits), medium (20), the all-47 pooled stage (20, decompose.json), small and
medium routes (9 and 16 qubits).

Also printed, only as a rule of thumb (the noise-model runs are separate): the probability that a
circuit runs with no two-qubit error, (1 - e)^n_cx for e = 0.1 % and 0.5 %.

Usage (from the repository root):
    python -m src.quantum.qiskit.hardware

Writes results/quantum/hardware_resources.csv: target, circuit, instance, qubits (logical, and
physical used on heavy-hex), CX, depth, two-qubit depth, SWAP overhead (heavy-hex CX / all-to-all CX),
the no-error probabilities, and the compile settings.
"""
import json
import time
from itertools import permutations

import numpy as np
import pandas as pd
from qiskit import QuantumCircuit, transpile
from qiskit.providers.fake_provider import GenericBackendV2
from qiskit.transpiler import CouplingMap

from src.core.instance import DEFAULT_VARIANT, load, optimum_sites, pauli_terms
from src.core.paths import RESULTS
from src.core.routes import tour_length
from src.quantum.qiskit.bfdcqo import BFDCQO
from src.quantum.qiskit.decompose import subinstance
from src.quantum.qiskit.qaoa import BASIS, qaoa_body
from src.quantum.qiskit.tsp_bfdcqo import TSPBFDCQO

VARIANT = DEFAULT_VARIANT
SEED = 0
HEAVY_HEX = GenericBackendV2(num_qubits=57, coupling_map=CouplingMap.from_heavy_hex(5), basis_gates=BASIS, seed=SEED)
Q = RESULTS / "quantum"


def qaoa_circuit(inst, mixer, depth):
    run = json.loads((Q / inst.tier / VARIANT / f"qaoa_{mixer}_gibbs.json").read_text())
    row = next(r for r in run["depths"] if r["depth"] == depth)
    lam = run["lam"] if mixer == "x" else None
    terms = pauli_terms(inst, lam=lam, penalty=mixer == "x")
    body, params = qaoa_body(inst.n, terms, depth, mixer)
    qc = QuantumCircuit(inst.n)
    if mixer == "x":
        qc.h(range(inst.n))
    qc.compose(body.assign_parameters(dict(zip(params, row["gammas"] + row["betas"]))), inplace=True)
    return qc


def bfdcqo_circuit(inst, path):
    run = json.loads(path.read_text())
    m = BFDCQO(inst, run["lam"], run["hx"], run["n_trot"])
    return m.circuit(np.array(run["round_results"][-1]["bias"]))[0]


def route_circuit(tier):
    run = json.loads((Q / tier / VARIANT / "tsp_bfdcqo.json").read_text())
    inst = load(tier, VARIANT)
    sites = optimum_sites(tier, VARIANT)
    nodes = [0] + [inst.sites.index(s) + 1 for s in sites]
    d = inst.d[np.ix_(nodes, nodes)]
    m = TSPBFDCQO(d, run["penalty_A"], run["hx"], run["n_trot"], sites)
    return m.circuit(np.array(run["round_results"][-1]["bias"]))[0]


def counts(qc, target):
    t0 = time.time()
    kw = dict(backend=HEAVY_HEX) if target == "heavy_hex" else dict(basis_gates=BASIS)
    t = transpile(qc, optimization_level=3, seed_transpiler=SEED, **kw)
    ops = t.count_ops()
    cx = int(ops.get("cx", 0))
    used = len({t.find_bit(q).index for inst in t.data for q in inst.qubits})
    return dict(cx=cx, depth=t.depth(), depth_2q=t.depth(lambda g: g.operation.num_qubits == 2),
                physical_qubits=used, compile_s=round(time.time() - t0, 1))


def main():
    small, medium = load("small", VARIANT), load("medium", VARIANT)
    all47 = load("all47", VARIANT)
    dec = json.loads((Q / "all47" / VARIANT / "decompose.json").read_text())
    pool = subinstance(all47, [all47.sites.index(s) for s in dec["bfdcqo"]["pool"]], all47.p, "all47_pool")
    pool_run = dec["bfdcqo"]["stage2"]
    circuits = []
    for inst in (small, medium):
        for mixer in ("x", "xy"):
            for depth in (1, 4):
                circuits.append((f"qaoa_{mixer} depth {depth}", inst.tier, inst.n,
                                 5 * inst.n * inst.p if mixer == "xy" else 0, qaoa_circuit(inst, mixer, depth)))
        circuits.append(("bfdcqo round", inst.tier, inst.n, 0,
                         bfdcqo_circuit(inst, Q / inst.tier / VARIANT / "bfdcqo.json")))
    m = BFDCQO(pool, pool_run["lam"], dec["params"]["hx"], dec["params"]["n_trot"])
    circuits.append(("bfdcqo round", "all47 pooled stage", pool.n, 0, m.circuit(np.zeros(pool.n))[0]))
    for tier in ("small", "medium"):
        qc = route_circuit(tier)
        circuits.append(("bfdcqo_route round", f"{tier} route", qc.num_qubits, 0, qc))

    rows = []
    for name, instance, n, dicke, qc in circuits:
        base = None
        for target in ("all_to_all", "heavy_hex"):
            c = counts(qc, target)
            base = base or c["cx"]
            rows.append(dict(target=target, circuit=name, instance=instance, qubits=n, **c,
                             swap_overhead=round(c["cx"] / base, 2) if base else None,
                             dicke_cx_estimate=dicke,
                             p_no_2q_error_0p1=round(0.999 ** (c["cx"] + dicke), 4),
                             p_no_2q_error_0p5=round(0.995 ** (c["cx"] + dicke), 4),
                             basis="cx rz sx x", optimization_level=3, seed=SEED))
            r = rows[-1]
            print(f"{target:10s} {name:22s} {instance:18s} {n:2d} q: {r['cx']:6d} CX, depth {r['depth']:6d} "
                  f"(2q {r['depth_2q']:5d}), x{r['swap_overhead']}, {r['compile_s']}s", flush=True)
    path = Q / "hardware_resources.csv"
    pd.DataFrame(rows).to_csv(path, index=False)
    print(f"-> {path}")


if __name__ == "__main__":
    main()
