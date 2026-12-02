# Qiskit vs Ket: same results, different cost

Every quantum method in this project exists twice:
- in **Qiskit**, simulated with Qiskit Aer (`src/quantum/qiskit/`);
- in **[Ket](https://quantumket.org/)**, simulated with its dense simulator (`src/quantum/ket/`).

The two versions share the model, the angle search, the metrics and the seeds; only the circuits and the simulator differ. This report uses the runs in `results/quantum/` (Qiskit) and `results/quantum/ket/` (Ket) to answer three questions:

1. Do the two versions compute the same quantum state?
2. Do the full runs give the same answers?
3. What does each version cost, in gates and in time?

## Summary

- **Same states.** With the same inputs, the two output distributions differ by at most 1 × 10⁻¹⁴, which is rounding error. This holds for all six methods, from 6 to 22 qubits.
- **Same answers.** Some runs have no classical optimiser: BF-DCQO, QAOA with transferred angles, and multi-objective QAOA with the same angles. Ket reproduces all of them exactly on both tiers: the same P(opt) in every round, the same answer and the same stopping round. The Qiskit runs were made on another machine and operating system.
- **The variational QAOA runs** return the same best set or tour in both versions. P(opt) at the deeper layers differs because COBYLA ends on other angles. The committed Qiskit runs drift the same way when Qiskit itself is re-run on this machine, so the drift comes from the optimiser and its environment, not from the SDK.
- **Gates.** Ket uses the same CNOT count for the penalty (X-mixer) QAOA and for BF-DCQO. It uses more for the XY mixer (1.5×, plus a circuit for the Dicke start state) and for the swap mixer (2.4×, plus its start state).
- **Time.** On this machine, one exact simulation takes 2 to 22 times longer with Ket. For example, a 20-qubit penalty-QAOA circuit takes 4.0 s with Ket and 0.19 s with Qiskit.

So the choice of SDK does not change any result in this repository. Qiskit Aer is the faster option for long angle optimisations. Ket is an independent second implementation that confirms the simulations behind the results.

## 1. How the two versions differ

| | Qiskit | Ket |
|---|---|---|
| Simulator | Aer statevector, double precision | `Process(simulator="dense", precision="double")`, state read with `ket.dump` |
| Basis order | bit j = qubit j | the same: qubit j sits on `q[n-1-j]`, because Ket's first qubit is the most significant bit |
| XY mixer | `XXPlusYYGate(2β)` | `RXX(β)` then `RYY(β)`; XX and YY commute, so this is the same gate |
| Dicke start (XY QAOA) | loaded as an exact state | built by a circuit, `ket.qulib.prepare.dicke` |
| Route start (swap mixer) | loaded as an exact state | `ket.qulib.prepare.state` |
| Pauli algebra (BF-DCQO, swap mixer) | `SparsePauliOp` | Ket Hamiltonians and `ket.commutator`: same terms, coefficients and term order |
| exp(−i a O) | `PauliEvolutionGate` (Lie–Trotter, terms in order) | `ket.evolve`, one term at a time, in the same order |
| Gate counts | transpiled to {cx, rz, sx, x} | `ket.qulib.gate_count`, which also counts the start-state circuit |

## 2. Same states

`python -m src.quantum.analysis.qiskit_vs_ket` runs both versions on the same inputs as `src.quantum.analysis.check`: depth-3 QAOA with fixed angles, and one BF-DCQO round with a fixed non-zero bias field. It then compares the full output distributions. The table shows the largest |P_Qiskit − P_Ket| over all basis states.

| Method | Small tier | Medium tier |
|---|---|---|
| Site QAOA, X mixer | 3.5 × 10⁻¹⁶ (10 qubits) | 2.6 × 10⁻¹⁶ (20 qubits) |
| Site QAOA, XY mixer | 5.3 × 10⁻¹⁶ | 6.6 × 10⁻¹⁷ |
| Site BF-DCQO, one round | 2.0 × 10⁻¹⁶ | 9.9 × 10⁻¹⁷ |
| Route QAOA, X mixer | 3.7 × 10⁻¹⁶ (9 qubits) | 7.8 × 10⁻¹⁸ (16 qubits) |
| Route QAOA, swap mixer | 9.9 × 10⁻¹⁵ | 8.6 × 10⁻¹⁵ |
| Route BF-DCQO, one round | 2.5 × 10⁻¹⁶ | 7.3 × 10⁻¹⁷ |

Site QAOA on the scaling instances n06, n08, …, n22 (both mixers, depth 3) agrees to 2.3 × 10⁻¹⁵ or better. `python -m src.quantum.analysis.check` also runs one BF-DCQO round with the 3-body coverage terms on the medium tier (the small tier has none): the gap is 7.9 × 10⁻¹⁷. The swap mixer has the largest gap because Ket applies its 8 Pauli strings one at a time; even so, the gap is still rounding error.

## 3. Same answers

### Runs without a classical optimiser: exact reproductions

These runs depend only on the simulated probabilities and the fixed seeds. Each BF-DCQO round draws its shots from P with a fixed seed. Since the two versions' P agree to 10⁻¹⁵, they draw the same shots, compute the same bias field and run the same next round. The Ket runs use the settings of the current Qiskit runs: seed 0, 1,024 shots per round and 3 Trotter steps. Site selection uses h_x = 0.25. The route uses the tuned h_x = 0.5 and A = 1.0 × the longest tour (`src/quantum/qiskit/route_tuning.py`). The transferred-angle runs use the same angle file.

| Run | Tier | Final P(opt), Qiskit = Ket | Largest gap over all rounds or depths | Answer in both versions |
|---|---|---|---|---|
| Site BF-DCQO | small | 0.902 | 2 × 10⁻¹⁵ | S* (SA026 + SA054 + SA149), first seen in round 1, stops in round 4 |
| Site BF-DCQO | medium | 0.774 | 3 × 10⁻¹⁵ | S* (SA003 + SA013 + SA026 + SA149), round 2, stops in round 6 |
| Site BF-DCQO, with the 3-body terms (HUBO) | medium | 0.774 | 2 × 10⁻¹⁵ | S*, round 2, stops in round 6 |
| Site BF-DCQO, no CD | small | 0.0002 | 5 × 10⁻²⁰ | S*, round 2, stops in round 7 |
| Site BF-DCQO, no CD | medium | 0.043 | 1 × 10⁻¹⁷ | S*, round 4, stops in round 10 |
| Route BF-DCQO, route through S* | small | 0.872 | 1 × 10⁻¹⁵ | optimal tour, 135.6 km, round 1, stops in round 4 |
| Route BF-DCQO, route through S* | medium | 0.688 | 4 × 10⁻¹⁵ | optimal tour, 131.6 km, round 1, stops in round 7 |
| Route BF-DCQO, knee-set route | medium | 0.691 | 5 × 10⁻¹⁵ | optimal tour, 65.4 km, round 1, stops in round 6 |
| Route BF-DCQO, no CD, route through S* | small | 6 × 10⁻⁶ | 9 × 10⁻¹⁹ | optimal tour, round 1, stops in round 9 |
| Route BF-DCQO, no CD, route through S* | medium | 4 × 10⁻⁶ | 9 × 10⁻¹⁹ | optimal tour, round 4, stops in round 9 |
| Route BF-DCQO, no CD, knee-set route | medium | 3 × 10⁻⁸ | 1 × 10⁻¹⁹ | 69.5 km (optimum 65.4), round 3, stops in round 10 |
| Site QAOA, X mixer, small-tier angles transferred, depths 1–5 | medium | 0.0050 | 7 × 10⁻¹⁷ | S* is the best shot |
| Site QAOA, XY mixer, small-tier angles transferred, depths 1–5 | medium | 0.0127 | 6 × 10⁻¹⁶ | S* is the best shot |
| Multi-objective QAOA (hypervolume share) | small | 1.000 | 0 | all 7 front points |
| Multi-objective QAOA, same angles (hypervolume share) | medium | 0.9965 | 0 | 11 of the 14 front points, same 13 non-dominated sets |

Ket reproduces a wrong answer too. On the knee-set route, both versions of the no-CD ablation end on the same 69.5 km tour (the optimum is 65.4 km), in the same round. The 3-body run is listed for the medium tier only: the small tier has no 3-body terms, so its 3-body run is the plain run.

**Multi-objective QAOA, medium tier.** The Ket script transfers its angles from the Ket small-tier XY run, and that run's depth-3 angles differ from the Qiskit ones (one angle by about π). The two angle sets give the same P(opt) on the small tier but not the same medium-tier distribution. As committed, the Ket run therefore reaches a hypervolume share of 0.9997, with 12 of the 14 front points and 14 non-dominated sets, against 0.9965 and 11 of 14 for Qiskit. With the Qiskit angles, Ket reproduces the Qiskit run exactly; this was checked with a copy of the script that reads the Qiskit angle file. The gap comes from the angles, not from the SDK.

### Variational runs (COBYLA): same answers, different P(opt) deeper

P(opt) per depth, small tier, same settings in both versions (Gibbs objective, η = 5, seed 0):

| Run | Depth 1 | Depth 2 | Depth 3 | Depth 4 | Depth 5 |
|---|---|---|---|---|---|
| Site QAOA, X mixer: Qiskit (committed) | 0.099 | 0.151 | 0.151 | 0.156 | 0.162 |
| Site QAOA, X mixer: Ket | 0.099 | 0.103 | 0.210 | 0.299 | 0.304 |
| Site QAOA, XY mixer: Qiskit (committed) | 0.073 | 0.170 | 0.278 | 0.386 | 0.471 |
| Site QAOA, XY mixer: Ket | 0.073 | 0.170 | 0.278 | 0.386 | 0.430 |

- **Route QAOA, X mixer, depths 1–8:** Ket is within 0.004 of Qiskit at every depth (depth 8: 0.0444 against 0.0456).
- **Route QAOA, swap mixer, depths 1–6:** identical at depths 1–2 (0.923, 0.977). At depth 6 the two runs reach 0.9984 (Ket) and 0.9999 (Qiskit).
- **Best shot:** in every run, the best shot is the exact optimum, S* or the Held-Karp tour, in both versions.

COBYLA takes the loss value of every evaluation. Rounding differences of 10⁻¹⁶ can send it down another path once the landscape has several near-equal optima. Depth 1 starts from a grid and does not drift for the site QAOA; deeper layers start from the previous depth and accumulate the difference.

## 4. Circuit cost

CNOT count per circuit: depth-3 QAOA, or one BF-DCQO round. Qiskit counts transpiled `cx` gates. Ket counts CNOTs with `ket.qulib.gate_count`. The last column is the extra cost of Ket's start state, which Qiskit loads exactly and does not count.

| Method | Small: Qiskit | Small: Ket | Medium: Qiskit | Medium: Ket | Ket start state (small / medium) |
|---|---|---|---|---|---|
| Site QAOA, X mixer | 270 | 270 | 1,140 | 1,140 | none (Hadamards) |
| Site QAOA, XY mixer | 102 | 162 | 222 | 342 | Dicke state: 126 / 382 |
| Site BF-DCQO, one round | 540 | 540 | 2,280 | 2,280 | none (RY product state) |
| Route QAOA, X mixer | 180 | 180 | 504 | 504 | none |
| Route QAOA, swap mixer | 384 | 912 | 1,134 | 2,760 | superposition of all tours: 426 / 5,512 |
| Route BF-DCQO, one round | 360 | 360 | 1,008 | 1,008 | none |

- **The XY mixer** costs 4 CNOTs per ring edge in Ket (RXX and RYY, 2 each), against 2 for Qiskit's fused XX+YY gate. That is 20 more CNOTs per layer on the small tier.
- **The swap mixer** is 8 commuting 4-qubit Pauli strings per swap. Ket applies them one by one; the transpiler merges them. Ket uses 304 CNOTs per layer on the small route, Qiskit 128.
- **The start states.** The Dicke circuit (Bärtschi–Eidenbenz) is the real cost of the XY start on hardware. The route start uses a generic state preparation, which grows quickly with the number of qubits (5,512 CNOTs at 16 qubits). A circuit that prepares the superposition of all tours directly would be much cheaper.
- **Neither count is a hardware compilation.** There is no qubit connectivity and no hardware gate set. The depth columns of the two tools also measure different things (Qiskit: all gates; Ket: CNOTs only), so this report compares only CNOT counts.

## 5. Run time

Median time of one exact simulation, after one untimed warm-up, on the same machine. The machine has an AMD x86-64 CPU with 16 logical cores and runs Windows 11, Python 3.11, qiskit 2.6.2, qiskit-aer 0.18.4 and Ket 0.10.5 (`results/quantum/qiskit_vs_ket/environment.json`).

| Method | Qubits | Qiskit | Ket | Ket / Qiskit |
|---|---|---|---|---|
| Site QAOA, X mixer, depth 3 | 10 / 20 | 0.006 s / 0.19 s | 0.058 s / 4.0 s | 10× / 22× |
| Site QAOA, XY mixer, depth 3 | 10 / 20 | 0.005 s / 0.16 s | 0.052 s / 0.61 s | 10× / 4× |
| Site BF-DCQO, one round | 10 / 20 | 0.18 s / 1.2 s | 0.59 s / 11.0 s | 3× / 9× |
| Route QAOA, X mixer, depth 3 | 9 / 16 | 0.004 s / 0.022 s | 0.035 s / 0.39 s | 9× / 18× |
| Route QAOA, swap mixer, depth 3 | 9 / 16 | 0.013 s / 0.11 s | 0.18 s / 1.26 s | 14× / 12× |
| Route BF-DCQO, one round | 9 / 16 | 0.14 s / 0.37 s | 0.33 s / 2.2 s | 2× / 6× |

![Time per simulation against the number of qubits, Qiskit vs Ket](../figures/quantum/qiskit_vs_ket_time.png)

- **Where Ket loses time.** Almost all of it goes into the call that reads the state: 4.4 s of 4.5 s for the 20-qubit X-mixer circuit. `ket.dump` returns the state as a Python dictionary with one entry per non-zero amplitude. With the X mixer all 2ᴺ amplitudes are non-zero, 1 million at 20 qubits. With the XY mixer only the C(N, p) states with p open sites are, 4,845 at 20 qubits, and the gap shrinks to 4–5×.
- **Whole Ket runs on the medium tier** (from the run log): route BF-DCQO, 25 rounds, about 1 min; site BF-DCQO, 10 rounds, about 2 min; multi-objective QAOA, 60 weights, about 4 min.
- **Angle optimisation.** The medium-tier variational runs need about 800 to 2,500 simulations each. For the penalty QAOA that is about 1 hour with Ket against a few minutes of simulation with Aer. This is why the medium-tier variational runs were not repeated with Ket (see section 7).
- **Building the method** (energy tables, circuit, gate counts) takes the same time in both, about 2 s at 20 qubits. Most of it is the classical energy table they share.

## 6. The variational runs depend on the environment, not on the SDK

The committed Qiskit results come from another machine (Linux) with the same qiskit 2.6.2 and qiskit-aer 0.18.4. The scipy and numpy versions were not recorded. Re-running the *Qiskit* code on this machine (scipy 1.17.1, numpy 2.4.6) moves the depth-5 P(opt) of the small-tier site QAOA. Ket in the same environment lands next to the re-run Qiskit, not next to the committed run:

| Mixer | Qiskit, committed | Qiskit, re-run here | Ket, here |
|---|---|---|---|
| X | 0.162 | 0.305 | 0.304 |
| XY | 0.471 | 0.430 | 0.430 |

COBYLA's path depends on the scipy build and on floating-point details. For a variational result, the environment is part of the result. Record the scipy and numpy versions next to every QAOA run. Then quote the depth-5 P(opt) as a range, not as a single value: for example, 0.16 to 0.30 for the small-tier penalty QAOA.

## 7. What was not compared

- **Medium-tier variational runs** (site QAOA refined with COBYLA, route QAOA with both mixers). They would take about 2 hours with Ket: 848 × 4.0 s for the penalty QAOA, 1,744 × 1.3 s for the swap mixer, plus the XY and route penalty runs. Section 2 shows that their circuits give the same states, and section 3 shows what happens to COBYLA.
- **The scaling study** (`scaling.py`, n06 to n22) and the β sweep of BF-DCQO, with Ket.

## Reproduce

```bash
python -m src.quantum.analysis.check            # Qiskit == Ket for every method, small tier, plus 3-body BF-DCQO on medium (~25 s)
python -m src.quantum.analysis.qiskit_vs_ket    # timing, gate counts, medium-tier check, side-by-side results (~10 min)
python -m src.quantum.ket.bfdcqo --tier medium                  # any Ket run: same options as the Qiskit script
python -m src.quantum.ket.qaoa --tier medium --mixer xy --depth 5 \
    --angles results/quantum/small/cutoff30_income/qaoa_xy_gibbs.json --tag _transfer
```

Outputs:
- `results/quantum/qiskit_vs_ket/timing.csv`: per method and tier, the time, the CNOT counts and the largest distribution gap.
- `results/quantum/qiskit_vs_ket/scaling_time.csv`: time per simulation for n06 to n22.
- `results/quantum/qiskit_vs_ket/results_cutoff30_income.csv`: every run that exists in both versions, side by side.
- `results/quantum/qiskit_vs_ket/environment.json`: the machine and library versions.
- `figures/quantum/qiskit_vs_ket_time.png`: the figure in section 5.
