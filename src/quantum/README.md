# Quantum solvers

QAOA and BF-DCQO for the site-selection QUBO, and QAOA for the delivery route. Site selection uses one qubit per candidate site (10 in the small tier, 20 in the medium tier); the route uses n² qubits for n stops. Every method exists twice, with the same model, angles and metrics: in Qiskit ([`qiskit/`](qiskit/), simulated exactly with Qiskit Aer, statevector, double precision) and in Ket ([`ket/`](ket/), Ket's dense statevector simulator, double precision); see [Qiskit and Ket](#qiskit-and-ket). Every solution is scored with the true objective F(S), never with the QUBO energy ([README, "Scoring solutions"](../../README.md#scoring-solutions-the-true-objective)).

```bash
python -m src.quantum.check                                           # E table, F(S*), XY weight, Qiskit == Ket for every method
python -m src.quantum.qiskit.qaoa --tier small --mixer x  --depth 5   # penalty QAOA
python -m src.quantum.qiskit.qaoa --tier small --mixer xy --depth 5   # XY-mixer QAOA
python -m src.quantum.qiskit.qaoa --tier medium --mixer xy --depth 4 --maxiter 120 --refine \
    --angles results/quantum/small/cutoff30_income/qaoa_xy_gibbs.json   # (same for --mixer x)
python -m src.quantum.qiskit.scaling                                  # n06-n22, transferred angles
python -m src.quantum.figures                                         # figures/quantum/, summary CSV
python -m src.quantum.compare                                         # QAOA vs classical references
python -m src.quantum.qiskit.bfdcqo                                   # BF-DCQO, plus --no-cd ablation
python -m src.quantum.qiskit.tsp_qaoa --mixer perm                    # route QAOA, swap mixer
python -m src.quantum.ket.qaoa --tier small --mixer xy --depth 5      # any of the above with Ket: qiskit -> ket
```

| File | Content |
|---|---|
| `qiskit/qaoa.py`, `ket/qaoa.py` | QAOA: circuit, objectives, angle search, metrics; writes `results/quantum/[ket/]<tier>/<variant>/qaoa_<mixer>_<objective>.json` |
| `check.py` | consistency checks (energy table = Qiskit operator, F(S*) = reference, XY keeps Σx = p) and Qiskit vs Ket: the two versions of every method give the same distribution to 1e-14 or better |
| `qiskit/scaling.py`, `ket/scaling.py` | transfers the small-tier angles to n06–n22 → `results/quantum/[ket/]scaling_<variant>.csv` |
| `figures.py` | `figures/quantum/depth_sweep.png`, `scaling.png`, `results/quantum/summary_<variant>.csv` (Qiskit results) |
| `compare.py` | QAOA vs quick classical references on the same metrics → `results/quantum/compare_<variant>.csv` (Qiskit results) |
| `qiskit/tsp_qaoa.py`, `ket/tsp_qaoa.py` | QAOA for the delivery route (TSP) through the open CRAS, penalty (`--mixer x`) or swap mixer (`--mixer perm`), against the exact Held-Karp tour → `results/quantum/[ket/]<tier>/<variant>/tsp_qaoa[_perm][_A<s>].json` |
| `qiskit/bfdcqo.py`, `ket/bfdcqo.py` | BF-DCQO for site selection, no classical optimiser, plus a no-CD ablation → `results/quantum/[ket/]<tier>/<variant>/bfdcqo[_nocd].json` |
| `qiskit/tsp_bfdcqo.py`, `ket/tsp_bfdcqo.py` | BF-DCQO for the route (TSP), same loop and stopping rule as `bfdcqo.py`, plus a no-CD ablation → `results/quantum/[ket/]<tier>/<variant>/tsp_bfdcqo[_nocd][_<sites>].json` |
| `qiskit/pareto.py`, `ket/pareto.py` | multi-objective QAOA after Kotil et al. 2025: random weights, transferred angles, non-dominated samples, hypervolume against the exact front → `results/quantum/[ket/]<tier>/<variant>/pareto_qaoa.json`, `figures/quantum/[ket/]pareto.png` |
| `tradeoff_figure.py` | BF-DCQO picks at each β on the exact coverage vs route front → `figures/quantum/tradeoff.png` (Qiskit results) |

## Qiskit and Ket

The two folders hold the same six scripts. The Ket copies change only the quantum part: circuits, simulation, Pauli algebra and gate counts. The model, angle search, losses, metrics, seeds and output format are unchanged, so a Ket result file has the same fields as its Qiskit twin. Ket needs Python ≥ 3.10; both run in one environment with `pip install -r requirements.txt`.

| | Qiskit (`qiskit/`) | Ket (`ket/`) |
|---|---|---|
| Simulator | Qiskit Aer, statevector, double precision | `ket.Process(simulator="dense", precision="double")`, read with `ket.dump` |
| Basis order | bit j of the index = qubit j | the same: qubit j is placed on `q[n - 1 - j]`, because Ket's first qubit is the most significant bit |
| Cost layer | `rz`, `rzz`, CX ladder for 3-body terms | `RZ`, `RZZ`, `CNOT` ladder |
| XY mixer | `XXPlusYYGate(2β)` | `RXX(β)` then `RYY(β)` (XX and YY commute, so this is the same gate) |
| Dicke start (XY) | loaded as an exact initial state | prepared by a circuit, `ket.qulib.prepare.dicke` (Bärtschi–Eidenbenz) |
| Pauli algebra (BF-DCQO, swap mixer) | `SparsePauliOp` | Ket Hamiltonians (`ket.obs`, `@`, `ket.commutator`): same terms, coefficients and term order |
| Evolution exp(−i a O) | `PauliEvolutionGate` (Lie–Trotter over the terms, in order) | `ket.evolve`, one exp(−i a c_k P_k) per term, in the same order |
| Route start (swap mixer) | equal superposition loaded exactly | `ket.qulib.prepare.state` |
| Gate counts | transpiled to {cx, rz, sx, x}: `cx`, `depth` | `ket.qulib.gate_count`: `cx` (CNOT), `cnot_depth`, plus the initial state's own CNOTs |
| Results | `results/quantum/<tier>/<variant>/` | `results/quantum/ket/<tier>/<variant>/`, `figures/quantum/ket/` |

**Same results.** `python -m src.quantum.check` runs both versions with the same angles (or bias field) and compares the full output distributions: site QAOA with both mixers, BF-DCQO, route QAOA with both mixers, and route BF-DCQO. The largest difference is 1.1 × 10⁻¹⁴, i.e. rounding error.

**What differs:**
- **Gate counts.** Ket decomposes gates its own way, so its counts are not the transpiler's. The X-mixer QAOA and BF-DCQO have the same CNOT count in both, e.g. 540 CNOT per BF-DCQO round in the small tier and 2,280 in medium. The XY mixer costs 4 CNOT per ring edge in Ket (RXX and RYY separately), against 2 CX for Qiskit's fused XX+YY gate. The swap mixer applies its 8 commuting Pauli strings one by one: 608 against 256 CNOT on the small route. Ket also counts the initial states that the Qiskit version loads exactly: the Dicke state costs 126 CNOT (small) and 382 (medium).
- **Speed.** `ket.dump` returns the state as a Python dictionary, which takes about 4 s for a full 20-qubit state (penalty QAOA, medium tier). The XY mixer stays in the C(N, p) feasible states and is fast. A BF-DCQO round on the medium tier takes about 14 s in Ket and 2 s in Aer. Optimising angles on the medium tier is therefore slower with Ket.

**Ket runs, small tier** (`results/quantum/ket/small/cutoff30_income/`, `figures/quantum/ket/pareto.png`, same settings as the Qiskit runs; medium tier and scaling not run yet):

| Run | Ket compared with Qiskit |
|---|---|
| BF-DCQO with and without CD, sites and route | identical: same P(opt) in every round (to 1e-15), same answer, same stopping round |
| Multi-objective QAOA (`pareto.py`, transferred angles) | identical: same non-dominated sets, all 7 front points, HV share 1.000 |
| Variational QAOA: sites (X, XY; depths 1–5), route (X, depth 8; swap, depth 6) | the same at depth 1. At greater depth COBYLA's path drifts with 1e-16 rounding differences, so the angles found differ a little: P(opt) within 0.01 of a Qiskit run in the same environment |

**The variational runs depend on the environment.** Re-running the Qiskit QAOA here (Python 3.11, qiskit 2.6.2, scipy 1.17.1) gives P(opt) at depth 5 of 0.305 (X mixer) and 0.430 (XY), against 0.162 and 0.471 in the committed Qiskit results: COBYLA lands on other angles. Ket gives 0.304 and 0.430. The sensitive part is the optimiser, not the simulator, so the scipy version should be recorded with each variational result.

## Method

| | Penalty QAOA (`--mixer x`) | XY-mixer QAOA (`--mixer xy`) |
|---|---|---|
| Start | \|+⟩ on every qubit | Dicke state \|D^N_p⟩ (all sets of p sites, equal weight) |
| Cost layer | exp(−iγH), H = `pauli_terms(inst)` (QUBO with λ(Σx − p)², λ = 1.05 λ_min) | the same without the penalty |
| Mixer | exp(−iβ ΣX) | exp(−iβ(XX + YY)/2) on each ring edge (`XXPlusYYGate`); keeps Σx = p exactly |
| Valid samples | some | all |

- **Objective: Gibbs**, −log⟨exp(−η(E − E_min)/σ)⟩ with η = 5 (Li et al. 2020). On the small tier it gave the highest probability of the optimum. The energy ⟨E⟩ optimises the average, not the optimum (XY: P(opt) 0.012 at depth 5). CVaR stalls at P(opt) ≈ α, because once the optimum holds the best α of the probability, the loss is minimal. `--objective energy|cvar` are still available.
- **γ in units of 1/σ**, σ = spread of the energy over the valid sets. The cost phases are then O(1) on every instance, and angles transfer between instances.
- **Angles:**
  - Depth 1: 16 × 16 grid, then COBYLA from the 3 best grid points.
  - Depth d + 1: COBYLA from INTERP (Zhou et al. 2020) and from depth d with an empty layer added. The loss therefore never gets worse with depth.
  - Medium tier: starts from the small tier's angles (`--angles … --refine`), with 120 COBYLA iterations per start.
- **Metrics** (from the exact distribution; shots are drawn from it with seed 0, 1,024 shots):
  - P(opt), compared with a random valid set, 1/C(N, p)
  - share of valid samples
  - expected F / F(S*) over valid samples
  - **shots to 99 %**: the number of shots needed to see S* at least once with 99 % probability, ln 0.01 / ln(1 − P(opt)), compared with drawing random valid sets
  - rank of the best shot
  - the most likely valid set
- **Gate counts:** transpiled to {cx, rz, sx, x}. The Dicke state is loaded exactly in simulation. On hardware it costs O(N p) extra CX (Bärtschi–Eidenbenz, the construction Ket's `prepare.dicke` uses).

## Results (`cutoff30_income`, the default since 2026-11-30, `results/quantum/summary_cutoff30_income.csv`)

The default weights are now the income-adjusted food-insecure residents (`docs/qubo_design.md`, decision 6), so F is "food-insecure residents newly within 30 min": F* = 53,924 (small), 78,709 (medium). All runs were repeated with the same settings as before (seed 0). Results on the previous weighting are kept in `results/quantum/*/cutoff30_plan/` and `*_cutoff30_plan.csv` (summary at the end of this section).

![depth sweep](../../figures/quantum/depth_sweep.png)

| Tier | QAOA | Depth | P(opt) | Shots to 99 % (random valid sets) | Valid samples | E[F/F*] over valid samples | Most likely valid set | CX (+ Dicke) |
|---|---|---|---|---|---|---|---|---|
| small | penalty | 4 | 0.156 | 27 (550) | 58 % | 0.86 | **S\*** | 360 |
| small | XY | 4 | **0.386** | **9** (550) | 100 % | 0.84 | **S\*** | 136 (+ ~150) |
| medium | penalty | 4 | **0.027** | **170** (22,310) | 11 % | 0.91 | **S\*** | 1,520 |
| medium | XY | 4 | 0.020 | 229 (22,310) | 100 % | 0.68 | 0.93 F* | 296 (+ ~400) |

- **Time to solution:** on the medium tier, penalty QAOA sees the optimum with 99 % confidence in about 170 shots and XY QAOA in about 230, against about 22,300 random valid sets (130× and 100× fewer).
- **Small tier: XY QAOA is now the better one.** P(opt) 0.39 at depth 4 and 0.47 at depth 5 (9 and 7 shots to 99 %). It keeps improving with depth; penalty QAOA levels off at about 0.16 from depth 2.
- **Medium tier: the two are close.** Penalty QAOA has the higher P(opt) (0.027 vs 0.020), but 89 % of its samples have the wrong number of sites (λ = 1.62); among valid samples it hits S* with probability 0.027 / 0.11 = 0.25. XY QAOA wastes no samples and uses about 2.2× fewer CX (with the Dicke state).
- **For penalty QAOA, the most likely valid set is S\*** on both tiers. For XY QAOA it is S\* on the small tier and a set at 0.93 F* on the medium tier.

**Previous weighting (`cutoff30_plan`), depth 4, for reference:** small: penalty P(opt) 0.205, XY 0.145; medium: penalty 0.039 (37 % valid), XY 0.009. The ordering on the small tier flipped. On the new weights the optimum stands further from the rest (medium: 2nd best 4.5 % below F*, against 1.5 %), which XY QAOA in particular benefits from.

![scaling](../../figures/quantum/scaling.png)

**Scaling (N = 6–22, p = 3, depth 3, small-tier angles reused with no re-optimisation, `scaling_cutoff30_income.csv`):**
- **XY QAOA** keeps a steady advantage once the optimum stops changing: P(opt) is 17–20× random from N = 16 to 22. Shots to 99 % grow from 14 at N = 10 to 377 at N = 22, against 550 and 7,090 for random valid sets. It dips at N = 7, 9, 11 and 15 (0.2–4× random), around the sizes where the optimum set changes (N = 7, 9, 11, 14), so angles tuned for n10 fit less well there.
- **Penalty QAOA** collapses away from N = 10. The share of valid samples drops from 55 % to 1–2 % (≈ 0 at N = 19–21), because λ and the spectrum change with N and the transferred angles no longer balance them. Without per-instance tuning, the XY mixer is the one that scales.
- **N = 23 and 24 are not run.** N = 22 already peaks at 1.4 GB, and this machine has 3 GB. Run them with `--max-n 24` on a larger machine.

## Comparison with classical methods (`compare.py`, `results/quantum/compare_cutoff30_income.csv`)

Same instances, same true objective, same metrics. The classical rows are quick references written for this comparison: exhaustive search, greedy, and simulated annealing (SA) on the same penalty-free QUBO, with swap moves, run 300 times with seed 0 (100 for all47). **The proper classical baselines belong to the classical workstream (`src/classical/`).**

**Medium tier (N = 20, p = 4):**

| Method | P(opt) per run / shot | Runs or shots to 99 % | Mean F/F* | Valid | Time per run |
|---|---|---|---|---|---|
| Exhaustive (4,845 sets) | 1 | 1 | 1.000 | 100 % | 0.54 s |
| Greedy | 1 | 1 | 1.000 | 100 % | 2.0 ms |
| SA, 20 sweeps | 0.48 | 7 | 0.96 | 100 % | 18 ms |
| SA, 5 sweeps | 0.14 | 31 | 0.88 | 100 % | 4 ms |
| **Penalty QAOA, depth 4** | 0.027 | 170 | 0.91 | 11 % | angles: ~480 circuit runs, then shots |
| SA, 1 sweep | 0.020 | 228 | 0.68 | 100 % | 1.3 ms |
| **XY QAOA, depth 4** | 0.020 | 229 | 0.68 | 100 % | as above |
| Random valid set | 0.0002 | 22,310 | 0.41 | 100 % | |

- **Greedy finds the exact optimum on every instance** (small, medium, n22, all47). Coverage has diminishing returns, the case greedy is built for, and these instances are easy for it.
- **One depth-4 QAOA shot is worth roughly one short SA run:** on the medium tier both QAOA versions match SA with 1 sweep. On the small tier XY QAOA (P(opt) 0.39) sits between SA with 5 sweeps (0.29) and 20 sweeps (0.68). n22 shows the same ordering as the medium tier.
- **Classical wins on total cost:** QAOA also has to tune its angles (hundreds of circuit runs), which SA and greedy don't need.

**What this shows, and what it does not.** The exact optimum takes milliseconds classically: C(20, 4) = 4,845 sets, or an ILP for all 47 CRAS. These runs show a complete, verified quantum workflow on the real instance, scored on the true objective. They do not show a quantum advantage. Also, the objective (Gibbs, η = 5) was chosen on the small tier (under the previous weighting) and the small-tier numbers come from those same settings; the medium tier and the scaling series are the out-of-sample evidence.

## Delivery route: QAOA for the TSP (`tsp_qaoa.py`)

The route from CEASA-RJ through the open CRAS of S* (the same stops and the same `inst.d` road-estimate km as `src/classical/tsp.py`), with position encoding: x[i, t] = 1 if stop i is visited t-th, n stops → n² qubits, the depot fixed at both ends. Both versions use the Gibbs objective (η = 5) and angle search of `qaoa.py`, seed 0, 1,024 shots, and are scored against the exact Held-Karp tour.

- **Penalty QAOA (`--mixer x`):** \|+⟩ start, X mixer, penalty A (each stop once, each position once) = s × the longest valid tour, in km. The script checks that the ground state is the optimal tour, which rejects s ≤ 0.3. s = 1 is the default; s = 0.5 is the best value from the sweep.
- **Swap-mixer QAOA (`--mixer perm`, Hadfield et al. 2019):** starts in the equal superposition of the n! tours (loaded exactly, like the Dicke state), has no penalty, and mixes with swaps of two stops at adjacent positions: one 4-qubit term per swap, 8 commuting Pauli strings. Every sample is a valid tour (asserted). Checked against a dense-matrix simulation.

```bash
python -m src.quantum.qiskit.tsp_qaoa --tier small --depth 8                       # 3 stops, 9 qubits, ~40 s
python -m src.quantum.qiskit.tsp_qaoa --tier small --depth 8 --penalty-scale 0.5   # tighter penalty
python -m src.quantum.qiskit.tsp_qaoa --tier medium --depth 4                      # 4 stops, 16 qubits, ~6 min
python -m src.quantum.qiskit.tsp_qaoa --mixer perm --tier small --depth 6          # swap mixer, ~2.5 min
python -m src.quantum.qiskit.tsp_qaoa --mixer perm --tier medium --depth 4          # ~45 min
```

| Tier | Method | Depth | P(optimal tour) | Valid samples | Shots to 99 % | CX |
|---|---|---|---|---|---|---|
| small (3 stops, 9 qubits) | **swap mixer** | 1 | 0.92 | 100 % | 2 | 128 |
| | **swap mixer** | 6 | 0.9999 | 100 % | 1 | 768 |
| | penalty, s = 0.5 | 8 | 0.094 | 10 % | 47 | 480 |
| | penalty, s = 1 | 8 | 0.046 | 5.1 % | 99 | 480 |
| | random valid tour (classical) | | 0.33 | 100 % | 11 | |
| | random bit string | | 0.004 | 1.2 % | 1,177 | |
| medium (4 stops, 16 qubits) | **swap mixer** | 1 | 0.54 | 100 % | 6 | 378 |
| | **swap mixer** | 4 | 0.93 | 100 % | 2 | 1,512 |
| | penalty, s = 1 | 4 | 0.024 | 27 % | 192 | 672 |
| | random valid tour (classical) | | 0.083 | 100 % | 53 | |
| | random bit string | | 0.00003 | 0.04 % | 150,000 | |

- On both tiers the best shot is the exact Held-Karp tour (small: CEASA → SA026 → SA054 → SA149 → CEASA, medium: CEASA → SA003 → SA026 → SA013 → SA149 → CEASA).
- **The swap mixer is what makes route QAOA useful.** Penalty QAOA spends 90–95 % of its samples on invalid assignments and needs more shots than drawing random tours (a classical shortcut). With the swap mixer every sample is a tour. One depth-1 layer gives P(opt) 0.92 on the small route and 0.54 on the medium route, and depth 4 gives 0.93 on the medium route. That beats random tours on both: 2 shots to 99 % against 11 and 53.
- **Penalty version:** halving A (s = 0.5) doubles P(opt) on the small route. On the medium route penalty QAOA at depth 4 mostly learns the constraints (valid share 0.04 % → 27 %) and has no preference among valid tours (8.7 % against 8.3 % at random).
- **Cost:** the swap mixer needs the tour superposition as its start state. It is loaded exactly in simulation; on hardware it needs a permutation-state preparation, not counted in the CX column.
- **Context:** 3–4 stops have 3–12 distinct tours, solved exactly in microseconds. This is the routing half of the plan as a verified quantum workflow, not an advantage.

### Route with BF-DCQO (`tsp_bfdcqo.py`)

The same BF-DCQO as for site selection (next section), on the penalty route Hamiltonian: A = 0.5 × the longest valid tour, h_x = 0.25 (taken from the site tuning, not tuned for the route), 3 Trotter steps, 1,024 shots per round, at most 25 rounds, seed 0. The answer is the lowest-energy shot before the bias field repeats; the exact Held-Karp tour only grades it.

```bash
python -m src.quantum.qiskit.tsp_bfdcqo                 # small and medium S* routes, ~5 s each
python -m src.quantum.qiskit.tsp_bfdcqo --no-cd         # ablation
python -m src.quantum.qiskit.tsp_bfdcqo --tier medium --sites SA027 SA026 SA013 SA003   # the knee set of the trade-off
```

| Route | Method | Answer (exact) | Found in round | Stops at round (shots) | P(optimal tour) at stop | Valid at stop | CX per circuit |
|---|---|---|---|---|---|---|---|
| small, S* (9 qubits) | **BF-DCQO** | 135.6 km (135.6) ✓ | 1 | 5 (5,120) | 0.96 | 96 % | 360 |
| | no CD | 135.6 km ✓ | 1 | 8 (8,192) | 0.000 (settles on the 150.4 km tour) | 87 % | 0 |
| medium, S* (16 qubits) | **BF-DCQO** | 131.6 km (131.6) ✓ | 1 | 10 (10,240) | 0.90 | 90 % | 1,008 |
| | no CD | 137.2 km ✗ | 9 | 19 (19,456) | 0.000 | 79 % | 0 |
| medium, knee set (16 qubits) | **BF-DCQO** | 65.4 km (65.4) ✓ | 1 | 13 (13,312) | 0.91 | 91 % | 1,008 |
| | no CD | 69.5 km ✗ | 9 | 14 (14,336) | 0.000 | 79 % | 0 |

- **On the route, the counterdiabatic evolution decides the answer.** BF-DCQO finds the optimal tour in round 1 on every route and ends with 90–96 % of its samples on it. Without the CD step the medium answers are wrong (+4 % and +6 % km), unlike site selection, where the ablation still found the optimum.
- **The loop is not smooth.** On the medium routes the bias field first drives the state into invalid assignments (0 % valid in rounds 2–5) before it recovers and converges, at rounds 10 and 13. A 10-round cap was too short; the default is now 25.
- **Against the swap-mixer QAOA** (100 % valid by construction): similar concentration (0.93 at depth 4 on the medium S* route) with fewer two-qubit gates (1,008 against 1,512) and no angle optimisation, but about 10,000 shots, where QAOA used ~1,700 exact-simulation evaluations to tune its angles (depths 1–4) plus 1,024 shots. Both find the optimal tour; 3–12 distinct tours are still solved exactly in microseconds classically.

## BF-DCQO (`bfdcqo.py`)

Bias-field digitized counterdiabatic optimisation (Cadavid et al. 2025) for site selection, on the same penalty Ising Hamiltonian as penalty QAOA (λ = 1.05 λ_min), normalised to max |coefficient| = 1. No classical optimiser and no variational angles.

- **Evolution:** impulse regime, only the first-order counterdiabatic term A(λ) = α(λ) O with O = i[H_i, H_f] = −2h_x(Σ h_j Y_j + Σ J_jk (Y_j Z_k + Z_j Y_k)). α(λ) is the variational value that minimises ‖∂_λH + i[A, H]‖, computed in Pauli algebra (checked against dense matrices). λ(t) = sin²(πt/2T), 3 Trotter steps.
- **Bias-field loop:** start in the ground state of H_i = −Σ(h_x X_j + b_j Z_j), a product state Ry(θ_j)\|0⟩ with θ_j = atan2(h_x, b_j). After each round, set b_j = ⟨z_j⟩ over the best 10 % of the 1,024 shots by energy. At most 10 rounds, seed 0 (+ round).
- **Stopping rule and answer, without knowing the optimum:** the loop stops when the bias field repeats, because every later round would be identical (or at the 10-round cap). The run's answer is the lowest-energy shot seen up to then. Both use only the QUBO energy of the sampled bit strings. The exact optimum is used only to grade the run (P(opt), whether the answer is the target). `--stop` ends the loop there; by default all rounds run, for the per-round tables.
- **h_x = 0.25** was chosen on the small tier (swept 1, 0.5, 0.25: final P(opt) 0.31, 0.68, 0.90). 3 or 5 Trotter steps gave the same result. The medium tier is out of sample.
- **Ablation (`--no-cd`):** the same bias-field loop with the counterdiabatic evolution switched off, so only product states are sampled. It isolates what the quantum evolution adds.

```bash
python -m src.quantum.qiskit.bfdcqo            # small and medium, ~10 s and ~3.5 min
python -m src.quantum.qiskit.bfdcqo --no-cd    # ablation
```

| Tier | Method | Answer = optimum? | Found in round | Stops at round (shots) | P(opt) at stop | P(opt), round 10 | Valid, round 10 | CX per circuit |
|---|---|---|---|---|---|---|---|---|
| small (N = 10) | **BF-DCQO** | yes | 1 | 4 (4,096) | 0.90 | 0.90 | 91 % | 540 |
| | no CD | yes | 2 | 7 (7,168) | 0.0002 | 0.0002 (settled on the 2nd best set) | 87 % | 0 |
| medium (N = 20) | **BF-DCQO** | yes | 2 | 6 (6,144) | 0.77 | 0.77 | 79 % | 2,280 |
| | no CD | yes | 4 | 10, cap (10,240) | 0.043 | 0.043 | 26 % | 0 |

For comparison at depth 4 (Gibbs, optimised angles): medium penalty QAOA P(opt) 0.027 (1,520 CX), XY QAOA 0.020 (296 CX). Random bit strings: 2⁻²⁰.

- **BF-DCQO is the strongest quantum method here.** On the medium tier it samples the optimum in round 2 and holds 77 % of its probability on it from round 6, without any angle optimisation.
- **Every run's answer is the optimum**, with and without the counterdiabatic evolution: on these sizes, the lowest-energy shot over a few thousand samples is the optimum either way.
- **What the counterdiabatic evolution adds is speed and concentration:** it finds the optimum sooner (round 2 against 4 on medium), the loop converges and stops sooner (6 rounds against the 10-round cap), and the final distribution holds the optimum (P 0.77 against 0.043; on small 0.90 against 0.0002, where the ablation settles on the second-best set). Without it, the answer depends on having kept the single best shot.
- **Caveats:**
  - Once the bias locks onto one bit string, P(opt) mostly reflects how far h_x lets the product state tilt toward it. The fair figures are the round the optimum is found and the total shots, 1,024 per round.
  - The answer is the best sample, not a proof of optimality; certifying the optimum still takes an exact method.
  - The circuits are deeper than QAOA's: 2,280 CX on 20 qubits, against 296 for XY QAOA at depth 4.
  - Greedy still finds the optimum classically in milliseconds. This is a stronger quantum workflow, not an advantage.

## Coverage vs route trade-off

The classical front (`src/classical/tradeoff.py`) shows that swapping SA149 for SA027 halves the delivery route for −4.8 % residents. The quantum methods were run at points on that front, with the delivery-cost weight β in the QUBO. P(opt) there means the exact QUBO optimum at that β, not S*.

```bash
python -m src.quantum.qiskit.bfdcqo --tier medium --beta 0.1      # also 0.225, 1.4; small: --beta 0.15
python -m src.quantum.qiskit.tsp_qaoa --mixer perm --tier medium --depth 2 --sites SA027 SA026 SA013 SA003
```

Figure: `figures/quantum/tradeoff.png` (`python -m src.quantum.tradeoff_figure`) marks each BF-DCQO answer on the exact front.

| Tier, β | Target set (exact QUBO optimum) | Residents, route | BF-DCQO answer = target? | Found in round | Stops at round (shots) | P(target) at stop |
|---|---|---|---|---|---|---|
| small, 0.15 | SA054 + SA008 + SA026 | 49,271, 68.4 km | yes | 1 | 5 (5,120) | 0.90 |
| medium, 0.1 | SA027 + SA026 + SA013 + SA003 | 74,908, 65.4 km | yes | 3 | 8 (8,192) | 0.77 |
| medium, 0.225 | SA008 + SA026 + SA013 + SA003 | 74,056, 64.9 km | yes | 2 | 9 (9,216) | 0.78 |
| medium, 1.4 | SA026 + SA003 + SA010 + SA073 | 43,154, 30.9 km | yes | 4 | 10, cap (10,240) | 0.0002: the distribution settles on the 6th-best set (65,750, 58.8 km) |

**The route for the knee set** (SA027 + SA026 + SA013 + SA003), with the swap mixer: P(optimal tour) 0.48 at depth 1 and 0.82 at depth 2. The exact tour is 65.4 km, against 131.6 km for S*.

- **The full plan, sites and route, can be produced by quantum methods** at the trade-off point, without the classical answer: BF-DCQO returns the knee set as its lowest-energy sample, and swap-mixer QAOA returns its route as the shortest sampled tour. The exact classical results only grade them.
- **BF-DCQO concentrates well for small β only.** Its h_x = 0.25 was tuned at β = 0. At β = 1.4 the answer is still right (found in round 4), but the loop does not converge in 10 rounds and the final distribution sits on a near-optimal set.

### Sampling the whole front: multi-objective QAOA (`pareto.py`)

Following Kotil et al. 2025 ([docs/papers/README.md](../../docs/papers/README.md), item 14). A weighted sum of coverage and distance (our β sweep) can only reach **supported** front points, the ones on the convex hull. On the medium tier that is 4 of the 14 front points; plans C and D of `figures/route/tradeoff_medium.png` are non-supported. The paper's recipe uses QAOA samples instead of weighted-sum optima:

1. Draw 60 random weights c ~ U(0, 1) and form the QUBO (1 − c) coverage + c distance (β = c / (1 − c)).
2. Run XY-mixer QAOA at depth 3 with the **small tier's angles, transferred without re-optimisation**, 200 shots per weight (12,000 samples, seed 0).
3. Keep the non-dominated samples and score them with the true objective and the exact route km. Quality = hypervolume (HV) against the reference point (min F, max km), as a share of the exact front's HV.

```bash
python -m src.quantum.qiskit.pareto            # small and medium, ~5 s and a few minutes
```

| Medium tier (4,845 sets) | Front points found (of 14) | Non-supported found (of 10) | HV at 100 samples | at 1,000 | at 12,000 |
|---|---|---|---|---|---|
| **QAOA, random weights, transferred angles** | 11 | 8 (including plans C and D) | 0.88 | 0.99 | 0.997 |
| Random valid sets (mean of 5 seeds) | – | – | 0.68 | 0.93 | 0.9997 |
| Weighted sum solved exactly (best case) | 4 | 0 | 0.97 (constant) | | |

- **QAOA reaches the frontier points a weighted sum cannot reach.** 8 of its 11 front points are non-supported, as the paper argues: a sample that is not optimal for its weight can still be Pareto optimal.
- **It is ahead of random sampling up to about 4,500 samples**, and above the exact weighted-sum line after about 300.
- **At 12,000 samples random sampling catches up and ends slightly ahead.** By then it has drawn most of the 4,845 sets, while QAOA misses 3 front points. On the small tier (120 sets) both reach the full front within ~250 samples.
- **Context:** the instance is small enough to enumerate exactly in under a second, so this shows the mechanism, not a speed-up. The sample budget would matter on instances too large to enumerate.
- **Side note:** the β-sweep optimum at β = 0.225 (SA008 + SA026 + SA013 + SA003) is a non-supported point in the true objectives. The QUBO's distance term is a proxy (Σ d₀ⱼ + Σ dⱼₖ, not a tour), so its weighted sum is not a weighted sum of the true objectives.

## Still to do

- BF-DCQO: HUBO version with the `--three-body` terms; h_x tuned for the route.
- A warm start from the greedy solution, and noise-model runs.
- Decomposition of `all47` (47 qubits cannot be simulated): sub-QUBOs by Planning Area, then merge and repair.
- Re-optimised (rather than transferred) angles along the scaling series, at least for penalty QAOA.
