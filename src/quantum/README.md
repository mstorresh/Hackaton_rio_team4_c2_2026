# Quantum solvers

QAOA and BF-DCQO for the site-selection QUBO, and QAOA for the delivery route. Site selection uses one qubit per candidate site (10 in the small tier, 20 in the medium tier); the route uses n² qubits for n stops. Every method exists twice, with the same model, angles and metrics: in Qiskit ([`qiskit/`](qiskit/), simulated exactly with Qiskit Aer, statevector, double precision) and in Ket ([`ket/`](ket/), Ket's dense statevector simulator, double precision); see [Qiskit and Ket](#qiskit-and-ket). Every solution is scored with the true objective F(S), never with the QUBO energy ([docs/algorithms.md](../../docs/algorithms.md#1-the-model)).

```bash
python -m src.quantum.analysis.check                                   # E table, F(S*), XY weight, Qiskit == Ket for every method
python -m src.quantum.qiskit.qaoa --tier small --mixer x  --depth 5    # penalty QAOA
python -m src.quantum.qiskit.qaoa --tier small --mixer xy --depth 5    # XY-mixer QAOA
python -m src.quantum.qiskit.qaoa --tier medium --mixer xy --depth 4 --maxiter 120 --refine \
    --angles results/quantum/small/cutoff30_income/qaoa_xy_gibbs.json  # (same for --mixer x)
python -m src.quantum.qiskit.scaling                                   # n06-n22, transferred angles
python -m src.quantum.analysis.figures                                 # figures/quantum/, summary CSV
python -m src.quantum.analysis.compare                                 # QAOA vs classical references
python -m src.quantum.qiskit.bfdcqo                                    # BF-DCQO, plus --no-cd ablation
python -m src.quantum.qiskit.tsp_qaoa --mixer perm                     # route QAOA, swap mixer
python -m src.quantum.qiskit.decompose                                 # all 47 CRAS: BF-DCQO by Planning Area, then a pooled stage (Qiskit only)
python -m src.quantum.qiskit.vrp_bfdcqo                                # 4-stop windows of the OR-Tools truck routes (after src.classical.vrp)
python -m src.quantum.qiskit.hardware                                  # compiled CX and depth, all-to-all and heavy-hex
python -m src.quantum.ket.qaoa --tier small --mixer xy --depth 5       # any of the six shared scripts with Ket: qiskit -> ket
```

| File | Content |
|---|---|
| `qiskit/qaoa.py`, `ket/qaoa.py` | QAOA: circuit, objectives, angle search, metrics; writes `results/quantum/[ket/]<tier>/<variant>/qaoa_<mixer>_<objective>.json` |
| `analysis/check.py` | consistency checks (energy table = Qiskit operator, F(S*) = reference, XY keeps Σx = p) and Qiskit vs Ket: the two versions of every method give the same distribution to 1e-14 or better |
| `qiskit/scaling.py`, `ket/scaling.py` | transfers the small-tier angles to n06–n22 → `results/quantum/[ket/]scaling_<variant>.csv` |
| `analysis/figures.py` | `figures/quantum/depth_sweep.png`, `scaling.png`, `results/quantum/summary_<variant>.csv` (Qiskit results) |
| `analysis/compare.py` | QAOA vs quick classical references on the same metrics → `results/quantum/compare_<variant>.csv` (Qiskit results) |
| `qiskit/tsp_qaoa.py`, `ket/tsp_qaoa.py` | QAOA for the delivery route (TSP) through the open CRAS, penalty (`--mixer x`) or swap mixer (`--mixer perm`), against the exact Held-Karp tour → `results/quantum/[ket/]<tier>/<variant>/tsp_qaoa[_perm][_A<s>].json` |
| `qiskit/bfdcqo.py`, `ket/bfdcqo.py` | BF-DCQO for site selection, no classical optimiser, plus a no-CD ablation → `results/quantum/[ket/]<tier>/<variant>/bfdcqo[_nocd].json` |
| `qiskit/tsp_bfdcqo.py`, `ket/tsp_bfdcqo.py` | BF-DCQO for the route (TSP), same loop and stopping rule as `bfdcqo.py`, plus a no-CD ablation → `results/quantum/[ket/]<tier>/<variant>/tsp_bfdcqo[_nocd][_<sites>].json` |
| `qiskit/pareto.py`, `ket/pareto.py` | multi-objective QAOA after Kotil et al. 2025: random weights, transferred angles, non-dominated samples, hypervolume against the exact front → `results/quantum/[ket/]<tier>/<variant>/pareto_qaoa.json`, `figures/quantum/[ket/]pareto.png` |
| `qiskit/decompose.py` | all 47 CRAS (47 qubits) split by Planning Area into sub-QUBOs of 5–17 qubits, then a 20-qubit pooled stage, all with BF-DCQO; exact sub-solves as a control; `--p`, `--keep auto`, ILP reference and SA baseline → `results/quantum/all47/<variant>/decompose[_p<p>][_k<keep>][_nocd][_3body][_s<seed>].json` |
| `analysis/decompose_figure.py` | map of the decomposition: the 47 candidates, the sites each Planning Area keeps, the final plan → `figures/quantum/decompose.png` |
| `qiskit/vrp_bfdcqo.py` | BF-DCQO on a 4-stop window (16 qubits) of each truck route of the vehicle-routing plan (`src/classical/vrp.py`), against Held–Karp and OR-Tools → `results/quantum/vrp/<variant>/vrp_bfdcqo.json` |
| `qiskit/route_tuning.py` | sweep of h_x × penalty × seeds for the route BF-DCQO on the 7 route instances → `results/quantum/route_tuning_<variant>.csv` |
| `qiskit/hardware.py` | compiles the main circuits for all-to-all and IBM heavy-hex targets: CX, depth, routing overhead → `results/quantum/hardware_resources.csv` |
| `analysis/qiskit_vs_ket.py` | Qiskit vs Ket: time per simulation and CNOT counts of every method (small, medium, n06–n22), distribution check on the medium tier, every run of both versions side by side → `results/quantum/qiskit_vs_ket/`, `figures/quantum/qiskit_vs_ket_time.png`; report in [docs/qiskit_vs_ket.md](../../docs/qiskit_vs_ket.md) |
| `analysis/tradeoff_figure.py` | BF-DCQO picks at each β on the exact coverage vs route front → `figures/quantum/tradeoff.png` (Qiskit results) |

## Qiskit and Ket

The two folders hold the same six scripts; `qiskit/` also has the decomposition, the route windows, the route tuning and the hardware estimate, which exist only in Qiskit. The Ket copies change only the quantum part: circuits, simulation, Pauli algebra and gate counts. The model, angle search, losses, metrics, seeds and output format are unchanged, so a Ket result file has the same fields as its Qiskit twin. Ket needs Python ≥ 3.10; both run in one environment with `pip install -r requirements.txt`.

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

**Same results.** `python -m src.quantum.analysis.check` runs both versions with the same angles (or bias field) and compares the full output distributions: site QAOA with both mixers, BF-DCQO (also with the 3-body terms, on the medium tier), route QAOA with both mixers, and route BF-DCQO. The largest difference is 1.1 × 10⁻¹⁴, i.e. rounding error.

**What differs:**
- **Gate counts.** Ket decomposes gates its own way, so its counts are not the transpiler's. The X-mixer QAOA and BF-DCQO have the same CNOT count in both, e.g. 540 CNOT per BF-DCQO round in the small tier and 2,280 in medium. The XY mixer costs 4 CNOT per ring edge in Ket (RXX and RYY separately), against 2 CX for Qiskit's fused XX+YY gate. The swap mixer applies its 8 commuting Pauli strings one by one: 608 against 256 CNOT on the small route. Ket also counts the initial states that the Qiskit version loads exactly: the Dicke state costs 126 CNOT (small) and 382 (medium).
- **Speed.** `ket.dump` returns the state as a Python dictionary, which takes about 4 s for a full 20-qubit state (penalty QAOA, medium tier). The XY mixer stays in the C(N, p) feasible states and is fast. A BF-DCQO round on the medium tier takes about 11 s in Ket and 1.2 s in Aer on the same machine. Optimising angles on the medium tier is therefore slower with Ket. Timing for every method: [docs/qiskit_vs_ket.md](../../docs/qiskit_vs_ket.md).

**Ket runs** (`results/quantum/ket/<tier>/cutoff30_income/`, `figures/quantum/ket/pareto.png`, same settings as the Qiskit runs). Small tier: every run. Medium tier: the runs without a classical optimiser. The medium variational runs and the scaling study were not run with Ket. The full comparison, with gate counts and timing, is in [docs/qiskit_vs_ket.md](../../docs/qiskit_vs_ket.md) (`python -m src.quantum.analysis.qiskit_vs_ket`).

| Run | Ket compared with Qiskit |
|---|---|
| BF-DCQO with and without CD, sites (also with the 3-body terms) and route (tuned h_x = 0.5, A = 1.0), small and medium | identical: same P(opt) in every round (to 1e-14), same answer, same stopping round |
| Site QAOA with transferred angles (medium, X and XY, depths 1–5) | identical (to 1e-15) |
| Multi-objective QAOA (`pareto.py`, transferred angles) | small: identical, with the same non-dominated sets, all 7 front points and HV share 1.000. Medium: the Ket script takes its angles from the Ket small-tier run, whose depth-3 angles differ, so it reaches HV 0.9997 (12/14 front points) against 0.9965 (11/14). With the Qiskit angles it is identical |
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
- **Re-optimising the angles rescues penalty QAOA** (`python -m src.quantum.qiskit.qaoa --tier n20 --mixer x --depth 3 --refine --maxiter 120 --angles results/quantum/small/cutoff30_income/qaoa_x_gibbs.json --tag _reopt`, also n12 and n16; depths 1 to 3 in turn, COBYLA from the transferred and padded angles, about 600 circuit evaluations in all at N = 20; `results/quantum/<tier>/cutoff30_income/qaoa_x_gibbs_reopt.json`):

  | N (p = 3, depth 3) | P(opt), transferred | P(opt), re-optimised | Valid samples, transferred → re-optimised | Random valid set |
  |---|---|---|---|---|
  | 12 | 0.025 | 0.066 | 11 % → 25 % | 0.0045 |
  | 16 | 0.0068 | 0.050 | 1.7 % → 7.1 % | 0.0018 |
  | 20 | 6 × 10⁻⁷ | 0.020 | 0.015 % → 3.2 % | 0.00088 |

  The collapse is an angle-transfer problem, not a limit of the penalty encoding at this size. The cost is a classical optimisation loop per instance (about 600 evaluations, 4.7 min of simulation at N = 20), which the XY mixer and BF-DCQO do without.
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
| **Penalty QAOA, depth 4** | 0.027 | 170 | 0.91 | 11 % | angles: 3,077 statevector evaluations (848 here + 2,229 on small), then shots |
| SA, 1 sweep | 0.020 | 228 | 0.68 | 100 % | 1.3 ms |
| **XY QAOA, depth 4** | 0.020 | 229 | 0.68 | 100 % | angles: 2,595 evaluations (766 + 1,829), then shots |
| Random valid set | 0.0002 | 22,310 | 0.41 | 100 % | |

- **Greedy finds the exact optimum on every instance in this table** (small, medium, n22, all47 at p = 4). Coverage has diminishing returns, the case greedy is built for. It does miss at larger p: see [where greedy fails](#where-greedy-fails-all-47-cras-at-p--7-and-8).
- **One depth-4 QAOA shot is worth roughly one short SA run:** on the medium tier both QAOA versions match SA with 1 sweep. On the small tier XY QAOA (P(opt) 0.39) sits between SA with 5 sweeps (0.29) and 20 sweeps (0.68). n22 shows the same ordering as the medium tier.
- **Classical wins on total cost:** QAOA also has to tune its angles, 2,600–3,100 exact statevector evaluations for the medium depth-4 runs (`training_evals` in the CSV), which SA and greedy don't need. On hardware each evaluation would itself take ~10³ shots, so "runs to 99 %" understates QAOA's cost by orders of magnitude.
- **These tiers barely exercise the quadratic (overlap) term.** The sites of the optimum share no coverage (overlap 0 at S* for small, medium and n22; `overlap_share_opt` in `results/network/encoding_report.csv`), the best plans are nested, and greedy is exact. The all-47 runs at p = 7–8 are where the interactions matter and greedy misses.

**What this shows, and what it does not.** The exact optimum takes milliseconds classically: C(20, 4) = 4,845 sets, or an ILP for all 47 CRAS. These runs show a complete, verified quantum workflow on the real instance, scored on the true objective. They do not show a quantum advantage. Also, the objective (Gibbs, η = 5) was chosen on the small tier (under the previous weighting) and the small-tier numbers come from those same settings; the medium tier and the scaling series are the out-of-sample evidence.

## Delivery route: QAOA for the TSP (`tsp_qaoa.py`)

The route from CEASA-RJ through the open CRAS of S* (the same stops and the same `inst.d` road-estimate km as `src/classical/tsp.py`), with position encoding: x[i, t] = 1 if stop i is visited t-th, n stops → n² qubits, the depot fixed at both ends. Both versions use the Gibbs objective (η = 5) and angle search of `qaoa.py`, seed 0, 1,024 shots, and are scored against the exact Held-Karp tour.

- **Penalty QAOA (`--mixer x`):** \|+⟩ start, X mixer, penalty A (each stop once, each position once) = s × the longest valid tour, in km. The script checks that the ground state is the optimal tour, which rejects s ≤ 0.3. s = 1 is the default; s = 0.5 is the best value from the sweep.
- **Swap-mixer QAOA (`--mixer perm`, Hadfield et al. 2019):** starts in the equal superposition of the n! tours (loaded exactly, like the Dicke state), has no penalty, and mixes with swaps of two stops at adjacent positions: one 4-qubit term per swap, 8 commuting Pauli strings. Every sample is a valid tour (asserted). Checked against a dense-matrix simulation.

```bash
python -m src.quantum.qiskit.tsp_qaoa --tier small --depth 8                      # 3 stops, 9 qubits, ~40 s
python -m src.quantum.qiskit.tsp_qaoa --tier small --depth 8 --penalty-scale 0.5  # tighter penalty
python -m src.quantum.qiskit.tsp_qaoa --tier medium --depth 4                     # 4 stops, 16 qubits, ~6 min
python -m src.quantum.qiskit.tsp_qaoa --mixer perm --tier small --depth 6         # swap mixer, ~2.5 min
python -m src.quantum.qiskit.tsp_qaoa --mixer perm --tier medium --depth 4        # ~45 min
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

The same BF-DCQO as for site selection (next section), on the penalty route Hamiltonian: A = 1.0 × the longest valid tour, h_x = 0.5 (tuned for routes, see [below](#tuning-bf-dcqo-for-routes-route_tuningpy); until 2026-12-01 the site-selection values 0.25 and 0.5), 3 Trotter steps, 1,024 shots per round, at most 25 rounds, seed 0. The answer is the lowest-energy shot before the bias field repeats; the exact Held-Karp tour only grades it.

```bash
python -m src.quantum.qiskit.tsp_bfdcqo                                                # small and medium S* routes, ~5 s each
python -m src.quantum.qiskit.tsp_bfdcqo --no-cd                                        # ablation
python -m src.quantum.qiskit.tsp_bfdcqo --tier medium --sites SA027 SA026 SA013 SA003  # the knee set of the trade-off
```

| Route | Method | Answer (exact) | Found in round | Stops at round (shots) | P(optimal tour) at stop | Valid at stop | CX per circuit |
|---|---|---|---|---|---|---|---|
| small, S* (9 qubits) | **BF-DCQO** | 135.6 km (135.6) ✓ | 1 | 4 (4,096) | 0.87 | 87 % | 360 |
| | no CD | 135.6 km ✓ | 1 | 9 (9,216) | 0.000 | 61 % | 0 |
| medium, S* (16 qubits) | **BF-DCQO** | 131.6 km (131.6) ✓ | 1 | 7 (7,168) | 0.69 | 69 % | 1,008 |
| | no CD | 131.6 km ✓ | 4 | 9 (9,216) | 0.000 | 42 % | 0 |
| medium, knee set (16 qubits) | **BF-DCQO** | 65.4 km (65.4) ✓ | 1 | 6 (6,144) | 0.69 | 69 % | 1,008 |
| | no CD | 69.5 km ✗ | 3 | 10 (10,240) | 0.000 | 42 % | 0 |

- **On the route, the counterdiabatic evolution matters.** BF-DCQO finds the optimal tour in round 1 on every route and ends with 69–87 % of its samples on it. Without the CD step the knee answer is wrong (+6 % km) and the medium S* tour is only found in round 4, with no probability left on it at the end. With the old settings (h_x 0.25, A 0.5) both medium ablations were wrong, while BF-DCQO ended with 90–96 % on the optimum but needed 5,120–13,312 shots.
- **The tuned settings trade concentration for speed:** P(opt) at the stop is lower (0.69 against 0.90 on medium), because a stronger transverse field tilts the product state less, but the loop stops sooner (7 and 6 rounds against 10 and 13) and never drifts into invalid assignments, which the old settings did in rounds 2–5. The round cap is 25.
- **Against the swap-mixer QAOA** (100 % valid by construction): lower concentration (0.69 against 0.93 at depth 4 on the medium S* route) with fewer two-qubit gates (1,008 against 1,512) and no angle optimisation, about 7,000 shots, where QAOA used ~1,700 exact-simulation evaluations to tune its angles (depths 1–4) plus 1,024 shots. Both find the optimal tour; 3–12 distinct tours are still solved exactly in microseconds classically.

### Tuning BF-DCQO for routes (`route_tuning.py`)

The route BF-DCQO first reused the site-selection settings (h_x = 0.25, A = 0.5 × the longest valid tour). On one truck window it never sampled the best order (+4 % km). `python -m src.quantum.qiskit.route_tuning` reruns BF-DCQO over h_x ∈ {0.25, 0.5, 1.0} × A ∈ {0.5, 1.0, 1.5} × seeds {0, 1, 2}, on all 7 route instances (small and medium S* tours, and the 5 truck windows): 189 runs, each graded against Held–Karp (`results/quantum/route_tuning_cutoff30_income.csv`).

| h_x | A (× longest tour) | Optimal runs (of 21) | Worst km ratio | Mean shots | Mean P(opt) at stop |
|---|---|---|---|---|---|
| 0.25 | 0.5 (old default) | 19 | 1.104 | 8,923 | 0.48 |
| 0.25 | 1.0 | 21 | 1 | 9,899 | 0.40 |
| 0.25 | 1.5 | 19 | 1.166 | 9,460 | 0.49 |
| 0.5 | 0.5 | 20 | 1.019 | 6,193 | 0.42 |
| **0.5** | **1.0 (new default)** | **21** | **1** | **6,242** | 0.42 |
| 0.5 | 1.5 | 21 | 1 | 6,437 | 0.39 |
| 1.0 | 0.5 / 1.0 / 1.5 | 21 each | 1 | 10,484–12,776 | 0.20–0.23 |

- **New route defaults: h_x = 0.5, A = 1.0 × the longest tour.** Every run is optimal, with the fewest shots. A larger penalty keeps the bias from drifting into invalid assignments; a stronger transverse field keeps enough exploration to sample the best order. At h_x = 1.0 the answers are still right, but the distribution stays spread out and needs about twice the shots.
- **In-sample:** the settings are chosen on the same 7 instances they are scored on, with 3 seeds each.
- The route results above and the truck windows ([vehicle-routing windows](#vehicle-routing-windows-vrp_bfdcqopy)) were re-run with the new defaults.

## BF-DCQO (`bfdcqo.py`)

Bias-field digitized counterdiabatic optimisation (Cadavid et al. 2025) for site selection, on the same penalty Ising Hamiltonian as penalty QAOA (λ = 1.05 λ_min), normalised to max |coefficient| = 1. No classical optimiser and no variational angles.

- **Evolution:** impulse regime, only the first-order counterdiabatic term A(λ) = α(λ) O with O = i[H_i, H_f] = −2h_x(Σ h_j Y_j + Σ J_jk (Y_j Z_k + Z_j Y_k)). α(λ) is the variational value that minimises ‖∂_λH + i[A, H]‖, computed in Pauli algebra (checked against dense matrices). λ(t) = sin²(πt/2T), 3 Trotter steps.
- **Bias-field loop:** start in the ground state of H_i = −Σ(h_x X_j + b_j Z_j), a product state Ry(θ_j)\|0⟩ with θ_j = atan2(h_x, b_j). After each round, set b_j = ⟨z_j⟩ over the best 10 % of the 1,024 shots by energy. At most 10 rounds, seed 0 (+ round).
- **Stopping rule and answer, without knowing the optimum:** the loop stops when the bias field repeats, because every later round would be identical (or at the 10-round cap). The run's answer is the lowest-energy shot seen up to then. Both use only the QUBO energy of the sampled bit strings. The exact optimum is used only to grade the run (P(opt), whether the answer is the target). `--stop` ends the loop there; by default all rounds run, for the per-round tables.
- **h_x = 0.25** was chosen on the small tier (swept 1, 0.5, 0.25: final P(opt) 0.31, 0.68, 0.90). 3 or 5 Trotter steps gave the same result. The medium tier is out of sample.
- **Ablation (`--no-cd`):** the same bias-field loop with the counterdiabatic evolution switched off, so only product states are sampled. It isolates what the quantum evolution adds.

```bash
python -m src.quantum.qiskit.bfdcqo          # small and medium, ~10 s and ~3.5 min
python -m src.quantum.qiskit.bfdcqo --no-cd  # ablation
```

| Tier | Method | Answer = optimum? | Found in round | Stops at round (shots) | P(opt) at stop | P(opt), round 10 | Valid, round 10 | CX per circuit |
|---|---|---|---|---|---|---|---|---|
| small (N = 10) | **BF-DCQO** | yes | 1 | 4 (4,096) | 0.90 | 0.90 | 91 % | 540 |
| | no CD | yes | 2 | 7 (7,168) | 0.0002 | 0.0002 (settled on the 2nd best set) | 87 % | 0 |
| medium (N = 20) | **BF-DCQO** | yes | 2 | 6 (6,144) | 0.77 | 0.77 | 79 % | 2,280 |
| | no CD | yes | 4 | 10, cap (10,240) | 0.043 | 0.043 | 26 % | 0 |

For comparison at depth 4 (Gibbs, optimised angles): medium penalty QAOA P(opt) 0.027 (1,520 CX), XY QAOA 0.020 (296 CX). Random bit strings: 2⁻²⁰.

**Over 10 seeds** (`python -m src.quantum.qiskit.bfdcqo_seeds`, `results/quantum/bfdcqo_seeds_summary_cutoff30_income.csv`; same defaults, `--stop`, seed s draws round r with seed s + r):

| Tier | Method | Answer = S* | S* first sampled after (median shots) | Shots used (median) | … / valid sets | Random valid sets, same shots | Random bit strings, same shots |
|---|---|---|---|---|---|---|---|
| small | BF-DCQO | 10 / 10 | 1,024 | 4,096 | 34× | 1.00 | 0.98 |
| | no CD | 10 / 10 | 1,024 | 4,096 | 34× | 1.00 | 0.98 |
| medium | **BF-DCQO** | **10 / 10** | **2,048** (every seed) | 6,144 | 1.3× | 0.72 | 0.006 |
| | no CD | 10 / 10 | 4,096 | 10,240 | 2.1× | 0.88 | 0.010 |

- **The counterdiabatic step halves the shots on the medium tier**, consistently over 10 seeds: S* is sampled after 2,048 shots instead of a median 4,096, and the loop stops after 6,144 instead of 10,240.
- **The last-round P(opt) is not a stable figure:** with CD it is 0.77 for 9 seeds and 0.0003 for the tenth (seed 7, which still answers S*); without CD the median is 0.0002. Report the answer and the shots, not P(opt) at the stop.
- **The shot budgets are not small next to the search space:** on the small tier 34× the number of valid sets, on medium 1.3×. Blind sampling of valid sets would also find S* within the same shots most of the time; blind bit strings, which is what the penalty encoding samples from, would not.

- **BF-DCQO is the strongest quantum method here.** On the medium tier it samples the optimum in round 2 and holds 77 % of its probability on it from round 6, without any angle optimisation.
- **Every run's answer is the optimum**, with and without the counterdiabatic evolution: on these sizes, the lowest-energy shot over a few thousand samples is the optimum either way.
- **What the counterdiabatic evolution adds is speed and concentration:** it finds the optimum sooner (round 2 against 4 on medium; 2,048 against a median 4,096 shots over 10 seeds), the loop converges and stops sooner (6 rounds against the 10-round cap), and the final distribution holds the optimum (P 0.77 against 0.043; on small 0.90 against 0.0002, where the ablation settles on the second-best set). Without it, the answer depends on having kept the single best shot.
- **Caveats:**
  - Once the bias locks onto one bit string, P(opt) mostly reflects how far h_x lets the product state tilt toward it. The fair figures are the round the optimum is found and the total shots, 1,024 per round.
  - The answer is the best sample, not a proof of optimality; certifying the optimum still takes an exact method.
  - The circuits are deeper than QAOA's: 2,280 CX on 20 qubits, against 296 for XY QAOA at depth 4.
  - Greedy still finds the optimum classically in milliseconds. This is a stronger quantum workflow, not an advantage.

### HUBO: with the three-body coverage terms (`--three-body`)

`python -m src.quantum.qiskit.bfdcqo --three-body` adds the third-order inclusion–exclusion terms (`hubo3`, Romero et al. 2025): the coverage part is then exact up to 3 open sites. The penalty bound grows to include them, λ = 1.05 × (λ_min + the largest sum of |three-body terms| through one site), so every minimiser stays feasible (checked on small, medium and every all-47 area). Three-body Pauli terms go straight into H_f and the commutator of the CD term; no other change.

| Instance | Pairwise QUBO optimum = true optimum? | With three-body terms | CX (last round), pairwise → three-body |
|---|---|---|---|
| small | yes | yes, same run: no hexagon is reached by 3 of its sites, so the terms are all zero | 540 → 540 |
| medium | yes | yes; optimum found in round 2 either way, P(opt) 0.77 from round 6 (round 5 pairwise) | 2,280 → 2,424 |
| all-47, AP2 | **no** (picks the true second-best, ratio 0.994) | **yes**: BF-DCQO now picks the true best set SA054 + SA027 + SA013 + SA096 | 180 → 216 |
| all-47, decomposition | final plan optimal | final plan optimal, and now **every** stage picks its exact optimum (30,720 shots) | pool 2,280 → 2,448 |

- **The three-body terms fix the one case where the pairwise approximation is wrong,** for 0–30 % more CX gates (AP2 +20 %, medium +6 %). Elsewhere they do not change the answer.
- With p = 4 the terms are still only exact up to 3 sites (a 4th-order term remains), so this is a better approximation, not the exact objective.

## Coverage vs route trade-off

The classical front (`src/classical/tradeoff.py`) shows that swapping SA149 for SA027 halves the delivery route for −4.8 % residents. The quantum methods were run at points on that front, with the delivery-cost weight β in the QUBO. P(opt) there means the exact QUBO optimum at that β, not S*.

```bash
python -m src.quantum.qiskit.bfdcqo --tier medium --beta 0.1      # also 0.225, 1.4; small: --beta 0.15
python -m src.quantum.qiskit.tsp_qaoa --mixer perm --tier medium --depth 2 --sites SA027 SA026 SA013 SA003
```

Figure: `figures/quantum/tradeoff.png` (`python -m src.quantum.analysis.tradeoff_figure`) marks each BF-DCQO answer on the exact front.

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

## All 47 CRAS: decomposition by Planning Area (`decompose.py`)

47 qubits cannot be simulated (a 2 PB statevector), so the instance is split. Sub-instances are column slices of the loaded `all47` instance (same hexagons, weights and gains), never a rebuilt model.

1. **By Planning Area**, with p = 4 sites kept per area: AP1 5 qubits, AP2 6, AP3 17, AP4 5, AP5 14.
2. **Pooled stage:** the 5 × 4 = 20 picks form one 20-qubit instance with p = 4 (the size of the medium tier).
3. The answer is repaired to exactly 4 sites if needed (never needed in these runs) and scored with `true_objective` on all 47 sites.

![Decomposition of the 47 CRAS](../../figures/quantum/decompose.png)

Every stage uses BF-DCQO with the `bfdcqo.py` defaults (h_x 0.25, 3 Trotter steps, α 0.1, 1,024 shots per round, at most 10 rounds, stop when the bias field repeats, answer = lowest-energy shot, λ = 1.05 λ_min of each sub-QUBO). The exact optimum is used only to score the result. A control runs the same two stages with exact enumeration of each sub-problem, so a miss can be traced to the decomposition or to the solver.

| Run | Plan | F / F(S*) | Max qubits | Shots, all stages |
|---|---|---|---|---|
| Exact optimum (enumeration of 178,365 sets) | SA149 + SA026 + SA013 + SA003 | 1 | – | – |
| Decomposition, exact sub-solves (control) | same | 1 | – | – |
| Decomposition, BF-DCQO, seeds 0–4 | same, all 5 seeds | 1 | 20 | 27,648–33,792 |
| Decomposition, BF-DCQO without CD (ablation, seed 0) | same | 1 | 20 | 41,984 |
| Decomposition, BF-DCQO with three-body terms (seed 0) | same; every stage exact, AP2 included | 1 | 20 | 30,720 |
| Greedy / SA, 20 sweeps (`compare.py`) | same / – | 1 / 0.94 mean, P(opt) 0.32 per run | – | – |

In `compare_<variant>.csv`, P(opt) of `decomp_bfdcqo` is the share of the 5 seeds that reach S*, where one run is the whole pipeline (≈ 30k shots). That is a different unit from one SA run or one QAOA shot.

- **BF-DCQO recovers the global optimum on all 47 CRAS** (78,709 food-insecure residents newly within 30 min), from sub-problems of at most 20 qubits, on all 5 seeds.
- **The decomposition loses nothing here:** the exact control also lands on S*. The CD term only saves shots (about 30k against 42k without it); the decomposition makes each piece easy.
- **Pairwise approximation, first case:** in AP2 the QUBO's lowest-energy set (SA027 + SA013 + SA001 + SA096) is the true second-best set (ratio 0.994 against SA054 + SA027 + SA013 + SA096). BF-DCQO correctly finds the QUBO optimum on every seed. The miss is harmless, since SA054 is not in S*, but it is the first instance where QUBO optimum ≠ true optimum. **Adding the three-body terms (`hubo3`) fixes it:** the true best set then has the lowest energy (−1.881 against −1.870), a reason to run the HUBO version of BF-DCQO.
- **AP1, seeds 2 and 3, pick SA028 instead of SA018:** the two sets tie exactly in F (5,603) and in energy, so both answers are optimal for the area.
- **Caveat:** S* is also the medium-tier optimum, all four sites lie in the medium tier, and greedy finds it too. This shows that the workflow scales past the simulation limit with no loss, not that the problem is hard. The next section uses instances where greedy fails.

### Where greedy fails: all 47 CRAS at p = 7 and 8

At p = 4, greedy finds the optimum, so the decomposition above cannot beat it. Greedy is exact on all 47 CRAS for every p from 2 to 10 under the default weights, but it misses by about 1 % from p = 7 under `cutoff30_insecure` and from p = 8 under `cutoff30_plan` (checked with an ILP). On those instances the decomposition is the same two stages, with p = 7 or 8 in the pooled stage. The exact optimum comes from an integer program, since C(47,8) = 314 million sets is too many to enumerate. SA is the same swap-move annealer as `compare.py`, 100 runs of 20 sweeps.

| Instance (all 47 CRAS) | Greedy | SA, P(opt) / mean | Decomposition, 4 kept per area | **Decomposition, kept by area size (`--keep auto`)** | Shots (auto) |
|---|---|---|---|---|---|
| `cutoff30_insecure`, p = 7 | 0.9938 | 0.00 / 0.933 | 1 | **1** | 29,696 |
| `cutoff30_insecure`, p = 8 | 0.9900 | 0.00 / 0.934 | 1 | **1** | 30,720 |
| `cutoff30_plan`, p = 8 | 0.9912 | 0.02 / 0.953 | 0.9912 | **1** | 28,672 |

Ratios are F / F(S*). Every run is BF-DCQO with the default settings, seed 0, at most 20 qubits. The exact control (same split, exact sub-solves) gives the same ratios in every column, so every loss is the split's, never BF-DCQO's.

- **The quantum workflow finds the exact optimum where both classical heuristics miss** on all three instances. Greedy is 0.6–1.0 % short, and SA almost never finds the optimum.
- **The split rule matters.** Keeping each area's own best 4 loses the `cutoff30_plan` optimum: its best plan uses SA065 (AP5) and SA019 (AP3), which only pay off together with sites in other areas. Keeping sites in proportion to area size (AP1 2, AP2 3, AP3 7, AP4 2, AP5 6; 20 in all) keeps them. Neither rule is guaranteed, and the exact control is how we detect a loss.
- **Still not an advantage:** the ILP solves each of these instances exactly in about 0.1 s. The point is that the workflow beats the simple heuristics on the instances where they fail, while staying within 20 qubits.

## Vehicle-routing windows (`vrp_bfdcqo.py`)

The plan's VRP extension: OR-Tools routes the whole network (62 stops, 5 trucks, [src/classical/README.md](../classical/README.md#vehicle-routing-the-whole-network-vrppy)); a full truck route is far beyond simulation (10–14 stops → 100–196 qubits). So each route's first 4 stops are re-optimised as an open path from CEASA-RJ to the route's 5th stop (fixed ends): the 16-qubit route Hamiltonian of `tsp_bfdcqo.py` with an asymmetric start/end row, same BF-DCQO settings (route-tuned: A = 1.0 × longest path, h_x 0.5, 3 Trotter steps, 1,024 shots per round, stop when the bias repeats, answer = lowest-energy shot).

| Truck | Window (OR-Tools order) | Exact km | OR-Tools km | BF-DCQO km | Round found / stop | Shots | P(opt), last round |
|---|---|---|---|---|---|---|---|
| 1 | CEASA → KIT42 → KIT45 → KIT01 → KIT08 → KIT20 | 10.28 | 10.28 | 10.28 | 1 / 6 | 6,144 | 0.69 |
| 2 | CEASA → KIT24 → KIT14 → RP01 → KIT17 → KIT52 | 18.59 | 18.59 | 18.59 | 1 / 6 | 6,144 | 0.00 |
| 3 | CEASA → KIT53 → KIT44 → KIT33 → KIT32 → RP02 | 19.62 | 19.62 | 19.62 | 1 / 5 | 5,120 | 0.69 |
| 4 | CEASA → KIT09 → KIT28 → KIT05 → KIT07 → KIT18 | 41.87 | 41.87 | 41.87 | 1 / 6 | 6,144 | 0.69 |
| 5 | CEASA → RP05 → KIT38 → KIT43 → KIT15 → KIT39 | 44.76 | 44.76 | 44.76 | 1 / 5 | 5,120 | 0.69 |

- **BF-DCQO returns the exact best order on all 5 windows,** found in round 1 every time, with 1,008 CX per round and 5–6k shots.
- **Truck 4 was the case that motivated the tuning:** with the site-selection settings (h_x 0.25, A 0.5) it never sampled the optimum and returned the second-best order (+4 % km), after the bias field had pushed almost every shot to invalid assignments in rounds 2–7.
- **OR-Tools' order was already optimal on every window,** so this tests the quantum solver on real sub-problems of the fleet plan; it does not improve the plan.
- **The answer rule still matters:** on truck 2 the bias field ends on a near-optimal order (P(opt) 0 in the last round), and the lowest-energy shot from round 1 is what returns the optimum. The same happens on n22 (below).
- The routes come from `src/classical/vrp.py` with a fixed solution count, so these windows are reproducible. (An earlier, time-limited OR-Tools run gave different routes, on which BF-DCQO found all 5 optima.)

## BF-DCQO on n22 (22 qubits)

`python -m src.quantum.qiskit.bfdcqo --tier n22`: the largest site-selection instance simulated directly (22 candidates, p = 3, 2,772 CX per round). The optimum SA026 + SA013 + SA003 first appears in round 3 and is the run's answer (lowest energy; 10 rounds, 10,240 shots). But the bias field does not settle on it: P(opt) peaks at 0.029 (round 7) and the loop ends on SA149 + SA026 + SA013 (ratio 0.906) at the 10-round cap. **At 22 qubits the bias loop alone would miss the optimum; keeping the best shot rescues it.** Compare medium (20 qubits, p = 4): P(opt) 0.77 from round 6.

## Hardware resource estimate (`hardware.py`)

All results above are exact simulations with all-to-all connectivity. `python -m src.quantum.qiskit.hardware` compiles the same circuits, with the committed angles and bias fields, for two targets, and counts what a device would run. The targets are all-to-all (trapped ions, neutral atoms) and IBM's heavy-hex lattice (57-qubit patch), where the router adds SWAPs between distant qubits. Both use the basis CX, RZ, SX, X, at Qiskit optimization level 3, seed 0 (`results/quantum/hardware_resources.csv`).

| Circuit | Qubits | CX, all-to-all | CX, heavy-hex | ×, routing | 2-qubit depth, heavy-hex | No CX error at 0.1 % / 0.5 % (heavy-hex) |
|---|---|---|---|---|---|---|
| XY-QAOA depth 1, small | 10 | 33 (+150 Dicke) | 35 | 1.06 | 13 | 83 % / 40 % |
| XY-QAOA depth 4, small | 10 | 132 (+150) | 167 | 1.27 | 55 | 73 % / 20 % |
| Penalty QAOA depth 4, small | 10 | 360 | 705 | 1.96 | 330 | 49 % / 3 % |
| BF-DCQO round, small | 10 | 540 | 1,193 | 2.21 | 933 | 30 % / 0.3 % |
| XY-QAOA depth 1, medium | 20 | 74 (+400 Dicke) | 123 | 1.66 | 43 | 59 % / 7 % |
| XY-QAOA depth 4, medium | 20 | 293 (+400) | 607 | 2.07 | 181 | 37 % / 0.6 % |
| Penalty QAOA depth 4, medium | 20 | 1,520 | 2,642 | 1.74 | 632 | 7 % / 0 |
| BF-DCQO round, medium (and the all-47 pooled stage) | 20 | 2,280 | 5,715 | 2.51 | 4,239 | 0.3 % / 0 |
| Route BF-DCQO round, small | 9 | 360 | 781 | 2.17 | 529 | 46 % / 2 % |
| Route BF-DCQO round, medium (and each truck window) | 16 | 1,008 | 2,851 | 2.83 | 1,795 | 6 % / 0 |

"Dicke" is the start state of XY-QAOA: it is loaded exactly in simulation and not compiled here; a Bärtschi–Eidenbenz circuit needs about 5·N·p CX (150 small, 400 medium), included in the last column; the Ket port compiles one for real, at 126 and 382 CNOT ([Qiskit and Ket](#qiskit-and-ket)), so the estimate is slightly pessimistic. The last column, (1 − e)^CX, is only a rule of thumb for how often a run has no two-qubit error; the noise-model runs are done separately.

- **XY-QAOA is the most hardware-ready method.** Its ring mixer couples only neighbours, so routing adds 1.1–2.1× CX. At 0.1 % two-qubit error, a depth-1 medium circuit runs without a two-qubit error about 60 % of the time.
- **BF-DCQO, the best method in simulation, is the hardest to run.** Its counterdiabatic term couples many pairs of qubits, so routing multiplies the CX count by 2.2–2.8×. One medium round is about 5,700 CX on heavy-hex, out of reach for today's error rates without error mitigation. On all-to-all hardware it needs 2.3–2.5× fewer CX.
- **Penalty QAOA sits in between,** and its cost grows fastest with depth (every layer repeats all pairwise ZZ terms).
- **What this means for the claims:** the simulated results show what each method does with perfect gates. On current devices, only shallow XY-QAOA on the small and medium tiers is plausible as is.

## IBM Quantum noisy simulation and real hardware (`qiskit/ibm_qaoa.py`, `qiskit/ibm_bfdcqo.py`)

Evaluates both Penalty QAOA (`qaoa_x_gibbs.json`) and closed-loop BF-DCQO transpiled to an IBM Quantum backend's ISA (`generate_preset_pass_manager`, `optimization_level=3`) via `SamplerV2` / `AerSimulator.from_backend`, scored on the true objective F(S).

**Credentials via `.env` (never commit `.env`):** copy [`.env.example`](../../.env.example) to `.env` (already in `.gitignore`) and set `QISKIT_IBM_TOKEN`, `QISKIT_IBM_CHANNEL`, `QISKIT_IBM_INSTANCE` (and optionally `QISKIT_IBM_URL`). Both scripts auto-load `<repo>/.env` or `<repo>/../.env` (or `--env-file`) without logging or writing any secret.

```bash
python -m src.quantum.qiskit.ibm_qaoa --tier small --backend FakeFez --shots 4096 --plot                # local IBM noisy Aer (0 QPU min)
python -m src.quantum.qiskit.ibm_qaoa --list-backends                                                   # list live IBM QPUs via .env
python -m src.quantum.qiskit.ibm_qaoa --tier small --mode live-sim --depths 1 2 --plot                  # local Aer with live QPU noise model
python -m src.quantum.qiskit.ibm_qaoa --tier small --real-hardware --depths 1 2 --dd --twirling --plot  # real IBM QPU
python -m src.quantum.qiskit.ibm_compare                                                                # compare Penalty QAOA results/ibm/ vs previous runs

python -m src.quantum.qiskit.ibm_bfdcqo --tier small --backend FakeFez --n-trot 1 --plot                # local IBM noisy BF-DCQO (CRAS placement, small)
python -m src.quantum.qiskit.ibm_bfdcqo --tier medium --backend FakeFez --n-trot 1 --shots 64 --rounds 5 --precision single --plot
python -m src.quantum.qiskit.ibm_bfdcqo --tier medium --real-hardware --backend ibm_fez --n-trot 1 --rounds 5 --shots 1024 --dd --twirling --plot
python -m src.quantum.qiskit.ibm_bfdcqo_compare                                                         # compare CRAS placement BF-DCQO ideal vs IBM noisy & real QPU

python -m src.quantum.qiskit.ibm_tsp_bfdcqo --tier small --backend FakeFez --n-trot 1 --plot            # local IBM noisy BF-DCQO (delivery route TSP, small 9q)
python -m src.quantum.qiskit.ibm_tsp_bfdcqo --tier medium --backend FakeFez --n-trot 1 --shots 512 --rounds 10 --precision single --plot
python -m src.quantum.qiskit.ibm_tsp_compare                                                            # compare route BF-DCQO ideal vs IBM noisy sims
python -m src.quantum.qiskit.evolution_scaling                                                          # theoretical & IBM hardware evolution-time scaling vs N, p
```

- **Penalty QAOA — small tier real-hardware & noisy simulation** (`results/ibm/small/cutoff30_income/`, `results/ibm/comparison_cutoff30_income.md`, `figures/quantum/ibm/qaoa_x_small_ibm_backends.png`, 4,096 shots, depths 1–5):
  - **Real IBM QPU (`ibm_fez`, Heron r2, XY4 DD + Pauli twirling, job `dc7ir55hdvas73bu7lq0`):** peaks at depth 1 (`174 CZ`, `d2q = 93`) with `P(opt) = 0.0425 ± 0.0032` (5.1× random valid sets, ~106 shots to 99 % vs 550, `feas = 28.1 %`, `E[F/F*|feas] = 0.793`), tracking below `ibm_fez live-sim` due to coherent/crosstalk errors beyond the local Markovian noise model. That is **below 1-sweep simulated annealing** (`sa_1`, `0.0600`), the weakest classical baseline.
  - **How much this shows:** 4,096 shots on 120 valid sets (1,024 bitstrings), with the angles tuned on the noiseless statevector and never re-tuned on hardware. It checks that the hardware path works and S* survives the noise; it is not evidence of a speed-up.
  - **Noisy Aer simulations:** under live `ibm_fez` calibration (`live-sim`), Penalty QAOA peaks at depth 2 (`316 CZ`, `d2q = 138`) with `P(opt) = 0.0735 ± 0.0041` (8.8× random valid sets, ~60 shots to 99 %, ahead of `sa_1` at `0.0600`). Static fake backends peak at depth 1: `FakeFez` `0.0588`, `FakeTorino` `0.0435`, `FakeBrisbane` (`166 ECR`) `0.0334`.
  - Deeper layers decay as heavy-hex SWAP overhead grows (`174 → 951 CZ`), while S* (`SA149 + SA054 + SA026`) remains the single most probable feasible bitstring across every backend (including real `ibm_fez`) and every depth 1–5.

- **BF-DCQO (CRAS site placement) — small & medium noisy simulation + real `ibm_fez` QPU** (`results/ibm/{small,medium}/cutoff30_income/`, `results/ibm/bfdcqo_comparison_cutoff30_income.md`, `figures/quantum/ibm/bfdcqo_ideal_vs_noisy_summary.png`, `bfdcqo_small_ideal_vs_noisy.png`, `bfdcqo_medium_ideal_vs_noisy.png`):
  - **Small tier (`N = 10, p = 3`, 10 rounds × 1,024 shots, exact `density_matrix` noise):** noise flips the optimal Trotter count from `n_trot = 3` to `1`. At `n_trot = 3` (`1,094–1,244` ISA 2Q gates), peak `P(opt)` drops from `0.902` (ideal) to `0.0127` (`FakeFez`), `0.0088` (`FakeTorino`), and `0.0049` (`FakeBrisbane`). Cutting to **`n_trot = 1`** (`381–392` ISA 2Q) boosts peak `P(opt)` up to **22.8×**: **`0.2891`** on `FakeFez` (34.7× random valid, 14 shots to 99 %, 4.9× above `FakeFez` Penalty QAOA), **`0.1992`** on `FakeTorino`, and **`0.0312`** on `FakeBrisbane`. All 6 noisy `small` runs still recover the exact optimum `S*`.
  - **Medium tier (`N = 20, p = 4`) — noisy simulation vs real `ibm_fez` QPU:**
    - **Noisy `FakeFez` simulator:** `n_trot = 3` (`6,045 CZ`, 3 × 32 shots) completely thermalizes (`0 %` feasible vs `30 %` ideal by round 3, 0 `S*` hits); `n_trot = 1` (`1,788 CZ`, 5 × 64 shots) lifts feasibility to `10.9 %` (23.7× random bitstrings, best `F/F* = 0.692`) with 0 `S*` hits.
    - **Real IBM QPU (`ibm_fez`, Heron r2, `n_trot = 1`, `1,788 CZ`, `d2q = 1,422`, XY4 DD + Pauli twirling, 5 × 1,024 = 5,120 shots, jobs `dc7tfcsqtr3c73bd83og`..`dc7tga5pv6mc73bt49tg`):** real hardware coherent/crosstalk errors beyond the local Markovian noise model hold feasibility at `0.3–0.9 %` (near the `0.46 %` uniform bitstring floor), yielding 0 exact `S*` hits across 5,120 shots while the best feasible sample (`SA066 + SA027 + SA026 + SA003`) reaches **`0.7869 F*`** (`61,935` food-insecure residents, rank 63 of 4,845 valid sets, top 1.3 %).

- **BF-DCQO (Delivery route / TSP) — small & medium noisy simulation** (`results/ibm/route/{small,medium}/cutoff30_income/`, `results/ibm/route/tsp_bfdcqo_comparison_cutoff30_income.md`, `figures/quantum/ibm/route/tsp_bfdcqo_ideal_vs_noisy_summary.png`, `tsp_bfdcqo_small_ideal_vs_noisy.png`, `tsp_bfdcqo_medium_ideal_vs_noisy.png`):
  - **Small route (`p = 3` stops, 9 qubits, 10 rounds × 1,024 shots, exact `density_matrix` noise):** cutting `n_trot = 3 → 1` reduces heavy-hex 2Q gates from `770–800` to `250–255` and boosts peak `P(opt tour)` up to **25.4×**: **`0.3965`** (`FakeFez`, 44.4 % of ideal `0.8938`), **`0.2998`** (`FakeTorino`), and **`0.1562`** (`FakeBrisbane`) vs `0.0156 / 0.0098 / 0.0117` at `n_trot = 3`. All 6 noisy runs recover the exact `135.6 km` Held-Karp tour.
  - **Medium route (`p = 4` stops, 16 qubits, `FakeFez` parallel `statevector`):** `n_trot = 3` (`3,107 CZ`, `d2q = 1,849`, 5 × 128 shots) produces `0.0 %` valid tours; `n_trot = 1` (`952 CZ`, `d2q = 584`, 10 × 512 = 5,120 shots) lifts valid tours to `1.6 %` (43× uniform random `0.037 %`) and finds a `143.0 km` valid tour (`1.087×` of the `131.6 km` optimum) with 0 exact hits.

- **Evolution-time scaling vs. N and p** (`src/quantum/qiskit/evolution_scaling.py`, `results/quantum/evolution_time_scaling.md`, `figures/quantum/evolution_time_scaling.png`):
  - Analytical 2Q gate, 2Q depth, and single-shot coherent duration (`T_evol = D_2Q × τ_CZ`) formulas calibrated to `ibm_fez` (`τ_CZ = 84 ns`, median `T_2 = 88 μs`) and overlaid with 12 empirical transpilation points across site placement and delivery routing.

## Still to do

- Noise-model and real-QPU runs for XY-QAOA (small and medium), plus real-QPU `small` BF-DCQO (`n_trot = 1`, site placement and 9-qubit delivery route).
- Decomposition with QAOA (XY mixer) per Planning Area, beside BF-DCQO.
- Re-optimised angles for the XY mixer along the scaling series, and for penalty QAOA beyond N = 12, 16, 20.

Not planned: a warm start from the greedy solution. Greedy already returns the exact optimum on every instance of `compare.py` (small, medium, n22, all47 at p = 4), so a warm-started circuit would begin at the answer and show nothing; where greedy fails (p = 7–8), the decomposition already reaches the optimum.
