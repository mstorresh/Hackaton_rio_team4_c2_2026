# Quantum solvers

QAOA for the site-selection QUBO: one qubit per candidate site (10 in the small tier, 20 in the medium tier), simulated exactly with Qiskit Aer (statevector, double precision) and cross-checked against Ket. Every solution is scored with the true objective F(S), never with the QUBO energy ([README, "Scoring solutions"](../../README.md#scoring-solutions-the-true-objective)).

```bash
python -m src.quantum.check                                    # E table, F(S*), XY weight, Aer == Ket
python -m src.quantum.qaoa --tier small --mixer x  --depth 5   # penalty QAOA
python -m src.quantum.qaoa --tier small --mixer xy --depth 5   # XY-mixer QAOA
python -m src.quantum.qaoa --tier medium --mixer xy --depth 4 --maxiter 120 --refine \
    --angles results/quantum/small/cutoff30_income/qaoa_xy_gibbs.json   # (same for --mixer x)
python -m src.quantum.scaling                                  # n06-n22, transferred angles
python -m src.quantum.figures                                  # figures/quantum/, summary CSV
python -m src.quantum.compare                                  # QAOA vs classical references
```

| File | Content |
|---|---|
| `qaoa.py` | QAOA: circuit, objectives, angle search, metrics; writes `results/quantum/<tier>/<variant>/qaoa_<mixer>_<objective>.json` |
| `check.py` | consistency checks (energy table = Qiskit operator, F(S*) = reference, XY keeps Σx = p, Aer and Ket distributions agree to 1e-16) |
| `scaling.py` | transfers the small-tier angles to n06–n22 → `results/quantum/scaling_<variant>.csv` |
| `figures.py` | `figures/quantum/depth_sweep.png`, `scaling.png`, `results/quantum/summary_<variant>.csv` |
| `compare.py` | QAOA vs quick classical references on the same metrics → `results/quantum/compare_<variant>.csv` |
| `tsp_qaoa.py` | QAOA for the delivery route (TSP) through the open CRAS, against the exact Held-Karp tour → `results/quantum/<tier>/<variant>/tsp_qaoa.json` |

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

The route from CEASA-RJ through the open CRAS of S* (the same stops and the same `inst.d` road-estimate km as `src/classical/tsp.py`), as a QUBO with position encoding: x[i, t] = 1 if stop i is visited t-th, n stops → n² qubits, the depot fixed at both ends. Penalty A (each stop once, each position once) = the longest valid tour, in km; the script checks that the ground state is the optimal tour. Penalty QAOA with the same circuit, Gibbs objective (η = 5) and angle search as `qaoa.py`. Seed 0, 1,024 shots.

```bash
python -m src.quantum.tsp_qaoa --tier small --depth 8     # 3 stops, 9 qubits, ~40 s
python -m src.quantum.tsp_qaoa --tier medium --depth 4    # 4 stops, 16 qubits, ~6 min
```

| Tier | Qubits | Depth | P(optimal tour) | Valid samples | P(opt \| valid) | Random valid tour | Shots to 99 % | Best shot |
|---|---|---|---|---|---|---|---|---|
| small (3 stops) | 9 | 8 | 0.046 | 5.1 % (random bits 1.2 %) | 0.90 | 0.33 | 99 | 135.6 km = optimum |
| medium (4 stops) | 16 | 4 | 0.024 | 27 % (random bits 0.04 %) | 0.087 | 0.083 | 192 | 131.6 km = optimum |

- On both tiers the best shot is the exact Held-Karp tour (small: CEASA → SA026 → SA054 → SA149 → CEASA, medium: CEASA → SA003 → SA026 → SA013 → SA149 → CEASA).
- **Small tier:** among valid samples QAOA strongly prefers the optimal tour (90 %, against 1 in 3 at random). Only 5 % of samples are valid, though.
- **Medium tier:** depth 4 mostly learns the constraints (valid share 0.04 % → 27 %) and has no preference among valid tours yet (8.7 % against 8.3 % at random).
- **Context:** 3–4 stops have 3–12 distinct tours, solved exactly in microseconds. Sampling random permutations needs fewer shots (11 and 53 to 99 %) than QAOA on bit strings, because QAOA spends most of its samples on invalid assignments. This is the case for a constraint-preserving mixer, as with XY for site selection. The run shows the routing half of the plan as a verified quantum workflow, not an advantage.

## Still to do

- BF-DCQO (bias-field digitised counterdiabatic optimisation) on the same Hamiltonian, compared on the same metrics; HUBO version with `--three-body` terms.
- A warm start from the greedy solution, and noise-model runs.
- Decomposition of `all47` (47 qubits cannot be simulated): sub-QUBOs by Planning Area, then merge and repair.
- Re-optimised (rather than transferred) angles along the scaling series, at least for penalty QAOA.
- TSP with a permutation-preserving mixer (Hadfield et al. 2019), so every sample is a valid tour.
