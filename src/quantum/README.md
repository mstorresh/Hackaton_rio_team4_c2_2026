# Quantum solvers

QAOA for the site-selection QUBO: one qubit per candidate site (10 in the small tier, 20 in the medium tier), simulated exactly with Qiskit Aer (statevector, double precision) and cross-checked against Ket. Every solution is scored with the true objective F(S), never with the QUBO energy ([README, "Scoring solutions"](../../README.md#scoring-solutions-the-true-objective)).

```bash
python -m src.quantum.check                                    # E table, F(S*), XY weight, Aer == Ket
python -m src.quantum.qaoa --tier small --mixer x  --depth 5   # penalty QAOA
python -m src.quantum.qaoa --tier small --mixer xy --depth 5   # XY-mixer QAOA
python -m src.quantum.qaoa --tier medium --mixer xy --depth 4 --maxiter 120 --refine \
    --angles results/quantum/small/cutoff30_plan/qaoa_xy_gibbs.json   # (same for --mixer x)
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

## Results (`cutoff30_plan`, `results/quantum/summary_cutoff30_plan.csv`)

![depth sweep](../../figures/quantum/depth_sweep.png)

| Tier | QAOA | Depth | P(opt) | Shots to 99 % (random valid sets) | Valid samples | E[F/F*] over valid samples | Most likely valid set | CX (+ Dicke) |
|---|---|---|---|---|---|---|---|---|
| small | penalty | 4 | **0.205** | **20** (550) | 63 % | 0.94 | **S\*** | 360 |
| small | XY | 4 | 0.145 | 29 (550) | 100 % | 0.73 | **S\*** | 136 (+ ~150) |
| medium | penalty | 4 | **0.039** | **117** (22,310) | 37 % | 0.88 | **S\*** | 1,520 |
| medium | XY | 4 | 0.009 | 493 (22,310) | 100 % | 0.66 | 0.86 F* | 296 (+ ~400) |

- **Time to solution:** on the medium tier, penalty QAOA sees the optimum with 99 % confidence in about 117 shots and XY QAOA in about 490. Drawing random valid sets takes about 22,300 (190× and 45× more).
- **For penalty QAOA, the single most likely valid set is S\*** at every depth on both tiers, so reading off the top valid outcome already gives the optimum.
- **Penalty QAOA concentrates more probability on the optimum. XY-mixer QAOA wastes no samples and uses fewer CX:** about 2.2× fewer on the medium tier and 1.3× fewer on the small tier, including ~5Np CX for the Dicke state (2.6–5.1× fewer without it). On the medium tier, 63 % of the penalty samples have the wrong number of sites. Among valid samples, penalty QAOA hits S* with probability 0.039 / 0.37 = 0.11, against 0.009 for XY.
- **Depth helps up to 4 layers.** Depth 5 adds nothing on the small tier.

![scaling](../../figures/quantum/scaling.png)

**Scaling (N = 6–22, p = 3, depth 3, small-tier angles reused with no re-optimisation, `scaling_cutoff30_plan.csv`):**
- **XY QAOA** keeps a steady advantage: P(opt) is 5–13× random (median 11×) from N = 11 to 22. Shots to 99 % grow from 49 at N = 10 to 614 at N = 22, against 550 and 7,090 for random valid sets. At N = 6–8 it is no better than random, because the optimum there is a different set (SA146 + SA149 + SA043), so angles tuned for n10 don't fit.
- **Penalty QAOA** collapses away from N = 10. The share of valid samples drops from 47 % to 2 %, because λ and the spectrum change with N and the transferred angles no longer balance them. Without per-instance tuning, the XY mixer is the one that scales.
- **N = 23 and 24 are not run.** N = 22 already peaks at 1.4 GB, and this machine has 3 GB. Run them with `--max-n 24` on a larger machine.

## Comparison with classical methods (`compare.py`, `results/quantum/compare_cutoff30_plan.csv`)

Same instances, same true objective, same metrics. The classical rows are quick references written for this comparison: exhaustive search, greedy, and simulated annealing (SA) on the same penalty-free QUBO, with swap moves, run 300 times with seed 0. **The proper classical baselines belong to the classical workstream (`src/classical/`).**

**Medium tier (N = 20, p = 4):**

| Method | P(opt) per run / shot | Runs or shots to 99 % | Mean F/F* | Valid | Time per run |
|---|---|---|---|---|---|
| Exhaustive (4,845 sets) | 1 | 1 | 1.000 | 100 % | 0.44 s |
| Greedy | 1 | 1 | 1.000 | 100 % | 1.6 ms |
| SA, 20 sweeps | 0.31 | 12 | 0.96 | 100 % | 11 ms |
| SA, 5 sweeps | 0.050 | 90 | 0.87 | 100 % | 4 ms |
| **Penalty QAOA, depth 4** | 0.039 | 117 | 0.88 | 37 % | angles: ~480 circuit runs, then shots |
| SA, 1 sweep | 0.010 | 458 | 0.70 | 100 % | 1.1 ms |
| **XY QAOA, depth 4** | 0.009 | 493 | 0.66 | 100 % | as above |
| Random valid set | 0.0002 | 22,310 | 0.44 | 100 % | |

- **Greedy finds the exact optimum on every instance** (small, medium, n22, all47). Coverage has diminishing returns, the case greedy is built for, and these instances are easy for it.
- **One depth-4 QAOA shot is worth roughly one short SA run:** penalty QAOA sits between SA with 1 and 5 sweeps, and XY QAOA matches SA with 1 sweep. The small tier and n22 show the same ordering.
- **Classical wins on total cost:** QAOA also has to tune its angles (hundreds of circuit runs), which SA and greedy don't need.

**What this shows, and what it does not.** The exact optimum takes milliseconds classically: C(20, 4) = 4,845 sets, or an ILP for all 47 CRAS. These runs show a complete, verified quantum workflow on the real instance, scored on the true objective. They do not show a quantum advantage. Also, the objective (Gibbs, η = 5) was chosen on the small tier and the small-tier numbers come from those same runs; the medium tier and the scaling series are the out-of-sample evidence.

## Still to do

- BF-DCQO (bias-field digitised counterdiabatic optimisation) on the same Hamiltonian, compared on the same metrics; HUBO version with `--three-body` terms.
- A warm start from the greedy solution, and noise-model runs.
- Decomposition of `all47` (47 qubits cannot be simulated): sub-QUBOs by Planning Area, then merge and repair.
- Re-optimised (rather than transferred) angles along the scaling series, at least for penalty QAOA.
