# Results

Every result of the project in one place, with the file it comes from. Methods are in [algorithms.md](algorithms.md); the story and the recommendation are in [report.md](report.md). The full per-run tables stay in [src/quantum/README.md](../src/quantum/README.md), [src/classical/README.md](../src/classical/README.md) and [classical_report.md](classical_report.md).

**How to read the numbers.**
- Every answer is scored with the true objective F(S), the food-insecure residents newly within 30 minutes, against the exact optimum S\*. QUBO energies are never compared.
- P(opt) is the probability that one sample (quantum) or one run (classical heuristic) returns S\*.
- "Shots to 99 %" is how many samples it takes to see S\* at least once with 99 % probability.
- Simulations are exact statevector runs, seed 0, 1,024 shots per circuit, on the default weights (`cutoff30_income`).

## 1. The plan

Exact optimum of each tier (`results/network/reference_optima.csv`), confirmed by exhaustive search, an integer program and every quantum method:

| Tier | Open | Optimum S\* | F(S\*): food-insecure residents | 2nd best | Residents newly ≤ 30 min | City coverage ≤ 30 min (today 63.7 %) | Exact route from CEASA-RJ |
|---|---|---|---|---|---|---|---|
| small | 3 of 10 | SA149 + SA054 + SA026 | **53,924** | 50,415 | 564 k | 72.8 % | 135.6 km |
| medium | 4 of 20 | SA149 + SA026 + SA013 + SA003 | **78,709** | 75,200 | 477 k | 71.4 % | 131.6 km |
| all 47 CRAS | 4 of 47 | SA149 + SA026 + SA013 + SA003 (the medium optimum) | 78,709 | 76,488 | 477 k | | 131.6 km |

**Two plans for the medium tier.** The survey's margin cannot separate the optimum (A) from the knee of the coverage vs route front (B):

| Plan | Sites | Food-insecure reached | … below the food basket | Residents | Coverage ≤ 30 min | Route | Optimal under survey error* |
|---|---|---|---|---|---|---|---|
| **A: the optimum** | SA149 + SA026 + SA013 + SA003 | **78,709** | **42.4 k** | 477 k | 71.4 % | 131.6 km | 59 % |
| **B: the short route** | SA027 + SA026 + SA013 + SA003 | 74,908 | 36.1 k | 647 k | 74.1 % | **65.4 km** | 36 % |

\* Share of 389 draws: each Planning Area's rate shifted by up to ±3.5 points, the income slope refitted freely (`results/classical/sensitivity_survey.csv`). In the other 111 of 500 draws the slope hits its bound (−5) and A wins 90 %; over all 500, 66 % and 28 %. Over all draws A keeps on average 98.6 % of each draw's optimum (worst 86.5 %), B 92.9 % (worst 77.8 %).

![Plan A](../figures/route/final_medium.png)

**How the medium optimum moves with the other uncertain inputs** (`python -m src.classical.sensitivity`, exact enumeration):

| Access cutoff T | Optimum | Lead over the 2nd best | Plan A's ratio |
|---|---|---|---|
| 20 min | SA008 + SA026 + SA013 + SA003 | 2.0 % | 0.914 |
| 25 min | SA146 + SA026 + SA013 + SA003 | 0.5 % | 0.967 |
| **30 min** | **SA149 + SA026 + SA013 + SA003 (A)** | 4.5 % | 1 |
| 35 min | SA149 + SA054 + SA026 + SA003 | 0.9 % | 0.991 |
| 40 min | SA149 + SA026 + SA013 + SA003 (A) | 5.0 % | 1 |
| 45 min | SA146 + SA149 + SA043 + SA013 | 0.1 % | 0.942 |

- **Income slope** (`sensitivity_beta.csv`): every slope from −1 to −3 keeps plan A; the fitted slope is −1.28. At −0.5 SA054 replaces SA013, and at 0 (an even share within each Planning Area) the optimum is SA043 + SA054 + SA026 + SA003.
- **What is stable:** SA026 and SA003 are in the optimum for every T from 20 to 40 minutes, and SA013 in all but 35. Plan A keeps at least 91 % of every cutoff's optimum.

![Sensitivity of the plan](../figures/classical/sensitivity.png)

**How many CRAS** (formulation C, a cost λ per CRAS; `results/classical/<tier>_lambda_sweep.csv`): each extra CRAS adds less. At λ = 10,000 people the optimum opens exactly 3 (small) and 4 (medium), and it stays the same for λ between 8.6–13.3 k (small) and 9.5–13.3 k (medium). Brute force and the ILP agree on all 51 values of λ in both tiers.

![How many CRAS, medium tier](../figures/classical/medium_curve.png)

**Robustness** (`results/classical/robustness.csv`): each weighting's optimum, scored under every other.

| Medium tier, optimum under | Sites | Food-insecure reached | Worst ratio under the other weightings |
|---|---|---|---|
| **default** (income-adjusted food-insecure residents) | SA149 SA026 SA013 SA003 | **78.7 k** | 0.69 |
| same, decaying access (τ = 20 min) | same four sites | 78.7 k | 0.69 |
| even share per Planning Area | SA043 SA054 SA026 SA003 | 68.0 k | 0.85 |
| × affordability × food environment (approach plan) | SA149 SA043 SA026 SA003 | 64.0 k | 0.55 |
| every resident | SA008 SA027 SA026 SA013 | 64.1 k | 0.70 |

SA026 is chosen under every weighting, and the access function does not change the plan. The default weights reach the most food-insecure residents, and the most of them below the food basket (42.4 k).

## 2. Site selection: classical against quantum

`results/quantum/compare_cutoff30_income.csv` (`python -m src.quantum.analysis.compare`). QAOA at depth 4 (n22: depth 3, transferred angles); BF-DCQO at its last round (10).

| Method | Small (10 qubits) P(opt) | Shots / runs to 99 % | Medium (20 qubits) P(opt) | Shots / runs to 99 % | Valid samples (medium) |
|---|---|---|---|---|---|
| Exhaustive, greedy | 1 | 1 | 1 | 1 | 100 % |
| **BF-DCQO** | **0.90** | 2 | **0.77** | 3 | 79 % |
| Simulated annealing, 20 sweeps | 0.68 | 4 | 0.48 | 7 | 100 % |
| XY-mixer QAOA | 0.39 | 9 | 0.020 | 229 | 100 % |
| Simulated annealing, 5 sweeps | 0.29 | 14 | 0.14 | 31 | 100 % |
| Penalty QAOA | 0.16 | 27 | 0.027 | 170 | 11 % |
| Simulated annealing, 1 sweep | 0.060 | 74 | 0.020 | 228 | 100 % |
| BF-DCQO without the CD step | 0.0002 | | 0.043 | 105 | 26 % |
| Random valid set | 0.0083 | 550 | 0.0002 | 22,310 | 100 % |

- **BF-DCQO's answer** (its lowest-energy shot) is S\* in every run, with or without the counterdiabatic step. The CD step finds it sooner and makes the final distribution concentrate on it: 0.77 against 0.043 on medium. On small, the ablation settles on the second-best set.
- **Depth-4 QAOA needs 100–130× fewer shots than random valid sets on medium**, but one QAOA shot is worth about one 1-sweep annealing run. Its shot counts also leave out training: tuning the angles takes 2,595 (XY) and 3,077 (penalty) exact evaluations on medium, counting the small-tier tuning they start from. On hardware each evaluation would need about 10³ shots (`training_evals` in the CSV).

**BF-DCQO over 10 seeds** (`results/quantum/bfdcqo_seeds_summary_cutoff30_income.csv`, `python -m src.quantum.qiskit.bfdcqo_seeds`). The last-round P(opt) is measured after the bias field has locked onto the best shot so far, so shots are the fair measure:

| Tier | Method | Answer = S\* | S\* first sampled after (median shots) | Loop stops after (median shots) | Random valid sets, same shots: P(see S\*) | Random bit strings, same shots |
|---|---|---|---|---|---|---|
| small | BF-DCQO | 10 of 10 | 1,024 | 4,096 | 1.00 | 0.98 |
| medium | **BF-DCQO** | **10 of 10** | **2,048** | **6,144** | 0.72 | 0.006 |
| medium | without the CD step | 10 of 10 | 4,096 | 10,240 | 0.88 | 0.010 |

- **The answer is right on every seed.** The last-round P(opt) is 0.77 for 9 of 10 medium seeds and 0.0003 for the tenth.
- **The comparison that matters is with random bit strings,** because the penalty encoding samples from all 2²⁰ of them. Random valid sets would also find S\* with this many shots, because there are only 4,845 of them.
- **The CD step halves the shots** needed to see S\* and to stop.
- **Two-qubit gates (medium):** XY-QAOA 296 CX at depth 4 (+ the Dicke state), penalty QAOA 1,520, BF-DCQO 2,280 per round.
- **Three-body (HUBO) BF-DCQO:** the same answer on small and medium, with 6 % more CX on medium.
- **22 qubits (n22):** BF-DCQO finds the optimum in round 3 and returns it as its answer. The bias field, though, ends on a near-optimal set (P(opt) 0.0002 at round 10), so keeping the best shot is what saves the run.

![P(opt) against depth](../figures/quantum/depth_sweep.png)

## 3. Scaling with the number of sites

`results/quantum/scaling_cutoff30_income.csv`: N = 6 to 22 candidates, p = 3, depth 3. The angles are the small tier's (N = 10), reused without re-optimising.

| N | XY-QAOA P(opt) | × random | Shots to 99 % (random valid) | Penalty QAOA P(opt) | Penalty valid share |
|---|---|---|---|---|---|
| 10 | 0.278 | 33× | 14 (550) | 0.151 | 55 % |
| 12 | 0.064 | 14× | 70 (1,011) | 0.025 | 11 % |
| 16 | 0.030 | 17× | 151 (2,577) | 0.0068 | 1.7 % |
| 20 | 0.016 | 19× | 281 (5,248) | 6 × 10⁻⁷ | 0.02 % |
| 22 | 0.012 | 19× | 377 (7,090) | 0.0060 | 1.5 % |

- **XY-QAOA scales with transferred angles.** From N = 16 to 22 it stays 17–20× better than a random valid set, so it needs about 19 times fewer shots than random sampling at each size. It dips at N = 7, 9, 11 and 15, the sizes where the optimum changes.
- **Penalty QAOA collapses with transferred angles,** because the penalty and the energy spectrum change with N. Re-optimising its angles (about 600 circuit runs at N = 20) restores it: P(opt) goes from 6 × 10⁻⁷ to 0.020 at N = 20, 22× random (`qaoa_x_gibbs_reopt.json`).

![Scaling with N](../figures/quantum/scaling.png)

## 4. All 47 CRAS: decomposition within 20 qubits

`results/quantum/all47/<variant>/decompose*.json` (`python -m src.quantum.qiskit.decompose`). Split by Planning Area (5–17 qubits each), then a 20-qubit pooled stage, all with BF-DCQO.

| Instance | Greedy | Simulated annealing P(opt) | Decomposition + BF-DCQO | Same split, exact sub-solves | Shots |
|---|---|---|---|---|---|
| default weights, p = 4 | optimal | 0.32 | **optimal, 5 of 5 seeds** | optimal | 27,648–33,792 |
| `cutoff30_insecure`, p = 7 | 0.9938 | 0.00 | **optimal** | optimal | 29,696 |
| `cutoff30_insecure`, p = 8 | 0.9900 | 0.00 | **optimal** | optimal | 30,720 |
| `cutoff30_plan`, p = 8 | 0.9912 | 0.02 | **optimal** (sites kept by area size) | optimal | 28,672 |

- **The quantum workflow reaches the exact optimum on all 47 CRAS,** including the three instances where greedy and simulated annealing miss it. An integer program still solves each of them in about 0.1 s.
- **The split rule matters.** Keeping each area's best 4 sites loses the `cutoff30_plan` p = 8 optimum (0.9912); keeping sites in proportion to area size recovers it. The exact control shows the loss comes from the split, never from BF-DCQO.
- **The three-body terms fix the one area where the pairwise QUBO ranks wrongly** (AP2, ratio 0.994), for 20 % more CX in that area.

![Decomposition of the 47 CRAS](../figures/quantum/decompose.png)

## 5. Delivery route

**Exact routes** (`results/classical/tsp_routes.csv`, Held-Karp = brute force):
- small: CEASA → SA026 → SA054 → SA149 → CEASA, 135.6 km;
- medium: CEASA → SA003 → SA026 → SA013 → SA149 → CEASA, 131.6 km.

**Quantum route solvers** (`results/quantum/<tier>/cutoff30_income/tsp_*.json`):

| Route | Method | P(optimal tour) | Valid samples | Shots to 99 % | CX |
|---|---|---|---|---|---|
| small (3 stops, 9 qubits) | swap-mixer QAOA, depth 1 / depth 6 | 0.92 / 0.9999 | 100 % | 2 / 1 | 128 / 768 |
| | BF-DCQO (stops at round 4) | 0.87 | 87 % | | 360 per round |
| | penalty QAOA, depth 8 (A = 0.5 × longest) | 0.094 | 10 % | 47 | 480 |
| | random valid tour | 0.33 | 100 % | 11 | |
| medium (4 stops, 16 qubits) | **swap-mixer QAOA, depth 4** | **0.93** | 100 % | 2 | 1,512 |
| | **BF-DCQO** (optimal tour found in round 1, stops at round 7) | 0.69 | 69 % | | 1,008 per round |
| | BF-DCQO without the CD step | 0.000 | 42 % | | 0 |
| | penalty QAOA, depth 4 | 0.024 | 27 % | 192 | 672 |
| | random valid tour | 0.083 | 100 % | 53 | |

- **Every sample of the swap-mixer QAOA is a tour,** which is what makes route QAOA useful. Penalty QAOA spends most of its samples on invalid assignments.
- **BF-DCQO returns the optimal tour on all 7 route instances:** the two tier routes and the first 4 stops of each of the 5 truck routes. Its settings (h_x 0.5, A = 1.0 × the longest tour) were tuned on those same 7 instances, 21 of 21 runs optimal (`results/quantum/route_tuning_cutoff30_income.csv`). With the site-selection settings it missed one window by 4 %.
- **Without the CD step** the route answer can be wrong: on the knee-set route it returns 69.5 km against the optimal 65.4 km.

**The whole network** (`results/classical/vrp_summary.json`): 62 stops (the 58 existing facilities plus the 4 new CRAS of the all-47 optimum), 14 drops per truck.

| Plan | Trucks | Total km |
|---|---|---|
| **Joint routing (OR-Tools)** | 5 | **376** |
| One depot run per Planning Area | 7 | 471 |
| One truck, no capacity (≈ lower bound) | 1 | 294 |

Routing jointly saves 95 km (20 %) and 2 trucks. Route BF-DCQO on the first 4 stops of each truck (16 qubits) returns the exact best order on all 5; OR-Tools' order was already optimal there.

![Fleet routes](../figures/route/vrp.png)

## 6. Coverage against route length

`results/classical/tradeoff_<tier>.csv`, `tradeoff_beta_<tier>.csv`, `results/quantum/medium/cutoff30_income/pareto_qaoa.json`.

- **The exact front (medium):** 14 Pareto-optimal plans among the 4,845 sets.
  - Swapping SA149 for SA027 halves the route, 131.6 → 65.4 km, for −4.8 % food-insecure residents (78,709 → 74,908).
  - The QUBO's delivery term is a proxy (star plus pairs, not a tour), but it correlates 0.96–0.98 with the exact route length.
- **BF-DCQO at fixed β** finds each β's exact QUBO optimum:
  - β = 0.1, 0.225 and 1.4 on medium, and 0.15 on small;
  - at β = 1.4 the loop does not converge in 10 rounds, but the answer is still right.
- **Multi-objective QAOA:**

| Medium tier | Front points found (of 14) | Non-supported found (of 10) | Hypervolume at 100 samples | at 1,000 | at 12,000 |
|---|---|---|---|---|---|
| **QAOA, random weights, transferred angles** | 11 | 8 | 0.88 | 0.99 | 0.997 |
| Random valid sets (mean of 5 seeds) | | | 0.68 | 0.93 | 0.9997 |
| Weighted sum solved exactly | 4 | 0 | 0.97 | | |

QAOA finds plans that no weighted sum can reach, and it beats random sampling up to about 4,500 samples. By 12,000 samples random sampling has drawn most of the 4,845 sets and catches up.

![The trade-off with the quantum answers](../figures/quantum/tradeoff.png)

## 7. Hardware

**Compiled circuits** (`results/quantum/hardware_resources.csv`, Qiskit optimisation level 3):

| Circuit | Qubits | CX, all-to-all | CX, IBM heavy-hex | Runs with no CX error at 0.1 % error per CX |
|---|---|---|---|---|
| XY-QAOA depth 1, medium | 20 | 74 (+400 Dicke) | 123 | 59 % |
| XY-QAOA depth 4, medium | 20 | 293 (+400) | 607 | 37 % |
| Penalty QAOA depth 4, medium | 20 | 1,520 | 2,642 | 7 % |
| BF-DCQO round, medium | 20 | 2,280 | 5,715 | 0.3 % |
| Route BF-DCQO round, medium | 16 | 1,008 | 2,851 | 6 % |

**The best method in simulation (BF-DCQO) is the hardest to run.** Its counterdiabatic term couples many pairs, so routing on heavy-hex multiplies its CX count by 2.5. Only shallow XY-QAOA is plausible on today's devices without error mitigation.

**IBM noise models and the real `ibm_fez` device** (Heron r2; dynamical decoupling and Pauli twirling on hardware). Sources: `results/ibm/comparison_cutoff30_income.md`, `bfdcqo_comparison_cutoff30_income.md` and `route/tsp_bfdcqo_comparison_cutoff30_income.md`.

| Circuit | Where | Two-qubit gates | Result |
|---|---|---|---|
| Penalty QAOA, small, depth 1 | **real ibm_fez**, 4,096 shots | 174 CZ | P(opt) 0.0425: 5.1× a random valid set, below 1-sweep simulated annealing (0.06); S\* is still the most probable valid answer |
| BF-DCQO, small, 1 Trotter step | FakeFez noise model, 10 × 1,024 shots | 392 CZ | P(opt) 0.289, 35× a random valid set; S\* recovered on all 6 noisy runs |
| BF-DCQO, small, 3 Trotter steps (as in simulation) | FakeFez noise model | 1,231 CZ | P(opt) 0.013 |
| Route BF-DCQO, small route, 1 Trotter step | FakeFez noise model | 254 CZ | P(optimal tour) 0.397; the 135.6 km tour recovered on all 6 noisy runs |
| BF-DCQO, medium, 1 Trotter step | **real ibm_fez**, 5 × 1,024 shots | 1,788 CZ | 0.3–0.9 % valid samples (random bit strings: 0.46 %), no shot is S\*; best valid sample 0.787 F\* (rank 63 of 4,845) |
| Route BF-DCQO, medium route, 1 Trotter step | FakeFez noise model, 10 × 512 shots | 952 CZ | 1.6 % valid tours, best 143.0 km against the optimal 131.6 |

- **Under noise, shallower is better.** Cutting BF-DCQO from 3 Trotter steps to 1 multiplies its P(opt) by up to 23× on the noise models, because it divides the two-qubit gates by three.
- **10 qubits work; 20 do not yet.** On the small tier the noisy runs still recover the optimum. The 20-qubit BF-DCQO circuit on the real device takes about 119 μs, longer than the qubits' coherence time (T₂ ≈ 88 μs), and its samples are no better than random bit strings.
- **Penalty QAOA on hardware** has depth-1 angles tuned on the noiseless simulator and never re-tuned. With 4,096 shots against 120 valid sets, it checks the hardware path, not a speed-up.

![IBM backends](../figures/quantum/ibm/qaoa_x_small_ibm_backends.png)

![BF-DCQO, ideal against noisy](../figures/quantum/ibm/bfdcqo_ideal_vs_noisy_summary.png)

## 8. Qiskit and Ket

`results/quantum/qiskit_vs_ket/` ([qiskit_vs_ket.md](qiskit_vs_ket.md)):
- **Same output distributions:** for the same inputs, Qiskit and Ket agree to 10⁻¹⁴ for every method, from 6 to 22 qubits.
- **Exact reproduction:** every run without a classical optimiser reproduces exactly, on both tiers.
- **Variational runs:** they return the same answers, but COBYLA's path depends on the software environment, so P(opt) at depth 5 varies between environments (0.16–0.30 for small-tier penalty QAOA).
- **Speed:** Ket is 2–22× slower per simulation.

## 9. The end-to-end run

`python main.py` (`results/main/<tier>_<sdk>/`): model, classical, quantum, route and summary with fixed settings. Every answer is optimal in all four runs.

| Tier, SDK | Exhaustive, greedy, SA | XY-QAOA depth 3 | BF-DCQO | Held-Karp, route BF-DCQO |
|---|---|---|---|---|
| small, Qiskit | S\* | S\* (P(opt) 0.28) | S\* | 135.6 km |
| medium, Qiskit | S\* | S\* (transferred angles) | S\* | 131.6 km |
| small, Ket | S\* | S\* | S\* | 135.6 km |
| medium, Ket | S\* | S\* | S\* | 131.6 km |

## 10. What was tuned where

So that in-sample results are not read as out-of-sample ones:
- **Small tier** (on the previous weighting): the Gibbs objective (η = 5) and BF-DCQO's h_x = 0.25. The medium tier and the scaling series are out of sample for both.
- **Route BF-DCQO:** h_x 0.5 and A = 1.0 were chosen on the same 7 route instances they are scored on.
- **Decomposition:** the keep-by-size rule was introduced after the keep-4 rule lost one p = 8 optimum.
- **Penalty QAOA:** the re-optimised angles at N = 12, 16 and 20 are per-instance optimisations, not transfers.
