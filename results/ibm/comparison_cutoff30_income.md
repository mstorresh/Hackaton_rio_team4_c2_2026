# IBM Quantum Simulation Results vs Previous Baselines (`small`, `cutoff30_income`)

Instance: **N = 10 candidate sites, p = 3 open** (`C(10,3) = 120` valid sets; random valid `P(opt) = 0.0083`, `550` shots to 99%).
All IBM runs reuse the exact Penalty QAOA QUBO terms, penalty $\lambda$, and angles from `results/quantum/small/cutoff30_income/qaoa_x_gibbs.json`, transpiled to each backend's native ISA (`optimization_level=3`) and scored with the true objective $F(S)$.

## 1. Best-depth IBM runs vs previous quantum & classical results

| Method | Source | P(opt) | Shots/Runs to 99% | Mean F/F* (valid) | Valid share | Notes |
|---|---|---:|---:|---:|---:|---|
| `greedy` | previous_classical | 1.0000 | 1.0 | 1.0000 | 100.0% | deterministic |
| `exhaustive` | previous_classical | 1.0000 | 1.0 | 1.0000 | 100.0% | 120 sets |
| `bfdcqo_r10` | previous_qiskit_ideal | 0.9021 | 2.0 | 0.9985 | 90.9% | h_x 0.25, n_trot 3, 10 rounds x 1024 shots, optimum first seen in round 1; run's answer (lowest-energy shot) = optimum: True, found in round 1; p_opt is the last round only |
| `sa_20` | previous_classical | 0.6800 | 4.0 | 0.9722 | 100.0% | 20 sweeps, 300 runs, seed 0 |
| `qaoa_xy_d4` | previous_qiskit_ideal | 0.3865 | 9.4 | 0.8439 | 100.0% | gibbs, eta 5.0, COBYLA from 2 starts, best from INTERP (300 evals) |
| `ket_qaoa_x_d4` | previous_ket_ideal | 0.2990 | 13.0 | 0.9185 | 47.1% | Ket dense statevector (re-optimised COBYLA) |
| `sa_5` | previous_classical | 0.2867 | 13.6 | 0.8951 | 100.0% | 5 sweeps, 300 runs, seed 0 |
| `qaoa_x_d4` | previous_qiskit_ideal | 0.1563 | 27.1 | 0.8606 | 58.0% | gibbs, eta 5.0, COBYLA from 2 starts, best from padded (300 evals) |
| `qaoa_x_d1` | previous_qiskit_ideal | 0.0987 | 44.3 | 0.8721 | 31.6% | ideal statevector, 90 CX |
| `ibm_fez_live-sim_d2` | ibm_live-sim | 0.0735 | 60.3 | 0.8139 | 37.2% | AerSimulator.from_backend(live ibm_fez), 316 CZ, d2q=138, 4096 shots |
| `sa_1` | previous_classical | 0.0600 | 74.4 | 0.7484 | 100.0% | 1 sweeps, 300 runs, seed 0 |
| `ibm_fake_fez_d1` | ibm_fake | 0.0588 | 75.9 | 0.8234 | 30.0% | AerSimulator.from_backend(FakeFez), 174 CZ, d2q=93, 4096 shots |
| `ibm_fake_torino_d1` | ibm_fake | 0.0435 | 103.7 | 0.7986 | 29.7% | AerSimulator.from_backend(FakeTorino), 169 CZ, d2q=93, 4096 shots |
| `ibm_fez_qpu_d1` | ibm_qpu | 0.0425 | 106.1 | 0.7934 | 28.1% | real IBM QPU (ibm_fez), 174 CZ, d2q=93, 4096 shots |
| `ibm_fake_brisbane_d1` | ibm_fake | 0.0334 | 135.4 | 0.7613 | 28.1% | AerSimulator.from_backend(FakeBrisbane), 166 ECR, d2q=97, 4096 shots |
| `random` | previous_classical | 0.0083 | 550.3 | 0.5802 | 100.0% | uniform valid set |

## 2. Depth-by-depth comparison vs previous ideal Qiskit Penalty QAOA

| Backend (mode) | Depth | ISA 2Q (d2q) | 2Q vs ideal CX | P(opt) | Ideal P(opt) | Retained | Feasible (ideal) | E[F/F*\|feas] (ideal) | Top feasible = S*? |
|---|---:|---:|---:|---:|---:|---:|---:|---:|:---:|
| `ibm_fez` (qpu) | 1 | 174 CZ (93) | 1.93× | 0.0425 ± 0.0032 | 0.0987 | 43.0% | 28.1% (31.6%) | 0.793 (0.872) | yes |
| `ibm_fez` (qpu) | 2 | 316 CZ (138) | 1.76× | 0.0317 ± 0.0027 | 0.1514 | 21.0% | 27.0% (54.7%) | 0.757 (0.864) | yes |
| `ibm_fez` (qpu) | 3 | 488 CZ (210) | 1.81× | 0.0198 ± 0.0022 | 0.1514 | 13.1% | 22.6% (54.7%) | 0.718 (0.864) | yes |
| `ibm_fez` (qpu) | 4 | 680 CZ (302) | 1.89× | 0.0088 ± 0.0015 | 0.1563 | 5.6% | 17.9% (58.0%) | 0.678 (0.861) | yes |
| `ibm_fez` (qpu) | 5 | 951 CZ (475) | 2.11× | 0.0044 ± 0.0010 | 0.1615 | 2.7% | 16.5% (62.8%) | 0.652 (0.859) | yes |
| `ibm_fez` (live-sim) | 1 | 174 CZ (93) | 1.93× | 0.0681 ± 0.0039 | 0.0987 | 69.0% | 30.9% (31.6%) | 0.833 (0.872) | yes |
| `ibm_fez` (live-sim) | 2 | 316 CZ (138) | 1.76× | 0.0735 ± 0.0041 | 0.1514 | 48.6% | 37.2% (54.7%) | 0.814 (0.864) | yes |
| `ibm_fez` (live-sim) | 3 | 488 CZ (210) | 1.81× | 0.0471 ± 0.0033 | 0.1514 | 31.1% | 32.1% (54.7%) | 0.774 (0.864) | yes |
| `ibm_fez` (live-sim) | 4 | 680 CZ (302) | 1.89× | 0.0281 ± 0.0026 | 0.1563 | 18.0% | 28.9% (58.0%) | 0.743 (0.861) | yes |
| `ibm_fez` (live-sim) | 5 | 951 CZ (475) | 2.11× | 0.0261 ± 0.0025 | 0.1615 | 16.2% | 26.9% (62.8%) | 0.716 (0.859) | yes |
| `fake_fez` (fake) | 1 | 174 CZ (93) | 1.93× | 0.0588 ± 0.0037 | 0.0987 | 59.6% | 30.0% (31.6%) | 0.823 (0.872) | yes |
| `fake_fez` (fake) | 2 | 316 CZ (138) | 1.76× | 0.0566 ± 0.0036 | 0.1514 | 37.4% | 36.0% (54.7%) | 0.792 (0.864) | yes |
| `fake_fez` (fake) | 3 | 488 CZ (210) | 1.81× | 0.0396 ± 0.0030 | 0.1514 | 26.1% | 29.8% (54.7%) | 0.759 (0.864) | yes |
| `fake_fez` (fake) | 4 | 680 CZ (302) | 1.89× | 0.0269 ± 0.0025 | 0.1563 | 17.2% | 27.5% (58.0%) | 0.738 (0.861) | yes |
| `fake_fez` (fake) | 5 | 951 CZ (475) | 2.11× | 0.0139 ± 0.0018 | 0.1615 | 8.6% | 24.4% (62.8%) | 0.696 (0.859) | yes |
| `fake_torino` (fake) | 1 | 169 CZ (93) | 1.88× | 0.0435 ± 0.0032 | 0.0987 | 44.0% | 29.7% (31.6%) | 0.799 (0.872) | yes |
| `fake_torino` (fake) | 2 | 363 CZ (194) | 2.02× | 0.0408 ± 0.0031 | 0.1514 | 26.9% | 30.6% (54.7%) | 0.772 (0.864) | yes |
| `fake_torino` (fake) | 3 | 492 CZ (225) | 1.82× | 0.0225 ± 0.0023 | 0.1514 | 14.8% | 26.3% (54.7%) | 0.728 (0.864) | yes |
| `fake_torino` (fake) | 4 | 728 CZ (361) | 2.02× | 0.0151 ± 0.0019 | 0.1563 | 9.7% | 23.9% (58.0%) | 0.702 (0.861) | yes |
| `fake_torino` (fake) | 5 | 948 CZ (474) | 2.11× | 0.0066 ± 0.0013 | 0.1615 | 4.1% | 22.2% (62.8%) | 0.670 (0.859) | yes |
| `fake_brisbane` (fake) | 1 | 166 ECR (97) | 1.84× | 0.0334 ± 0.0028 | 0.0987 | 33.9% | 28.1% (31.6%) | 0.761 (0.872) | yes |
| `fake_brisbane` (fake) | 2 | 343 ECR (174) | 1.91× | 0.0173 ± 0.0020 | 0.1514 | 11.5% | 25.2% (54.7%) | 0.718 (0.864) | yes |
| `fake_brisbane` (fake) | 3 | 475 ECR (197) | 1.76× | 0.0103 ± 0.0016 | 0.1514 | 6.8% | 22.2% (54.7%) | 0.686 (0.864) | yes |
| `fake_brisbane` (fake) | 4 | 672 ECR (311) | 1.87× | 0.0063 ± 0.0012 | 0.1563 | 4.1% | 17.4% (58.0%) | 0.670 (0.861) | yes |
| `fake_brisbane` (fake) | 5 | 847 ECR (372) | 1.88× | 0.0046 ± 0.0011 | 0.1615 | 2.9% | 16.2% (62.8%) | 0.647 (0.859) | yes |

## Key findings compared with previous results

- **Real IBM QPU (`ibm_fez`, XY4 DD + Pauli twirling):** peaks at **depth 1** with `P(opt) = 0.0425 ± 0.0032` (43.0% of ideal depth-1, **5.1× random valid sets**, `106` shots to 99% vs `550` random valid, `E[F/F*|feas] = 0.793`) vs `0.0681` in `live-sim` Aer at the same depth (reflecting coherent/crosstalk errors beyond the local Markovian noise model). It **falls below 1-sweep simulated annealing** (`sa_1`: `P(opt) = 0.0600`), the weakest classical baseline in the table.
- **Strongest IBM noisy simulator:** `ibm_fez` (live-sim) at **depth 2** achieves `P(opt) = 0.0735 ± 0.0041` (48.6% of ideal depth-2 statevector `P(opt) = 0.1514`, **8.8× random valid sets**, `60` shots to 99% vs `550` random valid).
- **Where IBM runs sit on the previous leaderboard:** `ibm_fez` (live-sim, depth 2) **beats 1-sweep Simulated Annealing** (`sa_1`: `P(opt) = 0.0600`, `74` runs to 99%; mean feasible solution quality `0.814` vs `0.748`), while remaining below ideal depth-4 Qiskit Penalty QAOA (`0.1563`), XY-QAOA (`0.3865`), BF-DCQO (`0.9021`, its last round, after the bias field has converged) and 5-sweep SA (`0.2867`).
- **How much this shows:** small tier only (120 valid sets, 1024 bitstrings), so each 4,096-shot run draws about 34× as many shots as there are valid sets and S* shows up even from blind sampling; a QPU P(opt) above random is a sanity check of the hardware path, not evidence of a speed-up. The angles were optimised on the noiseless statevector and transferred, never re-tuned on hardware; hardware-in-the-loop tuning was not tried.
- **Noise flips the optimal depth:** in the previous noiseless Aer & Ket runs, Penalty QAOA improved monotonically from depth 1 to 5 (`0.099 → 0.162`). Under IBM heavy-hex routing (`~1.8–2.1×` 2-qubit gate overhead per layer), **depth 1–2 is optimal** (depth 1 on real `ibm_fez` and fake backends; depth 2 on `ibm_fez live-sim`), and deeper layers decay due to decoherence.
- **Exact optimum preserved as mode:** across every IBM backend (including real `ibm_fez` QPU) and every depth 1–5, the most likely feasible bitstring sampled is still the exact optimum `S* = SA149 + SA054 + SA026` (`F* = 53,924`).
