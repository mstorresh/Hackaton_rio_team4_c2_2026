# BF-DCQO: IBM Noisy Simulation & Real QPU vs Noiseless Ideal Statevector (`cutoff30_income`)

Closed-loop BF-DCQO (impulse regime, first-order nested commutator, $h_x = 0.25$, $\alpha_{\mathrm{CVaR}} = 0.1$) executed on IBM heavy-hex noisy backend simulators (`AerSimulator.from_backend`) and real IBM Quantum hardware (`ibm_fez`, XY4 dynamical decoupling + Pauli twirling), transpiled with `optimization_level=3` and compared against noiseless ideal statevector results (`src.quantum.qiskit.bfdcqo`). Every sample is scored with the true coverage objective $F(S)$.

## 1. Summary across tiers, backends, and Trotter steps

| Tier | Backend (mode) | n_trot | Rounds × Shots | ISA 2Q (overhead vs ideal CX) | Peak P(opt) (round) | Ideal P(opt) | Retained | Peak Feasible | Final E[F/F*\|feas] | Best-so-far F/F* | Answer = S*? |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---:|
| `small` (N=10, p=3) | `ideal_statevector` (ideal) | 1 | 10 × 1024 | 180 CX (1.00×) | 0.9034 (r4) | 0.9034 | 100.0% | 91.0% | 0.998 | 1.0000 | yes |
| `small` (N=10, p=3) | `fake_fez` (fake) | 1 | 10 × 1024 | 392 CZ (2.18×) | 0.2891 ± 0.0142 (r8) | 0.9034 | 32.0% | 42.8% | 0.929 | 1.0000 | yes |
| `small` (N=10, p=3) | `fake_torino` (fake) | 1 | 10 × 1024 | 381 CZ (2.12×) | 0.1992 ± 0.0125 (r5) | 0.9034 | 22.1% | 35.7% | 0.896 | 1.0000 | yes |
| `small` (N=10, p=3) | `fake_brisbane` (fake) | 1 | 10 × 1024 | 381 ECR (2.12×) | 0.0312 ± 0.0054 (r6) | 0.9034 | 3.5% | 29.8% | 0.770 | 1.0000 | yes |
| `small` (N=10, p=3) | `ideal_statevector` (ideal) | 3 | 10 × 1024 | 540 CX (1.00×) | 0.9021 (r4) | 0.9021 | 100.0% | 90.9% | 0.998 | 1.0000 | yes |
| `small` (N=10, p=3) | `fake_fez` (fake) | 3 | 10 × 1024 | 1,231 CZ (2.28×) | 0.0127 ± 0.0035 (r3) | 0.9021 | 1.4% | 23.7% | 0.723 | 1.0000 | yes |
| `small` (N=10, p=3) | `fake_torino` (fake) | 3 | 10 × 1024 | 1,244 CZ (2.30×) | 0.0088 ± 0.0029 (r3) | 0.9021 | 1.0% | 23.7% | 0.652 | 1.0000 | yes |
| `small` (N=10, p=3) | `fake_brisbane` (fake) | 3 | 10 × 1024 | 1,094 ECR (2.03×) | 0.0049 ± 0.0022 (r3) | 0.9021 | 0.5% | 18.9% | 0.633 | 1.0000 | yes |
| `medium` (N=20, p=4) | `ideal_statevector` (ideal) | 1 | 10 × 1024 | 760 CX (1.00×) | 0.6774 (r10) | 0.6774 | 100.0% | 71.7% | 0.993 | 1.0000 | yes |
| `medium` (N=20, p=4) | `ibm_fez` (qpu) | 1 | 5 × 1024 | 1,788 CZ (2.35×) | 0.0000 ± 0.0000 (r1) | 0.0022 | 0.0% | 0.9% | 0.390 | 0.7869 | no |
| `medium` (N=20, p=4) | `fake_fez` (fake) | 1 | 5 × 64 | 1,788 CZ (2.35×) | 0.0000 ± 0.0000 (r1) | 0.0022 | 0.0% | 10.9% | 0.414 | 0.6924 | no |
| `medium` (N=20, p=4) | `ideal_statevector` (ideal) | 3 | 10 × 1024 | 2,280 CX (1.00×) | 0.7736 (r6) | 0.7736 | 100.0% | 78.8% | 0.997 | 1.0000 | yes |
| `medium` (N=20, p=4) | `fake_fez` (fake) | 3 | 3 × 32 | 6,045 CZ (2.65×) | 0.0000 ± 0.0000 (r1) | 0.0284 | 0.0% | 0.0% | 0.000 | 0.0000 | no |

## 2. Key findings

- **Small tier (`N=10, p=3`) — Noise flips the optimal Trotter count:** under ideal noiseless simulation, `n_trot=3` (540 CX) and `n_trot=1` (180 CX) both converge to `P(opt) = 0.902–0.903` by round 4. On IBM heavy-hex noisy backends, routing expands `n_trot=3` to `~1,231` 2Q gates, suppressing peak `P(opt)` to `0.0127` on `fake_fez` (`1.4%` of ideal). Cutting to **`n_trot=1`** (`392` CZ) raises peak `P(opt)` by **22.8×** to **`0.2891`** (`34.7×` random valid sets, `13` shots to 99%), beating IBM `fake_fez` Penalty QAOA (`0.0588`) by **4.9×**.
- **Small tier optimum recovery:** `6/6` noisy IBM BF-DCQO runs return the exact global optimum `S* = SA149 + SA054 + SA026` (`F* = 53,924`) via the lowest-energy shot rule.
- **Real IBM QPU on `medium` (`ibm_fez`, `N=20, p=4`, `n_trot=1`, XY4 DD + Pauli twirling, `5 × 1024` = `5,120` hardware shots):** at `1,788` ISA CZ gates (`d2q=1422`), real hardware coherent/crosstalk decoherence holds feasibility near the uniform random bitstring floor (`0.3%–0.9%` vs `0.46%` random and `10.9%` in the local `FakeFez` Markovian simulator), yielding `0` hits on `S*` across 5,120 shots. The best feasible hardware sample still reaches **`0.7869 F*`** (rank 63 of 4,845 valid sets, top 1.3%).
- **Medium tier (`N=20, p=4`) — The heavy-hex gate-count wall:** because the all-to-all CD operator $O = i[H_i, H_f]$ contains 380 two-qubit Pauli terms, transpiling to IBM heavy-hex requires **`1,788` ISA CZ gates at `n_trot=1`** and **`6,045` ISA CZ gates at `n_trot=3`** (vs 760 and 2,280 ideal CX). Even on the newest Heron r2 processor (`ibm_fez`), `1,788–6,045` CZ gates exceed the coherent depth budget, confirming experimentally why shallow XY-QAOA or Planning-Area decomposition (`src/quantum/qiskit/decompose.py`) is needed at 20+ qubits.
