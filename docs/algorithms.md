# Algorithms

The model, and every classical and quantum algorithm we ran on it, with the choices that matter. Results are in [results.md](results.md). Deeper material:
- [qubo_design.md](qubo_design.md): every modelling decision.
- [classical_report.md](classical_report.md): the classical maths step by step, with a worked example.
- [src/quantum/README.md](../src/quantum/README.md): the quantum methods with all their runs.

## 1. The model

**Communities and weights.** Hexagon i (6,167 of them) has population popᵢ and an estimated share pᵢ of moderately or severely food-insecure residents:

$$p_i = \sigma\big(\alpha_{AP(i)} + \beta \ln(\text{income}_i / \text{food basket})\big), \qquad w_i = \text{pop}_i \cdot p_i$$

- The slope β = −1.28 is fitted on the five Planning Areas: when income doubles, the odds of food insecurity fall to 0.41×.
- Each α_AP is calibrated so the area's population-weighted mean of pᵢ equals its survey rate exactly. The weights never contradict the survey; they only place the food-insecure residents inside each area.
- With only five points, a perturbed survey can push the free fit to extreme slopes. The fit is then redone with β bounded to [−5, 0]. That never happens on the survey itself, so the default weights are unchanged.

**Access and gain.** A trip of t minutes gives access A(t) = 1 if t ≤ 30 (default), or exp(−t/20) (sensitivity). A blank travel time gives A = 0. Candidate site j adds, for hexagon i, its gain over the 58 existing kitchens and restaurants:

$$G_{ij} = \max\Big(0,\; A(t_{ij}) - \max_{k \in \text{existing}} A(t_{ik})\Big)$$

**True objective.** With exactly p sites open (the set S):

$$F(S) = \sum_i w_i \max_{j \in S} G_{ij}$$

With the default cutoff, F(S) is the number of food-insecure residents newly within 30 minutes. **Every solver, classical or quantum, is scored with F (`src.core.instance.true_objective`), against the exact optimum S\*.** A sample with the wrong number of open sites is reported as infeasible, never scored.

**QUBO.** The max is not quadratic. Inclusion–exclusion truncated at pairs gives the energy that solvers minimise (`src.core.instance.qubo`):

$$E(x) = -\frac{1}{C}\Big(\sum_j v_j x_j - \sum_{j<k} o_{jk} x_j x_k\Big) + \frac{\beta}{D}\Big(\sum_j d_{0j} x_j + \sum_{j<k} d_{jk} x_j x_k\Big) + \lambda\Big(\sum_j x_j - p\Big)^2$$

| Term | Definition | Choice |
|---|---|---|
| vⱼ | Σᵢ wᵢ Gᵢⱼ, site j alone | |
| oⱼₖ | Σᵢ wᵢ min(Gᵢⱼ, Gᵢₖ), the coverage j and k share | |
| C, D | the largest vⱼ and the largest distance | both terms of order 1 |
| d | 1.35 × straight-line km; index 0 is the CEASA-RJ depot | no road network is supplied |
| β | weight of delivery cost | 0 by default; swept for the trade-off |
| λ | penalty for not opening exactly p | 1.05 × λ_min, the smallest value that makes every minimiser feasible (checked over all 2²⁰ medium states) |

- **Three-body terms** (`hubo3`): Σ tripleⱼₖₗ xⱼxₖxₗ / C. They make the coverage exact up to 3 open sites (HUBO).
- **Ising form:** x = (1 − z)/2, giving `pauli_terms()` and the Qiskit or Ket operators.
- **Encoding check:** the QUBO optimum equals the true optimum on every tier and variant (small, medium, n06–n24, all 47 CRAS). So a ratio below 1 is the solver's gap, not the encoding's.

**Route.** The truck leaves the depot, visits n stops and returns. For the quantum solvers, position encoding: x[i, t] = 1 if stop i is the t-th visited, so n² qubits (9 for 3 stops, 16 for 4). The energy is the tour length plus a penalty A (each stop once, each position once), with A = s × the longest valid tour.

**Formulation C** (the classical report's "how many CRAS"): no fixed p, a cost λ in people per opened CRAS, max Σ_c W_c [community c reached] − λ Σ xⱼ. Hexagons that reach the same set of candidates are grouped into communities c.

## 2. Classical algorithms

All in `src/classical/` as classes ([src/classical/README.md](../src/classical/README.md)).

| Algorithm | Problem | How | Cost |
|---|---|---|---|
| `Exhaustive` | p sites | score all C(N, p) sets with F, vectorised | 4,845 sets in 0.45 s; 178,365 (all 47 CRAS) in about 12 s |
| `BruteForce` | formulation C | value of all 2^N subsets once by bitmasks, then any λ is an argmax | 2²⁰ subsets in 0.4 s |
| `ILP` | formulation C, and p sites on all 47 CRAS | max Σ W_c y_c − λ Σ xⱼ, y_c ≤ Σ_{j reaches c} xⱼ, xⱼ binary; CBC via PuLP | tens of ms; about 0.1 s for all 47 CRAS at p = 8 |
| `Greedy` | p sites | add the site that raises F most, p times | milliseconds |
| `SimulatedAnnealing` | p sites | the penalty-free QUBO with swap moves (one site out, one in, so always p open), sweeps × N steps, temperature linear from max \|Q\| to 0, Metropolis acceptance | 1–18 ms per run |
| `ExactRoute` | route | Held-Karp dynamic programming, O(2^k k²), cross-checked by brute force over (k−1)!/2 orders up to 9 stops | under 1 ms for 4 stops |
| `Tradeoff` | coverage vs route | F and the exact route km of every set (all orders at once), Pareto front, and the QUBO optimum for 81 values of β | seconds |
| `Sensitivity` | stability of the plan | the exact optimum of every C(N, p) set again for 6 access cutoffs, 6 income slopes and 500 random shifts of the survey rates (±3.5 points per Planning Area, slope refitted) | about 2 min |
| `FleetRouting` | 62-stop network | OR-Tools capacitated routing: cheapest-arc start, guided local search, stopped at 5,000 solutions so every run gives the same routes; 5 trucks of 14 drops | about 4 min for the joint, per-area and one-truck plans |

Greedy works well here because coverage has diminishing returns, the case it is built for. It fails only on all 47 CRAS at p = 7–8 under two sensitivity weightings. There, sites in different areas pay off only together, and greedy commits too early.

## 3. Quantum algorithms

All circuits are simulated exactly (statevector, double precision) in Qiskit Aer and in Ket. Shots are drawn from the exact distribution with a fixed seed (1,024 per circuit).

### QAOA for site selection (`src/quantum/<sdk>/qaoa.py`)

| | Penalty QAOA (`--mixer x`) | XY-mixer QAOA (`--mixer xy`) |
|---|---|---|
| Start | \|+⟩ on every qubit | Dicke state \|D^N_p⟩: every set of p sites, equal weight |
| Cost layer | exp(−iγH), H = the QUBO with the penalty | the same without the penalty |
| Mixer | exp(−iβ Σ X) | exp(−iβ (XX + YY)/2) on each edge of a ring; keeps Σx = p exactly |
| Valid samples | some | all |

**Choices that made QAOA work:**
- **Gibbs objective:** −log ⟨exp(−η (E − E_min)/σ)⟩ with η = 5 (Li et al. 2020). It rewards probability on the lowest energies, while ⟨E⟩ optimises the average (XY: P(opt) 0.012 at depth 5). CVaR stalls at P(opt) ≈ α.
- **γ in units of 1/σ**, σ = the spread of the energy over the valid sets. The phases are then of order 1 on every instance, so angles transfer between instances.
- **Angle search:**
  - Depth 1: a 16 × 16 grid, then COBYLA from the 3 best points.
  - Depth d + 1: COBYLA from the INTERP extrapolation (Zhou et al. 2020) and from depth d padded with an empty layer, so the loss never gets worse with depth.
  - Larger instances: start from the small tier's angles, then refine.
- **Dicke state:** loaded exactly in Qiskit. Ket builds it with a circuit (Bärtschi–Eidenbenz; 126 CNOT on 10 qubits, 382 on 20).

### BF-DCQO (`src/quantum/<sdk>/bfdcqo.py`)

Bias-field digitized counterdiabatic quantum optimisation (Cadavid et al. 2025). It runs on the same penalty Ising Hamiltonian H_f, normalised to max |coefficient| = 1, with no variational angles and no classical optimiser.

1. **Start** in the ground state of H_i = −Σ (h_x Xⱼ + bⱼ Zⱼ): a product state Ry(θⱼ)\|0⟩ with θⱼ = atan2(h_x, bⱼ), so \|+⟩ in round 1.
2. **Evolve** with the first-order counterdiabatic term only (impulse regime): A(λ) = α(λ) O, with O = i[H_i, H_f]. α(λ) minimises ‖∂_λH + i[A, H]‖ and is computed in Pauli algebra. The schedule is λ(t) = sin²(πt / 2T), with 3 Trotter steps.
3. **Sample** 1,024 shots. Set the new bias bⱼ = ⟨zⱼ⟩ over the best 10 % of the shots by energy.
4. **Stop** when the bias field repeats, since every later round would be identical (cap 10 rounds; 25 for routes).

**The answer is the lowest-energy shot seen.** Both the stopping rule and the answer use only the energy of the samples; the exact optimum only grades the run.

- **Settings:** h_x = 0.25, chosen on the small tier.
- **Ablation (`--no-cd`):** the same loop with the evolution switched off, so only product states are sampled. It isolates what the counterdiabatic term adds.
- **HUBO (`--three-body`):** adds the three-body terms to H_f. The penalty bound grows to include them, so every minimiser stays feasible.

### All 47 CRAS: decomposition (`src/quantum/qiskit/decompose.py`)

47 qubits cannot be simulated: the statevector alone would take about 2 PB. The instance is split into column slices of the same model, never a rebuilt one:

1. **One sub-problem per Planning Area:** AP1 5 qubits, AP2 6, AP3 17, AP4 5, AP5 14. Each keeps its best sites: 4 per area, or in proportion to area size with `--keep auto` (2, 3, 7, 2, 6).
2. **A pooled stage:** the 20 kept sites form a 20-qubit instance with the original p.
3. **Repair** to exactly p sites if needed, and score with F on all 47 sites.

Every stage uses BF-DCQO. A control runs the same split with exact sub-solves, so a miss can be traced to the split or to the solver.

### Route QAOA and route BF-DCQO (`tsp_qaoa.py`, `tsp_bfdcqo.py`)

- **Penalty route QAOA:** \|+⟩ start, X mixer, the route energy with penalty A.
- **Swap-mixer QAOA** (Hadfield et al. 2019): starts in the equal superposition of the n! tours and has no penalty. It mixes with swaps of two stops at adjacent positions: one 4-qubit term per swap, 8 commuting Pauli strings. Every sample is a tour.
- **Route BF-DCQO:** the BF-DCQO loop above on the route Hamiltonian. h_x = 0.5 and A = 1.0 × the longest tour were chosen by a sweep of 189 runs (h_x × A × 3 seeds × 7 route instances, `route_tuning.py`).
- **Fleet windows (`vrp_bfdcqo.py`):** a whole truck route would need 100–196 qubits. Instead, each truck's first 4 stops are re-optimised as an open path with fixed ends, 16 qubits.

### Multi-objective QAOA (`pareto.py`)

After Kotil et al. 2025. A weighted sum of coverage and route length can only reach the Pareto points on the convex hull ("supported" points). Instead:

1. Draw 60 random weights c ~ U(0, 1) and form the QUBO (1 − c) coverage + c distance.
2. Run XY-mixer QAOA at depth 3 with the small tier's angles, unchanged, and take 200 shots per weight.
3. Keep the non-dominated samples, scored with F and the exact route km.

Quality is the hypervolume against the exact front.

### Hardware: compiled circuits and IBM runs

- **`hardware.py`** compiles the same circuits, with their committed angles and bias fields, for two targets: all-to-all connectivity and IBM's heavy-hex lattice. Basis CX, RZ, SX, X; Qiskit optimisation level 3. It counts CX gates, routing overhead and two-qubit depth.
- **`ibm_qaoa.py`** runs the saved small-tier penalty-QAOA circuits on IBM noise models and on the real `ibm_fez` device. It uses dynamical decoupling and Pauli twirling, and scores the samples with F.
- **`ibm_bfdcqo.py` and `ibm_tsp_bfdcqo.py`** run the closed BF-DCQO loop, for sites and for the route, on the same backends. Each round's bias field comes from the device's samples, and 1 or 3 Trotter steps are used.
- **`evolution_scaling.py`** models how the two-qubit gate count, two-qubit depth and run time of each circuit grow with N and p, calibrated to `ibm_fez` and checked against 12 compiled circuits.

## 4. Implementation

- **One model, loaded by every solver:**
  - `src/core/build.py` turns the data into `results/network/<tier>/<variant>/`.
  - `src/core/instance.py` loads it, scores with F, and builds the QUBO, the Ising form and the Pauli operators.
  - No solver reads the raw data.
- **Shared helpers** live in `src/core/`: exact route lengths, Held-Karp and network stops (`routes.py`), maps (`maps.py`), and the result types `SiteSolution` and `RouteSolution` (`solution.py`).
- **Two quantum SDKs.**
  - `src/quantum/qiskit/` and `src/quantum/ket/` hold the same six core solvers.
  - `src.quantum.analysis.check` confirms that they give the same output distributions to 10⁻¹⁴ for every method.
  - Ket reports its own gate counts; the XY and swap mixers cost more CNOT there.
  - Details: [qiskit_vs_ket.md](qiskit_vs_ket.md).
- **One entry point.** `main.py` runs model → classical → quantum → route → summary through `src/pipeline.py`, with the settings above and fixed seeds.

## 5. Metrics

| Metric | Definition | Why |
|---|---|---|
| Ratio | F(S) / F(S\*) | quality of an answer; the second-best set is 0.5–8 % below the optimum depending on the instance, so a high ratio can still be a miss |
| P(opt) | probability that one sample (or one classical run) is S\* | the main quantum figure |
| Shots to 99 % | ln 0.01 / ln(1 − P(opt)) | time to solution in samples; compared with drawing random valid sets, 1 / C(N, p) |
| Shots until S\* is seen, shots used | for BF-DCQO, over 10 seeds: the round S\* first appears and the round the loop stops, times 1,024 shots | the fair measure for BF-DCQO, whose last-round P(opt) is taken after the bias field has locked on; compared with random valid sets and random bit strings at the same budget |
| Training evaluations | exact circuit evaluations spent tuning QAOA's angles, including those of the tier they were transferred from | QAOA's hidden cost; about 10³ shots each on hardware |
| Valid share | samples with exactly p sites (or a valid tour) | the cost of a penalty |
| Rank | position of the returned set among all C(N, p) sets | |
| Gates | CX (Qiskit, transpiled to {CX, RZ, SX, X}) or CNOT (Ket), two-qubit depth, heavy-hex overhead | hardware cost |
| Hypervolume | area dominated by the non-dominated samples, as a share of the exact front's | quality of a Pareto set |
