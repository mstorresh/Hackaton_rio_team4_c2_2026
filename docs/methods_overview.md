# Methods overview: from the data to every strategy we tried

Two parts: how the organiser's data becomes the model (which columns feed which quantities), and a comparison of every solution strategy we ran, classical and quantum, on the same instances and metrics. Details are in [docs/qubo_design.md](qubo_design.md) (model), [src/classical/README.md](../src/classical/README.md) and [src/quantum/README.md](../src/quantum/README.md) (solvers).

## 1. From the CSV columns to the model

`python -m src.core.build` reads the data, computes everything below once, and writes `results/network/<tier>/<variant>/instance.npz` and `meta.json`. Solvers only load that instance (`src.core.instance.load()`); none of them reads the CSVs. Default variant `cutoff30_income`.

```mermaid
flowchart LR
    subgraph DATA["data/ (organiser files)"]
        HEX["<b>hexagons.csv</b><br/>population_2022<br/>income_pc_2022<br/>planning_area<br/>x_km, y_km"]
        FI["<b>food_insecurity_by_planning_area.csv</b><br/>moderate, severe (%)"]
        PR["<b>prices.csv</b><br/>basic_food_basket"]
        TT["<b>travel_times_bus_rail.csv</b><br/>minutes, hexagon × facility<br/>(blank = not within 60 min)"]
        FAC["<b>public_facilities.csv</b><br/>kind, travel_times_available<br/>existing_food_facility<br/>x_km, y_km, planning_area"]
        DEP["<b>depot.csv</b><br/>x_km, y_km (CEASA-RJ)"]
        TIER["<b>tiers.json</b><br/>candidate_sites, p"]
        OUT["<b>food_outlets.csv</b><br/>category, x_km, y_km<br/>(plan variant only)"]
    end

    subgraph DERIVED["src/core/build.py"]
        P["p_h = sigmoid(α_AP + β ln(income / basket))<br/>calibrated to each Planning Area's<br/>moderate + severe rate"]
        W["<b>w</b> = population × p_h<br/>food-insecure residents per hexagon"]
        CAND["candidates: 47 CRAS<br/>(kind = social_assistance,<br/>travel times available);<br/>tier subsets of N sites, p to open"]
        AEX["A_ex = access to the best<br/>existing kitchen / restaurant"]
        G["<b>G</b>[h, j] = max(0, A(t_hj) − A_ex[h])<br/>A = 1 if t ≤ 30 min"]
        NEW["<b>new30</b>[h, j]: within 30 min of j<br/>and of no existing facility"]
        V["<b>v</b> = wᵀG, <b>overlap</b>, triple<br/>(QUBO coefficients)"]
        D["<b>d</b> = 1.35 × straight-line km<br/>depot + candidate sites"]
    end

    subgraph USE["what the solvers use"]
        F["<b>true objective</b><br/>F(S) = Σ_h w_h max_j∈S G[h, j]<br/>scores every solution"]
        Q["<b>QUBO / Ising</b><br/>−coverage + β·distance + λ(Σx − p)²<br/>qubo(), pauli_terms()"]
        R["<b>route</b> CEASA → S → CEASA<br/>Held-Karp, route QAOA, route BF-DCQO"]
        PPL["people newly served<br/>(residents, food-insecure)"]
    end

    HEX -->|"population_2022, income_pc_2022, planning_area"| P
    FI -->|"moderate + severe"| P
    PR -->|"basic_food_basket"| P
    P --> W
    HEX -->|"population_2022"| W
    FAC -->|"kind, travel_times_available"| CAND
    TIER -->|"candidate_sites, p"| CAND
    TT -->|"columns of existing facilities"| AEX
    FAC -->|"existing_food_facility"| AEX
    TT -->|"columns of candidate CRAS"| G
    AEX --> G
    TT --> NEW
    CAND --> G
    W --> V
    G --> V
    DEP -->|"x_km, y_km"| D
    FAC -->|"x_km, y_km"| D
    CAND --> D
    W --> F
    G --> F
    V --> Q
    D -->|"d[0, j], d[j, k]"| Q
    D --> R
    NEW --> PPL
    HEX -->|"population_2022"| PPL
    OUT -.->|"plan variant: food environment"| W
```

- **Not used by the model:** `census_tracts.csv` and `hex_tract_shares.csv` (exploratory analysis only), `planning_areas.geojson` and the `lat`/`lon` columns (maps only). Other columns of the CSVs above (names, addresses, sources, `meals_served`) are not used.
- **Sensitivity variants** change only the weights or the access function: `cutoff30_insecure` (same food-insecurity share in every hexagon of a Planning Area), `cutoff30_plan` (× affordability × food environment, which uses `food_outlets.csv`), `decay20_income` (A = exp(−t/20)), `cutoff30_pop` (all residents).
- **Blank travel times** mean "not reachable within 60 min" and give access 0, never a dropped row.

## 2. Strategies compared

All on the default variant, medium tier unless noted: open 4 of the 20 candidate CRAS (4,845 sets, 20 qubits), route through 4 stops (16 qubits). Every result is scored with the true objective F(S) and the exact route km, against the exact optimum. "P(opt)" = probability that one sample (quantum) or one run (classical heuristic) returns the optimum. Simulations are exact statevector (Qiskit Aer), seed 0.

### Site selection: which CRAS to open

| Strategy | Type | Code | P(opt) | Valid samples | Cost | Notes |
|---|---|---|---|---|---|---|
| Exhaustive search | classical, exact | `src/classical/brute_force.py` | 1 | 100 % | 0.4 s | gives S* = SA149 + SA026 + SA013 + SA003, 78,709 food-insecure residents |
| Integer program (PuLP) | classical, exact | `src/classical/ilp.py` | 1 | 100 % | seconds | same optimum; scales to all 47 CRAS |
| Greedy | classical heuristic | `src/quantum/analysis/compare.py` | 1 | 100 % | 1.4 ms | exact on every tier, including all 47 CRAS at p = 4; about 1 % short at p = 7–8 under two sensitivity weightings |
| Simulated annealing, 20 / 5 / 1 sweeps | classical heuristic | `src/quantum/analysis/compare.py` | 0.48 / 0.14 / 0.020 | 100 % | 10 / 3 / 1 ms per run | |
| Random valid set | baseline | | 0.0002 | 100 % | | 22,310 draws for a 99 % chance |
| **BF-DCQO** | quantum, no optimiser | `src/quantum/qiskit/bfdcqo.py` | **0.77** in the last round (see notes) | 79 % | 2,280 CX; median 6 rounds × 1,024 shots (6,144, 1.3× the 4,845 valid sets) | **answer = optimum in 10 of 10 seeds**, S* first sampled after 2,048 shots in every seed (`bfdcqo_seeds.py`). The last-round P(opt) is measured after the bias field has locked onto the incumbent, and it is unstable (one seed ends at 0.0003 with the right answer). Random valid sets would see S* within the same 6,144 shots with probability 0.72, random bitstrings 0.006 |
| BF-DCQO without the CD step | ablation (product states) | `src/quantum/qiskit/bfdcqo.py --no-cd` | 0.043 (seed 0; median 0.0002) | 26 % | median 10 rounds (10,240 shots) | answer also = optimum in 10 of 10 seeds, but S* first sampled after a median 4,096 shots: **the CD step halves the shots**, consistently over 10 seeds |
| Penalty QAOA, depth 4 | quantum, variational | `src/quantum/qiskit/qaoa.py --mixer x` | 0.027 | 11 % | 1,520 CX; 3,077 statevector evaluations to tune 8 angles (848 on medium + 2,229 on small) | each evaluation would need ~10³ shots on hardware |
| XY-mixer QAOA, depth 4 | quantum, variational | `src/quantum/qiskit/qaoa.py --mixer xy` | 0.020 | 100 % | 296 CX + Dicke state; 2,595 evaluations (766 + 1,829) | angles from the small tier, refined |
| Three-body (HUBO) BF-DCQO | quantum, no optimiser | `src/quantum/qiskit/bfdcqo.py --three-body` | 0.77 | 79 % | 2,424 CX | same answer; matters only where the pairwise QUBO ranks wrongly (all-47 AP2) |

### Delivery route: CEASA-RJ → the 4 open CRAS → CEASA-RJ

| Strategy | Type | Code | P(optimal tour) | Valid samples | Cost | Notes |
|---|---|---|---|---|---|---|
| Held-Karp, brute force | classical, exact | `src/classical/tsp.py` | 1 | 100 % | ~0.1 ms | 131.6 km (S*); 65.4 km for the knee set |
| Random visit order | baseline | | 0.083 | 100 % | | 12 distinct tours |
| **Swap-mixer QAOA, depth 4** | quantum, variational | `src/quantum/qiskit/tsp_qaoa.py --mixer perm` | **0.93** | 100 % | 1,512 CX; ~1,700 circuit runs to tune | every sample is a tour |
| **BF-DCQO** (route-tuned h_x 0.5, A 1.0) | quantum, no optimiser | `src/quantum/qiskit/tsp_bfdcqo.py` | **0.69** | 69 % | 1,008 CX; 7 rounds × 1,024 shots | answer = optimal tour, found in round 1; also all 5 truck windows |
| BF-DCQO without the CD step | ablation | `src/quantum/qiskit/tsp_bfdcqo.py --no-cd` | 0.000 | 42 % | 9 rounds | right on S*, **wrong on the knee set** (69.5 km against 65.4) |
| Penalty QAOA, depth 4 | quantum, variational | `src/quantum/qiskit/tsp_qaoa.py` | 0.024 | 27 % | 672 CX | small route: penalty scale 0.5 doubles P(opt) |

### All 47 CRAS (47 qubits, beyond simulation)

| Strategy | Type | Code | Result | Cost | Notes |
|---|---|---|---|---|---|
| Exhaustive / integer program | classical, exact | `src/quantum/qiskit/decompose.py` | the optimum at every p | 12 s (enumeration, p = 4); 0.1 s (ILP, p = 7–8) | the reference |
| Greedy | classical heuristic | `src/quantum/qiskit/decompose.py` | optimal at p = 4; **0.990–0.994** at p = 7–8 (two sensitivity weightings) | ms | misses where gains interact across areas |
| Simulated annealing, 20 sweeps | classical heuristic | `src/quantum/qiskit/decompose.py` | P(opt) 0.32 at p = 4; **0–0.02** at p = 7–8 | 100 runs | |
| **Decomposition + BF-DCQO** | quantum, no optimiser | `src/quantum/qiskit/decompose.py` | **optimal** at p = 4 (5 of 5 seeds) and at p = 7–8 (3 of 3 instances, `--keep auto`) | ≤ 20 qubits; 22–34k shots per run | split by Planning Area, then a pooled 20-qubit stage |
| Same split, exact sub-solves | control | `src/quantum/qiskit/decompose.py` | optimal in every case above | | shows the split itself loses nothing; with 4 kept per area it loses one p = 8 optimum |
| Decomposition + three-body BF-DCQO | quantum, no optimiser | `decompose.py --three-body` | optimal; every stage exact | 0–30 % more CX | fixes the one area (AP2) where the pairwise QUBO ranks wrongly |

### Delivery to the whole network (62 stops, fleet)

| Strategy | Type | Code | Result | Notes |
|---|---|---|---|---|
| **Joint routing, OR-Tools** | classical heuristic | `src/classical/vrp.py` | **5 trucks, 376 km** | guided local search, fixed solution count (reproducible) |
| One run per Planning Area | classical policy | `src/classical/vrp.py` | 7 trucks, 471 km | joint routing saves 95 km (20 %) |
| One truck, no capacity | reference | `src/classical/vrp.py` | 294 km | ≈ lower bound |
| **BF-DCQO on a 4-stop window of each truck** | quantum, no optimiser | `src/quantum/qiskit/vrp_bfdcqo.py` | **5 of 5 exact** | 16 qubits, 5–6k shots each; OR-Tools was already optimal there |

### Tuning and hardware

| Study | Code | Result |
|---|---|---|
| Re-optimised penalty-QAOA angles, N = 12, 16, 20 | `src/quantum/qiskit/qaoa.py --refine` | P(opt) at N = 20: 6 × 10⁻⁷ with transferred angles → 0.020 (22× a random valid set) |
| Route BF-DCQO tuning, h_x × A × 3 seeds, 7 instances | `src/quantum/qiskit/route_tuning.py` | h_x 0.5, A 1.0: 21 of 21 optimal, fewest shots (old settings: 19 of 21) |
| Compiled for IBM heavy-hex | `src/quantum/qiskit/hardware.py` | XY-QAOA depth 1 (medium): 123 CX; BF-DCQO round (medium): 5,715 CX, 2.5× routing overhead |
| Penalty QAOA on IBM noise models and the real `ibm_fez` QPU (small tier, depth 1–5, 4,096 shots) | `src/quantum/qiskit/ibm_qaoa.py`, `ibm_compare.py` | QPU best at depth 1: P(opt) 0.042, 5× a random valid set but **below 1-sweep SA (0.06)**; noise makes depth 1–2 best (`ibm_fez` live-sim d = 2 reaches 0.074, `FakeFez` d = 1 reaches 0.059); the most likely valid sample is S* on every backend and depth. Angles from the noiseless run, not re-tuned on hardware ([results/ibm/comparison_cutoff30_income.md](../results/ibm/comparison_cutoff30_income.md)) |
| IBM noisy BF-DCQO (`small`, N = 10, `FakeFez` / `FakeTorino` / `FakeBrisbane`) | `src/quantum/qiskit/ibm_bfdcqo.py`, `ibm_bfdcqo_compare.py` | Noise flips optimal Trotter steps from `n_trot = 3` to `1`: at `n_trot = 3` (1,094–1,244 ISA 2Q), peak P(opt) drops from 0.902 (ideal) to 0.013 / 0.009 / 0.005; at `n_trot = 1` (381–392 ISA 2Q), peak P(opt) jumps up to **22.8×** to **0.289 / 0.199 / 0.031** (`FakeFez` beats noisy Penalty QAOA by 4.9×). All 6 noisy runs still recover S* (`figures/quantum/ibm/bfdcqo_small_ideal_vs_noisy.png`) |
| IBM noisy & real-QPU BF-DCQO (`medium`, N = 20, `FakeFez` & real `ibm_fez` QPU) | `src/quantum/qiskit/ibm_bfdcqo.py`, `ibm_bfdcqo_compare.py` | Heavy-hex noise wall verified on hardware: on `FakeFez`, `n_trot = 3` (6,045 CZ, 3 × 32 shots) completely thermalizes (0% feasible vs 30% ideal by round 3), while `n_trot = 1` (1,788 CZ, 5 × 64 shots) lifts feasibility to 10.9% (best F/F* = 0.692, 0 S* hits). On **real `ibm_fez` QPU** (`n_trot = 1`, 1,788 CZ, `d2q = 1,422`, XY4 DD + Pauli twirling, 5 × 1,024 = 5,120 shots), real hardware coherent/crosstalk noise holds feasibility at 0.3–0.9% (vs 0.46% random, 0 S* hits), with best feasible sample `SA066 + SA027 + SA026 + SA003` at **0.7869 F*** (rank 63/4,845; `figures/quantum/ibm/bfdcqo_medium_ideal_vs_noisy.png`) |
| IBM noisy Delivery Route (TSP) BF-DCQO (`small` 9q & `medium` 16q) | `src/quantum/qiskit/ibm_tsp_bfdcqo.py`, `ibm_tsp_compare.py` | Separate from site placement: on `small` route (3 stops, 9q, 10 × 1,024 shots), `n_trot = 1` (250–255 ISA 2Q) jumps peak P(opt tour) up to **25.4×** over `n_trot = 3` (770–800 ISA 2Q): **`0.3965`** (`FakeFez`), **`0.2998`** (`FakeTorino`), **`0.1562`** (`FakeBrisbane`) vs `0.0156 / 0.0098 / 0.0117` (all 6 recover exact 135.6 km tour; ideal `0.894`). On `medium` route (4 stops, 16q, `FakeFez`), `n_trot = 3` (3,107 CZ) gives 0% valid tours, while `n_trot = 1` (952 CZ, 10 × 512 shots) lifts valid rate to 1.6% (43× uniform bits, best tour 143.0 vs 131.6 km opt, 0 exact hits; `figures/quantum/ibm/route/tsp_bfdcqo_ideal_vs_noisy_summary.png`) |
| Theoretical & hardware evolution-time scaling vs N and p | `src/quantum/qiskit/evolution_scaling.py` | Calibrated to `ibm_fez` (τ_CZ = 84 ns, T₂ ≈ 88 μs): site BF-DCQO scales as Θ(n_trot N²) logical gates / Θ(N^{2.1}) heavy-hex depth (independent of p), crossing T₂ at N ≈ 17 (`n_trot = 1`, 119 μs at N = 20); XY-QAOA scales linearly Θ(Np + LN) staying below T₂ across all N ≤ 47; TSP scales as Θ(p³) logical / Θ(p⁴) heavy-hex depth, crossing T₂ between p = 4 (49 μs at `n_trot = 1`) and p = 5 (`figures/quantum/evolution_time_scaling.png`) |

### Coverage vs delivery-route trade-off

| Strategy | Type | Code | What it finds (medium: 14 front points, 4 supported) | Notes |
|---|---|---|---|---|
| Exact enumeration and Pareto front | classical, exact | `src/classical/tradeoff.py` | all 14 | swapping SA149 for SA027 halves the route (131.6 → 65.4 km) for −4.8 % residents |
| Weighted sum (β sweep), solved exactly | classical | `src/classical/tradeoff.py` | 4 sets, all on the front | reaches supported points only; never plans C and D |
| BF-DCQO at fixed β (0.1, 0.225, 1.4) | quantum | `src/quantum/qiskit/bfdcqo.py --beta` | each run's target (the β optimum) | one weighted-sum optimum per run |
| **Multi-objective QAOA** (Kotil et al. 2025) | quantum, transferred angles | `src/quantum/qiskit/pareto.py` | **11 of 14, 8 of them non-supported** | ahead of random sets up to ~4,500 samples (HV 0.88 vs 0.68 at 100); random catches up at 12,000 |

### Considered and not done

| Strategy | Why not |
|---|---|
| Quantum annealing (D-Wave) | no hardware access; simulating it classically would repeat the simulated-annealing baseline; BF-DCQO is the gate-model counterpart |
| XY QAOA re-optimised to depth 6 (medium) | stopped: ~5 h of simulation for an expected P(opt) of 0.03–0.04 |
| All 47 qubits in one circuit (tensor-network simulator) | not tried; the decomposition by Planning Area covers all 47 CRAS within 20 qubits |
| QAOA angles tuned on hardware | not tried; the IBM QAOA runs (Tuning and hardware, above) reuse the noiseless small-tier angles |

### Summary

- **Classical methods solve every instance exactly in milliseconds to seconds**, including all 47 CRAS (an ILP, 0.1 s at p = 8). They are the reference every other result is graded against. The simple heuristics do fail: greedy and SA miss the optimum on all 47 CRAS at p = 7–8.
- **Best quantum methods (noiseless):** BF-DCQO for site selection (right answer in 10 of 10 seeds after about 6 k shots, no optimiser; at that budget blind sampling of valid sets would also find S* 72 % of the time), swap-mixer QAOA and BF-DCQO for the route (0.93 with tuned angles; 0.69 with no optimiser and every answer optimal), multi-objective QAOA for the trade-off (non-supported front points that no weighted sum reaches), and the decomposition with BF-DCQO for all 47 CRAS (the exact optimum at p = 4 and at p = 7–8, where greedy and SA miss it).
- **On hardware the ranking flips and circuit depth dominates:** XY-QAOA is the most hardware-ready (tens to hundreds of CX, linear Θ(Np + LN) scaling staying below `ibm_fez` T₂ ≈ 88 μs across all N ≤ 47), while BF-DCQO's all-to-all couplings expand to thousands of CX on heavy-hex. On `small` (N = 10 sites / 9q route), trimming BF-DCQO to `n_trot = 1` recovers P(opt) = 0.289 (sites) and 0.397 (route) on `FakeFez` (vs 0.042 for real `ibm_fez` Penalty QAOA, below 1-sweep SA). On `medium` (N = 20), however, BF-DCQO reaches 1,788–6,045 CZ (`T_evol ≈ 119 μs > T₂` even at `n_trot = 1`) and hits a decoherence wall verified directly on **real `ibm_fez` QPU** (5,120 shots: feasibility 0.3–0.9%, 0 S* hits, best feasible 0.787 F*).
- **The cost columns leave out QAOA training:** 2,600–3,100 statevector evaluations for the medium depth-4 angles, each worth ~10³ shots on hardware.
- **None of this is a quantum advantage.** It is a complete quantum workflow on the real instance, verified against exact classical answers; the instances are small enough to enumerate.
