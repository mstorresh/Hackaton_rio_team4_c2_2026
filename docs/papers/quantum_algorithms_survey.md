# Quantum algorithms for site selection and routing: a literature survey

Survey of quantum algorithms that fit Challenge 2. Researched 2026-12-02 by web search, mostly from abstracts and snippets: **check the numbers in the papers before quoting them in the pitch.** Items marked *(from memory)* are foundational papers whose arXiv IDs were not re-checked.

The two problems:
1. **Site selection**: choose exactly k of n CRAS sites (n = 10–20) to maximise F(S) = Σᵢ wᵢ max_{j∈S} G[i,j]. The objective is a max-coverage / p-median type.
2. **Route**: TSP or VRP from the CEASA depot over the k chosen sites.

Already in the repo: penalty QAOA, XY-QAOA (Dicke start, ring mixer), BF-DCQO, and runs on IBM ibm_fez.

## Bottom line

- No source shows a quantum advantage for this problem class. Greedy already guarantees 1−1/e of the optimum for submodular coverage (Nemhauser–Wolsey–Fisher 1978). Brute force covers 120 / 4,845 subsets instantly. Pitch results as "matches the exact optimum", not as a speedup.
- Kipu's 2025 runtime-advantage claim for BF-DCQO (arXiv:2505.08663) has two rebuttals: arXiv:2510.06337 and arXiv:2509.14358.
- On IBM Heron, a 2026 benchmark of 247 method–instance runs found that past about 770 two-qubit gates most results were no better than random sampling. Warm-start QAOA was the only exception (arXiv:2607.11637). Keep circuits shallow and always report a random-feasible-sampling baseline.
- Gate-based p-median / max-coverage studies are scarce. A clean 10–20-qubit study scored with the true F(S) is a reasonable novelty claim.

## 1. Site selection: additions to the current stack, ranked

| # | Method | Why it fits | Cost | Key refs |
|---|---|---|---|---|
| 1 | **CVaR on the true F(S)** as the training loss | Trains on the real objective even though the circuit uses the quadratic surrogate; no higher-order gates | Free | Barkoutsos 2020, arXiv:1907.04769 *(from memory)* |
| 2 | **LR-QAOA** (fixed linear-ramp schedule, no optimiser) / parameter transfer n=10→20 | No optimiser loop; proven at scale on IBM incl. ibm_fez | Free | arXiv:2405.09169 (109 qubits, p=100), arXiv:2502.06471 (24 QPUs); code github.com/alejomonbar/LR-QAOA |
| 3 | **Warm-start XY-QAOA** from the greedy or LP solution | Only method above random on Heron; has a facility-location precedent; a 144-qubit IBM run used greedy repair | Changes only the initial state and mixer | Egger et al. arXiv:2009.10095; IBM Qiskit tutorial "warm-start-qaoa"; arXiv:2604.02083 |
| 4 | **Complete-graph XY mixer** in place of the ring mixer | Beats the ring mixer on max-k vertex cover | Dicke state O(kn) gates, O(n) depth | arXiv:1910.13483 |
| 5 | **Multi-angle QAOA**, p=1 | More expressive at the same depth | More parameters | arXiv:2109.11455 *(from memory)* |
| 6 | **Pauli Correlation Encoding (PCE)** | Qubit-efficiency story for more than 20 sites: O(nᵏ) variables on n qubits | Loses native constraints; needs a penalty plus repair to k | Nat. Commun. 2025, arXiv:2401.09421; arXiv:2506.17391 |
| 7 | **Recursive QAOA** | Strong in simulation | About n−3 sequential runs; re-impose exactly-k at each step | arXiv:1910.08980 *(from memory)* — simulator only |
| 8 | **HE-QAOA+** | Designed for uncapacitated facility location; ≥53% fewer CNOTs | New ansatz | arXiv:2312.06922 |

**Skip on hardware:**
- ADAPT-QAOA: needs too many shots.
- Grover-mixer QAOA (arXiv:2006.00354): deep, and limited by the number of distinct objective values (arXiv:2609.18209).
- Filtering VQE, Zeno projection, DC-QAOA: XY already enforces exactly-k.

### The max term

Encoding max exactly gives terms up to order k (3- and 4-body phase gates). That is OK at n=10 and costly at n=20.
- p-median assignment variables y_ij blow up the qubit count.
- Penalty-only cardinality did poorly on hardware: 15.9% feasible shots in arXiv:2602.09047.
- BF-DCQO handles higher-order terms natively, a point in its favour.
- Recommendation: quadratic surrogate in the circuit, CVaR/rescoring on the true F.

### Non-variational and other hardware

| Method | Exactly-k handling | Verdict |
|---|---|---|
| **D-Wave Leap hybrid CQM** (`LeapHybridCQMSampler`) | Native equality constraint; no λ tuning | Best practical option if Leap access exists; scales to hundreds of sites |
| **Grover adaptive search from a Dicke state** | Native, in the initial state | About √4845 ≈ 70 oracle calls at n=20; nice exact-search demo in simulation (n ≤ 12–15); too deep for hardware. arXiv:1912.04088, arXiv:2601.17725 |
| **Quantum-enhanced MCMC** | Penalty, or a weight-preserving proposal | n qubits, ran on IBM (Layden et al., Nature 619:282, 2023); a feasible small demo |
| **SQD / SKQD** (IBM) | Configuration recovery repairs the Hamming weight | High effort. arXiv:2501.09702 |
| **Rydberg MIS** (QuEra/Pasqal via Braket) | Needs re-encoding as weighted MIS on a unit-disk graph | High effort; speedup only vs generic simulated annealing. arXiv:2202.09372, arXiv:2404.02658 |
| **QITE, QAOA-in-QAOA** | Penalty | Low payoff; Goemans-Williamson beats QAOA-in-QAOA (arXiv:2406.17383) |
| **Quantum-inspired** (simulated bifurcation, Digital Annealer) | Penalty | Good classical baseline. Sci. Rep. 2022 |

### Location-science papers to cite

- Broesamle & Nickel 2026, arXiv:2602.10951: QUBOs for p-median and fixed-charge facility location, a tight penalty bound, and QAOA vs warm-start QAOA. Abstract only read. Most relevant to us.
- Giraldo-Quintero et al. 2022, Comput. Urban Sci.: maximal covering location; D-Wave promising, QAOA poor.
- Decomposition QAOA for maximum coverage location, arXiv:2607.08102.
- Logistics review arXiv:2402.17520: p-median on D-Wave.
- Two-level facility location on D-Wave, Optimization Online 2024.

## 2. Routing from CEASA

**Fits the hackathon:**
- Fix CEASA as the start, so k stops need k² one-hot qubits (16 / 25 / 36 for k = 4 / 5 / 6).
- Use XY / permutation-preserving mixers; warm-start + XY-QAOA has been run on 5-city TSP (arXiv:2504.19934); mixer comparison in arXiv:2307.07243.
- Compare against brute force (4! = 24, 5! = 120 tours).
- Run real hardware only at k=4.
- Report the probability of sampling the optimal tour and the approximation ratio.

**Hardware evidence:**
- IBM Sherbrooke, 4–8 cities: quantum alone was up to 21.7% worse than classical; a hybrid closed that to 11.3% (arXiv:2503.00219).
- ibm_kyiv, 80 cities: ratio 1.0287, but only via clustering plus classical refinement (arXiv:2512.10813).
- QAOA VRP on hardware: feasibility is the main difficulty (arXiv:2505.01614).

**Compact encodings (scaling slide only):**
- Glos et al., about N log N qubits but higher-order terms (arXiv:2009.07309).
- Phase encoding (arXiv:2412.07450).
- Grover TSP (arXiv:2405.07129, arXiv:2603.21283).

**CVRP hybrids on D-Wave:**
- Cluster-then-route (Feld et al., arXiv:1811.07403; arXiv:2412.02720).
- Hybrid quantum tabu search (arXiv:2404.13203, arXiv:2501.12652).
- CQM with time windows (arXiv:2503.24285).

No joint quantum location-routing paper was found, which is an open niche for the pitch.

## Suggested next steps

1. Add CVaR-on-true-F and warm-start (greedy) to the existing XY-QAOA. Try the complete-graph XY mixer.
2. Run LR-QAOA with fixed schedules on ibm_fez at n=10 and n=20; report the feasible-shot fraction and the random-feasible baseline.
3. If Leap is available, run D-Wave CQM as the "native constraint" comparison.
4. Route: XY-QAOA TSP at k=4 (16 qubits) vs brute force.

## Gaps

- Broesamle & Nickel numbers not read.
- No hardware comparison of ADAPT, recursive or DC-QAOA on cardinality-constrained problems.
- No Quantinuum or IonQ routing hardware results found.
- Peer-review status of the 2026 preprints not checked.
- Leap free-tier terms not checked.
