# Food-access CRAS for Rio de Janeiro: a verified quantum workflow for site selection and delivery

**Rio Quantum Hack 2026 · Team 4 · Challenge 2 (territorial planning for food-security infrastructure)**

This is the main report. It tells the whole story in one place and links to the four detailed documents:
[data and EDA](eda.md) · [algorithms](algorithms.md) · [results](results.md) · [limitations](limitations.md).
How to run everything: [README](../README.md#run).

## Summary

- **The question.** Rio has 47 social-assistance centres (CRAS) that could also serve food. Which ones should open, so that the most food-insecure residents reach food within 30 minutes by public transport, and how should a truck from the CEASA-RJ wholesale market supply them?
- **The answer: two plans** for the medium tier (open 4 of 20 candidates). Both open **SA026** Engenho de Dentro, **SA013** Rocinha and **SA003** Ramos; they differ in the fourth site.

  | Plan | Fourth CRAS | Food-insecure residents newly within 30 min | All residents newly within 30 min | City coverage within 30 min (today 63.7 %) | Delivery loop from CEASA-RJ |
  |---|---|---|---|---|---|
  | **A: the optimum** | SA149 Paciência | **78,709** | 477 k | 71.4 % | 131.6 km |
  | **B: the short route** | SA027 Botafogo | 74,908 (−4.8 %) | 647 k | 74.1 % | **65.4 km** |

  - **Plan A** is the exact optimum of our model, confirmed by every classical and quantum method. One in six of its newly served residents is food-insecure (16.5 %, against 11.6 % for plan B).
  - **The survey cannot separate the two plans.** Within the survey's own margin (about ±3.5 points per Planning Area), A is the optimum in 59 % of the draws and B in 36 %.
  - **So the final choice is a policy one:** how much delivery distance 3.8 k food-insecure residents are worth.
- **The classical baseline is exact.** Exhaustive search and an integer program solve every instance, including all 47 CRAS, in seconds or less. Every quantum result below is scored against that exact optimum, on the true objective, never on the QUBO energy.
- **The quantum workflow:** QAOA (penalty and constraint-preserving XY mixer), BF-DCQO (bias-field digitized counterdiabatic optimisation), a three-body (HUBO) version, a decomposition that reaches all 47 CRAS within 20 qubits, route QAOA with a swap mixer, route BF-DCQO, and multi-objective QAOA for the coverage vs route trade-off. The six core solvers exist in both Qiskit and Ket, which give the same output distributions to 10⁻¹⁴.
- **Main findings:**
  - **BF-DCQO is the strongest method for site selection.** It needs no classical optimiser. On the medium tier it returns the optimum in 10 of 10 seeds. The optimum first appears after a median of 2,048 shots, and the loop stops after 6,144. For comparison, random bit strings, which is what the penalty encoding samples from, would find it with probability 0.006. Random valid sets with the same budget would find it with probability 0.72, so the gain is in searching the 2²⁰ bit strings, not the 4,845 valid sets.
  - **QAOA finds the optimum too, but at a higher cost.** It needs 2,600–3,100 exact evaluations to tune its angles before sampling.
  - **The decomposition reaches all 47 CRAS within 20 qubits and recovers the exact optimum.** That includes three instances (p = 7–8) where greedy and simulated annealing miss it.
  - **For the route, the swap-mixer QAOA puts 93 % of its samples on the optimal tour, and BF-DCQO finds the optimal tour on every route instance.**
  - **Multi-objective QAOA finds 8 Pareto-optimal plans that no weighted-sum method can reach.**
  - **On IBM hardware, 10 qubits work and 20 do not yet.**
    - On the real ibm_fez device, small-tier depth-1 QAOA samples the optimum 5× more often than random. With only 120 valid sets, that checks the hardware path; it is not evidence of a speed-up.
    - Under IBM noise models, shallow BF-DCQO still recovers the small-tier optimum and route.
    - On the real device, the 20-qubit BF-DCQO circuit runs longer than the qubits' coherence time, and its samples are no better than random bit strings.
- **What this is not:** a quantum advantage. These instances are classically easy. The value is a complete, honest quantum workflow on the real data, graded against exact answers, plus evidence of where simple classical heuristics fail and the quantum pipeline does not.

## 1. The problem and why it matters

Food insecurity in Rio is concentrated. The 2024 municipal survey (EBIA scale) finds moderate or severe food insecurity in 22.4 % of households in the North Zone (AP3) and 16.3 % in the West Zone (AP5), against 5.8 % in Barra/Jacarepaguá (AP4). AP3 and AP5 together hold about 770 thousand people in that situation, roughly 80 % of the city's total. The same areas are the poorest and the farthest from fresh food. In AP5 there are 0.56 fresh-food outlets per 10,000 residents, a food desert ([EDA](eda.md)).

The city already runs 53 community kitchens and 5 popular restaurants; within 30 minutes by walking and public transport they reach 63.7 % of residents. The challenge asks which CRAS to convert into food-access facilities to close the gap, and how to supply them from CEASA-RJ, the wholesale market in Irajá.

**SDG framing.**
- **SDG 2 (Zero Hunger), target 2.1:** access to sufficient, nutritious food for the people in vulnerable situations.
- **SDG 10 (Reduced Inequalities):** we weight people by their estimated food insecurity, so the plan targets the poorest areas, not the densest.
- **SDG 11 (Sustainable Cities):** access is measured by public transport, the way residents actually travel.

The headline metric is therefore people, not an abstract score: **food-insecure residents newly within 30 minutes of a food facility.**

## 2. Data: what it tells us

Full analysis: [eda.md](eda.md).

- **Communities are the 6,167 populated H3 hexagons.** They are the only unit with population, income *and* travel times.
- **About 83 % of hexagon-to-facility travel times are blank.** Blank means "not reachable within 60 minutes"; we treat these cells as no access and never drop them.
- **Food insecurity is surveyed only per Planning Area**, five values. We spread it within each area using income and calibrate to the survey (section 3).
- **Some CRAS add nothing.** SA073 reaches 272 k residents within 30 min, but every one of them already reaches a kitchen. A site's value is its *new* coverage.
- **Sites overlap.** SA054 (Copacabana) and SA027 (Botafogo) serve mostly the same people, so the best set is not the best sites taken one by one. This overlap is the quadratic term of the model.
- **Access and logistics pull apart.** The West Zone sites that matter most for vulnerable people are 24–37 km from CEASA-RJ.

## 3. The model

Details and every decision: [algorithms.md](algorithms.md), [qubo_design.md](qubo_design.md).

- **Weights.** w_i is the estimated number of food-insecure residents of hexagon i. It equals the population times a share p_i = sigmoid(α_AP + β ln(income_i / food basket)). The slope β = −1.28 is fitted on the five Planning Areas, and each α_AP is calibrated so the area's population-weighted mean equals its survey rate exactly. The model never contradicts the survey; income only decides where inside an area the food-insecure residents live.
- **Gain.** G_ij = 1 if hexagon i reaches site j within 30 minutes and reaches no existing kitchen or restaurant; otherwise 0. A CRAS next to an existing kitchen is worth nothing.
- **True objective.** F(S) = Σ_i w_i max_{j∈S} G_ij: the food-insecure residents newly within 30 minutes when the set S of p sites opens. Every solver is scored with it.
- **QUBO.** The max is not quadratic, so the QUBO keeps inclusion–exclusion up to pairs: site values minus pairwise overlaps. On top of that come an optional delivery-cost term β·(distances) and a penalty λ(Σx − p)² that enforces exactly p sites. We also export the three-body terms (HUBO). On every tier the QUBO optimum equals the true optimum. The pairwise QUBO ranks wrongly in only one Planning Area of the 47-CRAS decomposition, and the three-body terms fix that case.
- **Route.** The route goes from the depot through the open sites and back, with distances of 1.35 × straight-line km (no road network is supplied). The quantum route model uses position encoding: n stops give n² qubits.
- **Instances.**

  | Instance | Candidates | Open | Search space | Qubits |
  |---|---|---|---|---|
  | small | 10 | 3 | C(10, 3) = 120 sets | 10 |
  | medium | 20 | 4 | C(20, 4) = 4,845 sets | 20 |
  | scaling series | 6 to 24 | 3 | up to 2,024 sets | 6 to 24 |
  | all CRAS | 47 | 4 or 7–8 | 178,365 sets at p = 4 | 47, beyond simulation |

## 4. Classical baseline

| Method | Role | Medium-tier result |
|---|---|---|
| Exhaustive search over the C(N, p) sets | exact reference | S*, 0.45 s |
| Integer linear program (CBC via PuLP) | exact, scales to all 47 CRAS | S*; about 0.1 s even at p = 8 |
| Greedy (add the best next site) | fast heuristic | S*, 2 ms; misses by 0.6–1.0 % on all 47 CRAS at p = 7–8 under two sensitivity weightings |
| Simulated annealing (swap moves, same QUBO) | fast heuristic | P(opt) 0.48 per 20-sweep run; almost never at p = 7–8 on all 47 |
| Held-Karp dynamic programming | exact route | 131.6 km, under 1 ms |
| OR-Tools vehicle routing | whole network (62 stops) | 5 trucks, 376 km |

**How many CRAS?** We also solved a version where each CRAS has a cost λ, measured in people. The optimum then chooses the number of sites itself. Each extra CRAS adds less than the one before: in the medium tier the 4th adds 13.3 k food-insecure residents and the 5th 9.5 k. At λ = 10,000 (a new facility must bring at least ten thousand people that nothing else serves), the optimum opens exactly 3 CRAS in the small tier and 4 in the medium tier, the numbers the challenge suggests. Brute force over all 2^N subsets and the ILP agree on all 51 values of λ ([classical_report.md](classical_report.md)).

**How stable is the plan?** We re-solved the tiers exactly while changing the uncertain inputs (`src/classical/sensitivity.py`):
- **Survey error.** Shifting each Planning Area's food-insecurity rate within ±3.5 points (500 draws): plan A wins 59 % of the draws, plan B 36 %.
- **Income slope of the weights.** Any slope from −1 to −3 keeps plan A. At −0.5, SA054 replaces SA013.
- **Access cutoff T.** SA026 and SA003 are in every medium plan from 20 to 40 minutes; the fourth site changes with T. The 30-minute plan keeps at least 91 % of each cutoff's optimum.

So the core of the plan, SA026, SA013 and SA003, is stable, while the fourth site depends on choices the data cannot settle.

## 5. Quantum workflow

Details: [algorithms.md](algorithms.md); every number: [results.md](results.md).

| Method | Idea | What we added |
|---|---|---|
| **Penalty QAOA** | X mixer, constraint as a penalty | Gibbs objective (focuses on the optimum, not the average energy); γ measured in units of the energy spread, so angles transfer between instances; depth-by-depth angle search (grid, INTERP, padding) |
| **XY-mixer QAOA** | Dicke start state and XY ring mixer: every sample opens exactly p sites, no penalty | angle transfer from 10 to 20 qubits; circuit for the Dicke state (Ket) |
| **BF-DCQO** | counterdiabatic evolution with a bias field updated from the best samples; no classical optimiser | stopping rule and answer rule that use only the energy, never the known optimum; no-CD ablation to isolate the quantum part |
| **HUBO BF-DCQO** | adds the three-body overlap terms | penalty bound that keeps every minimiser feasible |
| **Decomposition** | all 47 CRAS split by Planning Area (5–17 qubits each), then a 20-qubit pooled stage | exact control with the same split, to tell a split loss from a solver loss; a keep rule by area size |
| **Route QAOA** | position encoding, penalty or **swap mixer** (every sample is a tour) | exact checks against Held-Karp |
| **Route BF-DCQO** | BF-DCQO on the route Hamiltonian | settings tuned over 189 runs (h_x 0.5, A = 1 × longest tour) |
| **Multi-objective QAOA** | random weights between coverage and route length, transferred angles, keep the non-dominated samples (Kotil et al. 2025) | scored by hypervolume against the exact Pareto front |

**Two SDKs.** The six core solvers (QAOA, BF-DCQO, route QAOA, route BF-DCQO, multi-objective QAOA, scaling) exist in Qiskit (Aer) and in Ket; the decomposition, fleet windows and hardware estimate are Qiskit only. For the same inputs they give the same output distributions to 10⁻¹⁴, and every run without a classical optimiser reproduces exactly ([qiskit_vs_ket.md](qiskit_vs_ket.md)).

## 6. Results and benchmarking

Every number is in [results.md](results.md), with its source file.

**Site selection, medium tier (20 qubits, 4,845 valid sets):**

| Method | P(optimum) per sample or run | Valid samples | Two-qubit gates | Tuning before sampling |
|---|---|---|---|---|
| **BF-DCQO** | **0.77** at the last round (9 of 10 seeds; answer = optimum in 10 of 10) | 79 % | 2,280 CX per round | none |
| BF-DCQO without the CD step | 0.043 | 26 % | 0 | none |
| Penalty QAOA, depth 4 | 0.027 (170 shots to 99 %) | 11 % | 1,520 CX | 3,077 exact evaluations |
| XY-mixer QAOA, depth 4 | 0.020 (229 shots to 99 %) | 100 % | 296 CX + Dicke state | 2,595 exact evaluations |
| Simulated annealing, 20 sweeps | 0.48 per run | 100 % | | none |
| Greedy / exhaustive | 1 | 100 % | | none |
| Random valid set | 0.0002 (22,310 draws to 99 %) | 100 % | | |

- **Every quantum method finds the optimum, and BF-DCQO concentrates on it.**
  - **It is consistent across seeds:** over 10 seeds its answer is always the optimum. The optimum first appears after a median of 2,048 shots, and the loop stops after 6,144.
  - **The counterdiabatic step makes the difference.** Without it, the optimum appears later (median 4,096 shots), and the loop stops later (10,240). It ends with only 4 % of the probability on the optimum.
  - **Its last-round P(opt) of 0.77 says little about the search.** It is measured after the bias field has locked onto the best shot so far, and one seed in ten ends at 0.0003, still with the right answer.
- **QAOA's real cost is its training.** In shots it beats random valid sets by 100–130×, but its angles take 2,600–3,100 exact evaluations to tune; on hardware each one would need about 10³ shots. One depth-4 QAOA shot is worth about one short simulated-annealing run.
- **Scaling (N = 6–22, angles transferred from N = 10).** XY-QAOA stays 17–20× better than random from N = 16 to 22. With transferred angles, penalty QAOA collapses away from N = 10; re-optimising its angles brings it back to 22× random at N = 20.

**All 47 CRAS** (47 qubits, beyond simulation): the decomposition stays within 20 qubits and finds the exact optimum.

| Instance | Greedy | Simulated annealing P(opt) | Decomposition + BF-DCQO |
|---|---|---|---|
| default weights, p = 4 | optimal | 0.32 | **optimal, 5 of 5 seeds** |
| `cutoff30_insecure`, p = 7 | 0.9938 | 0.00 | **optimal** |
| `cutoff30_insecure`, p = 8 | 0.9900 | 0.00 | **optimal** |
| `cutoff30_plan`, p = 8 | 0.9912 | 0.02 | **optimal** |

**Delivery route** (4 stops, 16 qubits): the swap-mixer QAOA puts 0.93 of its probability on the optimal tour at depth 4. BF-DCQO returns the optimal tour, found in round 1, on all 7 route instances: the two tier routes and the 5 truck windows of the fleet plan. Penalty QAOA wastes 73 % of its samples on invalid assignments.

**Coverage vs route.** On the medium tier the exact front has 14 plans; only 4 of them are reachable by any weighted sum of the two objectives. Multi-objective QAOA, with random weights and no re-optimisation, finds 11 of the 14, including 8 that no weighted sum reaches.

![The coverage vs route trade-off on the medium tier](../figures/route/tradeoff_medium.png)

**Hardware.**
- **Compilation for IBM's heavy-hex layout:** a depth-1 XY-QAOA circuit on 20 qubits needs 123 CX, which is plausible on today's devices. One BF-DCQO round needs about 5,700 CX, which is not. The best method in simulation is the hardest to run.
- **IBM noise models and the real ibm_fez device:**
  - **10 qubits work.** On the real device, small-tier depth-1 penalty QAOA samples the optimum with P = 0.0425, 5× a random valid set (but below 1-sweep simulated annealing). Under IBM noise models, BF-DCQO cut to one Trotter step reaches P(opt) 0.29 and recovers the optimum on every run; route BF-DCQO recovers the optimal small route.
  - **20 qubits do not yet.** The medium-tier BF-DCQO circuit (1,788 CZ) runs longer than the qubits' coherence time on the real device: no shot is the optimum and the valid share is close to random bit strings. Its best valid sample reaches 0.79 F\*.
  - So on today's hardware only shallow circuits are usable: depth-1 XY-QAOA, one Trotter step of BF-DCQO on 10 qubits, or the 5–17-qubit sub-problems of the decomposition.

## 7. Impact: what the plan means for Rio

![Plan A and its delivery route](../figures/route/final_medium.png)

| Medium tier | Plan A: the optimum | Plan B: the short route |
|---|---|---|
| CRAS | SA026, SA013, SA003, **SA149** (Paciência) | SA026, SA013, SA003, **SA027** (Botafogo) |
| Food-insecure residents newly within 30 min | **78.7 k** | 74.9 k |
| … of whom with income below the food basket | **42.4 k** | 36.1 k |
| All residents newly within 30 min | 477 k | 647 k |
| Share of new users who are food-insecure | **16.5 %** | 11.6 % |
| City coverage within 30 min (today 63.7 %) | 71.4 % | 74.1 % |
| Delivery loop from CEASA-RJ | 131.6 km | **65.4 km** |
| Optimal under survey error (share of draws) | 59 % | 36 % |

- **Where the people are (plan A).** 42.9 k of the 78.7 k live in the North Zone (AP3), the area with the highest food-insecurity rate. Another 22.4 k live in the South Zone (AP2, mostly Rocinha) and 13.3 k in the West Zone (AP5).
- **Why each site.**
  - SA026 reaches the largest unserved group in the North Zone.
  - SA003, next to Complexo do Alemão, has the highest density of need: 32 % of the people it adds are food-insecure.
  - SA013 serves Rocinha.
  - SA149 is the only West Zone CRAS that adds more than 10,000 food-insecure residents. It is also why plan A's loop is long: Paciência is 32 km from CEASA-RJ in a straight line, the farthest of the four.
- **A versus B.** Plan B swaps the far West Zone site for Botafogo. It reaches more residents overall and halves the route, but fewer food-insecure and fewer of the poorest. The survey cannot settle the choice. A targets need; B serves more people and is cheaper to supply. Both are on the exact Pareto front of coverage against route length, along with 12 other plans a planner can choose from.
- **The plans target need, not density.** Counting every resident instead would choose denser areas (SA008, SA027): that plan reaches 690 k people but only 64 k food-insecure.
- **What is robust.** SA026, SA013 and SA003 are in both plans and in the optimum for every income slope from −1 to −3. SA026 is chosen under every weighting we tried. A smooth access function (exponential decay, τ = 20 min) picks exactly plan A.
- **The small tier** (open 3 of 10): SA026, SA054 and SA149 reach 53.9 k food-insecure residents on a 135.6 km loop.
- **The whole network.** Supplying all 58 existing facilities plus the new CRAS takes 5 trucks and 376 km with joint routing (OR-Tools). Routing each Planning Area separately needs 7 trucks and 471 km.
- **Who is still left out.** 161 k food-insecure residents are beyond 30 minutes of every candidate. Reaching them needs other sites, not a better choice among these.

## 8. Limitations

Full list: [limitations.md](limitations.md).

- **Data.**
  - Food insecurity is surveyed for only 5 areas (about 400 households each), so within the survey's margin two plans tie (section 7).
  - The income slope that spreads it inside each area is fitted on those 5 points.
  - The survey counts households and we apply it to residents.
  - Income is a household-head proxy. OpenStreetMap misses street markets. Rail and ferry times are approximate.
- **Model.**
  - Access is a 30-minute cutoff, and the fourth site changes with the cutoff.
  - Facilities have no capacity.
  - Distances are 1.35 × the straight line, not a road network.
  - On the small and medium tiers the chosen sites barely overlap, so the QUBO's pairwise term matters little there. The all-47 instances at p = 7–8 are the real test of the encoding.
- **Quantum evidence.**
  - The benchmarks are noiseless simulations. The hardware runs cover small-tier penalty QAOA and medium-tier BF-DCQO on ibm_fez, plus BF-DCQO on IBM noise models; at 20 qubits the hardware result is no better than random.
  - BF-DCQO's answer is its best sample, not a proof of optimality, and its last-round P(opt) varies by seed.
  - QAOA's shot counts leave out the 2,600–3,100 evaluations spent tuning its angles.
  - Some settings were tuned on the small tier or on the instances they are scored on; [results.md](results.md) says which.
  - The instances are classically easy: an ILP solves all 47 CRAS in about 0.1 s. We claim no quantum advantage.

## 9. Reproducibility

- **One command:** `python main.py` runs the whole workflow (model, classical, quantum, route, summary) on the small tier in about a minute; `--tier medium --sdk ket` switches tier and SDK. [demo.ipynb](../demo.ipynb) does the same cell by cell, and the Dockerfile gives the same environment.
- **Fixed seeds:** every result records its parameters. 38 tests and a Qiskit vs Ket consistency check run in about a minute, without the organisers' data.
- **Everything else:** `scripts/reproduce.sh` reruns each experiment in order, and each script's docstring says what it writes.
