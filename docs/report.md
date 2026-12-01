# Food-access CRAS for Rio de Janeiro: a verified quantum workflow for site selection and delivery

**Rio Quantum Hack 2026 · Team 4 · Challenge 2 (territorial planning for food-security infrastructure)**

This is the main report. It tells the whole story in one place and links to the four detailed documents:
[data and EDA](eda.md) · [algorithms](algorithms.md) · [results](results.md) · [limitations](limitations.md).
How to run everything: [README](../README.md#how-to-run).

## Summary

- **The question.** Rio has 47 social-assistance centres (CRAS) that could also serve food. Which ones should open, so that the most food-insecure residents reach food within 30 minutes by public transport, and how should a truck from the CEASA-RJ wholesale market supply them?
- **The answer** for the medium tier (open 4 of 20 candidates), exact and confirmed by every method:

  | Open these CRAS | Food-insecure residents newly within 30 min | All residents newly within 30 min | Delivery loop from CEASA-RJ |
  |---|---|---|---|
  | **SA026** Engenho de Dentro, **SA013** Rocinha, **SA003** Ramos, **SA149** Paciência | **78,709** | 477 k | 131.6 km (road estimate) |

  City coverage within 30 minutes goes from 63.7 % to 71.4 % of residents. One in six of the newly served residents is food-insecure (16.5 %), against one in ten for the small-tier plan. If delivery cost matters more, swapping SA149 for SA027 halves the route (65.4 km) and keeps 95 % of the food-insecure residents reached.
- **The classical baseline is exact.** Exhaustive search and an integer program solve every instance, including all 47 CRAS, in seconds or less. Every quantum result below is scored against that exact optimum, on the true objective, never on the QUBO energy.
- **The quantum workflow:** QAOA (penalty and constraint-preserving XY mixer), BF-DCQO (bias-field digitized counterdiabatic optimisation), a three-body (HUBO) version, a decomposition that reaches all 47 CRAS within 20 qubits, route QAOA with a swap mixer, route BF-DCQO, and multi-objective QAOA for the coverage vs route trade-off. The six core solvers exist in both Qiskit and Ket, which give the same output distributions to 10⁻¹⁴.
- **Main findings:**
  - **BF-DCQO is the strongest method for site selection.** It needs no classical optimiser and finds the medium-tier optimum in round 2. From round 6 it puts 77 % of its samples on the optimum, against 2–3 % for depth-4 QAOA.
  - **The decomposition reaches all 47 CRAS within 20 qubits and recovers the exact optimum.** That includes three instances (p = 7–8) where greedy and simulated annealing miss it.
  - **For the route, the swap-mixer QAOA puts 93 % of its samples on the optimal tour, and BF-DCQO finds the optimal tour on every route instance.**
  - **Multi-objective QAOA finds 8 Pareto-optimal plans that no weighted-sum method can reach.**
  - **On a real IBM quantum computer (ibm_fez)**, depth-1 QAOA samples the optimum 5× more often than random. The optimum is also the most probable valid answer.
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

| Method | P(optimum) per sample or run | Valid samples | Two-qubit gates | Classical optimiser |
|---|---|---|---|---|
| **BF-DCQO** | **0.77** (answer = optimum, found in round 2, ~6,000 shots) | 79 % | 2,280 CX per round | none |
| BF-DCQO without the CD step | 0.043 | 26 % | 0 | none |
| Penalty QAOA, depth 4 | 0.027 (170 shots to 99 %) | 11 % | 1,520 CX | COBYLA, ~480 circuit runs |
| XY-mixer QAOA, depth 4 | 0.020 (229 shots to 99 %) | 100 % | 296 CX + Dicke state | COBYLA |
| Simulated annealing, 20 sweeps | 0.48 per run | 100 % | | |
| Greedy / exhaustive | 1 | 100 % | | |
| Random valid set | 0.0002 (22,310 draws to 99 %) | 100 % | | |

- **Every quantum method finds the optimum, and BF-DCQO concentrates on it.** The counterdiabatic step is what makes the difference: without it the loop still finds the optimum by keeping its best shot, but it ends with only 4 % of the probability there.
- **QAOA is 100–130× faster than random sampling** in shots to the optimum, but one depth-4 QAOA shot is worth about one short simulated-annealing run.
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
- **Real IBM quantum computer (ibm_fez):** on the small tier, depth-1 penalty QAOA samples the optimum with P = 0.0425. That is 5× a random valid set, and the optimum is still the most probable valid answer.

## 7. Impact: what the plan means for Rio

![The recommended plan and its delivery route](../figures/route/final_medium.png)

| | Recommended plan (medium tier) | Smaller plan (small tier) |
|---|---|---|
| CRAS | SA026, SA013, SA003, SA149 | SA026, SA054, SA149 |
| Food-insecure residents newly within 30 min | **78.7 k** | 53.9 k |
| … of whom with income below the food basket | 42.4 k | 16.9 k |
| All residents newly within 30 min | 477 k | 564 k |
| Share of new users who are food-insecure | **16.5 %** | 9.6 % |
| City coverage within 30 min (today 63.7 %) | 71.4 % | 72.8 % |
| Delivery loop from CEASA-RJ | 131.6 km | 135.6 km |

- **Where the people are.** 42.9 k of the 78.7 k live in the North Zone (AP3), the area with the highest food-insecurity rate; 22.4 k in the South Zone (AP2, mostly Rocinha) and 13.3 k in the West Zone (AP5).
- **Why each site.** SA026 reaches the largest unserved group in the North Zone. SA003, next to Complexo do Alemão, has the highest density of need: 32 % of the people it adds are food-insecure. SA013 serves Rocinha. SA149 is the only West Zone CRAS that adds more than 10,000 food-insecure residents.
- **The plan targets need, not density.** Counting every resident instead would choose denser areas (SA008, SA027): that plan reaches 690 k people but only 64 k food-insecure.
- **Robustness.** SA026 is chosen under every weighting we tried, and a smooth access function (exponential decay, τ = 20 min) picks exactly the same four sites. The plan is most sensitive to how people are weighted, which is a policy choice; we state ours.
- **The delivery trade-off.** The one 132 km loop is long because SA149 lies in the far West Zone. Replacing it with SA027 (Botafogo) gives a 65.4 km loop and still reaches 74.9 k food-insecure residents (95 %). A planner can pick from the 14 Pareto-optimal plans.
- **The whole network.** Supplying all 58 existing facilities plus the new CRAS takes 5 trucks and 376 km with joint routing (OR-Tools). Routing each Planning Area separately needs 7 trucks and 471 km.
- **Who is still left out.** 161 k food-insecure residents are beyond 30 minutes of every candidate. Reaching them needs other sites, not a better choice among these.

## 8. Limitations

Full list: [limitations.md](limitations.md).

- **Data.** Food insecurity is surveyed for only 5 areas (about 400 households each). The survey counts households and we apply it to residents. Income is a household-head proxy. OpenStreetMap misses street markets. Rail and ferry times are approximate.
- **Model.** Access is a 30-minute cutoff, facilities have no capacity, and distances are 1.35 × straight line instead of a road network.
- **Quantum evidence.**
  - Almost every run is a noiseless simulation; the real-hardware run covers only small-tier penalty QAOA.
  - BF-DCQO's answer is its best sample, not a proof of optimality.
  - Some settings were tuned on the small tier or on the instances they are scored on; this is stated in [results.md](results.md).
  - The instances are classically easy: an ILP solves all 47 CRAS in about 0.1 s. We claim no quantum advantage.

## 9. Reproducibility

- **One command:** `python main.py` runs the whole workflow (model, classical, quantum, route, summary) on the small tier in about a minute; `--tier medium --sdk ket` switches tier and SDK. [demo.ipynb](../demo.ipynb) does the same cell by cell, and the Dockerfile gives the same environment.
- **Fixed seeds:** every result records its parameters. 33 tests and a Qiskit vs Ket consistency check run in under a minute, without the organisers' data.
- **Everything else:** `scripts/reproduce.sh` reruns each experiment in order, and each script's docstring says what it writes.
