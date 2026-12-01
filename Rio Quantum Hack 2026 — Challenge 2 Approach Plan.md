# Rio Quantum Hack 2026 — Challenge 2 Approach Plan

Nov 30, 2026 · @John

## Summary

We choose which CRAS (social-assistance centres) in Rio de Janeiro become food-access facilities, with delivery from CEASA-RJ (the wholesale market in Irajá). Site selection is the main quantum problem, encoded as a QUBO with route cost as a secondary term. The delivery route (TSP) is a smaller second demo.

- **Instances:** small tier = 10 candidates, open 3 (10 qubits); medium tier = 20 candidates, open 4 (20 qubits).
- **Why it works as a testbed:** both tiers can be solved exactly, so every quantum run is graded against the true optimum.
- **Honest framing:** the problem is classically easy at every size here. The challenge is building a defensible score and encoding it faithfully, not finding the optimum.

## What the data tells us

The kit gives raw data only: no scores, weights, capacities, costs or road distances. Four facts shape the model.

| Finding | Detail | What we do |
| --- | --- | --- |
| Tiers are tiny | C(20,4) = 4,845 combinations | Compute the exact optimum; grade every quantum run against it |
| Travel times mostly empty | About 83% of hexagon-to-facility cells are blank (over 60 min) | Treat blanks as no access (score 0), never drop them |
| Insecurity only per Planning Area | Moderate+severe: AP1 18.1%, AP2 8.0%, AP3 22.4%, AP4 5.8%, AP5 16.3% | Get variation inside an area from income and food outlets |
| Gaps | 132 hexagons lack income; no road distances | Impute income from census tracts; distance = 1.35 × straight line (stated assumption) |

AP3 (Zona Norte, 2.1M people) and AP5 (1.8M) carry most of the need.

**Known limitations:** OpenStreetMap under-counts street markets (feiras livres); metro, rail and ferry times are approximate; income is a household-head proxy.

## Modelling concepts

The statement leaves communities and accessibility functions to us. Our choice: hexagons as communities, a 30-minute cutoff as the access function, exponential decay as a sensitivity check.

**Communities** are the demand nodes whose access we measure, from finest to coarsest:

| Option | Count | Note |
| --- | --- | --- |
| H3 hexagons | 6,167 | Travel times already given per hexagon; our default |
| Census tracts | 13,782 | Where income originates; linked via hex\_tract\_shares.csv |
| Neighbourhoods (bairros) | \~160 | Good for reporting results |
| Clusters of hexagons | chosen | Fewer, more meaningful nodes |
| Planning Areas | 5 | Too coarse to optimise; only level with insecurity data |

**Accessibility functions** turn travel time t into an access score A(t):

| Type | Form | Meaning |
| --- | --- | --- |
| Cumulative cutoff | 1 if t ≤ 30 min, else 0 | Easy to communicate |
| Smooth decay | exp(−t/τ), τ ≈ 15–20 min | No jump between 29 and 31 min |
| Nearest facility | −min travel time | The p-median view |
| Gravity / 2SFCA | supply ÷ demand in catchment | Needs capacity assumptions |

**EBIA** (Escala Brasileira de Insegurança Alimentar) is the 14-question household survey behind the insecurity data. It classifies households as food secure, mild (worry, lower quality), moderate (adults eat less) or severe (children eat less too). Each Planning Area sampled about 400 households, so figures carry roughly ±3–4 points of error.

## Model inputs

Four inputs feed the QUBO. Demand weights and the gain matrix combine into one value per candidate site; distances add delivery cost.

### Demand weights wᵢ (one per hexagon)

How much hexagon i's access matters, fixed before optimisation:

```latex
w_i = \text{population}_i \times \text{insecurity}_i \times \text{affordability}_i \times \text{food environment}_i
```

- **Insecurity:** moderate + severe share of the hexagon's Planning Area.
- **Affordability:** min(1, 723.75 / per-capita income), against the R$723.75 food basket.
- **Food environment:** desert (few fresh outlets within 1 km) and swamp (high ultra-processed share), e.g. 1 − fresh / (fresh + ultra + 1).
- **Combining:** multiplying requires a hexagon to score high on all three; a weighted sum is more forgiving. Run a sensitivity check either way.
- **Implemented default (changed 2026-11-30):** wᵢ = population × the hexagon's estimated food-insecurity share (`cutoff30_income`): a logistic function of income, calibrated so each Planning Area matches the survey. The objective then equals the headline, "food-insecure residents newly within 30 min", and the classical and quantum solvers share one model. The formula above is kept as the `cutoff30_plan` variant: it reaches fewer food-insecure residents, and fewer of the poorest. See `docs/qubo_design.md`, decision 6.

### Gain matrix G (hexagons × candidates)

G\[i,j\] is the extra access hexagon i gains if site j opens, beyond what the 58 existing kitchens and restaurants already give it:

```latex
G_{ij} = \max\left(0,\; A(t_{ij}) - \max_{k \in \text{existing}} A(t_{ik})\right)
```

A CRAS next to an existing kitchen scores close to zero, and blank travel times give 0.

### Site values vⱼ and overlaps (one per qubit)

```latex
v_j = \sum_i w_i\, G_{ij} \qquad \text{overlap}_{jk} = \sum_i w_i \min(G_{ij}, G_{ik})
```

The true objective for an open set S is Σᵢ wᵢ · max over j in S of G\[i,j\]. Use it to score every sampled solution. (Earlier notes called vⱼ "aⱼ"; renamed to avoid confusion with A(t).)

### Distances d

- **Estimate:** 1.35 × straight-line km between planar coordinates (x\_km, y\_km) of the depot and each CRAS. The detour factor is a stated assumption.
- **Size:** (N+1) × (N+1), so 11×11 or 21×21.
- **Use:** d₀ⱼ (depot to site) as a linear cost, dⱼₖ as a pairwise cost, both scaled by β; the same matrix feeds the TSP.

## QUBO formulation

One binary variable xⱼ per candidate site (1 = open), maximising:

```latex
\sum_j v_j x_j \;-\; \sum_{j<k} \text{overlap}_{jk}\, x_j x_k \;-\; \beta \Big( \sum_j d_{0j} x_j + \sum_{j<k} d_{jk}\, x_j x_k \Big)
```

subject to exactly p sites open, enforced either as a penalty λ(Σxⱼ − p)² or by a constraint-preserving circuit.

Three encoding risks to measure and report:

- **Approximation:** true coverage is not quadratic; the overlap term is a second-order approximation, so the QUBO optimum may differ from the true optimum.
- **Constraint:** a penalty needs λ tuning and lets infeasible states in.
- **Scaling:** access, distance and penalty terms live on different scales; normalise them, or QAOA and annealing both perform poorly.

The main difficulty of the challenge is here: defining a defensible score and encoding it faithfully.

## Delivery route

With 3–4 open sites the route is trivial (6 or 24 orders), so its main role is the β delivery-cost term in site selection. As a quantum demo, a depot-fixed TSP needs p² qubits: 9 for p = 3, 16 for p = 4.

What a route minimises: distance or driving time, operating cost, emissions, or latest arrival for fresh food.

Realistic extensions, any of which makes routing genuinely hard:

- **Existing facilities as stops:** the 53 kitchens and 5 restaurants plus new CRAS give a 60+ stop problem.
- **Several trucks (VRP):** split stops across a fleet, e.g. by Planning Area.
- **Capacity:** each site's demand limits stops per truck.
- **Time windows:** opening hours, morning delivery of produce, Avenida Brasil traffic.
- **More supply points:** family farms in AP5 or local hubs alongside CEASA.
- **Frequency:** daily versus weekly deliveries per site.

**Location and routing together** (a location-routing problem) makes the tradeoff explicit: a vulnerable area far from CEASA improves access but raises delivery cost.

**Plan:** show one extension, a small capacitated VRP solved by quantum on a subset and classically with OR-Tools at full size.

## Quantum workflow

The core comparison is penalty QAOA against constraint-preserving QAOA; the refinements and decomposition earn the methodology points.

1. **Baseline QAOA:** penalty constraint, standard X mixer, statevector simulation (Qiskit Aer or PennyLane).
2. **Constraint-preserving QAOA:** start from a Dicke state (all ways to pick p sites in superposition) with an XY ring mixer. Feasibility is 100% and no λ is needed.
3. **Refinements:**
   - CVaR objective: optimise the best α-fraction of samples.
   - Parameter transfer: train on the 10-site tier, reuse angles for the 20-site tier.
   - Warm start from a greedy solution.
   - Noise-model runs to show hardware behaviour.
4. **BF-DCQO (stretch):** bias-field digitized counterdiabatic optimisation (Cadavid et al. 2025) on the same Ising Hamiltonian, with the penalty constraint and no classical optimiser. Compare against both QAOA variants on approximation ratio, probability of the optimum, feasibility and circuit depth. If time allows, run a HUBO version with 3-body overlap terms (Romero et al. 2025) to measure the cost of the second-order approximation.
5. **Scaling beyond the tiers:** all 47 CRAS need 47 qubits, too many to simulate (about 2 PB of statevector versus 16 GB at 30 qubits). Decompose by Planning Area or spatial cluster, solve sub-QUBOs, then merge and repair (qbsolv-style), or use recursive QAOA.

## Baselines, benchmarks and hardness

The classical MILP is the exact reference at every size; the quantum part is a workflow demonstration, not a claim of advantage.

**Is 47 CRAS classically hard? No.** C(47,4) = 178,365 combinations takes under a second; C(47,10) ≈ 5×10⁹ is still feasible. A max-coverage MILP with 6,167 demand points solves exactly in seconds (HiGHS, Gurobi, OR-Tools). The 47 limit is about simulating qubits, not solving the problem.

**Baselines:**

- Exact optimum: enumeration, or a MILP of the true coverage objective (not the QUBO approximation).
- Same-QUBO heuristics: greedy and simulated annealing, for a fair comparison.

**Metrics:**

- approximation ratio on the true objective;
- probability of sampling the optimum, and share of feasible samples;
- time-to-solution;
- dependence on circuit depth;
- qubit and gate counts.

**Scaling evidence:** optimality gap and success probability for N = 6 to 24, plus decomposition results on all 47 CRAS.

**Where quantum might matter (hypothesis only):** much richer versions with many vehicles, capacities, time windows and joint location-routing.

## Impact framing

Impact judges hold 40% of the score; report results in people, not objective values.

- **SDG targets:** 2.1 (end hunger), 11 (inclusive cities), 10 (reduced inequalities).
- **Headline number:** "+X thousand moderately or severely food-insecure residents within 30 min of a facility", by Planning Area.
- **Map:** selected sites, newly covered hexagons, and the delivery route from CEASA.
- **Robustness:** show whether the chosen sites change under different weights and access functions.
- **Limitations to name ourselves:** OSM under-counts street markets, rail and ferry times are approximate, insecurity is only known per Planning Area, EBIA measures households not individuals.

## Team split and order

The data pipeline comes first because every other workstream depends on it. Code, docs and results are due at least 2 hours before presentations.

1. **Data pipeline:** demand weights, gain matrix, site values, distances, QUBO builder.
2. **Classical baselines and exact optima:** the ground truth for both tiers.
3. **QAOA:** penalty version, then Dicke + XY, then refinements, then BF-DCQO as a stretch goal.
4. **TSP / VRP module and maps.**
5. **Benchmarking, scaling plots and the pitch.**
