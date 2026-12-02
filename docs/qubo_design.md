# QUBO design – decisions and interface

How the site-selection model in `src/core/` is built, and the choices behind it. The approach plan sets the overall method; this file records the concrete decisions taken while implementing it, so every teammate (and every Claude session) uses the same ones.

```bash
python -m src.core.build                          # default variant cutoff30_income (since 2026-11-30)
python -m src.core.build --weights insecure       # cutoff30_insecure (even share within a Planning Area, sensitivity)
python -m src.core.build --weights plan           # cutoff30_plan (the original default, sensitivity)
python -m src.core.build --weights pop            # cutoff30_pop (checks, sensitivity)
python -m src.core.build --access decay --tau 20  # decay20_income (sensitivity; add --weights plan for decay20_plan)
python -m src.core.build --tiers scale all47      # only the scaling series n06–n24 and all47
python -m src.core.check                          # sanity checks, encoding_report.csv, reference_optima.csv
```

## Objective

One binary variable xⱼ per candidate site j (1 = open), exactly p of them open. H3 hexagons i are the communities.

1. **Access** A(t) of a trip taking t minutes: 1 if t ≤ 30, else 0 (default); exp(−t/τ) with τ = 20 (sensitivity). A blank travel time (not reachable within 60 min) gives A = 0.
2. **Gain** of site j for hexagon i, beyond the 58 existing kitchens and restaurants:

   G[i,j] = max(0, A(t_ij) − max over existing k of A(t_ik))

3. **Demand weight** wᵢ = population × pᵢ, the hexagon's estimated food-insecure residents, with pᵢ from income and calibrated to its Planning Area's survey rate (decision 6 below; until 2026-11-30 it was population × insecurity × affordability × food environment).
4. **Coverage** of the open set S: each hexagon counts its best new gain, weighted.

   coverage(S) = Σᵢ wᵢ · max over j ∈ S of G[i,j]

   This is `true_objective()`, the score every solver reports. With the cutoff, G is 0 or 1, and coverage is the weight of hexagons that become reachable within 30 min and were not already. With wᵢ = population it is "people newly within 30 min".
5. **QUBO approximation.** The max is not quadratic. Inclusion–exclusion, truncated at second order:

   coverage(S) ≈ Σⱼ vⱼ xⱼ − Σ_{j<k} overlapⱼₖ xⱼ xₖ

   vⱼ = Σᵢ wᵢ G[i,j] (site j alone) and overlapⱼₖ = Σᵢ wᵢ min(G[i,j], G[i,k]) (the coverage j and k share). The third-order term + Σ_{j<k<l} tripleⱼₖₗ xⱼxₖxₗ, tripleⱼₖₗ = Σᵢ wᵢ min(G[i,j], G[i,k], G[i,l]), makes it exact for p = 3 (`hubo3()`). The full QUBO, with delivery cost and the penalty for Σx = p, is decision 9.

## True objective (for comparing solvers)

Every solver, classical or quantum, is scored on the same function, **not** on its own energy:

$$
F(S) \;=\; \sum_{i=1}^{6167} w_i \,\max_{j \in S} G_{ij}, \qquad |S| = p
$$

- **In words:** for each hexagon, take the best access gain any open site gives it (over the existing facilities), weight it by wᵢ, and add up.
- **Code:** `true_objective(inst, x)`, with x a 0/1 vector or a list of site indices.
- **Feasibility:** F is only defined for |S| = p. A sample with the wrong number of open sites counts as **infeasible**; report it as such, never score it.
- **Units:** `cutoff30_income` (default): food-insecure residents newly within 30 min, the headline number itself. `cutoff30_insecure`: the same with an even share within each Planning Area. `cutoff30_pop`: people newly within 30 min. `cutoff30_plan`: vulnerability-weighted people newly within 30 min (people × insecurity × affordability × food environment). `decay20_*`: the same, but with partial credit for shorter trips.
- **Not in F:** delivery cost. If a solver runs with β > 0, compare it on F and report the route length (from the TSP module) separately.

**How F differs from the QUBO energy E(x):**

| | True objective F(S) | QUBO energy E(x) |
|---|---|---|
| Direction | maximise | minimise |
| Overlaps | exact (max over open sites) | second order (pairs only); 3-body with `hubo3()` |
| Scale | raw weighted people | divided by C (and D) |
| Delivery cost | no | yes if β > 0 |
| Cardinality | only feasible sets | penalty λ(Σx − p)² |

**Reference values** (exhaustive search over all C(N, p) sets, `python -m src.core.check`):

| Tier | Variant | Optimum S* | F(S*) | 2nd best | Median set | Worst set |
|---|---|---|---|---|---|---|
| small | **cutoff30_income** (default) | SA149 + SA054 + SA026 | 53,924 | 50,415 | 29,546 | 15,983 |
| medium | **cutoff30_income** (default) | SA149 + SA026 + SA013 + SA003 | 78,709 | 75,200 | 31,734 | 4,611 |
| small | decay20_income | SA149 + SA054 + SA026 | 16,695 | 16,453 | 10,173 | 4,360 |
| medium | decay20_income | SA149 + SA026 + SA013 + SA003 | 26,746 | 26,505 | 12,079 | 2,960 |
| small | cutoff30_insecure | SA043 + SA054 + SA026 | 76,322 | 74,941 | 39,634 | 14,509 |
| medium | cutoff30_insecure | SA043 + SA054 + SA026 + SA003 | 90,096 | 88,716 | 35,795 | 4,418 |
| small | cutoff30_plan (default until 2026-11-30) | SA149 + SA043 + SA026 | 24,111 | 23,644 | 13,984 | 6,434 |
| medium | cutoff30_plan (default until 2026-11-30) | SA149 + SA043 + SA026 + SA003 | 30,803 | 30,336 | 13,128 | 2,094 |
| small | cutoff30_pop | SA054 + SA008 + SA026 | 595,226 | 572,459 | 354,168 | 103,333 |
| medium | cutoff30_pop | SA008 + SA027 + SA026 + SA013 | 689,774 | 676,814 | 297,363 | 24,216 |
| small | decay20_plan | SA146 + SA054 + SA026 | 6,354 | 6,239 | 4,373 | 2,451 |
| medium | decay20_plan | SA146 + SA026 + SA013 + SA003 | 8,918 | 8,719 | 4,670 | 1,108 |

**Metrics to report** for a solver that returns samples S₁, S₂, …:

- **Approximation ratio** F(S_best) / F(S*), and the mean over feasible samples.
- **Probability of the optimum:** share of samples equal to S*.
- **Feasible share:** share of samples with exactly p sites open.
- **Rank** of the returned set among all C(N, p) sets.

The approximation ratio alone hides a lot: the second-best set is within 1.5–4 % of the optimum, so a ratio of 0.98 can still mean the optimum was missed. Always report the probability of the optimum and the rank as well.

## Cost function

Solvers **minimise** this energy over x ∈ {0,1}ᴺ (built by `qubo(inst, beta, lam)`):

$$
E(x) \;=\; \underbrace{-\frac{1}{C}\Big(\sum_j v_j x_j \;-\; \sum_{j<k} \mathrm{overlap}_{jk}\, x_j x_k\Big)}_{\text{coverage, to maximise}}
\;+\; \underbrace{\frac{\beta}{D}\Big(\sum_j d_{0j}\, x_j \;+\; \sum_{j<k} d_{jk}\, x_j x_k\Big)}_{\text{delivery cost}}
\;+\; \underbrace{\lambda\Big(\sum_j x_j - p\Big)^2}_{\text{open exactly } p}
$$

| Symbol | Meaning | Default |
|---|---|---|
| vⱼ, overlapⱼₖ | site value and shared coverage, from the Objective section | – |
| C | max over j of vⱼ: scales the coverage term to O(1) | – |
| dⱼₖ | 1.35 × straight-line km; index 0 = CEASA-RJ depot, site j = index j + 1 | – |
| D | the largest entry of d: scales the distance term to O(1) | – |
| β | weight of delivery cost against coverage | **0** (sweep it, decision 10) |
| λ | penalty weight | **1.05 × λ_min** (decision 11): ≈ 1.14 small, ≈ 1.42 medium at β = 0 |
| p | sites to open | 3 small, 4 medium |

**As a matrix**, E(x) = xᵀQx + offset with Q upper-triangular (xⱼ² = xⱼ, so linear terms sit on the diagonal):

- Qⱼⱼ = −vⱼ/C + β d₀ⱼ/D + λ(1 − 2p)
- Qⱼₖ = overlapⱼₖ/C + β dⱼₖ/D + 2λ  (j < k)
- offset = λp²

On a feasible x (Σx = p) the penalty is 0, so E(x) = −(coverage approximation)/C + β · (delivery cost)/D.

**Ising form** (`ising(Q, offset)`), with xⱼ = (1 − zⱼ)/2 and zⱼ ∈ {+1, −1} (z = −1 means open):

- E = Σⱼ hⱼ zⱼ + Σ_{j<k} Jⱼₖ zⱼ zₖ + c
- Jⱼₖ = Qⱼₖ/4, hⱼ = −Qⱼⱼ/2 − Σ_{k≠j} Qⱼₖ/4, c = offset + Σⱼ Qⱼⱼ/2 + Σ_{j<k} Qⱼₖ/4

**Variants:**

- `qubo(inst, penalty=False)` drops the λ term. Use it with constraint-preserving circuits (Dicke state + XY mixer), which keep Σx = p by construction.
- `hubo3(inst)` returns the extra 3-body terms −tripleⱼₖₗ/C · xⱼxₖxₗ. Added to E, they make the coverage part exact for p = 3.

**Scale warning for penalty-based solvers.** With the default λ, the penalty dominates Q. In the small tier every off-diagonal entry is ≈ 2.29 (= 2λ), and the overlaps add only 0–0.18 on top; the diagonal is ≈ −5.9 to −6.7 (medium: off-diagonal ≈ 2.84–3.02, diagonal ≈ −9.9 to −10.9). The optimum is still the lowest energy (checked), but the signal that ranks feasible sets is small next to the penalty. Penalty QAOA will likely need λ tuned below the safe default (report the feasible-sample share); the XY-mixer version avoids the issue.

## Interface for solvers

Solvers never rebuild the model. They load an instance and score with the shared functions:

```python
from src.core.instance import load, true_objective, newly_served, qubo, ising, hubo3, lambda_min

inst = load("small")                        # or load("medium", "decay20_plan")
Q, offset = qubo(inst, beta=0.0)            # minimise x^T Q x + offset (upper-triangular Q)
Q0, _ = qubo(inst, penalty=False)           # no penalty: for XY-mixer QAOA (sum x = p kept by the circuit)
h, J, c = ising(Q, offset)                  # E = sum h z + sum_{i<j} J z z + c, with x = (1 - z) / 2
true_objective(inst, x)                     # the score to report: sum_i w_i max_{j in S} G_ij
newly_served(inst, x)                       # (residents, food-insecure residents) newly within 30 min

terms = pauli_terms(inst, beta=0.0)         # same energy as qubo() as {(j, k, ...): coeff} of Z products, () = constant
terms3 = pauli_terms(inst, three_body=True) # + hubo3() terms (HUBO)
with ket.obs(): H = to_ket(terms, q)        # Ket Hamiltonian, q = process.alloc(inst.n); use with ket.exp_value
op = to_qiskit(terms, inst.n)               # Qiskit SparsePauliOp
x = x_from_ket(k, inst.n)                   # decode a Ket sample integer; x_from_qiskit(bitstring) for Qiskit
```

- `x` is a 0/1 vector of length N or a list of site indices.
- **Qubit j = site `inst.sites[j]`**, in the `tiers.json` order (the challenge's numbering 0..N−1).
- z = +1 is |0⟩ (site closed), x = (1 − z) / 2. `pauli_terms()` is checked against `qubo()` on all 2¹⁰ small-tier states.
- **Ket samples are big-endian:** in the integer from `ket.sample(q)`, q[0] is the **most** significant bit. Qiskit bitstrings are little-endian: x[j] is the j-th character **from the right**. Use `x_from_ket` / `x_from_qiskit` instead of decoding by hand.
- In `inst.d`, index 0 is the CEASA-RJ depot and site j is index j + 1.

Files: `results/network/<tier>/<variant>/instance.npz` (arrays) and `meta.json` (config, scales, site list, p). Arrays: `w`, `G`, `pop`, `insecure`, `new30`, `v`, `overlap`, `triple`, `d` (shapes in `src/core/instance.py`).

## Decisions

| # | Decision | Why / alternative |
|---|---|---|
| 1 | **Fixed p** from `tiers.json`: small = 3 of 10, medium = 4 of 20. | Same instances as every other team. `docs/network_design.md` talks of "as few CRAS as possible"; that is a different (variable-p) problem, not done here. |
| 2 | **Communities = the 6,167 H3 hexagons.** | Only unit with population, income and travel times. |
| 3 | **Default access: 30-min cutoff**, A(t) = 1 if t ≤ 30. **Sensitivity: decay** exp(−t/τ), τ = 20 min. | Cutoff is easy to explain and matches the headline metric. |
| 4 | **Blank travel time = no access** (A = 0) under both forms, never dropped. | Blank means "not reachable within 60 min". |
| 5 | **Gain over existing facilities:** G = max(0, A(t_ij) − max over the 58 existing kitchens/restaurants of A(t_ik)). | A CRAS next to an existing kitchen adds ≈ 0. |
| 6 | **Default weights (`income`, since 2026-11-30):** w = population × pᵢ, the hexagon's estimated food-insecure residents. pᵢ = sigmoid(α_AP + β ln(income / food basket)): one slope β (= −1.28) fitted on the 5 Planning Areas, and each α_AP calibrated so the Planning Area's population-weighted mean of pᵢ equals its survey rate (moderate + severe) exactly. Same estimate as the classical report (`estimate_food_insecurity`, now in `src/core/build.py` and imported by `src/classical/coverage.py`). **Sensitivity variants:** `insecure` (w = population × the Planning Area's rate, the same share in every hexagon) and `plan` (the approach plan's formula: Planning Area rate × affordability × food environment, the default until 2026-11-30). | **Changed by team decision on 2026-11-30** (first to `insecure`, then the same day to `income`). The objective now *is* the headline, food-insecure residents newly within 30 min, and the pipeline, the classical report, the exact baselines and QAOA all optimise the same model. Each Planning Area keeps its survey total; income only decides *where inside it* the food-insecure residents live, which is more realistic than an even share. Measured with this estimate, the default optimum reaches the most food-insecure residents (78.7 k medium vs 64.0 k for `plan`, 68.0 k for `insecure`), but that holds by construction: it is the set that maximises exactly this count. The informative comparison is the other way round, each weighting's optimum scored under the others (worst ratio 0.69–0.91 for the default, table below). **Caveats:** β is fitted on only 5 data points, across area averages (an ecological slope); a free fit can diverge under small survey shifts, so it is bounded to [−5, 0] when it leaves that range (never on the survey itself). The survey counts households, not residents. Sensitivity to β and to survey error: `python -m src.classical.sensitivity`. `pop` variant (w = residents) for checks and sensitivity. |
| 7 | **Missing income (132 hexagons, 13 k residents):** the default weights (`income`, inside `estimate_food_insecurity`) use the Planning Area's median income; the `plan` variant's affordability term uses the population-weighted mean of the 6 nearest hexagons with income (`impute_income`). Using the 6 nearest in the default too moves some hexagons' share by up to 18 points but leaves the medium optimum unchanged (78,665 vs 78,709). | Their census tracts have no income either, so the plan's "impute from tracts" is impossible. The tract formula itself reproduces the given income exactly (r = 0.999998). |
| 8 | **Distances:** 1.35 × straight-line km between planar coordinates, (N+1)×(N+1). | No road network supplied; the detour factor is a stated assumption. Same matrix for the TSP. |
| 9 | **QUBO = maximise coverage, exported as minimisation:** E(x) = −(Σ vⱼxⱼ − Σ overlapⱼₖxⱼxₖ)/C + β(Σ d₀ⱼxⱼ + Σ dⱼₖxⱼxₖ)/D + λ(Σx − p)². | C = max vⱼ and D = max d, so coverage and distance terms are both O(1). |
| 10 | **β = 0 by default; β is a sweep, not a fixed value.** | The pairwise dⱼₖ term rewards sites close to each other, which pulls against the overlap term, and Σ over pairs is not a route length (p = 4: 6 pairs, 3 legs between sites). Report results as a function of β. |
| 11 | **λ = 1.05 × λ_min**, λ_min = maxⱼ (|linearⱼ| + Σₖ |quadⱼₖ|). | With λ > λ_min, removing a site from an over-full state (or adding one to an under-full state) always lowers the energy, so every minimiser is feasible (checked over all 2²⁰ states). It is conservative; QAOA users may tune it lower and must report feasibility. λ_min ≈ 1.09 small, ≈ 1.35 medium at β = 0. |
| 12 | **3-body terms exported** (`triple`, `hubo3()`). | max(a, b, c) = a + b + c − Σ pair mins + min(a, b, c) exactly, so QUBO + 3-body terms is exact for p = 3. Input for the HUBO BF-DCQO stretch goal. |
| 13 | **Score every solver on `true_objective`**, not on QUBO energy; report people with `newly_served`. | The QUBO is a second-order approximation of coverage. |
| 14 | **Scaling series `n06` … `n24`:** the first N sites of a fixed order (the medium tier's 20, then the other CRAS by ID), **p = 3** for all N (`--scale-p`). Built for the default variant; the `cutoff30_plan` and `cutoff30_insecure` series built earlier on 2026-11-30 are kept, so the QAOA scaling results on `cutoff30_plan` stay reproducible. |
| 15 | **`all47`:** all 47 CRAS with travel times, p = 4 (`--all-p`). | For decomposition and the classical baseline. 47 qubits cannot be simulated; C(47, 4) = 178,365 sets is exhaustive in seconds, so its optimum is known. |

## Results so far (`results/network/encoding_report.csv`, `results/classical/robustness.csv`)

People are counted with the default estimate (income-adjusted food-insecure residents) for every row, so the columns compare like with like, but they also favour the default row, which maximises exactly the "Food-insecure" column. Read the worst ratio first. Worst ratio = the lowest F_b(S*)/F_b(S*_b) of this optimum under the other variants (`python -m src.classical.robustness`).

| Tier | Variant | True optimum = QUBO optimum | Residents newly ≤ 30 min | Food-insecure | … and income below the basket | Worst ratio |
|---|---|---|---|---|---|---|
| small | **cutoff30_income** (default) | SA149 + SA054 + SA026 | 564 k | **53.9 k** | **16.9 k** | 0.91 |
| small | decay20_income | SA149 + SA054 + SA026 | 564 k | 53.9 k | 16.9 k | 0.91 |
| small | cutoff30_insecure | SA043 + SA054 + SA026 | 572 k | 48.6 k | 9.8 k | 0.89 |
| small | cutoff30_plan | SA149 + SA043 + SA026 | 320 k | 44.6 k | 12.6 k | 0.54 |
| small | cutoff30_pop | SA054 + SA008 + SA026 | 595 k | 49.3 k | 13.3 k | 0.79 |
| medium | **cutoff30_income** (default) | SA149 + SA026 + SA013 + SA003 | 477 k | **78.7 k** | **42.4 k** | 0.69 |
| medium | decay20_income | SA149 + SA026 + SA013 + SA003 | 477 k | 78.7 k | 42.4 k | 0.69 |
| medium | cutoff30_insecure | SA043 + SA054 + SA026 + SA003 | 634 k | 68.0 k | 24.8 k | 0.85 |
| medium | cutoff30_plan | SA149 + SA043 + SA026 + SA003 | 381 k | 64.0 k | 27.7 k | 0.55 |
| medium | cutoff30_pop | SA008 + SA027 + SA026 + SA013 | 690 k | 64.1 k | 25.2 k | 0.70 |

- **The default reaches the most food-insecure residents and the most of the poorest** in both tiers. The first is true by construction (it is the default's own objective); the second is a different count but rests on the same income estimate, so neither shows that the default weighting is right. The cross-weighting ratios do.
- **Same sites under decaying access (τ = 20 min), but the cutoff T matters.** On the medium tier the optimum changes at T = 20, 25, 35 and 45 min, often by under 1 % (`results/classical/sensitivity_T.csv`); SA026 and SA003 stay for T = 20–40 and the fourth site moves. The T = 30 plan keeps at least 91 % of every T's optimum.
- **Two near-equal plans under survey error.** Shifting each area's survey rate by up to ±3.5 points (500 draws), the medium default wins 59 % and SA027 + SA026 + SA013 + SA003 wins 36 % (389 of the 500 draws where the income-slope fit is free; 66 % and 28 % counting all draws). The latter is 4.8 % lower at the survey values but has half the route (65 vs 132 km): present both (`results/classical/sensitivity_survey.csv`). **Less robust to the weights in the medium tier:** under resident weights the default keeps 69 % of that optimum, because counting everyone favours denser areas (SA008 in Jacarepaguá, SA027 in Botafogo) over the poor West Zone (SA149).
- **The weights decide where:** income-adjusted weights pull sites to the poor West Zone (SA149) and the South Zone (SA013); an even share per Planning Area pulls them to the dense South Zone (SA054).
- **No encoding gap anywhere:** the QUBO optimum is the true optimum in every case above and in every scaling tier, n06–n24 and all47, for `cutoff30_income`, `cutoff30_insecure` and `cutoff30_plan`. The 3-body (HUBO) terms change nothing at p = 3–4; a gap could only appear at larger p. So a ratio below 1 for a solver is the solver's gap, not the encoding's.
- **SA026 is chosen in every case**, a robust pick.
- Checks: with w = population, site values equal the EDA's `new_pop_30min` (error < 10⁻¹⁰), and all 10 small-tier sites newly serve 912,546 people (as in `network_design.md`). The default weights equal the classical model's hexagon weights exactly, and its optima match the classical report (53,924 small, 78,709 medium).

## Reference optima for the scaling tiers (`results/network/reference_optima.csv`)

Exhaustive over all C(N, p) sets for every built tier (columns: optimum, F(S*), second best, median set, worst set, people newly served). For the default variant `cutoff30_income`:

| N | p | Optimum S* | F(S*) | 2nd best |
|---|---|---|---|---|
| 6 | 3 | SA149 + SA043 + SA054 | 38,395 | 38,214 |
| 7–8 | 3 | SA149 + SA054 + SA008 | 39,098 | 38,395 |
| 9–10 | 3 | SA149 + SA054 + SA026 | 53,924 | 50,415 |
| 11–13 | 3 | SA149 + SA026 + SA013 | 59,279 | 55,770 |
| 14–24 | 3 | SA026 + SA013 + SA003 | 65,454 | 60,099 |
| 47 (`all47`) | 4 | SA149 + SA026 + SA013 + SA003 | 78,709 | 76,488 |

With all 47 CRAS as candidates, the optimum is the medium-tier optimum itself. The optimum changes four times over the series (N = 7, 9, 11, 14). The `cutoff30_insecure` series is also built (in `reference_optima.csv`).

For `cutoff30_plan` (the default until 2026-11-30, on which the QAOA scaling results in `results/quantum/` were run):

| N | p | Optimum S* | F(S*) | 2nd best |
|---|---|---|---|---|
| 6–8 | 3 | SA146 + SA149 + SA043 | 17,128 | 16,693 |
| 9–13 | 3 | SA149 + SA043 + SA026 | 24,111 | 23,644 |
| 14–24 | 3 | SA043 + SA026 + SA003 | 24,636 | 24,429 |
| 47 (`all47`) | 4 | SA043 + SA026 + SA003 + SA031 | 31,281 | 30,803 |

- The optimum changes only twice over the series (at N = 9 and N = 14), so a solver must find it among more and more distractors: 20 sets at N = 6, 2,024 at N = 24.
- With `cutoff30_plan`, opening all 47 CRAS as candidates gains only 1.6 % over the medium-tier optimum (31,281 vs 30,803); the 2nd-best all-47 set **is** the medium optimum.

## Open questions

- ~~Headline impact metric~~ **Resolved 2026-11-30:** food-insecure residents newly served (income-adjusted estimate) is the headline, and the default weights optimise it (decision 6). It also reaches the most food-insecure residents below the food basket.
- β: which delivery-cost weight to present, once the TSP module gives real route lengths.
- ~~Whether to replace the per-Planning-Area insecurity with something finer~~ Done: the default spreads it by income (decision 6). Still only 5 survey values to calibrate on.
- Combining the weights as a sum instead of a product (plan: sensitivity check), not built yet.
