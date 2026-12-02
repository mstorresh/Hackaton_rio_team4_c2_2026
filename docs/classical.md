# Classical optimisation – which CRAS to open, and how many

Code in [`src/classical/`](../src/classical/); run with `python -m src.classical.run`. Results in `results/classical/` and [`figures/classical/`](../figures/classical/).

This is the short summary. The full report, with the worked example, all the maths and the brute-force and ILP procedures step by step, is [classical_report.md](classical_report.md). All documents: [README – Documentation map](../README.md#documentation-map).

## 1. What we optimise (formulation C)

Each candidate CRAS $j$ gets a decision $x_j \in \{0,1\}$ (open or not). Opening a CRAS has a cost $\lambda$, measured in people: **a CRAS is only worth opening if it brings at least $\lambda$ new food-insecure residents**. The number of CRAS is not fixed; it comes out of the optimisation.

$$\max_x \; F(x) = \sum_h w_h \Big[1 - \prod_{j \in A_h} (1 - x_j)\Big] \;-\; \lambda \sum_j x_j$$

- $h$: a hexagon that is **not** already within 30 min (walk + public transport) of an existing community kitchen or popular restaurant. People who are already served do not count, so a CRAS next to an existing kitchen gains nothing and is never opened. SA073 is the extreme case: it reaches nobody new.
- $A_h$: the candidate CRAS that hexagon $h$ reaches within 30 min.
- $w_h$: the estimated number of food-insecure residents of $h$ (Sec. 2).
- The bracket is 1 if at least one CRAS of $A_h$ is open, so the first sum counts each person once, even if several open CRAS reach them.

**Same problem as a polynomial.** Expanding the bracket gives:

$$F(x) = \sum_j (a_j - \lambda)\,x_j \;-\; \sum_{j<k} a_{jk}\, x_j x_k \;+\; \sum_{j<k<l} a_{jkl}\, x_j x_k x_l$$

- $a_j$: the people CRAS $j$ reaches.
- $a_{jk}$: the people both $j$ and $k$ reach. This is the overlap, subtracted so people are not counted twice.
- $a_{jkl}$: the people all three reach.

In the small tier no hexagon reaches three candidates, so the cubic term vanishes and $F$ is exactly a QUBO. There are no constraints, so every combination of CRAS is a valid answer. This is the form the quantum solvers will use.

**Choosing λ.** λ = 0 opens every CRAS that adds anyone; a very large λ opens none. We sweep λ from 0 to 25,000 in steps of 500 and report the plan at each value.

## 2. Food insecurity per hexagon

The survey gives moderate + severe food insecurity only per Planning Area (AP). We spread it inside each AP according to income:

$$p_h = \sigma\big(\alpha_{AP} + \beta \,\ln(\text{income}_h / \text{food basket})\big), \qquad w_h = \text{population}_h \cdot p_h$$

- **$\beta = -1.28$**, fitted on the 5 APs. When income doubles, the odds of food insecurity are multiplied by 0.41.
- **$\alpha_{AP}$** is calibrated so that each AP's population-weighted mean equals the survey **exactly**.

So the model never contradicts the survey; it only adds within-AP variation. For example, in AP3 the hexagon values range from 9% to 36% (10th–90th percentile).

**Limits.** This is a model estimate, not a measurement. β comes from only 5 points, and they are area averages: AP5 is the poorest area (mean ln(income / basket) 0.12) but less insecure (16.3 %) than AP3 (0.32, 22.4 %) and AP1 (0.40, 18.1 %), so the slope rests mostly on the richer AP2 and AP4. Shifting the survey rates by a few points can send a free fit to slopes of −100s, so the fit is bounded to [−5, 0] when it leaves that range (it never does on the survey itself, so β = −1.28 is unchanged). The survey reports households, and we apply the rates to people.

**Does the plan depend on β?** (`results/classical/sensitivity_beta.csv`) For β from −1 to −3 the medium optimum stays SA149 + SA026 + SA013 + SA003; at β = −0.5 SA054 replaces SA013 (the default keeps 93 % of that optimum), and at β = 0 (the same share in every hexagon of an area) the optimum is SA043 + SA054 + SA026 + SA003 (85 %).

## 3. Methods

| Method | How | Exact? |
|---|---|---|
| **Brute force** | evaluates $F$ for all $2^N$ subsets: 1,024 (small), 1,048,576 (medium) | yes |
| **ILP** | $\max \sum_c W_c y_c - \lambda \sum_j x_j$ s.t. $y_c \le \sum_{j \in S_c} x_j$, $0 \le y_c \le 1$, $x_j \in \{0,1\}$; solved with CBC (PuLP) | yes |

In the ILP, $c$ is a community (hexagons that reach the same set of CRAS $S_c$) and $W_c$ is its total weight.

**Check:** both methods return the same objective and the same CRAS for all 51 values of λ in both tiers.

| Running time | Small (10 CRAS) | Medium (20 CRAS) |
|---|---|---|
| Brute force | < 1 ms | 0.37 s to enumerate once, then ~6 ms per λ |
| ILP | ~30 ms per λ | ~30 ms per λ |

Brute force grows as $2^N$ (47 CRAS would mean $1.4 \times 10^{14}$ subsets). The ILP does not, so the ILP is the reference for larger instances.

## 4. Results

### How many CRAS: the exact curve

![Curve, small tier](../figures/classical/small_curve.png)
![Curve, medium tier](../figures/classical/medium_curve.png)

- **Left panel:** the best possible plan for each number of CRAS, computed by brute force over every subset of that size. Each extra CRAS adds less than the previous one: in the small tier, from 23.4 k food-insecure people for the first to 1.5 k for the tenth; in the medium tier, the 16th to 20th add less than 0.5 k each.
- **Right panel:** how many CRAS the optimum opens for each λ. A higher λ means a stricter "is it worth it" bar, so fewer CRAS.

### Which CRAS: the optimal plans

![Plans, small tier](../figures/classical/small_plans.png)
![Plans, medium tier](../figures/classical/medium_plans.png)

| Tier | λ | CRAS opened | Food-insecure newly served | City coverage ≤ 30 min (today 63.7%) |
|---|---|---|---|---|
| small | 5 k | 7: SA146, SA149, SA043, SA066, SA054, SA008, SA026 | 84.4 k (91% of reachable) | 77.0% |
| small | **10 k** | **3: SA149, SA054, SA026** | 53.9 k (58%) | 72.8% |
| small | 15 k | 2: SA054, SA026 | 40.7 k (44%) | 71.6% |
| medium | 5 k | 9: SA146, SA149, SA043, SA066, SA008, SA027, SA026, SA013, SA003 | 118.6 k (88%) | 79.5% |
| medium | **10 k** | **4: SA149, SA026, SA013, SA003** | 78.7 k (58%) | 71.4% |
| medium | 15 k | 3: SA026, SA013, SA003 | 65.5 k (49%) | 70.2% |

"Reachable" means the food-insecure people that opening all candidates of the tier would reach: 92.8 k (small) and 134.6 k (medium).

**Why λ = 10 k.** The small tier opens exactly 3 CRAS for λ between 8.6 k and 13.3 k, and the medium tier exactly 4 for λ between 9.5 k and 13.3 k (the marginal gains of the 3rd/4th and 4th/5th CRAS, [classical_report.md](classical_report.md) Sec. 12). λ = 10 k was chosen inside both ranges so that the plans match the challenge tiers (p = 3 and 4). It is not derived from a cost per CRAS: read it as "open a CRAS only if it newly reaches at least 10 k food-insecure residents".

### Two plans to present (medium tier)

| Plan | Food-insecure newly served | Delivery route from CEASA-RJ | Optimal in … of the survey-error draws* |
|---|---|---|---|
| **S\*** = SA149 + SA026 + SA013 + SA003 | **78.7 k** | 131.6 km | 59 % |
| **Knee** = SA027 + SA026 + SA013 + SA003 | 74.9 k (−4.8 %) | **65.4 km** (−50 %) | 36 % |

\* 389 of 500 draws, those where the income-slope fit is free. In the other 111 it hits its bound (−5) and S\* wins 90 %; counting all draws, 66 % and 28 %.

The two plans share SA026, SA013 and SA003 and differ in the fourth site: SA149 (West Zone, far from CEASA) or SA027 (North Zone, near it). Within the survey's own margin (each area's rate shifted by up to ±3.5 points, the slope refitted), S* is optimal in about 6 of 10 draws and the knee set in most of the rest. Coverage alone cannot separate them: the choice is how much delivery distance one extra 3.8 k food-insecure residents is worth. Over all 500 draws, S* keeps on average 98.6 % of each draw's optimum (worst 86.5 %), the knee set 92.9 % (worst 77.8 %). Sources: `python -m src.classical.sensitivity` (`results/classical/sensitivity_survey.csv`, `figures/classical/sensitivity.png`), the Pareto front in `src/classical/tradeoff.py` (`figures/route/tradeoff_medium.png`).

![Sensitivity of the plan](../figures/classical/sensitivity.png)

**Access cutoff.** At other cutoffs the fourth site changes too: the optimum differs at T = 20, 25, 35 and 45 min, often by under 1 % (`results/classical/sensitivity_T.csv`, right panel above). The T = 30 plan keeps at least 91 % of every T's optimum.

What the plans show:
- **The kitchens and restaurants already shape the answer.** CRAS whose area is already served by existing facilities are not worth opening: SA073 is never opened, SA007 and SA010 only at λ = 0, and SA056 only up to λ = 1 k.
- **SA026 (Engenho de Dentro, North Zone) is always first.** It reaches the largest group of food-insecure people who have no kitchen within 30 min.
- **With 20 candidates the best plan changes.** SA013 (Rocinha) and SA003 (Complexo do Alemão) replace SA054 (Copacabana): they reach fewer people, but more of them are food-insecure.
- **With this weight the best plans are nested.** In both tiers, the best plan with p + 1 CRAS is the best plan with p CRAS plus one more, so a greedy "add the best next CRAS" rule would also find them. This is not guaranteed in general: weighting by total population, the medium tier's best 4 CRAS drop SA054, which is in the best 3. Exact methods are correct in both cases.

## 5. Metrics for comparing with the quantum solvers

**Optimisation quality**, measured against the exact optimum $F^*$ from brute force / ILP:
- optimality gap $(F^* - F)/F^*$;
- probability of returning the optimal set;
- runtime or number of evaluations.

**Plan quality**, for Rio:
- food-insecure residents newly served;
- number of CRAS;
- city coverage within 30 min;
- route length from CEASA-RJ (next step).

## 6. Next steps

- ~~Delivery route (TSP) from CEASA-RJ through the opened CRAS.~~ Done: `src/classical/tsp.py`.
- ~~Choose the reference λ with the team.~~ λ = 10 k, chosen to match the tiers (section 4).
- ~~Sensitivity to β and to the threshold T.~~ Done: `src/classical/sensitivity.py` (sections 2 and 4), also survey error.
