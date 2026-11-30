# Classical results report – which CRAS to open (λ = 10,000)

**Question.** Which CRAS should be opened as new food-access facilities, and how many, so that the most food-insecure residents gain access within 30 minutes, without wasting facilities on areas that existing kitchens and restaurants already serve?

**Answer (exact, verified by two independent methods).**

| | Small tier (10 candidates) | **Medium tier (20 candidates)** |
|---|---|---|
| CRAS to open | **3**: SA026, SA054, SA149 | **4**: SA026, SA013, SA003, SA149 |
| Food-insecure residents newly served | 53.9 k (58% of reachable) | **78.7 k** (58% of reachable) |
| All residents newly served | 564 k | 477 k |
| Share of newly served who are food-insecure | 9.6% | **16.5%** |
| City coverage within 30 min (today 63.7%) | 72.8% | 71.4% |
| Objective $F^*$ | 23.9 k | 38.7 k |
| Same plan is optimal for λ in | [8.6 k, 13.3 k] | [9.5 k, 13.3 k] |

**Recommendation:**
- **For the city plan, take the medium-tier answer: SA026, SA013, SA003 and SA149.** With one more CRAS it reaches 46% more food-insecure people than the small-tier plan, and it targets them better: one in six of the people it serves is food-insecure, against one in ten.
- **For the quantum benchmark, use the small tier.** It needs 10 qubits, its objective is an exact QUBO, and its known optimum is {SA026, SA054, SA149}.

Code: [`src/classical/`](../src/classical/). To reproduce: `python -m src.classical.run`, then `python -m src.classical.report 10000`. Tables are in `results/classical/lambda10k_*.csv`.

---

## 1. The model

### 1.1 Decision

One binary variable per candidate CRAS:

$$x_j = \begin{cases} 1 & \text{open CRAS } j \\ 0 & \text{do not open} \end{cases} \qquad j = 1,\dots,N \quad (N = 10 \text{ or } 20)$$

### 1.2 Who counts

The demand units are the H3 hexagons (~0.1 km²) of the city. For each hexagon $h$:
- **Existing facilities first.** If $h$ already reaches one of the 53 community kitchens or 5 popular restaurants within 30 min (walk + public transport), it is **already served** and is left out. A CRAS next to an existing kitchen therefore gains nothing. This is why SA073 is never opened, and SA007 and SA010 only at λ = 0.
- $A_h$ is the set of candidate CRAS that $h$ reaches within 30 min, from `travel_times_bus_rail.csv`.
- $w_h$ is the **estimated number of food-insecure residents** of $h$ (Sec. 1.5).

### 1.3 Objective (formulation C)

A hexagon is served if at least one of its reachable CRAS is open:

$$y_h(x) = 1 - \prod_{j \in A_h} (1 - x_j) \;=\; \begin{cases} 1 & \text{if some } j \in A_h \text{ is open} \\ 0 & \text{otherwise} \end{cases}$$

Each CRAS has a cost λ, measured in food-insecure residents. We maximise people served minus cost:

$$\boxed{\;\max_{x \in \{0,1\}^N} F(x) = \sum_h w_h\, y_h(x) \;-\; \lambda \sum_j x_j\;}$$

**Meaning of λ = 10,000:** a CRAS is opened only if it brings at least 10,000 food-insecure residents that no other open CRAS or existing facility already serves. The number of CRAS is not fixed beforehand; the optimisation decides it.

### 1.4 The same objective as a polynomial (QUBO)

Expanding the product with inclusion–exclusion, and grouping hexagons with the same $A_h$:

$$F(x) = \sum_j (a_j - \lambda)\, x_j \;-\; \sum_{j<k} a_{jk}\, x_j x_k \;+\; \sum_{j<k<l} a_{jkl}\, x_j x_k x_l$$

| Coefficient | Meaning | Example |
|---|---|---|
| $a_j$ | food-insecure residents CRAS $j$ reaches | $a_{\text{SA026}} = 23.4$ k |
| $a_{jk}$ | residents reached by **both** $j$ and $k$ (overlap, subtracted once) | $a_{\text{SA054,SA013}} = 8.3$ k |
| $a_{jkl}$ | residents reached by all three | only 4 in the medium tier, none in the small tier |

So the small tier is **exactly a QUBO** with 10 variables. There are no constraints, so every bitstring is a valid plan. This is the form the quantum solvers will minimise, as $E(x) = -F(x)$.

The overlap term explains the medium-tier answer. SA054 (Copacabana) alone reaches 17.2 k food-insecure residents, but 8.3 k of them are also reached by SA013 (Rocinha). Once SA013 is open, SA054 adds only $17.2 - 8.3 = 9.0$ k < λ, so it is not worth opening.

### 1.5 Food insecurity per hexagon

The food-insecurity survey only gives the share of households in moderate or severe insecurity per Planning Area (AP). We spread it inside each AP according to income:

$$p_h = \sigma\!\left(\alpha_{AP} + \beta \ln \frac{\text{income}_h}{\text{food basket}}\right), \qquad \sigma(z) = \frac{1}{1+e^{-z}}, \qquad w_h = \text{population}_h \cdot p_h$$

- **$\beta = -1.28$**, fitted on the 5 APs. When income doubles, the odds of food insecurity are multiplied by $2^{-1.28} = 0.41$.
- **$\alpha_{AP}$** is solved so that the population-weighted mean of $p_h$ in each AP equals the survey **exactly**. The estimate adds variation inside each AP but never contradicts the survey.

### 1.6 Solvers

**Brute force.** Evaluates $F$ for every one of the $2^N$ plans: 1,024 in the small tier, 1,048,576 in the medium tier. It is exact by construction.

**Integer linear program (ILP).** Uses communities $c$, i.e. groups of hexagons with the same reachable set $S_c$ and total weight $W_c$:

$$\max \sum_c W_c\, y_c - \lambda \sum_j x_j \quad \text{s.t.} \quad y_c \le \sum_{j \in S_c} x_j,\;\; 0 \le y_c \le 1,\;\; x_j \in \{0,1\}$$

It is solved with CBC (via PuLP) and is exact. Since $W_c > 0$, the solver sets $y_c = 1$ whenever an open CRAS reaches $c$.

**Verification.** Both methods give the same objective and the same CRAS for all 51 values of λ from 0 to 25,000, in both tiers. At λ = 10,000 the ILP status is *Optimal*.

| Running time | Small | Medium |
|---|---|---|
| Brute force | < 1 ms | 0.37 s to enumerate all plans once, ~6 ms per λ |
| ILP | ~30 ms | ~30 ms |

## 2. How many CRAS?

![Exact curve, small tier](../figures/classical/small_curve.png)
![Exact curve, medium tier](../figures/classical/medium_curve.png)

**Left panel: the best possible plan for every number of CRAS $p$.** Each point is the best of all $\binom{N}{p}$ plans of that size, found by brute force. The curve rises fast and then flattens; each extra CRAS adds less than the previous one:

| p-th CRAS added | 1st | 2nd | 3rd | 4th | 5th | 6th |
|---|---|---|---|---|---|---|
| small: gain $g_p$ | 23.4 k | 17.2 k | **13.3 k** | 8.6 k | 7.9 k | 7.7 k |
| medium: gain $g_p$ | 23.4 k | 22.6 k | 19.4 k | **13.3 k** | 9.5 k | 8.6 k |

**Right panel: how many CRAS the optimum opens for each λ.** Because the gains decrease, the plan with $p$ CRAS is optimal exactly when

$$g_{p+1} \le \lambda \le g_p .$$

The gains cross λ = 10 k between the 3rd and 4th CRAS in the small tier, and between the 4th and 5th in the medium tier. **So the answer is 3 CRAS (small) and 4 CRAS (medium).** The same plans stay optimal for λ from 8.6 k to 13.3 k (small) and from 9.5 k to 13.3 k (medium), so the answer is not fragile.

These are also exactly the numbers of facilities the challenge suggests for each tier (p = 3 and p = 4). Here they come out of the optimisation instead of being imposed.

## 3. Which CRAS?

![Optimal plans for λ = 10 k](../figures/classical/lambda10k_plans.png)

**How to read the map:**
- Each colour is the area served **only** by that CRAS. The label is the number of food-insecure residents lost if that CRAS were closed.
- Light blue: already served by kitchens/restaurants. Light grey: not served.
- Hollow triangles: candidates not opened. Dashed lines: delivery from CEASA-RJ (star).
- There is **no black area** (served by two open CRAS): the optimal plans have no overlap between their CRAS.

### The opened CRAS

| CRAS | Name and address | AP | Food-insecure residents it adds | Residents newly served | Est. road km from CEASA-RJ* |
|---|---|---|---|---|---|
| **SA026** | CRAS Doutor Sobral Pinto, Rua Pernambuco 484, Engenho de Dentro | 3 | 23.4 k | 165 k | 12 |
| **SA013** | CRAS Rinaldo de Lamare, Av. Niemeyer 776, Rocinha | 2 | 22.6 k | 177 k | 28 |
| **SA003** | CRAS Ramos, Estrada de Itararé 222, Ramos | 3 | 19.4 k | 61 k | 11 |
| **SA054** | CRAS Sebastião Theodoro Filho, Rua Saint Roman 172, Copacabana | 2 | 17.2 k | 326 k | 31 |
| **SA149** | CRAS Professora Helenice Nunes Jacintho, R. Pres. Juscelino Kubitschek 5, Paciência | 5 | 13.3 k | 73 k | 45 |

\* Straight-line distance × 1.4. This is an assumption, since no road distances are supplied.

- Small-tier plan: SA026 + SA054 + SA149.
- Medium-tier plan: SA026 + SA013 + SA003 + SA149.

What the table shows:
- **SA026** is the best single CRAS in both tiers. It serves a large area of the North Zone with no kitchen within 30 min.
- **SA003** (Complexo do Alemão area) has the highest density of need: 32% of the people it adds are food-insecure.
- **SA054 (Copacabana) serves many residents (326 k) but few food-insecure ones (5%).** That is why it is dropped when SA013 becomes available: SA013 reaches the poorer areas around Rocinha, and shares 8.3 k of SA054's food-insecure residents (Rocinha, Leblon, Ipanema).
- **SA149 (Paciência, West Zone) is in both plans.** It is the only West-Zone CRAS that adds more than λ; SA043, SA146 and SA066 add 6.8–7.9 k each. It is also the farthest from CEASA-RJ (≈ 45 km).

### Why exactly these: the optimality check

![Marginal gains vs λ](../figures/classical/lambda10k_marginal.png)

For a plan to be optimal, no single change can improve it:
- **Closing an open CRAS $j$** changes $F$ by $\lambda - \text{gain}_j$. This must be $\le 0$, so every open CRAS must add at least λ. Blue bars: all are above the red line.
- **Opening a closed CRAS $k$** changes $F$ by $\text{gain}_k - \lambda$. This must be $\le 0$, so every candidate left out must add at most λ. Grey bars: all are below the line.

The chart shows that the plan passes this check. Brute force goes further and proves global optimality by checking every plan.

The closest decisions are in the medium tier:
- **SA027** (Botafogo) would add 9.5 k, just below λ. With λ < 9.45 k the optimum would open it as a 5th CRAS.
- **SA054** would add 9.0 k, after its overlap with SA013.

### Where the newly served people live

| Planning Area | Small plan | Medium plan |
|---|---|---|
| AP2 (South Zone) | 17.2 k | 22.4 k |
| AP3 (North Zone) | 23.4 k | **42.9 k** |
| AP4 (Barra/Jacarepaguá) | 0.0 k | 0.2 k |
| AP5 (West Zone) | 13.3 k | 13.3 k |
| **Total** | **53.9 k** | **78.7 k** |

The medium plan puts most of its effort in AP3, the Planning Area with the highest food-insecurity rate in the survey (22.4%). The chosen plans serve almost no one in AP4 and nobody in AP1.

## 4. What to take

| If the goal is… | Take | Why |
|---|---|---|
| The recommended plan for Rio | **Medium: SA026, SA013, SA003, SA149** | most food-insecure residents (78.7 k) for 4 CRAS; best targeting (16.5%) |
| A smaller plan (3 CRAS) | Small: SA026, SA054, SA149 | 53.9 k food-insecure; reaches more residents in total (564 k), but fewer of them are in need |
| The quantum benchmark | Small tier, λ = 10 k | 10 qubits, exact QUBO; target bitstring = {SA026, SA054, SA149}, $F^* = 23{,}924$ |
| A harder quantum benchmark | Medium tier, λ = 10 k | 20 qubits plus 4 three-body terms; target = {SA026, SA013, SA003, SA149}, $F^* = 38{,}709$ |

## 5. Limits of these results

- **Food insecurity per hexagon is an estimate.** β is fitted on 5 Planning Areas only. The survey reports households, and we apply it to people. A sensitivity check with β = −0.5 and −1.0 is pending.
- **λ is a policy choice.** The plans hold for λ between about 9.5 k and 13.3 k; outside that range the number of CRAS changes (Sec. 2).
- **Access is binary at 30 min.** A resident at 31 min counts as not served.
- **Travel times** for metro, VLT, SuperVia and ferry are approximate (challenge statement, Sec. 2.5).
- **The delivery route is not yet optimised.** The km in Sec. 3 are straight-line × 1.4 estimates. The next step is the TSP from CEASA-RJ through the opened CRAS.
