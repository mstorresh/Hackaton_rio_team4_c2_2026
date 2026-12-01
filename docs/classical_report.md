# Classical results report – which CRAS to open, and how many (λ = 10,000)

**Question.** Rio has 47 CRAS (social-assistance centres) that could also work as food-access facilities. Which ones should be opened, and how many, so that the largest number of **food-insecure residents** gain access to food within **30 minutes** by public transport? Facilities should not be wasted on areas that the existing community kitchens and popular restaurants already serve.

**Answer.** Exact, and verified by two independent methods:

| | Small tier (10 candidates) | **Medium tier (20 candidates)** |
|---|---|---|
| Number of CRAS to open | **3** | **4** |
| Which CRAS | SA026, SA054, SA149 | SA026, SA013, SA003, SA149 |
| Food-insecure residents who gain access | 53.9 k (58% of those reachable) | **78.7 k** (58% of those reachable) |
| All residents who gain access | 564 k | 477 k |
| Share of the new users who are food-insecure | 9.6% | **16.5%** |
| City population within 30 min of a food facility (today 63.7%) | 72.8% | 71.4% |
| Objective value $F^*$ | 23,924 | 38,709 |
| Same plan stays optimal for λ between | 8.6 k and 13.3 k | 9.5 k and 13.3 k |

**Recommendation.** Take the medium-tier plan: **SA026** (Engenho de Dentro), **SA013** (Rocinha), **SA003** (Ramos) and **SA149** (Paciência).
- With one CRAS more than the small-tier plan, it reaches 46% more food-insecure residents.
- It also targets them better: one in six of its new users is food-insecure, against one in ten.

Code: [`src/classical/`](../src/classical/). To reproduce: `python -m src.classical.run`, then `python -m src.classical.report 10000`. Tables: `results/classical/`. Figures: `figures/classical/`.

**Contents**
1. [The idea in plain words](#1-the-idea-in-plain-words)
2. [Data used](#2-data-used)
3. [Notation](#3-notation)
4. [Step 1 – Who is already served](#4-step-1--who-is-already-served)
5. [Step 2 – Who each CRAS can serve](#5-step-2--who-each-cras-can-serve)
6. [Step 3 – The weights: food-insecure residents per hexagon](#6-step-3--the-weights-food-insecure-residents-per-hexagon)
7. [Step 4 – The objective function](#7-step-4--the-objective-function)
8. [Step 5 – Grouping hexagons into communities](#8-step-5--grouping-hexagons-into-communities)
9. [Step 6 – The objective as a polynomial](#9-step-6--the-objective-as-a-polynomial)
10. [Worked example](#10-worked-example)
11. [The two solvers](#11-the-two-solvers)
12. [How many CRAS](#12-how-many-cras)
13. [Which CRAS](#13-which-cras)
14. [What to take](#14-what-to-take)
15. [Limits](#15-limits)
16. [Link with the quantum part](#16-link-with-the-quantum-part)

---

## 1. The idea in plain words

1. **Split the city into small cells.** We use the 6,167 populated H3 hexagons (about 0.1 km² each) of the challenge data. They are the only unit where population, income **and** travel times are all available.
2. **Remove the people who are already served.** If a hexagon reaches an existing community kitchen or popular restaurant within 30 minutes, a new CRAS adds nothing there. This is how the existing facilities enter the model: a CRAS next to a kitchen is worth nothing, so it is never opened.
3. **Count food-insecure people, not just people.** Each remaining hexagon gets a **weight**: its estimated number of residents in moderate or severe food insecurity.
4. **A CRAS serves a hexagon if the trip takes at most 30 minutes** (walking + public transport).
5. **Each opened CRAS has a cost λ**, measured in people. A CRAS is worth opening only if it brings at least λ new food-insecure residents. The number of CRAS is not fixed in advance; it comes out of the optimisation.
6. **Never count a person twice.** If two open CRAS reach the same hexagon, its residents count once.
7. **Find the best plan** with two exact methods (brute force and integer linear programming), and check that they agree.

## 2. Data used

| File | What we take from it |
|---|---|
| `hexagons.csv` | for each of the 6,167 hexagons: population 2022, per-capita income proxy, Planning Area, coordinates |
| `travel_times_bus_rail.csv` | minutes from each hexagon to each of the 105 facilities (walk + bus/BRT + rail/metro/ferry); blank = more than 60 min |
| `public_facilities.csv` | the 53 community kitchens and 5 popular restaurants already open; the CRAS candidates; names and addresses |
| `tiers.json` | the candidate CRAS of the small (10) and medium (20) tiers |
| `food_insecurity_by_planning_area.csv` | share of households in moderate and severe food insecurity in each of the 5 Planning Areas (survey) |
| `prices.csv` | DIEESE basic food basket: R$ 723.75 per adult per month |
| `depot.csv` | CEASA-RJ location, used only for the delivery distances in Sec. 13 |

The **tiers** are the two starting instances that the challenge suggests, so that the problem fits a quantum simulator and teams can compare results. The small tier has 10 candidate CRAS. The medium tier has those 10 plus 10 more.

## 3. Notation

| Symbol | Meaning | Value / range |
|---|---|---|
| $h$ | a hexagon (demand unit) | 6,167 in the city |
| $j$ | a candidate CRAS | $N = 10$ (small) or $20$ (medium) |
| $x_j \in \{0,1\}$ | **decision variable**: 1 if CRAS $j$ is opened | |
| $x = (x_1,\dots,x_N)$ | a plan: one choice per CRAS | $2^N$ possible plans |
| $t_{hj}$ | travel time from hexagon $h$ to facility $j$ (minutes) | blank = > 60 min |
| $T$ | access threshold | 30 min |
| $\mathcal{E}$ | existing food facilities | 53 kitchens + 5 restaurants |
| $s_h \in \{0,1\}$ | 1 if $h$ is already served by an existing facility | |
| $A_h$ | candidate CRAS that $h$ reaches within $T$ | a subset of the $N$ candidates |
| $P_h$ | population of $h$ | |
| $I_h$ | per-capita income of $h$ (R$/month) | |
| $B$ | basic food basket | R$ 723.75 |
| $p_h$ | estimated share of residents of $h$ in moderate/severe food insecurity | 0 to 1 |
| $w_h = P_h\, p_h$ | **weight** of $h$: estimated food-insecure residents | |
| $\beta, \alpha_{AP}$ | parameters of the food-insecurity model | $\beta = -1.28$ |
| $\lambda$ | cost of opening one CRAS, in food-insecure residents | **10,000** |
| $y_h(x)$ | 1 if $h$ is served by plan $x$ | |
| $V(x)$ | food-insecure residents newly served by plan $x$ | |
| $F(x) = V(x) - \lambda \sum_j x_j$ | **objective** to maximise | |
| $c$, $S_c$, $W_c$ | community, its set of reachable CRAS, its total weight | Sec. 8 |
| $a_j$, $a_{jk}$, $a_{jkl}$ | coefficients of the polynomial form | Sec. 9 |

## 4. Step 1 – Who is already served

A hexagon is already served if at least one existing kitchen or restaurant is within $T$ minutes:

$$s_h = \begin{cases} 1 & \text{if } \min_{e \in \mathcal{E}} t_{he} \le T \\ 0 & \text{otherwise} \end{cases}$$

Blank travel times (not reachable within 60 min) count as no access.

| | Hexagons | Residents | Estimated food-insecure |
|---|---|---|---|
| Whole city | 6,167 | 6.21 M | 956 k |
| Already served ($s_h = 1$) | 3,191 | 3.96 M (63.7%) | 660 k |
| **Not yet served** ($s_h = 0$) | 2,976 | 2.26 M | **295 k** |

Only the not-yet-served hexagons can gain from a new CRAS. Everything below uses only them.

## 5. Step 2 – Who each CRAS can serve

For each not-yet-served hexagon, $A_h$ is the set of candidate CRAS it reaches within $T$:

$$A_h = \{\, j : t_{hj} \le T \,\} \qquad (\text{only for } s_h = 0)$$

| | Small tier | Medium tier |
|---|---|---|
| Not-yet-served hexagons reaching at least one candidate | 651 | 799 |
| Their residents | 912 k | 1,096 k |
| **Their food-insecure residents** (the most any plan can reach) | **92.8 k** | **134.6 k** |

The rest of the not-yet-served food-insecure residents (295 k − 92.8 k = 203 k in the small tier, 295 k − 134.6 k = 161 k in the medium tier) cannot be reached by any candidate of the tier within 30 min. Choosing different CRAS cannot help them; only other sites could.

**Why 30 minutes?** The EDA coverage curves (`docs/eda_analysis.md`, Fig. 08) show that the gap between "existing facilities" and "all CRAS opened" is largest between 20 and 35 minutes. 30 minutes is also easy to communicate.

## 6. Step 3 – The weights: food-insecure residents per hexagon

**The problem.** The food-insecurity survey only gives one number per Planning Area (AP): the share of households in moderate or severe food insecurity. Every hexagon of an AP would get the same value, even though income varies a lot inside each AP.

**The solution.** Spread each AP's rate across its hexagons according to income, keeping the AP average exactly as in the survey:

$$p_h = \sigma\!\Big(\alpha_{AP(h)} + \beta \,\ln\frac{I_h}{B}\Big), \qquad \sigma(z) = \frac{1}{1+e^{-z}}$$

$$\boxed{\,w_h = P_h \cdot p_h\,} \quad = \text{estimated number of food-insecure residents of hexagon } h$$

**How each part works:**
- $\ln(I_h / B)$ compares income with the food basket. It is 0 when income equals the basket, negative below it and positive above it.
- $\sigma$ turns any number into a share between 0 and 1. This is a logistic model, the standard choice for a probability.
- **$\beta$, the income effect, is the same for the whole city.** We fit one model with a single intercept $\alpha$ and slope $\beta$ to the 5 AP rates by least squares, where the model's AP rate is the population-weighted mean of $p_h$. The result is **$\beta = -1.28$**. When income doubles, the odds of food insecurity are multiplied by $e^{-1.28 \ln 2} = 2^{-1.28} = 0.41$.
- **$\alpha_{AP}$, one per Planning Area, is chosen so that the model reproduces the survey exactly:**
  $$\frac{\sum_{h \in AP} P_h\, p_h}{\sum_{h \in AP} P_h} = \text{survey rate of the AP}$$
  It is solved numerically for each AP (root finding).
- Missing incomes (132 hexagons) are replaced by the median of their AP.

| Planning Area | Survey: moderate + severe | $\alpha_{AP}$ | Residents | Estimated food-insecure |
|---|---|---|---|---|
| AP1 Centre | 18.1% | −1.175 | 286 k | 51.8 k |
| AP2 South Zone | 8.0% | −1.020 | 883 k | 70.6 k |
| AP3 North Zone | 22.4% | −0.946 | 2,093 k | 468.9 k |
| AP4 Barra/Jacarepaguá | 5.8% | −2.069 | 1,107 k | 64.2 k |
| AP5 West Zone | 16.3% | −1.561 | 1,841 k | 300.1 k |

The last column equals residents × survey rate, as the calibration requires.

**Example: three hexagons in AP3 that SA026 can reach** ($\alpha_{AP3} = -0.946$, $\beta = -1.281$, $B = 723.75$):

| Hexagon | Residents $P_h$ | Income $I_h$ (R$) | $\ln(I_h/B)$ | $z = \alpha + \beta \ln(I_h/B)$ | $p_h = \sigma(z)$ | **Weight** $w_h = P_h p_h$ |
|---|---|---|---|---|---|---|
| 89a8a06028fffff (poor) | 1,216 | 365 | −0.685 | −0.069 | 48.3% | **587** |
| 89a8a06032fffff (middle) | 272 | 1,468 | 0.707 | −1.852 | 13.6% | **37** |
| 89a8a060233ffff (richer) | 3,551 | 3,429 | 1.556 | −2.940 | 5.0% | **178** |

All three are in AP3, so the survey alone would give each of them 22.4%. With the model, the poor hexagon gets 48%, almost ten times the richer one, and its 1,216 residents count for more (587) than the richer hexagon's 3,551 residents (178).

**Why this weight and not another?** The weight decides which CRAS win. Best 3 CRAS of the small tier, by brute force, for four possible weights:

| Weight $w_h$ | Best 3 CRAS | What it favours |
|---|---|---|
| Population $P_h$ | SA054, SA008, SA026 | dense areas, rich or poor (Copacabana first) |
| Residents below the food basket | SA149, SA066, SA008 | the poorest hexagons only; ignores the survey |
| Population × AP survey rate (no income) | SA043, SA054, SA026 | treats a whole AP as uniform |
| **Population × estimated insecurity (ours)** | **SA149, SA054, SA026** | uses both the survey (AP level) and income (hexagon level) |

We use the last one because it is the only one that agrees with the official survey and also tells poor and rich neighbourhoods apart.

## 7. Step 4 – The objective function

**Coverage.** A not-yet-served hexagon $h$ becomes served if **at least one** of its reachable CRAS is open:

$$y_h(x) = 1 - \prod_{j \in A_h} (1 - x_j)$$

The product is 1 only if every $x_j$ in $A_h$ is 0 (all closed). So $y_h = 0$ if all of them are closed, and $y_h = 1$ as soon as one is open. Because a hexagon counts at most once, people reached by two CRAS are never double-counted.

**People served by a plan:**

$$V(x) = \sum_{h:\, s_h = 0} w_h \; y_h(x)$$

**Objective (formulation C):**

$$\boxed{\;\max_{x \in \{0,1\}^N} \; F(x) = V(x) \;-\; \lambda \sum_{j=1}^{N} x_j\;}$$

**Why a cost λ per CRAS, instead of fixing the number p of CRAS?**
- The question is "how many and which". With λ, the number of CRAS is an output of the optimisation, not an input.
- λ has a clear meaning: **a CRAS is opened only if it brings at least λ food-insecure residents that nothing else serves.** With λ = 10,000, a CRAS must add at least 10,000.
- There are no constraints: every one of the $2^N$ plans is valid. This also makes the problem easy to hand to the quantum solvers later (Sec. 16).

## 8. Step 5 – Grouping hexagons into communities

Hexagons with the same reachable set $A_h$ always behave the same way: a plan serves all of them or none. We group them into **communities** $c$, each with:
- $S_c$: the reachable set shared by its hexagons;
- $W_c = \sum_{h \in c} w_h$: its total weight.

This changes nothing in the result; it only makes the sums shorter:

$$V(x) = \sum_c W_c \Big[1 - \prod_{j \in S_c}(1 - x_j)\Big]$$

There are 17 communities in the small tier (651 hexagons) and 36 in the medium tier (799 hexagons). All 17 of the small tier:

| Community: CRAS that reach it $S_c$ | Weight $W_c$ (food-insecure) | Residents |
|---|---|---|
| {SA026} | 21,189 | 155,630 |
| {SA054} | 9,875 | 102,989 |
| {SA149} | 8,966 | 49,816 |
| {SA008} | 8,552 | 103,043 |
| {SA146} | 7,718 | 45,178 |
| {SA054, SA027} | 7,366 | 222,618 |
| {SA043} | 7,077 | 72,044 |
| {SA066} | 6,236 | 33,793 |
| {SA015} | 4,331 | 26,948 |
| {SA027} | 2,630 | 47,930 |
| {SA149, SA066} | 2,261 | 13,336 |
| {SA026, SA056} | 2,239 | 9,634 |
| {SA146, SA149} | 2,028 | 9,966 |
| {SA056} | 1,463 | 8,766 |
| {SA043, SA066} | 583 | 7,469 |
| {SA043, SA015} | 239 | 2,075 |
| {SA008, SA056} | 50 | 1,312 |
| **Total** | **92,804** | **912,546** |

No community is reached by three or more candidates in the small tier. The medium tier has 4 such communities.

## 9. Step 6 – The objective as a polynomial

Expanding each product $1 - \prod(1 - x_j)$ (inclusion–exclusion) and adding over communities gives:

$$F(x) = \sum_j (a_j - \lambda)\, x_j \;-\; \sum_{j<k} a_{jk}\, x_j x_k \;+\; \sum_{j<k<l} a_{jkl}\, x_j x_k x_l$$

with

$$a_j = \sum_{c:\, j \in S_c} W_c, \qquad a_{jk} = \sum_{c:\, \{j,k\} \subseteq S_c} W_c, \qquad a_{jkl} = \sum_{c:\, \{j,k,l\} \subseteq S_c} W_c .$$

- $a_j$: food-insecure residents CRAS $j$ reaches on its own.
- $a_{jk}$: residents that **both** $j$ and $k$ reach. This is the overlap; it is subtracted so they count once.
- $a_{jkl}$: residents reached by all three. It is added back, because subtracting the three pairs removed them once too often.

**Small tier, λ = 10,000.** All coefficients, taken from the table in Sec. 8:

| CRAS $j$ | $a_j$ | $a_j - \lambda$ |
|---|---|---|
| SA026 | 23,428 | **+13,428** |
| SA054 | 17,241 | **+7,241** |
| SA149 | 13,255 | **+3,255** |
| SA027 | 9,996 | −4 |
| SA146 | 9,746 | −254 |
| SA066 | 9,081 | −919 |
| SA008 | 8,602 | −1,398 |
| SA043 | 7,899 | −2,101 |
| SA015 | 4,571 | −5,429 |
| SA056 | 3,753 | −6,247 |

| Pair $(j,k)$ | Overlap $a_{jk}$ |
|---|---|
| SA054 – SA027 | 7,366 |
| SA149 – SA066 | 2,261 |
| SA026 – SA056 | 2,239 |
| SA146 – SA149 | 2,028 |
| SA043 – SA066 | 583 |
| SA043 – SA015 | 239 |
| SA008 – SA056 | 50 |

All other pairs have no overlap, and there are no triples. How to read these:
- **Only three CRAS have $a_j > \lambda$:** SA026, SA054 and SA149. They are worth opening even on their own.
- **SA027 is a borderline case.** It would be worth −4 alone, and once SA054 is open it loses another 7,366 to their overlap.

## 10. Worked example

Small tier, λ = 10,000. We compute $F$ for four plans, first with communities (Sec. 8) and then with the polynomial (Sec. 9). Both give the same number.

**Plan A = {SA026, SA054, SA149}: the optimum.** The communities it serves, i.e. those whose $S_c$ contains an open CRAS:

| Community | Served by | $W_c$ |
|---|---|---|
| {SA026} | SA026 | 21,189 |
| {SA026, SA056} | SA026 | 2,239 |
| {SA054} | SA054 | 9,875 |
| {SA054, SA027} | SA054 | 7,366 |
| {SA149} | SA149 | 8,966 |
| {SA149, SA066} | SA149 | 2,261 |
| {SA146, SA149} | SA149 | 2,028 |
| | **$V(x)$** | **53,924** |

$$F(A) = 53{,}924 - 3 \times 10{,}000 = \mathbf{23{,}924}$$

Check with the polynomial. The three open CRAS have no overlap between them, so:

$$F(A) = (23{,}428 - 10{,}000) + (17{,}241 - 10{,}000) + (13{,}255 - 10{,}000) - 0 = 13{,}428 + 7{,}241 + 3{,}255 = 23{,}924 \;\checkmark$$

**The other three plans:**

| Plan | $V(x)$ | Cost $\lambda \cdot n$ | $F(x)$ | Why it is worse than A |
|---|---|---|---|---|
| **A: SA026, SA054, SA149** | **53,924** | 30,000 | **23,924** | – optimal |
| B: SA026, SA054 | 40,669 | 20,000 | 20,669 | drops SA149, which brings 13,255 > λ |
| C: SA026, SA054, SA027 | 43,299 | 30,000 | 13,299 | SA027 overlaps SA054: $9{,}996 - 7{,}366 = 2{,}630$ new only |
| D: SA026, SA054, SA149, SA008 | 62,526 | 40,000 | 22,526 | SA008 adds 8,602 < λ = 10,000 |

Plan C with the polynomial:

$$F(C) = 13{,}428 + 7{,}241 + (-4) - 7{,}366 = 13{,}299$$

The overlap term is what makes C bad: SA054 and SA027 serve almost the same people.

Plan D shows the role of λ. Adding SA008 serves 8,602 more people, but costs 10,000, so $F$ drops by 1,398.

The solvers do exactly this calculation for **every** plan.

## 11. The two solvers

### Brute force

1. Number the CRAS $0, \dots, N-1$. Every plan is an integer from $0$ to $2^N - 1$ whose binary digits are $x_0, \dots, x_{N-1}$.
2. For every plan, compute $V(x) = \sum_c W_c \cdot [\,\text{plan and } S_c \text{ share an open CRAS}\,]$. This is one bitwise AND per community.
3. Compute $F(x) = V(x) - \lambda \cdot (\text{number of 1s})$ and keep the largest.

There are $2^{10} = 1{,}024$ plans in the small tier and $2^{20} = 1{,}048{,}576$ in the medium tier. Because every plan is checked, the result is the **global optimum** by construction. $V$ is computed once, and any λ then costs only a subtraction.

### Integer linear program (ILP)

The product in $y_h$ is not linear. The ILP replaces it with a variable $y_c \in [0,1]$ per community and a linear constraint:

$$\begin{aligned}
\max \quad & \sum_c W_c\, y_c - \lambda \sum_j x_j \\
\text{s.t.} \quad & y_c \le \sum_{j \in S_c} x_j && \text{for every community } c \\
& 0 \le y_c \le 1, \quad x_j \in \{0,1\}
\end{aligned}$$

**Why it is the same problem:**
- If no CRAS of $S_c$ is open, the right-hand side is 0, which forces $y_c = 0$.
- If at least one is open, $y_c$ may be 1, and since $W_c > 0$ the maximisation sets it to 1.

So $y_c$ equals the coverage indicator at the optimum. It is solved with the open-source CBC solver (through PuLP, version < 4), which proves optimality (status *Optimal*). Unlike brute force, the ILP does not need to list all plans, so it also works for all 47 CRAS, where brute force would need $2^{47} \approx 1.4 \times 10^{14}$ plans.

### Verification and running time

**Both methods return the same objective and the same CRAS for all 51 values of λ from 0 to 25,000, in both tiers.**

| | Small tier | Medium tier |
|---|---|---|
| Brute force | < 1 ms | 0.37 s to evaluate all plans once, then ~6 ms per λ |
| ILP | ~30 ms per λ | ~30 ms per λ |

## 12. How many CRAS

![Exact curve, small tier](../figures/classical/small_curve.png)
![Exact curve, medium tier](../figures/classical/medium_curve.png)

**Left panel.** $V_p^*$, the best $V(x)$ among all plans with exactly $p$ CRAS (brute force), for $p = 0, \dots, N$.

**Right panel.** The number of CRAS the optimum of $F$ opens, for each λ.

**The rule that links them.** Write $g_p = V_p^* - V_{p-1}^*$ for the gain of the $p$-th CRAS along the curve. The best plan with $p$ CRAS has value $V_p^* - \lambda p$. Moving from $p$ to $p+1$ CRAS is worth it when $g_{p+1} > \lambda$. In both tiers the gains decrease, so the optimum opens $p$ CRAS exactly when

$$g_{p+1} \;\le\; \lambda \;\le\; g_p .$$

| p | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|
| Small: $g_p$ | 23.4 k | 17.2 k | **13.3 k** | 8.6 k | 7.9 k | 7.7 k |
| Medium: $g_p$ | 23.4 k | 22.6 k | 19.4 k | **13.3 k** | 9.5 k | 8.6 k |

With λ = 10 k:
- small tier: $g_4 = 8.6\text{ k} \le 10\text{ k} \le g_3 = 13.3\text{ k}$, so **3 CRAS**;
- medium tier: $g_5 = 9.5\text{ k} \le 10\text{ k} \le g_4 = 13.3\text{ k}$, so **4 CRAS**.

**Why λ = 10,000?**
- It is a round, explainable bar: a new facility must bring at least ten thousand food-insecure people that nothing else serves.
- It sits well inside the stable ranges (8.6–13.3 k and 9.5–13.3 k), so a small change in λ does not change the answer.
- The resulting numbers, 3 and 4, are the ones the challenge suggests for each tier. Here they come out of the optimisation instead of being imposed.

## 13. Which CRAS

![Optimal plans for λ = 10 k](../figures/classical/lambda10k_plans.png)

**How to read the map:**
- Each colour is the area served only by that CRAS; its label is the number of food-insecure residents lost if that CRAS were closed.
- Light blue: already served by kitchens and restaurants. Light grey: not served.
- Hollow triangles: candidates not opened. Dashed lines: delivery from CEASA-RJ (star).
- There is no black area (served by two open CRAS): the optimal plans have no overlap between their own CRAS.

| CRAS | Name and address | AP | Food-insecure residents it adds | Residents newly served | Share food-insecure | Est. road km from CEASA-RJ* |
|---|---|---|---|---|---|---|
| **SA026** | CRAS Doutor Sobral Pinto, Rua Pernambuco 484, Engenho de Dentro | 3 | 23.4 k | 165 k | 14% | 12 |
| **SA013** | CRAS Rinaldo de Lamare, Av. Niemeyer 776, Rocinha | 2 | 22.6 k | 177 k | 13% | 28 |
| **SA003** | CRAS Ramos, Estrada de Itararé 222, Ramos | 3 | 19.4 k | 61 k | **32%** | 11 |
| **SA054** | CRAS Sebastião Theodoro Filho, Rua Saint Roman 172, Copacabana | 2 | 17.2 k | 326 k | 5% | 31 |
| **SA149** | CRAS Professora Helenice Nunes Jacintho, R. Pres. Juscelino Kubitschek 5, Paciência | 5 | 13.3 k | 73 k | 18% | 45 |

\* Straight-line distance × 1.4 (assumption; the data has no road distances). The route itself is not optimised yet.

- Small-tier plan: SA026 + SA054 + SA149.
- Medium-tier plan: SA026 + SA013 + SA003 + SA149.

What the table shows:
- **SA026** is the best single CRAS in both tiers. It serves a large area of the North Zone that has no kitchen within 30 min.
- **SA003** (Ramos, next to Complexo do Alemão) has the highest density of need: 32% of the people it adds are food-insecure.
- **SA054 (Copacabana) serves many residents (326 k), but only 5% are food-insecure.** It is dropped in the medium tier because SA013 shares 8.3 k of its food-insecure residents (Rocinha, Leblon, Ipanema). Once SA013 is open, SA054 would add only $17.2 - 8.3 = 9.0$ k < λ.
- **SA149 (Paciência, West Zone) is in both plans.** It is the only West-Zone CRAS that adds more than λ (SA043, SA146 and SA066 add 6.8–7.9 k each). It is also the farthest from CEASA-RJ.

### Why exactly these: the optimality check

![Marginal gains vs λ](../figures/classical/lambda10k_marginal.png)

In the optimal plan $x^*$, no single change can increase $F$:
- **Closing** an open CRAS $j$ changes $F$ by $\lambda - \text{gain}_j$, so every open CRAS must have $\text{gain}_j \ge \lambda$. These are the blue bars, all to the right of the red line.
- **Opening** a closed CRAS $k$ changes $F$ by $\text{gain}_k - \lambda$, so every closed CRAS must have $\text{gain}_k \le \lambda$. These are the grey bars, all to the left of the line.

This test only looks at single changes. Brute force goes further and proves that no plan at all is better.

The closest calls are in the medium tier:
- **SA027** (Botafogo) would add 9.45 k. With λ < 9.45 k it would become the 5th CRAS.
- **SA054** would add 9.0 k, after its overlap with SA013.

### Where the newly served people live

| Planning Area | Small plan | Medium plan |
|---|---|---|
| AP2 South Zone | 17.2 k | 22.4 k |
| AP3 North Zone | 23.4 k | **42.9 k** |
| AP4 Barra/Jacarepaguá | 0.0 k | 0.2 k |
| AP5 West Zone | 13.3 k | 13.3 k |
| **Total** | **53.9 k** | **78.7 k** |

The medium plan puts most of its effort in AP3, the Planning Area with the highest food-insecurity rate in the survey (22.4%). The chosen plans serve almost no one in AP4 and nobody in AP1.

## 14. What to take

| If the goal is… | Take | Why |
|---|---|---|
| **The recommended plan for Rio** | **Medium: SA026, SA013, SA003, SA149** | most food-insecure residents (78.7 k) with 4 CRAS; best targeting (16.5%) |
| A smaller plan (3 CRAS) | Small: SA026, SA054, SA149 | 53.9 k food-insecure; more residents in total (564 k), but fewer of them in need |
| A plan with more CRAS | lower λ (see the curves in Sec. 12) | e.g. λ = 5 k opens 7 (small) or 9 (medium) CRAS and reaches about 90% of the reachable food-insecure residents |

## 15. Limits

- **The weights are estimates.** Food insecurity per hexagon comes from a model with only 5 data points (the APs). The survey reports households, and we apply it to residents. A sensitivity check with β = −0.5 and −1.0 is pending.
- **Income is a proxy:** household-head income turned into a per-capita value (challenge statement, Sec. 2.5).
- **λ is a policy choice.** The plans hold for λ between about 9.5 k and 13.3 k; outside that range the number of CRAS changes.
- **Access is binary.** A resident at 31 minutes counts as not served.
- **Travel times for metro, VLT, SuperVia and ferry are approximate;** the bus and BRT timetables are real.
- **The delivery route is solved exactly** for these plans (`python -m src.classical.tsp`, Held–Karp on 1.35 × straight-line km): 136 km (small) and 132 km (medium), as straight-line estimates of road length.
- **Many food-insecure residents who are not yet served cannot be reached by any candidate:** 203 k in the small tier, 161 k in the medium tier. Helping them needs other sites.

## 16. Link with the quantum part

**Since 2026-11-30 the shared pipeline uses this report's food-insecurity estimate as its default weights** (`cutoff30_income`, `docs/qubo_design.md` decision 6). Its hexagon weights are identical to the ones in Sec. 6. The coverage rule is identical too: within 30 min, not already served. So for a fixed number of CRAS both models are the same problem. The pipeline fixes p (3 small, 4 medium); this report chooses p through λ, and λ = 10,000 opens exactly 3 and 4. The optima agree: SA149 + SA054 + SA026 = 53,924 (small) and SA149 + SA026 + SA013 + SA003 = 78,709 (medium). The quantum solvers score against these same values with `true_objective()`, so the classical and quantum results answer one question.

What remains specific to this report is the cost λ per CRAS: it answers *how many* CRAS to open (Sec. 12). The QUBO with fixed p answers *which* ones.

## 17. Robustness of the chosen sites (shared pipeline, five variants)

Each variant's exact optimum is scored under every variant: ratio = F_b(S\*_a) / F_b(S\*_b). People are always counted with this report's estimate. Run `python -m src.classical.robustness`; results are in `results/classical/robustness.csv` and the maps in `figures/route/robustness_<tier>.png`.

| Tier | Optimum under | Sites | Food-insecure newly ≤ 30 min | … and below the food basket | Residents | Route | Worst ratio |
|---|---|---|---|---|---|---|---|
| small | **default**: income-adjusted (cutoff30_income) | SA149 SA054 SA026 | **53.9 k** | **16.9 k** | 564 k | 136 km | 0.91 |
| small | same, decaying access (decay20_income) | SA149 SA054 SA026 | 53.9 k | 16.9 k | 564 k | 136 km | 0.91 |
| small | even share per Planning Area (cutoff30_insecure) | SA043 SA054 SA026 | 48.6 k | 9.8 k | 572 k | 115 km | 0.89 |
| small | × affordability × food env. (cutoff30_plan) | SA149 SA043 SA026 | 44.6 k | 12.6 k | 320 k | 102 km | 0.54 |
| small | every resident (cutoff30_pop) | SA054 SA008 SA026 | 49.3 k | 13.3 k | 595 k | 68 km | 0.79 |
| medium | **default**: income-adjusted (cutoff30_income) | SA149 SA026 SA013 SA003 | **78.7 k** | **42.4 k** | 477 k | 132 km | 0.69 |
| medium | same, decaying access (decay20_income) | SA149 SA026 SA013 SA003 | 78.7 k | 42.4 k | 477 k | 132 km | 0.69 |
| medium | even share per Planning Area (cutoff30_insecure) | SA043 SA054 SA026 SA003 | 68.0 k | 24.8 k | 634 k | 119 km | 0.85 |
| medium | × affordability × food env. (cutoff30_plan) | SA149 SA043 SA026 SA003 | 64.0 k | 27.7 k | 381 k | 109 km | 0.55 |
| medium | every resident (cutoff30_pop) | SA008 SA027 SA026 SA013 | 64.1 k | 25.2 k | 690 k | 70 km | 0.70 |

- **The default reaches the most food-insecure residents and the most of the poorest** in both tiers.
- **Robust to the access function:** decaying access picks exactly the same sites.
- **Sensitive to the weights in the medium tier:** under resident weights it keeps 69 % of that optimum, because counting everyone favours the dense North (SA008, SA027) over the poor West Zone (SA149). That is a different target, not a weakness of the plan.
- **SA026 is chosen in every variant** of both tiers.
