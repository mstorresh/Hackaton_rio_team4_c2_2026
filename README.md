# Rio Quantum Hack 2026 – Team 4, Challenge 2

**Quantum-based territorial planning for food-security infrastructure in Rio de Janeiro.**

Where should new food-access facilities be opened among the city's social-assistance centres (CRAS), and how should food reach them from the CEASA-RJ wholesale market, so that the people most exposed to food insecurity can reach healthy food? The full statement is in [docs/hackathon_challenges.pdf](docs/hackathon_challenges.pdf) (Challenge 2).

## Documentation map

Every document in the repository, in suggested reading order.

**1. The problem and the data**

| Document | What you find there |
|---|---|
| [docs/hackathon_challenges.pdf](docs/hackathon_challenges.pdf) | the official statement (Challenge 2, Sec. 2): data files, tiers, what is left to the teams |
| [data/read-data.md](data/read-data.md) | how to get the challenge data; it is not versioned |
| [docs/eda_analysis.md](docs/eda_analysis.md) | exploratory analysis with every figure explained: population, income, food insecurity, food outlets, facilities, travel times, candidates |
| [docs/network_design.md](docs/network_design.md) | the territory as a network (depot, CRAS, kitchens, hexagons; access and delivery links), maps, and coverage as CRAS are added one by one |

**2. The model**

| Document | What you find there |
|---|---|
| [Approach Plan](<Rio Quantum Hack 2026 — Challenge 2 Approach Plan.md>) | **source of truth for modelling choices:** demand weights, gain matrix, QUBO, route, quantum workflow, baselines, impact framing, team split |
| [docs/qubo_design.md](docs/qubo_design.md) | the shared model in detail: objective, true objective for scoring, cost function, solver interface (`results/network/`), decisions, reference optima |
| [docs/methods_overview.md](docs/methods_overview.md) | **diagram from the CSV columns to the model**, and **a table comparing every strategy we tried** (classical and quantum; sites, route, trade-off) |
| [docs/limitations.md](docs/limitations.md) | **every limitation and assumption in one place:** data (challenge Sec. 2.5), modelling choices (weights, food deserts and swamps, distances, fleet), and the limits of the quantum evidence |

**3. Classical solution**

| Document | What you find there |
|---|---|
| [docs/classical_report.md](docs/classical_report.md) | **full classical report:** the idea, notation, weights with a worked example, all the maths, brute force and ILP step by step, how many and which CRAS (λ = 10,000), robustness |
| [docs/classical.md](docs/classical.md) | short summary of the classical method and results |
| [src/classical/README.md](src/classical/README.md) | the classical code (instance, brute force, ILP, TSP route, robustness, maps) and how to run it |

**4. Quantum solution**

| Document | What you find there |
|---|---|
| [src/quantum/README.md](src/quantum/README.md) | QAOA (penalty and XY mixer), route QAOA, BF-DCQO: method, results, comparison with the classical methods, how to run; every method in Qiskit and in Ket |
| [docs/qiskit_vs_ket.md](docs/qiskit_vs_ket.md) | **Qiskit vs Ket:** same states and same answers, gate counts and run time of the two versions |
| [docs/papers/README.md](docs/papers/README.md) | literature: DCQO / BF-DCQO, QAOA and constraints, QUBO and location science, classical baselines |

**5. Working on the repository**

| Document | What you find there |
|---|---|
| [CLAUDE.md](CLAUDE.md) | team rules for parallel work: who owns which folder, code conventions, how to score results, git |
| [scripts/reproduce.sh](scripts/reproduce.sh), [tests/](tests/) | one-command reproduction (`quick`, `results`, `full`) and the test suite |

Outputs: figures in [`figures/`](figures/) (`eda/`, `network/`, `classical/`, `route/`, `quantum/`) and tables in [`results/`](results/) (`network/`, `classical/`, `quantum/`, `ibm/`).

## Status

- [x] Exploratory data analysis ([docs/eda_analysis.md](docs/eda_analysis.md), `src/exploration/eda.py`)
- [x] Literature review on QUBO, QAOA, DCQO and classical location models ([docs/papers/README.md](docs/papers/README.md))
- [x] Territory as a network: nodes and links ([docs/network_design.md](docs/network_design.md), `src/exploration/network.py`)
- [x] Approach plan ([Rio Quantum Hack 2026 — Challenge 2 Approach Plan.md](<Rio Quantum Hack 2026 — Challenge 2 Approach Plan.md>))
- [x] QUBO formulation: weights, gain matrix, QUBO/HUBO builder, scaling instances, Ket/Qiskit operators ([docs/qubo_design.md](docs/qubo_design.md), `src/model/`)
- [x] Classical formulation: coverage of food-insecure residents minus a cost λ per CRAS ([docs/classical.md](docs/classical.md))
- [x] Classical solvers: brute force and ILP, exact ([docs/classical_report.md](docs/classical_report.md), [docs/classical.md](docs/classical.md), `src/classical/`)
- [x] Delivery route (TSP) from CEASA-RJ: exact Held-Karp (`src/classical/tsp.py`), map in `figures/route/`; QAOA version on 9 and 16 qubits (`src/quantum/qiskit/tsp_qaoa.py`)
- [x] QAOA: penalty and XY-mixer, depth sweep, scaling N = 6–22 (Qiskit Aer; [src/quantum/README.md](src/quantum/README.md))
- [x] Every quantum method in Qiskit (`src/quantum/qiskit/`) and in Ket (`src/quantum/ket/`), same distributions to 1e-14 (`src.quantum.check`; [src/quantum/README.md](src/quantum/README.md#qiskit-and-ket)); comparison report in [docs/qiskit_vs_ket.md](docs/qiskit_vs_ket.md)
- [x] BF-DCQO (no classical optimiser, with a no-CD ablation) for sites and route, and route QAOA with a swap mixer ([src/quantum/README.md](src/quantum/README.md))
- [x] Vehicle-routing extension: OR-Tools fleet routes from CEASA-RJ to all 62 food sites (`src/classical/vrp.py`, map `figures/route/vrp.png`), BF-DCQO on 16-qubit windows of each route (`src/quantum/qiskit/vrp_bfdcqo.py`); three-body (HUBO) BF-DCQO; BF-DCQO on n22
- [x] Coverage vs delivery-route trade-off: exact Pareto front, QUBO β sweep, BF-DCQO and route QAOA on the front (`src/classical/tradeoff.py`, [src/quantum/README.md](src/quantum/README.md#coverage-vs-route-trade-off))
- [x] all-47 decomposition by Planning Area with BF-DCQO (max 20 qubits), recovers the exact optimum; benchmarked against exhaustive, greedy and SA; at p = 7–8, where greedy and SA miss the optimum, the decomposition still finds it (`src/quantum/qiskit/decompose.py`, [src/quantum/README.md](src/quantum/README.md#all-47-cras-decomposition-by-planning-area-decomposepy))
- [x] IBM Quantum noisy simulator (`FakeFez`, `FakeTorino`, `FakeBrisbane`, live-sim) and real IBM QPU (`ibm_fez`) experiments for Penalty QAOA (`small`) and closed-loop BF-DCQO (`small` & `medium`), compared against ideal statevector (`src/quantum/qiskit/ibm_qaoa.py`, `ibm_bfdcqo.py`, `results/ibm/`, `figures/quantum/ibm/`)

## Scoring solutions: the true objective

Every solver, classical or quantum, is compared on the same function, never on its own QUBO energy:

$$F(S) = \sum_i w_i \max_{j \in S} G_{ij}, \qquad |S| = p$$

For each hexagon i, the best access gain any open site j gives it over the existing kitchens and restaurants (G), weighted by its vulnerability (w), summed over the city. A set with the wrong number of open sites is infeasible and is not scored.

```python
from src.model.instance import load, true_objective, newly_served
inst = load("small")                 # or "medium"; default variant cutoff30_income (income-adjusted food-insecure residents)
true_objective(inst, [1, 5, 8])      # site indices or a 0/1 vector -> 53,924 food-insecure residents
newly_served(inst, [1, 5, 8])        # (residents, food-insecure residents) newly within 30 min
```

| Tier | Optimum S* (default variant) | F(S*) | 2nd best |
|---|---|---|---|
| small (10 sites, p = 3) | SA149 + SA054 + SA026 | 53,924 | 50,415 |
| medium (20 sites, p = 4) | SA149 + SA026 + SA013 + SA003 | 78,709 | 75,200 |

**S\* is one of two plans to present.** Within the survey's own error (±3.5 points per Planning Area) S\* is optimal in 59 % of draws, and SA027 + SA026 + SA013 + SA003 in 36 % (draws where the income-slope fit is free): 74.9 k food-insecure residents (−4.8 %) for half the delivery route (65 vs 132 km). The optimum also changes with the access cutoff T (at 20, 25, 35 and 45 min). See [docs/classical.md](docs/classical.md#two-plans-to-present-medium-tier) and `python -m src.classical.sensitivity`.

**Default weights changed on 2026-11-30** from `cutoff30_plan` (Planning Area food insecurity × affordability × food environment) to `cutoff30_income`: each hexagon's estimated food-insecure residents, spread by income within its Planning Area and calibrated to the survey, the same estimate as the classical report. The objective is now the headline number, and the classical report, the exact baselines and QAOA share one model. `cutoff30_plan` and `cutoff30_insecure` are kept as sensitivity variants; the QAOA results in `results/quantum/` were re-run on `cutoff30_income` (the earlier `cutoff30_plan` runs are kept next to them). Why: [docs/qubo_design.md](docs/qubo_design.md), decision 6.

Report the approximation ratio F(S)/F(S*), **and** the probability of sampling S*, the share of feasible samples and the rank of the returned set: the second-best set is within 2 % of the optimum, so a ratio of 0.98 alone can hide a miss. Definitions, the other variants and the QUBO are in [docs/qubo_design.md](docs/qubo_design.md).

## Repository layout

```
data/                    challenge data, not versioned (see data/read-data.md)
docs/                    challenge statement, analyses and literature notes
  eda_analysis.md        EDA results, every figure explained
  network_design.md      territory as a network: nodes, links, communities
  qubo_design.md         QUBO decisions and the interface solvers use
  classical.md           formulation, food-insecurity estimate, classical results (summary)
  classical_report.md    full classical report: maths, worked example, brute force and ILP, results
  papers/README.md       literature on QUBO, QAOA, DCQO and location models
src/                     all the code
  paths.py               project paths (data/, figures/, results/)
  exploration/           data understanding
    eda.py               exploratory data analysis
    network.py           draws the territorial network (nodes and links)
  model/                 instances and QUBO: build.py (writes results/network/), instance.py (load, score, QUBO, Ising, Ket/Qiskit operators), check.py
  classical/             exact classical solvers (brute force, ILP), TSP route, robustness, maps
  quantum/               quantum solvers (QAOA, XY-QAOA, route QAOA, BF-DCQO); check.py, figures and comparisons
    qiskit/              the solvers in Qiskit (Aer simulator)
    ket/                 the same solvers in Ket (writes results/quantum/ket/)
figures/                 generated plots (eda/, network/, classical/, route/, quantum/)
results/                 generated tables: network/ (built instances, one folder per tier — small, medium, n06–n24, all47 — and variant; reference_optima.csv), classical/, quantum/
```

## How to run

Run everything from the repository root, as modules, after copying the challenge data into `data/`:

```bash
pip install -r requirements.txt
python -m src.exploration.eda              # figures/eda/, a few minutes
python -m src.exploration.network 30       # figures/network/, T = 30 min
python -m src.model.build                  # results/network/<tier>/cutoff30_income/ (default variant)
python -m src.model.check                  # sanity checks, encoding_report.csv, reference_optima.csv
python -m src.classical.run                # results/classical/, figures/classical/
python -m src.quantum.check                # consistency checks, Qiskit vs Ket for every method
python -m src.quantum.qiskit.qaoa --tier small    # QAOA with Qiskit; see src/quantum/README.md for all runs
python -m src.quantum.ket.qaoa --tier small       # the same with Ket (Python >= 3.10)
python -m src.quantum.qiskit_vs_ket               # Qiskit vs Ket: timing, gate counts, results side by side
```

**Reproduce and check everything** with one command (seeds are fixed, so the committed results should come back unchanged; check with `git status`):

```bash
python -m pytest                    # 30 tests of the model, encodings, solvers and committed results (~15 s; 2 need data/, else skipped)
bash scripts/reproduce.sh            # quick: tests + quantum consistency checks
bash scripts/reproduce.sh results    # + rebuild the model and every table and figure that takes minutes (needs data/)
bash scripts/reproduce.sh full       # + the main QAOA and BF-DCQO experiments (hours)
```

## Key EDA findings

- 6.21 M residents in 6,167 H3 hexagons; AP5 (west) is the poorest (population-weighted per-capita income R$ 887), and 41% of its residents live in hexagons whose per-capita income is below the basic food basket (R$ 723.75).
- AP3 has the most people in moderate or severe food insecurity (≈ 469 k, 22.4%), followed by AP5 (≈ 300 k).
- 19% of residents live more than 1 km from a fresh-food outlet; AP1 has about 6 ultra-processed outlets per fresh one.
- Today 63.7% of residents reach an existing food facility within 30 min by public transport; opening all 47 CRAS would raise this to 84.3%.
- Candidates trade off newly covered population against vulnerability, and several overlap strongly (e.g. SA054 and SA027), which is the quadratic term of a coverage QUBO.

Data caveats: OpenStreetMap undercounts outlets; 83% of hexagon→facility travel times are empty (not reachable within 60 min); food insecurity is only known per Planning Area; the vulnerability flag used in the EDA (income below the food basket) is our own choice.

## Data sources

IBGE Census 2022; IPEA *Acesso a Oportunidades*; Prefeitura do Rio / Instituto Pereira Passos; © OpenStreetMap contributors (ODbL); SMTR GTFS (CC-BY 4.0); I Inquérito sobre a Insegurança Alimentar no Município do Rio de Janeiro; DIEESE.
