# Rio Quantum Hack 2026 – Team 4, Challenge 2

**Quantum-based territorial planning for food-security infrastructure in Rio de Janeiro.**

Where should new food-access facilities be opened among the city's social-assistance centres (CRAS), and how should food reach them from the CEASA-RJ wholesale market, so that the people most exposed to food insecurity can reach healthy food? The full statement is in [docs/hackathon_challenges.pdf](docs/hackathon_challenges.pdf) (Challenge 2).

## Quick start

```bash
pip install -r requirements.txt  # Python >= 3.10 (Ket needs it)
python main.py                   # the whole workflow on the small tier, about a minute
```

`main.py` runs the model, the classical solvers, the quantum solvers (Qiskit by default, `--sdk ket` for Ket), the delivery route and a summary table, every answer scored against the exact optimum. [demo.ipynb](demo.ipynb) runs the same stages cell by cell. With Docker: `docker build -t cras-team4 .` then `docker run --rm cras-team4`. Details and every other experiment: [How to run](#how-to-run).

## The report

**Answer (medium tier, open 4 of 20 candidates):** SA026 (Engenho de Dentro), SA013 (Rocinha), SA003 (Ramos) and SA149 (Paciência). These bring **78,709 food-insecure residents** newly within 30 minutes of food by public transport, supplied from CEASA-RJ on one 131.6 km loop. The classical solvers find this optimum exactly, and so does every quantum method, each graded against it.

| Read | What you find there |
|---|---|
| [docs/report.md](docs/report.md) | **start here:** the problem and SDG framing, data, model, classical baseline, quantum workflow, results, impact for Rio, limitations |
| [docs/eda.md](docs/eda.md) | the data and what it says: people, income, food insecurity, food environment, access, candidates, the territory as a network |
| [docs/algorithms.md](docs/algorithms.md) | the model (weights, true objective, QUBO, route encoding) and every classical and quantum algorithm |
| [docs/results.md](docs/results.md) | every result with its source file: the plan, classical vs quantum, scaling, all 47 CRAS, route, trade-off, hardware |
| [docs/limitations.md](docs/limitations.md) | every limitation and assumption |

## Documentation map

Every document in the repository, in suggested reading order. The report above summarises them; these are the detailed versions.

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
| [src/classical/README.md](src/classical/README.md) | the classical code (site selection, brute force, ILP, TSP route, fleet routing, trade-off, robustness, maps) and how to run it |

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

Outputs: figures in [`figures/`](figures/) (`eda/`, `network/`, `classical/`, `route/`, `quantum/`) and tables in [`results/`](results/) (`network/`, `classical/`, `quantum/`).

## Status

- [x] Exploratory data analysis ([docs/eda_analysis.md](docs/eda_analysis.md), `src/eda/eda.py`)
- [x] Literature review on QUBO, QAOA, DCQO and classical location models ([docs/papers/README.md](docs/papers/README.md))
- [x] Territory as a network: nodes and links ([docs/network_design.md](docs/network_design.md), `src/eda/network.py`)
- [x] Approach plan ([Rio Quantum Hack 2026 — Challenge 2 Approach Plan.md](<Rio Quantum Hack 2026 — Challenge 2 Approach Plan.md>))
- [x] QUBO formulation: weights, gain matrix, QUBO/HUBO builder, scaling instances, Ket/Qiskit operators ([docs/qubo_design.md](docs/qubo_design.md), `src/core/`)
- [x] Classical formulation: coverage of food-insecure residents minus a cost λ per CRAS ([docs/classical.md](docs/classical.md))
- [x] Classical solvers: brute force and ILP, exact ([docs/classical_report.md](docs/classical_report.md), [docs/classical.md](docs/classical.md), `src/classical/`)
- [x] Delivery route (TSP) from CEASA-RJ: exact Held-Karp (`src/classical/tsp.py`), map in `figures/route/`; QAOA version on 9 and 16 qubits (`src/quantum/qiskit/tsp_qaoa.py`)
- [x] QAOA: penalty and XY-mixer, depth sweep, scaling N = 6–22 (Qiskit Aer; [src/quantum/README.md](src/quantum/README.md))
- [x] Every quantum method in Qiskit (`src/quantum/qiskit/`) and in Ket (`src/quantum/ket/`), same distributions to 1e-14 (`src.quantum.analysis.check`; [src/quantum/README.md](src/quantum/README.md#qiskit-and-ket)); comparison report in [docs/qiskit_vs_ket.md](docs/qiskit_vs_ket.md)
- [x] BF-DCQO (no classical optimiser, with a no-CD ablation) for sites and route, and route QAOA with a swap mixer ([src/quantum/README.md](src/quantum/README.md))
- [x] Vehicle-routing extension: OR-Tools fleet routes from CEASA-RJ to all 62 food sites (`src/classical/vrp.py`, map `figures/route/vrp.png`), BF-DCQO on 16-qubit windows of each route (`src/quantum/qiskit/vrp_bfdcqo.py`); three-body (HUBO) BF-DCQO; BF-DCQO on n22
- [x] Coverage vs delivery-route trade-off: exact Pareto front, QUBO β sweep, BF-DCQO and route QAOA on the front (`src/classical/tradeoff.py`, [src/quantum/README.md](src/quantum/README.md#coverage-vs-route-trade-off))
- [x] all-47 decomposition by Planning Area with BF-DCQO (max 20 qubits), recovers the exact optimum; benchmarked against exhaustive, greedy and SA; at p = 7–8, where greedy and SA miss the optimum, the decomposition still finds it (`src/quantum/qiskit/decompose.py`, [src/quantum/README.md](src/quantum/README.md#all-47-cras-decomposition-by-planning-area-decomposepy))

## Scoring solutions: the true objective

Every solver, classical or quantum, is compared on the same function, never on its own QUBO energy:

$$F(S) = \sum_i w_i \max_{j \in S} G_{ij}, \qquad |S| = p$$

For each hexagon i, the best access gain any open site j gives it over the existing kitchens and restaurants (G), weighted by its vulnerability (w), summed over the city. A set with the wrong number of open sites is infeasible and is not scored.

```python
from src.core.instance import load, true_objective, newly_served
inst = load("small")                 # or "medium"; default variant cutoff30_income (income-adjusted food-insecure residents)
true_objective(inst, [1, 5, 8])      # site indices or a 0/1 vector -> 53,924 food-insecure residents
newly_served(inst, [1, 5, 8])        # (residents, food-insecure residents) newly within 30 min
```

| Tier | Optimum S* (default variant) | F(S*) | 2nd best |
|---|---|---|---|
| small (10 sites, p = 3) | SA149 + SA054 + SA026 | 53,924 | 50,415 |
| medium (20 sites, p = 4) | SA149 + SA026 + SA013 + SA003 | 78,709 | 75,200 |

**Default weights changed on 2026-11-30** from `cutoff30_plan` (Planning Area food insecurity × affordability × food environment) to `cutoff30_income`: each hexagon's estimated food-insecure residents, spread by income within its Planning Area and calibrated to the survey, the same estimate as the classical report. The objective is now the headline number, and the classical report, the exact baselines and QAOA share one model. `cutoff30_plan` and `cutoff30_insecure` are kept as sensitivity variants; the QAOA results in `results/quantum/` were re-run on `cutoff30_income` (the earlier `cutoff30_plan` runs are kept next to them). Why: [docs/qubo_design.md](docs/qubo_design.md), decision 6.

Report the approximation ratio F(S)/F(S*), **and** the probability of sampling S*, the share of feasible samples and the rank of the returned set: the second-best set is within 2 % of the optimum, so a ratio of 0.98 alone can hide a miss. Definitions, the other variants and the QUBO are in [docs/qubo_design.md](docs/qubo_design.md).

## Repository layout

```
main.py                  runs the whole workflow: model -> classical -> quantum -> route -> summary
demo.ipynb               the same stages, cell by cell
Dockerfile               the environment in a container (Python 3.11, Qiskit and Ket)
requirements.txt
src/                     all the code
  pipeline.py            the stages main.py and demo.ipynb call (class Pipeline)
  core/                  shared by every solver
    paths.py             project paths (data/, figures/, results/)
    build.py             builds the instances from the data (writes results/network/)
    instance.py          load an instance, score it (true objective), QUBO, Ising, Ket/Qiskit operators
    check.py             model checks, reference optima
    solution.py          result types: SiteSolution, RouteSolution
    routes.py            tour lengths, exact Held-Karp, route km of many sets, network stops and distances
    maps.py              map data and styling (City, Planning Areas, colours)
  eda/                   data understanding
    eda.py               exploratory data analysis
    network.py           draws the territorial network (nodes and links)
  classical/             classical solvers, as classes
    site_selection.py    Exhaustive, Greedy, SimulatedAnnealing on the shared model
    coverage.py          formulation C (cost lam per CRAS): CoverageInstance
    brute_force.py, ilp.py   exact solvers of formulation C (BruteForce, ILP)
    run.py, report.py    lambda sweep and the classical report
    tsp.py               exact delivery route (ExactRoute)
    vrp.py               fleet routing with OR-Tools (FleetRouting)
    tradeoff.py          coverage vs route Pareto front (Tradeoff)
    robustness.py        the plan under other weightings (Robustness)
    route_map.py         maps of a plan and its route (PlanMap)
  quantum/
    qiskit/              QAOA, XY-QAOA, route QAOA, BF-DCQO, Pareto QAOA, decomposition, hardware estimate (Qiskit Aer)
    ket/                 the same six core solvers in Ket (writes results/quantum/ket/)
    analysis/            consistency checks, figures, comparisons with the classical methods, Qiskit vs Ket
tests/                   pytest suite
scripts/reproduce.sh     every experiment in order (quick, results, full)
docs/                    challenge statement, reports and literature notes
data/                    challenge data, not versioned (see data/read-data.md)
figures/                 generated plots (eda/, network/, classical/, route/, quantum/, main/)
results/                 generated tables: network/ (built instances, one folder per tier — small, medium, n06–n24, all47 — and variant; reference_optima.csv), classical/, quantum/, main/
```

## How to run

**Set up** (Python ≥ 3.10; a fresh environment is best, e.g. `conda create -n rioquantum python=3.11`):

```bash
pip install -r requirements.txt
```

The model built from the data is committed in `results/network/`, so `main.py`, the notebook, the solvers and the tests run without the challenge data. The EDA, the model build and the maps need it in `data/` (see [data/read-data.md](data/read-data.md)).

**The whole workflow**, from the repository root:

```bash
python main.py                           # small tier (10 candidates, open 3), Qiskit, about a minute
python main.py --tier medium --sdk ket   # 20 candidates, open 4, with Ket (a few minutes: Ket simulates more slowly)
python main.py --stages classical route  # only some stages; --quiet hides the solvers' progress
jupyter lab demo.ipynb                   # the same, cell by cell
```

It writes `results/main/<tier>_<sdk>/` (`sites.csv`, `route.csv`, `parameters.json`) and `figures/main/<tier>_plan.png`.

**With Docker** (the image has Python 3.11, Qiskit and Ket; mount `data/` for the maps):

```bash
docker build -t cras-team4 .
docker run --rm cras-team4                                                                  # python main.py
docker run --rm cras-team4 python main.py --tier medium --sdk ket
docker run --rm -v "$PWD/data:/app/data" -v "$PWD/results:/app/results" -v "$PWD/figures:/app/figures" cras-team4
docker run --rm -p 8888:8888 cras-team4 jupyter lab --ip 0.0.0.0 --no-browser --allow-root  # the notebook
```

**Each step on its own**, as modules from the repository root (every script's docstring says what it writes):

```bash
python -m src.eda.eda                           # figures/eda/, a few minutes (needs data/)
python -m src.eda.network 30                    # figures/network/, T = 30 min
python -m src.core.build                        # results/network/<tier>/cutoff30_income/ (default variant)
python -m src.core.check                        # sanity checks, encoding_report.csv, reference_optima.csv
python -m src.classical.run                     # results/classical/, figures/classical/
python -m src.classical.tsp                     # exact delivery routes
python -m src.quantum.analysis.check            # consistency checks, Qiskit vs Ket for every method
python -m src.quantum.qiskit.qaoa --tier small  # QAOA with Qiskit; see src/quantum/README.md for all runs
python -m src.quantum.ket.qaoa --tier small     # the same with Ket
python -m src.quantum.analysis.qiskit_vs_ket    # Qiskit vs Ket: timing, gate counts, results side by side
```

**Reproduce and check everything** with one command (seeds are fixed, so the committed results should come back unchanged; check with `git status`):

```bash
python -m pytest                   # 33 tests: model, encodings, classical and quantum solvers, main workflow, committed results (~10 s, no data needed)
bash scripts/reproduce.sh          # quick: tests + quantum consistency checks
bash scripts/reproduce.sh results  # + rebuild the model and every table and figure that takes minutes (needs data/)
bash scripts/reproduce.sh full     # + the main QAOA and BF-DCQO experiments (hours)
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
