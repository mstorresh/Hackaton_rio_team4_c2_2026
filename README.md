# Rio Quantum Hack 2026 – Team 4, Challenge 2

**Quantum-based territorial planning for food-security infrastructure in Rio de Janeiro.**

Where should new food-access facilities be opened among the city's social-assistance centres (CRAS), and how should food reach them from the CEASA-RJ wholesale market, so that the people most exposed to food insecurity can reach healthy food? The full statement is in [docs/hackathon_challenges.pdf](docs/hackathon_challenges.pdf) (Challenge 2).

## Status

- [x] Exploratory data analysis ([docs/eda_analysis.md](docs/eda_analysis.md), `src/exploration/eda.py`)
- [x] Literature review on QUBO, QAOA, DCQO and classical location models ([docs/papers/README.md](docs/papers/README.md))
- [x] Territory as a network: nodes and links ([docs/network_design.md](docs/network_design.md), `src/exploration/network.py`)
- [x] Approach plan ([Rio Quantum Hack 2026 — Challenge 2 Approach Plan.md](<Rio Quantum Hack 2026 — Challenge 2 Approach Plan.md>))
- [x] Problem formulation: weights, gain matrix, QUBO/HUBO builder ([docs/qubo_design.md](docs/qubo_design.md), `src/model/`)
- [ ] Classical baselines (brute force, ILP, heuristics) in `src/classical/`
- [ ] Quantum algorithms (penalty QAOA, Dicke + XY-mixer QAOA, BF-DCQO as a stretch goal) in `src/quantum/`, and benchmarking

## Repository layout

```
data/                    challenge data, not versioned (see data/read-data.md)
docs/                    challenge statement, analyses and literature notes
  eda_analysis.md        EDA results, every figure explained
  network_design.md      territory as a network: nodes, links, communities
  qubo_design.md         QUBO decisions and the interface solvers use
  papers/README.md       literature on QUBO, QAOA, DCQO and location models
src/                     all the code
  paths.py               project paths (data/, figures/, results/)
  exploration/           data understanding
    eda.py               exploratory data analysis
    network.py           draws the territorial network (nodes and links)
  model/                 instances and QUBO: build.py (writes results/network/), instance.py (load, score, QUBO, Ising), check.py
  classical/             classical baselines (brute force, ILP, heuristics, TSP)
  quantum/               quantum solvers (QAOA, XY-QAOA, DCQO / BF-DCQO)
figures/                 generated plots (eda/, network/)
results/network/         built instances, one folder per tier and variant
```

## How to run

Run everything from the repository root, as modules, after copying the challenge data into `data/`:

```bash
pip install -r requirements.txt
python -m src.exploration.eda              # figures/eda/, a few minutes
python -m src.exploration.network 30       # figures/network/, T = 30 min
python -m src.model.build                  # results/network/<tier>/cutoff30_plan/
python -m src.model.check                  # sanity checks, encoding_report.csv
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
