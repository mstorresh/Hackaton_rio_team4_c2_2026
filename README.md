# Rio Quantum Hack 2026 – Team 4, Challenge 2

**Quantum-based territorial planning for food-security infrastructure in Rio de Janeiro.**

Where should new food-access facilities be opened among the city's social-assistance centres (CRAS), and how should food reach them from the CEASA-RJ wholesale market, so that the people most exposed to food insecurity can reach healthy food? The full statement is in [docs/hackathon_challenges.pdf](docs/hackathon_challenges.pdf) (Challenge 2).

## Status

- [x] Exploratory data analysis (`eda.py`, outputs in `figures/eda/`)
- [x] Literature review on QUBO, QAOA, DCQO and classical location models ([docs/papers/README.md](docs/papers/README.md))
- [ ] Problem formulation (objective, constraints, QUBO/HUBO)
- [ ] Classical baselines (brute force, ILP, heuristics)
- [ ] Quantum algorithms (QAOA, XY-mixer QAOA, DCQO / BF-DCQO) and benchmarking

## Repository layout

```
data/                 challenge data (see docs/hackathon_challenges.pdf, Sec. 2.3)
docs/                 challenge statement and literature notes
figures/eda/          EDA figures, summary.txt, candidates_summary.csv
eda.py                exploratory data analysis
```

## Running the EDA

```bash
pip install -r requirements.txt
python eda.py
```

Writes the figures to `figures/eda/` and a text summary to `figures/eda/summary.txt`. Run it from the repository root. It takes a few minutes, mostly for the hexagon × outlet distance matrices.

## Key EDA findings

- 6.21 M residents in 6,167 H3 hexagons; AP5 (west) is the poorest (population-weighted per-capita income R$ 887), and 41% of its residents live in hexagons whose per-capita income is below the basic food basket (R$ 723.75).
- AP3 has the most people in moderate or severe food insecurity (≈ 469 k, 22.4%), followed by AP5 (≈ 300 k).
- 19% of residents live more than 1 km from a fresh-food outlet; AP1 has about 6 ultra-processed outlets per fresh one.
- Today 63.7% of residents reach an existing food facility within 30 min by public transport; opening all 47 CRAS would raise this to 84.3%.
- Candidates trade off newly covered population against vulnerability, and several overlap strongly (e.g. SA054 and SA027), which is the quadratic term of a coverage QUBO.

Data caveats: OpenStreetMap undercounts outlets; 83% of hexagon→facility travel times are empty (not reachable within 60 min); food insecurity is only known per Planning Area; the vulnerability flag used in the EDA (income below the food basket) is our own choice.

## Data sources

IBGE Census 2022; IPEA *Acesso a Oportunidades*; Prefeitura do Rio / Instituto Pereira Passos; © OpenStreetMap contributors (ODbL); SMTR GTFS (CC-BY 4.0); I Inquérito sobre a Insegurança Alimentar no Município do Rio de Janeiro; DIEESE.
