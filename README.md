# Food-access CRAS for Rio de Janeiro

**Rio Quantum Hack 2026 · Team 4 · Challenge 2: quantum-based territorial planning for food-security infrastructure**

Rio has 47 social-assistance centres (CRAS) that could also serve food. Which ones should open, so that the most food-insecure residents reach food within 30 minutes by public transport, and how should a truck from the CEASA-RJ wholesale market supply them? We answer this question exactly with classical methods, then solve it with a full quantum workflow (QAOA and BF-DCQO, in Qiskit and in Ket) and grade every quantum answer against the exact one.

## The answer

Two plans for the medium tier (open 4 of 20 candidates). Both open SA026 (Engenho de Dentro), SA013 (Rocinha) and SA003 (Ramos); they differ in the fourth site:

| Plan | Fourth CRAS | Food-insecure residents newly within 30 min | All residents newly within 30 min | City coverage within 30 min (today 63.7 %) | Delivery loop from CEASA-RJ |
|---|---|---|---|---|---|
| **A: the optimum** | SA149 Paciência | **78,709** | 477 k | 71.4 % | 131.6 km |
| **B: the short route** | SA027 Botafogo | 74,908 (−4.8 %) | 647 k | 74.1 % | **65.4 km** (−50 %) |

![Plan A and its delivery route](figures/route/final_medium.png)

- **Plan A is the exact optimum of our model.** Plan B gives up 4.8 % of the food-insecure residents to halve the delivery route.
- **The survey cannot separate them.** The survey's own margin is about ±3.5 points per Planning Area. Within it, A is the optimum in 59 % of the draws and B in 36 %, so the choice is a policy one: how much route length 3.8 k food-insecure residents are worth.
- **Classical methods find the optimum exactly**, in milliseconds to seconds, including for all 47 CRAS. Every quantum method finds it too: BF-DCQO with no classical optimiser, and a decomposition that reaches all 47 CRAS within 20 qubits, even where greedy and simulated annealing miss.
- **This is not a quantum advantage**: these instances are classically easy. It is a complete, verified quantum workflow on the real data.

## Read

| Document | What you find there |
|---|---|
| [**docs/report.md**](docs/report.md) | **Start here.** The problem and SDG framing, data, model, classical baseline, quantum workflow, results, impact for Rio, limitations |
| [docs/eda.md](docs/eda.md) | The data and what it says: people, income, food insecurity, food environment, access by public transport, the candidates |
| [docs/algorithms.md](docs/algorithms.md) | The model (weights, true objective, QUBO, route encoding) and every classical and quantum algorithm |
| [docs/results.md](docs/results.md) | Every result with its source file: the plan, classical vs quantum, scaling, all 47 CRAS, route, trade-off, hardware |
| [docs/limitations.md](docs/limitations.md) | Every limitation and assumption |

## Run

**1. Install** (Python ≥ 3.10, which Ket needs; a fresh environment is best, e.g. `conda create -n cras python=3.11`):

```bash
pip install -r requirements.txt
```

**2. Run the whole workflow**, from the repository root:

```bash
python main.py
```

It runs five stages on the small tier (10 candidates, open 3) in under a minute:
1. the model and its exact optimum;
2. the classical solvers;
3. the quantum solvers;
4. the delivery route;
5. a summary table in which every answer is compared with the exact optimum.

Options:

```bash
python main.py --tier medium                 # 20 candidates, open 4
python main.py --sdk ket                     # the quantum stages with Ket instead of Qiskit (slower)
python main.py --stages classical route      # only some stages
python main.py --quiet                       # tables only
```

Outputs: `results/main/<tier>_<sdk>/` (`sites.csv`, `route.csv`, `parameters.json`) and `figures/main/<tier>_plan.png`.

**3. Or step by step in the notebook:** `jupyter lab demo.ipynb` runs the same stages cell by cell, with explanations.

**4. Or with Docker** (Python 3.11, Qiskit and Ket included):

```bash
docker build -t cras-team4 .
docker run --rm cras-team4                                   # python main.py
docker run --rm cras-team4 python main.py --tier medium --sdk ket
docker run --rm -p 8888:8888 cras-team4 jupyter lab --ip 0.0.0.0 --no-browser --allow-root   # the notebook
```

**5. Tests:** `python -m pytest` runs 38 tests in about 30 seconds (3 need the challenge data and are skipped without it).

**Data.** The model built from the challenge data is already in `results/network/`, so all of the above runs without the raw data. To rebuild the model, redo the EDA, or draw the maps, place the challenge data in `data/` (see [data/read-data.md](data/read-data.md)). With Docker, mount it: `-v "$PWD/data:/app/data"`.

<details>
<summary><b>Every experiment, one script each</b></summary>

Each script's docstring says what it does and what it writes. Seeds are fixed, so the committed results come back unchanged.

```bash
bash scripts/reproduce.sh                      # tests + Qiskit vs Ket consistency checks (~1 min)
bash scripts/reproduce.sh results              # + rebuild the model, every table and figure (minutes, needs data/)
bash scripts/reproduce.sh full                 # + every QAOA and BF-DCQO experiment (hours)

python -m src.eda.eda                          # exploratory figures (needs data/)
python -m src.core.build                       # the model: results/network/<tier>/<variant>/ (needs data/)
python -m src.core.check                       # model checks and exact optima of every tier
python -m src.classical.run                    # exact solvers, how many CRAS (cost per site)
python -m src.classical.tsp                    # exact delivery routes
python -m src.classical.tradeoff               # coverage vs route Pareto front
python -m src.classical.vrp                    # fleet routing for the whole network (OR-Tools)
python -m src.classical.sensitivity            # how the optimum moves with the cutoff, income slope and survey error
python -m src.quantum.qiskit.qaoa --tier small --mixer xy --depth 5   # QAOA (also --mixer x)
python -m src.quantum.qiskit.bfdcqo            # BF-DCQO (also --no-cd, --three-body)
python -m src.quantum.qiskit.bfdcqo_seeds      # BF-DCQO over 10 seeds, in shots, against random sampling
python -m src.quantum.qiskit.tsp_qaoa --mixer perm                    # route QAOA, swap mixer
python -m src.quantum.qiskit.tsp_bfdcqo        # route BF-DCQO
python -m src.quantum.qiskit.decompose         # all 47 CRAS within 20 qubits
python -m src.quantum.qiskit.pareto            # multi-objective QAOA
python -m src.quantum.qiskit.hardware          # compiled circuits for IBM heavy-hex
python -m src.quantum.qiskit.ibm_bfdcqo --tier small --backend FakeFez --n-trot 1   # BF-DCQO on an IBM noise model
python -m src.quantum.ket.qaoa --tier small    # any core solver with Ket: qiskit -> ket
python -m src.quantum.analysis.compare         # quantum vs classical table
```

</details>

## Repository layout

```
main.py              runs the whole workflow
demo.ipynb           the same, cell by cell
Dockerfile           the environment in a container
src/
  pipeline.py        the stages that main.py and the notebook call
  core/              the model and what every solver shares: data → instance, true objective, QUBO, routes, maps
  eda/               exploratory analysis
  classical/         classical solvers (exhaustive, greedy, simulated annealing, ILP, Held-Karp, OR-Tools)
  quantum/
    qiskit/          quantum solvers in Qiskit
    ket/             the same core solvers in Ket
    analysis/        checks, comparisons and figures
tests/               test suite
docs/                the report and the detailed notes
results/, figures/   every output, committed
data/                challenge data, not versioned
```

## Detailed notes

The documents above summarise these; read them for the full derivations and every run.

| Document | Content |
|---|---|
| [docs/classical_report.md](docs/classical_report.md) | the classical solution step by step, with a worked example; how many and which CRAS |
| [docs/qubo_design.md](docs/qubo_design.md) | every modelling decision and the solver interface |
| [docs/methods_overview.md](docs/methods_overview.md) | diagram from the data columns to the model; every strategy in one table |
| [docs/qiskit_vs_ket.md](docs/qiskit_vs_ket.md) | the two quantum SDKs compared: states, answers, gates, time |
| [src/quantum/README.md](src/quantum/README.md), [src/classical/README.md](src/classical/README.md) | every quantum and classical run, with commands |
| [docs/eda_analysis.md](docs/eda_analysis.md), [docs/network_design.md](docs/network_design.md) | the exploratory analysis figure by figure; the territory as a network |
| [docs/papers/README.md](docs/papers/README.md) | literature |
| [docs/hackathon_challenges.pdf](docs/hackathon_challenges.pdf) | the official challenge statement |

## Data sources

IBGE Census 2022; IPEA *Acesso a Oportunidades*; Prefeitura do Rio / Instituto Pereira Passos; © OpenStreetMap contributors (ODbL); SMTR GTFS (CC-BY 4.0); I Inquérito sobre a Insegurança Alimentar no Município do Rio de Janeiro; DIEESE.
