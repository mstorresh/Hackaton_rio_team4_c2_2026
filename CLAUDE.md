# CLAUDE.md

Team 4, Rio Quantum Hack 2026, Challenge 2: choose which CRAS in Rio become food-access facilities (a site-selection QUBO), supplied from the CEASA-RJ depot. Several people work in parallel, each with their own Claude session.

## Read first

- `Rio Quantum Hack 2026 — Challenge 2 Approach Plan.md` is the source of truth for modelling choices: demand weights, gain matrix, QUBO form, algorithms, metrics. If code and plan disagree, ask before changing either one.
- `README.md` lists the layout and how to run things. `docs/eda_analysis.md`, `docs/network_design.md` and `docs/papers/README.md` explain the data, the network and the literature.

## Workstreams and ownership

Each workstream lives in its own folder. Stay inside the one you were asked to work on.

| Workstream | Where |
|---|---|
| Data pipeline: weights, gain matrix, site values, distances, QUBO builder | `src/core/`, output in `results/network/<tier>/<variant>/` |
| Classical baselines and exact optima | `src/classical/` |
| QAOA, XY-QAOA, BF-DCQO | `src/quantum/` |
| Route (TSP / VRP), maps | `src/classical/` for solvers, `figures/` for maps |
| Benchmarks, scaling plots, pitch | `results/`, `figures/` |

- `results/network/<tier>/<variant>/` is the contract between the pipeline and the solvers. Solvers load it with `src.core.instance.load()` and score with its `true_objective()`; they never rebuild the model themselves. Modelling decisions are in `docs/qubo_design.md`. Changing its file names or formats breaks other people's code: do it only when asked, and say so in the commit message.
- Shared files (`README.md`, the plan, `requirements.txt`, `src/core/paths.py`, this file): make small, targeted edits; never rewrite them wholesale. Re-read them right before editing, since someone else may have just changed them.

## Code conventions

- Run everything from the repo root as modules: `python -m src.<package>.<module>`.
- Use the paths in `src/core/paths.py` (`DATA`, `FIGURES`, `RESULTS`), never hard-coded or relative paths.
- Plain scripts with a module docstring that says what they do, how to run them and what they write. Match the style of `src/eda/eda.py` and `network.py`.
- Classical code is written as classes (`@dataclass`, `@staticmethod`, `@classmethod`), as in `src/classical/`. Helpers that classical and quantum code both use go in `src/core/` (routes, maps, result types), not in one workstream's folder.
- `main.py` runs the whole workflow through `src/pipeline.py` (also used by `demo.ipynb`); when a solver's defaults or interface change, keep the pipeline in step.
- Every result, classical or quantum, is scored with `src.core.instance.true_objective()` (F(S) = Σᵢ wᵢ max_{j∈S} G[i,j], see the README section "Scoring solutions") and compared with the exact optimum (brute force: C(10,3) = 120, C(20,4) = 4,845). Never report only the QUBO energy.
- Fix random seeds and write the parameters used (T, τ, β, λ, depth, shots) next to every result.
- Add new dependencies to `requirements.txt`.

## Data

- `data/` is not versioned (organiser data); `data/read-data.md` says how to get it. Never commit data files and never edit them; derive everything in code.
- Blank travel times mean "not reachable within 60 min": treat them as no access, never drop the rows.

## Git

- Several people push to `main`. Pull before starting, commit small and often, and pull again before pushing.
- Commit messages: a gitmoji plus a short imperative summary, e.g. `✨ Add greedy baseline`.
- Generated figures and small results files are committed; large intermediate files are not.

## Deadline

Code, docs and results are due at least 2 hours before the presentations.
