# Classical solvers

Baselines that the quantum solvers are compared against. They read the network built by [`src/exploration/network.py`](../exploration/network.py) from `results/network/<tier>/`.

Planned (see [docs/papers/README.md](../../docs/papers/README.md), section D):

| Solver | Role |
|---|---|
| Brute force | exact optimum: C(10,3) = 120 and C(20,4) = 4,845 subsets |
| Integer linear programming (MCLP / p-median) | exact optimum that also scales beyond the tiers |
| Greedy | simple heuristic: add the site with the largest marginal gain |
| Teitz–Bart interchange | swap-based local search, the classical p-median heuristic |
| Simulated annealing | stochastic baseline on the same QUBO/HUBO the quantum solvers use |
| TSP (exact for p + 1 ≤ 5 nodes) | delivery route from CEASA-RJ through the opened sites |

**Scoring:** load instances with `src.model.instance.load()` and score every solution with `true_objective()`, never with the QUBO energy. Formula, reference optima and the metrics to report: [README, "Scoring solutions"](../../README.md#scoring-solutions-the-true-objective) and [docs/qubo_design.md](../../docs/qubo_design.md).
