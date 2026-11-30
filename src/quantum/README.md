# Quantum solvers

Quantum and hybrid algorithms for the site-selection problem (and, optionally, the route). One qubit per candidate site: 10 qubits in the small tier, 20 in the medium tier, plus any auxiliary qubits. They take the objective built from the network in `results/network/<tier>/` (see [docs/network_design.md](../../docs/network_design.md)).

Planned (see [docs/papers/README.md](../../docs/papers/README.md), sections A–C):

| Algorithm | Notes |
|---|---|
| QAOA, penalty form | the cardinality constraint Σx = p enters as a penalty |
| QAOA, XY mixer | keeps the Hamming weight at p, so every sample is feasible |
| DCQO / BF-DCQO (stretch) | counterdiabatic, digitised; bias-field iterations without a classical optimiser; uses the penalty constraint, so report its feasibility rate |
| HUBO BF-DCQO (stretch) | for the medium tier's 3-body coverage terms without auxiliary qubits |

**Scoring:** load instances with `src.model.instance.load()` and score every solution with `true_objective()`, never with the QUBO energy. Formula, reference optima and the metrics to report: [README, "Scoring solutions"](../../README.md#scoring-solutions-the-true-objective) and [docs/qubo_design.md](../../docs/qubo_design.md).
