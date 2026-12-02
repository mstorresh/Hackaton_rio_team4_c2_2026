# Classical solvers

Two classical views of the problem, both written as classes:

- **The shared model** (`src.core.instance`, open exactly p sites), the one the quantum solvers use: `site_selection.py` gives the baselines every quantum answer is compared with (exhaustive search, greedy, simulated annealing), and the route, trade-off, robustness and fleet scripts work on it too.
- **Formulation C** (`coverage.py`): choose which candidate CRAS to open, and how many, with a cost λ per opened CRAS, solved exactly by brute force and ILP. The maths and the results are in [docs/classical.md](../../docs/classical.md) and [docs/classical_report.md](../../docs/classical_report.md).

```python
from src.core.instance import load
from src.classical.site_selection import Exhaustive, Greedy, SimulatedAnnealing
from src.classical.tsp import ExactRoute

inst = load("small")
for solver in (Exhaustive(), Greedy(), SimulatedAnnealing(sweeps=20, seed=0)):
    print(solver.solve(inst))                       # SiteSolution: sites, F, ratio to the optimum, seconds
print(ExactRoute.solve(inst, ["SA026", "SA054", "SA149"]))   # Route: stops, legs_km, km
```

```bash
python -m src.classical.run    # formulation C, both tiers, λ = 0 … 25,000 → results/classical/, figures/classical/
```

| File | Classes | Content |
|---|---|---|
| `site_selection.py` | `SiteSelector` (abstract), `Exhaustive`, `Greedy`, `SimulatedAnnealing` | solvers for the shared model, scored with the true objective (`SiteSolution`, `src/core/solution.py`); used by `main.py` and `src/quantum/analysis/compare.py` |
| `coverage.py` | `CoverageInstance`, `Plan` | formulation C: food insecurity per hexagon, people already served by kitchens/restaurants, communities and weights (`CoverageInstance.build(tier)`) |
| `brute_force.py` | `BruteForce` | exact: evaluates all 2^N subsets once (1,024 small, 1,048,576 medium), then any λ is an argmax |
| `ilp.py` | `ILP` | exact: integer linear program (maximal covering with a cost per site), CBC via PuLP |
| `run.py` | `LambdaSweep` | λ sweep, checks that both methods agree, plan metrics, figures |
| `report.py` | `LambdaReport` | numbers and figures for the report at a chosen λ ([docs/classical_report.md](../../docs/classical_report.md)) |
| `tsp.py` | `ExactRoute`, `Route` | delivery route from CEASA-RJ through the open CRAS (from `notebooks/tsp problem.ipynb`): exact TSP by Held–Karp (`src/core/routes.py`, shared with the quantum route solvers), checked against brute force, on the pipeline distances `inst.d` (1.35 × straight-line km) → `results/classical/tsp_routes.csv`, `figures/classical/tsp_routes.png`. Run `python -m src.classical.tsp [--tier small medium] [--sites SA026 SA054 SA149]` |
| `route_map.py` | `PlanMap` | final plan map: open CRAS, the people each newly serves (per hexagon), Planning Areas, existing facilities and the exact route from CEASA-RJ → `figures/route/final_<tier>.png`, `results/classical/final_plan_by_area.csv`. Run `python -m src.classical.route_map [--tier medium] [--sites …]` |
| `robustness.py` | `Robustness` | each variant's optimum (cutoff30_income (default), decay20_income, cutoff30_insecure, cutoff30_plan, cutoff30_pop) scored under every variant, plus the people it serves and its route → `results/classical/robustness.csv`, `figures/route/robustness_<tier>.png` ([docs/classical_report.md](../../docs/classical_report.md) Sec. 17) |
| `sensitivity.py` | `Sensitivity`, `TierSets` | how stable the plan is: the exact optimum of small and medium under the access cutoff T (20–45 min), the income slope of the weights, and ±3.5-point survey error (500 draws) → `results/classical/sensitivity_{T,beta,survey}.csv`, `sensitivity_params.json`, `figures/classical/sensitivity.png`. Run `python -m src.classical.sensitivity` (about 2 min, needs `data/`) |
| `vrp.py` | `FleetRouting` | vehicle-routing extension: a fleet from CEASA-RJ to all 58 existing kitchens and restaurants plus the new CRAS, OR-Tools (joint), one run per Planning Area, and one uncapacitated truck → `results/classical/vrp_routes.csv`, `vrp_summary.json`, `figures/route/vrp.png`. Run `python -m src.classical.vrp [--trucks 5 --capacity 14 --solutions 5000]` (about 5 min) |
| `tradeoff.py` | `Tradeoff` | coverage vs delivery route: every set of open CRAS scored on F(S) and on its exact route km (all orders, checked against Held–Karp), the exact Pareto front, and the QUBO's delivery-cost weight β swept from 0 to 5 → `results/classical/tradeoff_<tier>.csv` (all47: front only), `tradeoff_beta_<tier>.csv`, `figures/classical/tradeoff.png`. Run `python -m src.classical.tradeoff [--tier small medium all47]` |

## Coverage vs delivery route (`tradeoff.py`)

Opening the CRAS that reach the most food-insecure residents (S*) also gives the longest route from CEASA-RJ. The exact front shows what each km buys:

| Tier | S*: residents, route | Knee of the front | Change |
|---|---|---|---|
| small (3 of 10) | SA149 + SA054 + SA026: 53,924, 135.6 km | SA054 + SA008 + SA026: 49,271, 68.4 km | −50 % km, −8.6 % residents |
| medium (4 of 20) | SA149 + SA026 + SA013 + SA003: 78,709, 131.6 km | SA027 + SA026 + SA013 + SA003: 74,908, 65.4 km | −50 % km, −4.8 % residents |
| all 47 (4 of 47) | same as medium | same as medium | −50 % km, −4.8 % residents |

- **Swapping SA149 for SA027 halves the delivery route and keeps 95 % of the coverage.** SA149 is the far leg: 43–55 km from its neighbours on the route.
- **The QUBO's delivery cost works as a proxy.** Its distance term (Σ d₀ⱼ + Σ dⱼₖ, not a tour) correlates 0.96–0.98 with the exact route km. On small and medium every β-sweep optimum lies on the exact front (3 and 4 distinct sets); on all 47 CRAS, 5 of 8 do.
- β = 0.1 (medium) or 0.15 (small) is enough to pick the knee. Quantum runs at these points are in [src/quantum/README.md](../quantum/README.md#coverage-vs-route-trade-off).

## Vehicle routing: the whole network (`vrp.py`)

The approach plan's routing extension. With 3–4 new CRAS the route is trivial; serving every food site from CEASA-RJ is a capacitated vehicle-routing problem (CVRP) with 62 stops: the 58 existing kitchens and restaurants plus the 4 new CRAS of the all-47 optimum.

**Assumptions** (the data has no trucks, loads or demand): one drop per stop (`meals_served` is cumulative and missing for the restaurants), 14 drops per truck, up to 5 trucks, distances 1.35 × straight-line km as everywhere else. OR-Tools routing, cheapest-arc start then guided local search stopped after 5,000 solutions, so the routes are the same on every run (a good heuristic, not a proof of optimality; about 5 min in all). RP03 and RP05 lie just outside the municipality; the by-area baseline puts each in the Planning Area of its nearest stop.

| Plan | Trucks | Total km |
|---|---|---|
| **Joint routing (OR-Tools)** | 5 | **376** |
| One depot run per Planning Area (same solver) | 7 | 471 |
| One truck, no capacity (reference, ≈ lower bound) | 1 | 294 |

- **Routing the network jointly saves 95 km (20 %) and 2 trucks** against splitting deliveries by Planning Area.
- The capacity limit costs 82 km over a single unlimited truck: every extra truck repeats the trip out of Irajá.
- Map of the joint routes: `figures/route/vrp.png`.
- **Quantum part:** a whole truck route needs 100–196 qubits in the position encoding, so BF-DCQO re-optimises a 4-stop window of each route (16 qubits), see [src/quantum/README.md](../quantum/README.md#vehicle-routing-windows-vrp_bfdcqopy).
