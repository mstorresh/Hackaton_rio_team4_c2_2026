# Classical solvers

Exact solvers for formulation C: choose which candidate CRAS to open, with a cost λ per opened CRAS. The maths and the results are in [docs/classical.md](../../docs/classical.md).

```bash
python -m src.classical.run    # both tiers, λ = 0 … 25,000 → results/classical/, figures/classical/
```

| File | Content |
|---|---|
| `instance.py` | builds the problem: food insecurity per hexagon, people already served by kitchens/restaurants, communities and weights |
| `brute_force.py` | exact: evaluates all 2^N subsets (1,024 small, 1,048,576 medium) |
| `ilp.py` | exact: integer linear program (maximal covering with a cost per site), CBC via PuLP |
| `run.py` | λ sweep, checks that both methods agree, plan metrics, figures |
| `report.py` | numbers and figures for the report at a chosen λ ([docs/classical_report.md](../../docs/classical_report.md)) |
| `tsp.py` | delivery route from CEASA-RJ through the open CRAS (from `notebooks/tsp problem.ipynb`): exact TSP by Held–Karp, checked against brute force, on the pipeline distances `inst.d` (1.35 × straight-line km) → `results/classical/tsp_routes.csv`, `figures/classical/tsp_routes.png`. Run `python -m src.classical.tsp [--tier small medium] [--sites SA026 SA054 SA149]` |
| `route_map.py` | final plan map: open CRAS, the people each newly serves (per hexagon), Planning Areas, existing facilities and the exact route from CEASA-RJ → `figures/route/final_<tier>.png`, `results/classical/final_plan_by_area.csv`. Run `python -m src.classical.route_map [--tier medium] [--sites …]` |
| `robustness.py` | each variant's optimum (cutoff30_income (default), decay20_income, cutoff30_insecure, cutoff30_plan, cutoff30_pop) scored under every variant, plus the people it serves and its route → `results/classical/robustness.csv`, `figures/route/robustness_<tier>.png` ([docs/classical_report.md](../../docs/classical_report.md) Sec. 17) |
| `tradeoff.py` | coverage vs delivery route: every set of open CRAS scored on F(S) and on its exact route km (all orders, checked against Held–Karp), the exact Pareto front, and the QUBO's delivery-cost weight β swept from 0 to 5 → `results/classical/tradeoff_<tier>.csv` (all47: front only), `tradeoff_beta_<tier>.csv`, `figures/classical/tradeoff.png`. Run `python -m src.classical.tradeoff [--tier small medium all47]` |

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
