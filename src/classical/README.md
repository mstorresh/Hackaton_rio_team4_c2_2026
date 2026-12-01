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
