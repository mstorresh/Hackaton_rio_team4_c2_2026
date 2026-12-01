# Limitations and assumptions

One place for everything a reader should discount when reading our results: the limits of the data (challenge statement, Section 2.5), the modelling choices we made, and the limits of the quantum evidence. Details are in the linked documents.

## 1. Data (from the challenge kit)

| Limitation | Effect on our results | What we do |
|---|---|---|
| **Food insecurity is known only for the 5 Planning Areas** (about 400 households each, ±3–4 points). | Variation inside an area must be modelled. | Spread each area's survey rate over its hexagons with a logistic function of income, calibrated so each area matches the survey (`cutoff30_income`, [qubo_design.md](qubo_design.md) decision 6). The survey counts households; we apply it to residents. |
| **Income is a proxy:** household-head income turned into a per-capita value; 132 hexagons (13 k residents) have none. | Weights in poor and rich areas carry this error. | Missing income: mean of the 6 nearest hexagons (decision 7). |
| **OpenStreetMap under-counts food outlets;** street markets (feiras livres) are mostly missing. | Food-desert and food-swamp scores are unreliable, mostly in the periphery where markets matter most. | The food environment is in the `cutoff30_plan` weighting only, as a sensitivity check, not in the default (see section 2). |
| **Metro, VLT, SuperVia and ferry times are approximate** (assumed speeds and headways); bus and BRT timetables are real. | Access near rail and ferry lines may be over- or under-stated. | Not corrected; named here. |
| **Blank travel times** (about 83 % of hexagon → facility cells) mean "not reachable within 60 min". | — | Treated as no access, never dropped. |
| **No road distances, capacities or costs** for new facilities. | Route km and fleet sizes are estimates. | See section 2. |
| **RP03 and RP05** (popular restaurants) lie just outside the municipality and have no Planning Area. | — | Kept as delivery stops; the "one run per Planning Area" routing baseline puts each in the area of its nearest stop. |

## 2. Modelling choices

- **Access is a 30-minute cutoff by public transport.** A resident at 31 minutes counts as not served. A smooth decay (`decay20_*`) is kept as a sensitivity check; it gives the same optimum on small and medium ([qubo_design.md](qubo_design.md)).
- **Food deserts and swamps are not in the default weights.** The default weight is a hexagon's estimated food-insecure residents; the challenge's food-environment terms (few fresh outlets nearby, or many ultra-processed ones) enter only `cutoff30_plan`. Reasons: the OpenStreetMap under-count above, and the default objective then equals the headline "food-insecure residents newly within 30 min". Under `cutoff30_plan` the medium-tier optimum changes one site (SA013 → SA043); `src/classical/robustness.py` scores every weighting's plan under every other.
- **Facilities have no capacity.** Coverage counts every resident within 30 minutes, however many a site would serve.
- **The number of sites p is fixed** (3 small, 4 medium and all 47), as the challenge suggests; the classical report also solves a version with a cost per site instead.
- **Distance = 1.35 × straight-line km** (a detour factor, not a road network) for the QUBO's delivery term, the route and the fleet.
- **Delivery-route term in the QUBO is a proxy** (Σ d₀ⱼ + Σ dⱼₖ, not a tour). It correlates 0.96–0.98 with the exact route km ([src/classical/README.md](../src/classical/README.md)).
- **Vehicle routing** (`src/classical/vrp.py`): one drop per stop (`meals_served` is cumulative and missing for restaurants), 14 drops per truck, up to 5 trucks. OR-Tools is a heuristic: good routes, no optimality proof.

## 3. The quantum evidence

- **The problem is classically easy at every size here.** An ILP solves all 47 CRAS exactly in about 0.1 s, at any p we tried. Greedy finds the exact optimum on small, medium, n22 and all 47 at p = 4; it misses by about 1 % only at p = 7–8 under the `cutoff30_insecure` and `cutoff30_plan` weightings, where the quantum decomposition does find the optimum. The quantum runs show a complete, verified workflow, not an advantage.
- **Almost every run is a noiseless statevector simulation** (Qiskit Aer or Ket, double precision). The exception is small-tier penalty QAOA, run on IBM noise models and on the real `ibm_fez` device (depth 1: P(opt) 0.0425, 5× a random valid set; [results.md](results.md#7-hardware)). Compiled for IBM's heavy-hex layout, the circuits need 35–5,715 CX: only shallow XY-QAOA is plausible on current devices, and one BF-DCQO round on 20 qubits needs about 5,700 CX ([hardware resource estimate](../src/quantum/README.md#hardware-resource-estimate-hardwarepy)).
- **The Dicke initial state of XY-QAOA is loaded exactly,** not compiled; a Bärtschi–Eidenbenz circuit would add about 5·N·p CX.
- **The pairwise QUBO is an approximation** of the coverage objective. It matches the true optimum on every tier, but not in one Planning Area of the all-47 decomposition (AP2, ratio 0.994); the three-body terms fix that case, and with p = 4 a fourth-order term still remains.
- **BF-DCQO's answer is its lowest-energy shot,** not a proof of optimality. At 22 qubits and on one route window the bias field settles on a near-optimal state, and only the kept best shot returns the optimum. With the site-selection settings it missed one route window (+4 % km); the route settings (h_x 0.5, A 1.0) were then tuned on the same 7 route instances they are scored on, so the 7-of-7 route result is in-sample ([src/quantum/README.md](../src/quantum/README.md)).
- **The all-47 decomposition at p = 4 recovers the medium-tier optimum,** which is weak evidence on its own; the p = 7–8 runs are the stronger test. Splitting by Planning Area is a heuristic: keeping each area's own best 4 loses one p = 8 optimum, and keeping sites by area size recovers it, but neither rule is guaranteed.
- **Settings were tuned on the small tier** (Gibbs objective, h_x = 0.25), so the medium tier and the scaling series are the out-of-sample evidence.
