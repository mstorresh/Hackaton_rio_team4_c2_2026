# Data and exploratory analysis

What the challenge data says about Rio, and how each finding shaped the model. This page gathers the exploratory analysis and the territorial network in one place. The figure-by-figure notes are kept in [eda_analysis.md](eda_analysis.md), and the network walk-through in [network_design.md](network_design.md).

Figures come from `python -m src.eda.eda` (`figures/eda/`) and `python -m src.eda.network 30` (`figures/network/`); both need the challenge data in `data/` ([data/read-data.md](../data/read-data.md)).

## 1. The data

| File | Content | Used for |
|---|---|---|
| `hexagons.csv` | 6,167 populated H3 hexagons (about 0.1 km² each): population, per-capita income proxy, Planning Area, coordinates | the communities, their weights |
| `food_insecurity_by_planning_area.csv` | EBIA survey 2024, about 400 households per Planning Area: secure, mild, moderate, severe (%) | calibrating the weights |
| `prices.csv` | DIEESE basic food basket, R$ 723.75 per adult per month | the income ratio in the weights |
| `travel_times_bus_rail.csv` | walking + public-transport minutes from each hexagon to each facility; blank = not reachable within 60 min | access |
| `public_facilities.csv` | 53 community kitchens, 5 popular restaurants (the existing food facilities), 47 CRAS (the candidates), other public facilities | existing coverage, candidate sites |
| `depot.csv`, `tiers.json` | the CEASA-RJ depot in Irajá; the small (10 sites, open 3) and medium (20 sites, open 4) candidate lists | distances, instances |
| `food_outlets.csv` | 2,872 OpenStreetMap outlets, fresh or ultra-processed | food environment (sensitivity variant only) |
| `census_tracts.csv`, `hex_tract_shares.csv`, `planning_areas.geojson` | income at tract level, tract–hexagon shares, area borders | exploration and maps only |

How the columns become the model is drawn in [methods_overview.md](methods_overview.md), section 1.

## 2. People, income and food insecurity

![Population and income maps](../figures/eda/01_population_income_map.png)

| Planning Area | Population | Income per capita (R$) | Residents below the food basket* | Moderate + severe food insecurity |
|---|---|---|---|---|
| AP1 Centre | 0.29 M | 1,307 | 35 % | 18.1 % |
| AP2 South Zone | 0.88 M | 4,073 | 12 % | 8.0 % |
| AP3 North Zone | 2.09 M | 1,144 | 31 % | **22.4 %** (≈ 469 k people) |
| AP4 Barra / Jacarepaguá | 1.11 M | 2,452 | 18 % | 5.8 % |
| AP5 West Zone | 1.84 M | **887** | **41 %** | 16.3 % (≈ 300 k people) |

\* Residents of hexagons whose per-capita income is below the food basket; our threshold, not an official poverty line.

- **Need is concentrated.** AP3 and AP5 hold about 80 % of the city's food-insecure residents, and they are the poorest areas.
- **Food insecurity is known only per Planning Area.** It is surveyed in 5 areas, about 400 households each, so each rate carries ±3–4 points of error. Inside an area, income is the only signal of where need concentrates. The model therefore spreads each area's survey rate over its hexagons with a logistic function of income, calibrated so the area total matches the survey ([algorithms.md](algorithms.md#1-the-model)).
- **Hexagons are very unequal in size.** Most have fewer than 2,000 residents, and a few have more than 8,000, so every count is weighted by population.

![Food insecurity by Planning Area](../figures/eda/03_food_insecurity.png)

## 3. Food environment

![Food outlets](../figures/eda/04_food_outlets_map.png)

| Planning Area | Fresh outlets per 10 k residents | Ultra-processed per fresh outlet |
|---|---|---|
| AP1 | 1.36 | **6.08** (food swamp) |
| AP2 | 2.29 | 2.56 |
| AP3 | 1.30 | 1.70 |
| AP4 | 1.13 | 3.22 |
| AP5 | **0.56** (food desert) | 0.96 |

- **19.4 % of residents (1.2 M) live more than 1 km from a fresh-food outlet.**
- **The poor are both poorer and farther from fresh food.** Poor hexagons spread up to 4–7 km away, while rich ones almost all lie within 1 km.
- **Caveat:** OpenStreetMap misses most street markets (feiras livres), which matter most in the periphery. That is why the food environment enters only a sensitivity variant (`cutoff30_plan`), not the default weights.

![Access to fresh food against income](../figures/eda/05_fresh_access_vs_income.png)

## 4. Access by public transport

![Travel time to the nearest food facility](../figures/eda/07_travel_time_maps.png)

| Share of residents within | Existing 58 facilities | + all 47 CRAS |
|---|---|---|
| 15 min | 17.7 % | 30.3 % |
| 30 min | **63.7 %** | **84.3 %** |
| 45 min | 90.8 % | 97.5 % |
| 60 min | 97.8 % | 99.5 % |

- **30 minutes is where the CRAS make the biggest difference.** The gap between today and "all CRAS open" is largest in the 20–35 minute band, so the model uses a 30-minute cutoff, with a smooth decay as a sensitivity check.
- **82.7 % of hexagon-to-facility travel times are blank** (not reachable within 60 minutes). They count as no access and are never dropped.
- **Returns diminish fast.** The 10 small-tier sites already close most of the gap to "all 47 CRAS". This is what makes choosing p sites a real optimisation problem.

![Coverage curves](../figures/eda/08_coverage_curves.png)

## 5. The candidates: who each one can newly serve

![Facilities, candidates and depot](../figures/eda/06_facilities_map.png)

![Population reached by each candidate](../figures/eda/09_candidates_reach.png)

A site's real value is the people it reaches who reach no existing kitchen or restaurant within 30 minutes:

- **Raw reach is misleading.** SA045 reaches 469 k residents, but only 111 k are new and none is below the food basket. SA073 reaches 272 k, all already served.
- **High new reach, low vulnerability:** SA054 (Copacabana, 326 k new) and SA027 (Botafogo, 271 k), both in the rich South Zone.
- **Best for vulnerable residents:** SA013 (Rocinha), SA003 (Ramos), SA149 (Paciência), SA008, SA066, SA146.
- **Almost no gain:** SA073, SA007 and SA010, next to existing kitchens in the North Zone.

![Overlap between candidates](../figures/eda/10_candidate_overlap.png)

- **Sites overlap.** SA054 and SA027 share most of their new residents, so opening both counts the same people twice. Picking the best sites one by one does not give the best set; this pairwise overlap becomes the quadratic term of the QUBO.

## 6. The territory as a network

![The territorial network, medium tier](../figures/network/medium_network.png)

- **Nodes:**
  - the CEASA-RJ depot (supplier);
  - the candidate CRAS;
  - the 58 existing food facilities;
  - the 6,167 hexagons (communities).
- **Links:**
  - access: a hexagon reaches a CRAS within 30 minutes;
  - delivery: from the depot to every CRAS.
- **Coverage ceiling:** all 10 small-tier CRAS together newly reach 0.91 M residents (0.27 M of them in overlaps); all 20 medium-tier CRAS reach 1.10 M.
- **The order of opening matters.** Opening the small tier in list order, the first five (all in the West Zone) reach 261 k residents; SA054 alone then adds 326 k. The best combination is not obvious from the map, which is why it is optimised ([network_design.md](network_design.md)).
- **Access and delivery pull apart.** The West Zone CRAS (SA043, SA066, SA149, SA146), which serve the poorest areas of the city, are 24–37 km from CEASA-RJ in a straight line.

## 7. What this means for the model

| Finding | Modelling decision |
|---|---|
| Only hexagons have population, income and travel times | communities = the 6,167 hexagons |
| Existing kitchens already serve 63.7 % within 30 min | a site counts only residents not already served (the gain over existing facilities) |
| Food insecurity known only per Planning Area | weights = estimated food-insecure residents per hexagon, spread by income and calibrated to the survey |
| Blank travel times mean "over 60 minutes" | blank = no access, never dropped |
| Sites overlap | pairwise overlap terms in the QUBO; three-body terms as a check |
| Vulnerable areas are far from the depot | delivery cost as an optional QUBO term, plus a separate exact route and a coverage vs route trade-off |
| C(10, 3) = 120 and C(20, 4) = 4,845 sets | exact optima for every tier: every quantum run is graded against the truth |
| No road network | distance = 1.35 × straight-line km (stated assumption) |

## 8. Data caveats

- Food insecurity is surveyed only for 5 Planning Areas, and the survey counts households, not residents.
- Income is a household-head proxy; 132 hexagons (13 k residents) have none and take the mean of their 6 nearest neighbours.
- OpenStreetMap under-counts food outlets, street markets above all.
- Metro, VLT, SuperVia and ferry times are approximate; bus and BRT timetables are real.
- There are no capacities, costs or road distances.

All the caveats, and what each one does to the results: [limitations.md](limitations.md).
