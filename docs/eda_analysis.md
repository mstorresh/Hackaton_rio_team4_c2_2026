# EDA analysis – Challenge 2 (food-security infrastructure, Rio de Janeiro)

Produced by [`src/exploration/eda.py`](../src/exploration/eda.py). All numbers come from [`figures/eda/summary.txt`](../figures/eda/summary.txt) and [`candidates_summary.csv`](../figures/eda/candidates_summary.csv).

**How the maps are drawn.** Every map uses the `lat`/`lon` columns of the CSV files. Each H3 hexagon (`hexagons.csv`) is drawn as a point at its centre, coloured by the variable shown, so the maps show the populated part of the city only (white = no residents). Black lines are the five Planning Area (AP) borders from `planning_areas.geojson`. Distances are computed with the planar `x_km`/`y_km` columns, not with lat/lon.

---

## 1. Population and income

### Fig. 01 – Population density and income maps

![Population and income maps](../figures/eda/01_population_income_map.png)

- **Left: residents per km² (log scale).** Density is highest in AP3 (North Zone), AP1 (Centre) and AP2 (South Zone), with 10⁴–10⁵ res/km². AP5 (West Zone) is large and less dense, with dense pockets around Campo Grande, Bangu and Santa Cruz. The big white areas are the Tijuca and Pedra Branca massifs, which have no residents.
- **Right: per-capita income proxy (log scale, red = poor, green = rich).** Income has a clear geography. The coast of AP2 and AP4 (South Zone, Barra) is rich (> R$ 5,000). AP5 and much of AP3 are red (< R$ 1,000).
- **Takeaway:** the most populated areas and the poorest areas overlap in AP3 and AP5. That is where new facilities can reach many vulnerable people.

### Fig. 02 – Distributions

![Population and income distributions](../figures/eda/02_population_income_distributions.png)

- **Left: residents per hexagon** (log y-axis). Very skewed: most hexagons have fewer than 2,000 residents, a few have more than 8,000 (dense favelas and apartment blocks). Hexagons must be weighted by population, never counted equally.
- **Centre: per-capita income** (log₁₀ R$). The red dashed line is the DIEESE basic food basket, R$ 723.75 per adult per month. A large share of hexagons sits close to or below this line, meaning that a full food basket would take most of a resident's income.
- **Right: income by Planning Area** (boxplots, outliers hidden). AP2 (median ≈ R$ 4,000) and AP4 (≈ R$ 2,000) are rich and very unequal. AP1, AP3 and AP5 are poor and homogeneous; AP5 has the lowest median and the narrowest box.

| Planning Area | Population | Income pc (R$, pop-weighted) | Share below food basket* |
|---|---|---|---|
| AP1 (Centre) | 0.29 M | 1,307 | 35% |
| AP2 (South) | 0.88 M | 4,073 | 12% |
| AP3 (North) | 2.09 M | 1,144 | 31% |
| AP4 (Barra/Jacarepaguá) | 1.11 M | 2,452 | 18% |
| AP5 (West) | 1.84 M | **887** | **41%** |

\* Residents in hexagons whose per-capita income is below the food basket. This threshold is our modelling choice, not an official poverty line.

## 2. Food insecurity

### Fig. 03 – Food insecurity by Planning Area (EBIA scale)

![Food insecurity](../figures/eda/03_food_insecurity.png)

- Share of households in each level of the Brazilian Food Insecurity Scale (EBIA), from the 2024 Rio food-insecurity survey (about 400 households per AP).
- **AP3 is the worst**: only 54% food secure and 22.4% in moderate or severe insecurity. AP1 (18.1%) and AP5 (16.3%) follow. AP2 (8.0%) and AP4 (5.8%) are the best.
- In absolute numbers, moderate + severe insecurity affects ≈ 469 k people in AP3 and ≈ 300 k in AP5: **about 80% of the city's total**.
- **Limitation:** this is the only direct food-insecurity measure, and it exists only at AP level. Every hexagon inside an AP gets the same value, so the model needs income (Fig. 01–02) to tell neighbourhoods apart.

## 3. Food environment

### Fig. 04 – Fresh and ultra-processed outlets, distance to fresh food

![Food outlets](../figures/eda/04_food_outlets_map.png)

- **Left: fresh-food outlets** (supermarkets, greengrocers, markets, butchers…; 937 in OSM). They cluster in AP2, AP1 and the AP3 core, and are sparse in AP5.
- **Centre: ultra-processed outlets** (fast food, convenience stores, kiosks…; 1,935). They are densest along the South Zone and Barra coast (AP2, AP4) and in AP1.
- **Right: distance from each hexagon to the nearest fresh outlet.** Most of the city is within 1 km (yellow). The orange/red patches (2–7 km) are in AP5 and on the edges of AP4.
- 411 outlets fall outside the city (Niterói, Baixada Fluminense) or far from any populated hexagon. They appear on the left and centre maps but are excluded from the per-AP counts below.

| Planning Area | Fresh outlets | Ultra-processed | Fresh per 10 k residents | Ultra per fresh |
|---|---|---|---|---|
| AP1 | 39 | 237 | 1.36 | **6.08** (food swamp) |
| AP2 | 202 | 517 | 2.29 | 2.56 |
| AP3 | 273 | 464 | 1.30 | 1.70 |
| AP4 | 125 | 402 | 1.13 | 3.22 |
| AP5 | 103 | 99 | **0.56** (food desert) | 0.96 |

### Fig. 05 – Access to fresh food vs. income

![Fresh access vs income](../figures/eda/05_fresh_access_vs_income.png)

- **Left: residents by distance to the nearest fresh outlet.** Most people live within 1 km, but the tail is long: 52% live more than 0.5 km away, **19.4% (1.2 M) more than 1 km**, and 4.5% more than 2 km.
- **Right: each point is a hexagon** (income on a log scale vs. distance to fresh food). Poorer hexagons (left) spread up to 4–7 km, while rich hexagons (right) almost all sit below 1 km. **The poor are both poorer and farther from fresh food**, which is the double burden the new facilities should target.

## 4. Existing facilities, candidates and depot

### Fig. 06 – Facilities map

![Facilities map](../figures/eda/06_facilities_map.png)

- **Blue circles:** the 53 existing community kitchens. **Purple squares:** the 5 popular restaurants. **Grey triangles:** the 47 CRAS, the candidate sites for new facilities. **Red triangles:** the 10 small-tier candidates. **Orange triangles:** the 10 additional medium-tier candidates. **Gold star:** the CEASA-RJ depot in Irajá (AP3).
- The existing kitchens concentrate in AP3 and AP1. AP5 has few, spread over a large area.
- Half of the small tier (SA146, SA149, SA043, SA066, SA015) is in AP5, 24–36 km from the depot.

## 5. Access by public transport

### Fig. 07 – Travel time to the nearest food facility

![Travel time maps](../figures/eda/07_travel_time_maps.png)

- Minimum walking + public-transport time from each hexagon to a food facility, from `travel_times_bus_rail.csv`. Values above 60 min are shown as 65 (dark red).
- **Left: existing 58 facilities.** Long times (40–60+ min) in AP5, AP4 and the South Zone (the South Zone coast has few existing facilities).
- **Right: if all 47 CRAS were also opened.** Most of AP3 and AP1 turns yellow (< 20 min). AP5 improves, but large parts stay orange.

### Fig. 08 – Coverage curves

![Coverage curves](../figures/eda/08_coverage_curves.png)

- Share of the population that reaches a food facility within T minutes, for four scenarios: existing facilities only, plus the 10 small-tier CRAS, plus the 20 medium-tier CRAS, plus all 47 CRAS.

| Threshold | Existing 58 facilities | + all 47 CRAS |
|---|---|---|
| 15 min | 17.7% | 30.3% |
| 30 min | **63.7%** | **84.3%** |
| 45 min | 90.8% | 97.5% |
| 60 min | 97.8% | 99.5% |

- The gap between the curves is largest in the **20–35 min band**, so 30 min is a natural coverage threshold for the model.
- The 10 small-tier sites already close most of the gap between "existing" and "all 47 CRAS". Returns diminish fast. This is what makes "choose p sites" a real optimisation problem: the value of a site depends on which other sites are open.

## 6. Candidate sites (medium tier, 20 CRAS)

### Fig. 09 – Population reached by each candidate within 30 min

![Candidate reach](../figures/eda/09_candidates_reach.png)

Three bars per site:
- **Blue `pop_30min`:** all residents within 30 min of the site.
- **Orange `new_pop_30min`:** residents within 30 min of the site who are **not** within 30 min of any existing facility. This is the real gain.
- **Green `vulnerable_new_pop`:** new residents whose hexagon income is below the food basket.

What it shows:
- Blue bars are misleading. SA045 reaches 469 k people, but only 111 k are new and none is vulnerable. SA073 reaches 272 k, all of whom are already served.
- **High new reach, low vulnerability:** SA054 (326 k new, 18 k vulnerable) and SA027 (271 k new, 5 k vulnerable), both in the rich AP2.
- **Best for vulnerable people:** SA013 (53 k), SA003 (40 k), SA149 (34 k), SA008 (30 k), SA066 (27 k), SA146 (25 k).
- **Almost no gain:** SA073 (0 new), SA007 (5 k), SA010 (9 k), all in AP3 next to existing kitchens.

### Fig. 10 – Overlap between candidates

![Candidate overlap](../figures/eda/10_candidate_overlap.png)

- Cell (i, j) = new residents (thousands) covered by **both** candidates i and j within 30 min. The diagonal is each site's own new population (the orange bars of Fig. 09).
- Most off-diagonal cells are near zero: most candidates serve separate areas.
- **Strong overlaps:** SA054–SA027 share most of their new population. SA013 and SA045 also overlap with both. Opening SA054 and SA027 together would count the same people twice.
- **Takeaway:** picking the best sites one by one does not give the best set. This matrix is the quadratic coupling $J_{ij}$ of a coverage QUBO.

## 7. What this means for the model

1. **The objective decides the answer.** Maximising newly covered population favours AP2 (SA054, SA027). Weighting by vulnerability favours AP3/AP5 (SA013, SA003, SA149…). The weights must be defined and justified.
2. **Overlap is the quadratic term.** Fig. 10 maps onto the $J_{ij}$ couplings of a QUBO. Overlaps of three sites would need 3-body (HUBO) terms.
3. **Access vs. logistics.** The sites that matter most for vulnerable people (AP5) are the farthest from CEASA-RJ, so location and routing must be evaluated together.
4. **Instances are small enough for exact baselines.** C(10,3) = 120 and C(20,4) = 4,845 combinations, so brute force gives the true optimum for benchmarking.

## 8. Data caveats

- OpenStreetMap undercounts outlets, and street markets (*feiras livres*) are mostly missing.
- 82.7% of hexagon→facility travel times are empty (not reachable within 60 min). Metro, VLT, SuperVia and ferry times are approximate.
- Food insecurity is only available for the 5 Planning Areas.
- Income is missing for 2.1% of hexagons (filled with the median for the vulnerability flag).
- There are no capacities, costs, or depot-to-site road distances. The depot distances quoted here are straight-line km.
