# Territorial network – a first look

A first picture of the territory as a network, to share with the team before choosing the model. Built by [`src/exploration/network.py`](../src/exploration/network.py):

```bash
python -m src.exploration.network 30   # T = maximum travel time in minutes
```

## Nodes and links

| Nodes | What they are |
|---|---|
| **Supplier** | CEASA-RJ wholesale market (Irajá), where the food comes from |
| **Candidate CRAS** | the sites we can open: 10 (small tier) or 20 (medium tier) |
| **Existing food facilities** | 53 community kitchens + 5 popular restaurants, already open |
| **Communities** | the 6,167 populated hexagons (~0.1 km² each), with population and income |

| Links | When they exist |
|---|---|
| **Access:** community → CRAS | the trip by walking + public transport takes at most T = 30 min (`travel_times_bus_rail.csv`) |
| **Delivery:** depot → CRAS | always; this is the route the food takes (no road distances are supplied, so straight-line km for now) |

We use hexagons because they are the only unit with population, income **and** travel times. Census tracts have no travel times, and neighbourhoods or Planning Areas are too coarse.

## The network on the map

**Colours:**
- **Light blue:** people who already reach an existing kitchen or restaurant within 30 min.
- **Coloured:** people that **only one** CRAS would newly serve; the colour is that CRAS's colour.
- **Black:** people that **two or more** CRAS would serve (overlap).
- **Light grey:** people that none of the candidates reaches.

Each CRAS label shows how many new residents it could serve on its own.

### Small tier (10 candidates)

![Network, small tier](../figures/network/small_network.png)

### Medium tier (20 candidates)

![Network, medium tier](../figures/network/medium_network.png)

## What we see

- **Not every CRAS is worth opening.**
  - Some reach many new people: SA054 326 k, SA027 271 k, SA026 165 k.
  - Others almost none: SA073 0, SA007 5 k, SA010 9 k. They sit next to existing kitchens in the North Zone.
- **Overlaps (black) waste facilities.** In the South Zone, SA054 and SA027 serve almost the same people. Opening both adds little over opening one.
- **The West Zone (AP5) works like a chain.** SA146, SA149, SA066, SA043 and SA015 each serve their own area, with small overlaps between neighbours. Each one adds new people.
- **Access and delivery pull in opposite directions.** The CRAS that add most in AP5 are the farthest from CEASA-RJ: SA043, SA066, SA149 and SA146 are 24–37 km away in a straight line.
- **Coverage ceiling at 30 min:** in the small tier, all 10 CRAS together reach 0.91 M new residents (0.27 M of them in overlaps). In the medium tier, all 20 reach 1.10 M (0.40 M in overlaps).

## Opening the CRAS one at a time (k = 2 … 10)

A visual guide to how coverage grows as we add CRAS. We open the first k CRAS of the small tier, in the order of `tiers.json` (the order the challenge uses to number the sites 0..N−1), for k = 2 to 10. **This order is not optimised.** It only shows how each extra CRAS changes the map.

![Opening the CRAS one at a time](../figures/network/steps_2_to_10.png)

Each map is also available full size in [`figures/network/steps/`](../figures/network/steps/) (`step_02.png` … `step_10.png`), with labels on every CRAS.

| k | CRAS added | Newly served (total) | Gain from this CRAS |
|---|---|---|---|
| 2 | SA146 + SA149 | 118 k | 118 k |
| 3 | SA043 | 200 k | +82 k |
| 4 | SA066 | 234 k | +34 k |
| 5 | SA015 | 261 k | +27 k |
| 6 | SA054 | 586 k | **+326 k** |
| 7 | SA008 | 691 k | +104 k |
| 8 | SA027 | 739 k | +48 k (most of its 271 k is already covered by SA054) |
| 9 | SA026 | 904 k | **+165 k** |
| 10 | SA056 | 913 k | +9 k |

What the sequence shows:
- **The order matters a lot.** In this order, the first 5 CRAS (all in the West Zone) serve only 261 k people. SA054 alone adds 326 k. Opening SA054, SA026 and SA008 first would reach about 600 k with only 3 CRAS, two thirds of what all 10 reach.
- **Some CRAS add little once others are open:**
  - SA027 adds only 48 k after SA054, because they overlap (black area in the South Zone).
  - SA056 adds 9 k at the end.
  - SA066 and SA015 add about 30 k each.
- **So "how many CRAS do we need" has no single answer.** It depends on which ones we open, and finding the best combination is the optimisation problem.

## Towards the optimisation

The goal is to **open as few CRAS as possible while serving as many people as possible**: if 3 well-chosen CRAS cover almost what 10 do, the other 7 are not needed. The map already suggests it:
- overlapping CRAS are redundant;
- CRAS near existing kitchens add almost nothing.

The network gives the optimisation what it needs:
- one yes/no decision per CRAS (one qubit each);
- the access links, which say who each CRAS serves and where they overlap;
- the delivery links for the route.

How to weigh people (everyone vs. the most vulnerable) and how many CRAS to open is the next discussion.
