"""Final plan map: the open CRAS, who they newly serve, and the delivery route from CEASA-RJ.

Reuses the existing tools instead of rebuilding anything:
  - src.model.instance: the tier's instance, its new30 coverage (hexagon newly within
    T min of site j and of no existing facility), food-insecure residents per hexagon;
  - src.classical.tsp: the exact route (Held-Karp on the pipeline distances inst.d);
  - results/network/reference_optima.csv: the exact optimum of each tier;
  - the map conventions of src/exploration/network.py (gold star depot, triangle CRAS,
    blue existing facilities, pale "already served") and the Planning Area outlines of
    src/exploration/eda.py (lon/lat with the latitude aspect correction).

Usage (from the repository root):
    python -m src.classical.route_map                    # small and medium optima
    python -m src.classical.route_map --tier medium --sites SA149 SA043 SA026 SA003

Writes figures/route/final_<tier>.png and results/classical/final_plan_by_area.csv
(newly served residents and food-insecure residents per Planning Area, per tier).
Route lines are straight segments between stops; their length is the road estimate
(detour factor x straight-line km), not a street-level path.
"""
import argparse
import json

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from src.classical.tsp import optimum_sites, route
from src.model.instance import DEFAULT_VARIANT, load, newly_served
from src.paths import DATA, FIGURES, RESULTS

# categorical palette of the dataviz skill, fixed order, never cycled (8 slots: at most 8 distinct sites per figure)
SITE_COLOURS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
SERVED_NOW, NOT_SERVED, OVERLAP = "#d4dbe3", "#efefef", "#3a3a3a"
INK, INK_2 = "#1f1f1f", "#5c5c5c"
HEX = 9  # marker size that tiles the H3 res-9 hexagons at this figure size

hexes = pd.read_csv(DATA / "hexagons.csv")
fac = pd.read_csv(DATA / "public_facilities.csv").set_index("facility_id")
depot = pd.read_csv(DATA / "depot.csv").iloc[0]
tt = pd.read_csv(DATA / "travel_times_bus_rail.csv", index_col="hex_id")
areas = json.loads((DATA / "planning_areas.geojson").read_text())
existing = fac.index[fac.existing_food_facility == 1]
assert (tt.index == hexes.hex_id).all(), "travel-time rows must follow hexagons.csv"


def planning_areas(ax):
    """Planning Area outlines and labels (as in src/exploration/eda.py base_map)."""
    for f in areas["features"]:
        for poly in f["geometry"]["coordinates"]:
            ring = np.array(poly[0])
            ax.plot(ring[:, 0], ring[:, 1], color=INK_2, lw=0.6, zorder=1)
        area = lambda r: abs(np.dot(r[:, 0], np.roll(r[:, 1], 1)) - np.dot(r[:, 1], np.roll(r[:, 0], 1)))
        c = max((np.array(p[0]) for p in f["geometry"]["coordinates"]), key=area).mean(axis=0)
        ax.text(*c, f"AP{f['properties']['codapnum']}", fontsize=11, weight="bold", color=INK_2, alpha=0.7,
                ha="center", va="center", zorder=1)
    ax.set_aspect(1 / np.cos(np.radians(-22.9)))
    ax.set_xticks([])
    ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)


def outward(prev, here, nxt, centre):
    """Label offset (points) on the outer side of the route at a stop: away from the chord
    between its two neighbours, or from the loop's centre if the stop lies on that chord."""
    chord = nxt - prev
    t = np.clip(np.dot(here - prev, chord) / (np.dot(chord, chord) or 1), 0, 1)
    v = here - (prev + t * chord)
    if np.linalg.norm(v) < 1e-3:
        v = here - centre
    return 25 * np.sign(v[0]), 40 * (1 if v[1] >= 0 else -1)


def by_area(inst, S):
    """Newly served residents and food-insecure residents per Planning Area."""
    hit = inst.new30[:, S].any(axis=1)
    df = pd.DataFrame({"planning_area": hexes.planning_area, "residents_new": inst.pop * hit,
                       "food_insecure_new": inst.insecure * hit})
    return df.groupby("planning_area", as_index=False).sum()


def draw_plan(ax, inst, sites, colours=None, detail=True, hex_size=HEX, legend=True):
    """Draw one plan on `ax`: coverage per open CRAS, Planning Areas, existing facilities, route.

    colours maps site id -> colour (default: SITE_COLOURS in the order of `sites`); pass the same
    mapping to several panels so a CRAS keeps its colour. detail=False labels only "order. site".
    Returns residents and food-insecure residents newly served, the route and T.
    """
    colours = colours or dict(zip(sites, SITE_COLOURS))
    S = [inst.sites.index(s) for s in sites]
    T = inst.meta["access"]["T_min"]
    served_now = (tt[existing] <= T).any(axis=1).to_numpy()
    reach = inst.new30[:, S]
    n = reach.sum(axis=1)
    residents, insecure = newly_served(inst, S)
    r = route(inst, sites)
    scale = 1 if detail else 0.6

    ax.scatter(hexes.lon, hexes.lat, s=hex_size, marker="h", linewidths=0, zorder=0,
               c=np.where(served_now, SERVED_NOW, NOT_SERVED))
    for k, site in enumerate(sites):
        only = (n == 1) & reach[:, k]
        ax.scatter(hexes.lon[only], hexes.lat[only], s=hex_size, marker="h", linewidths=0, c=colours[site], zorder=0)
    ax.scatter(hexes.lon[n > 1], hexes.lat[n > 1], s=hex_size, marker="h", linewidths=0, c=OVERLAP, zorder=0)
    planning_areas(ax)
    ax.scatter(fac.loc[existing].lon, fac.loc[existing].lat, s=9 * scale, c="#1f4e8c", zorder=3)

    lonlat = {s: (fac.at[s, "lon"], fac.at[s, "lat"]) for s in sites} | {"CEASA": (depot.lon, depot.lat)}
    path = np.array([lonlat[s] for s in r["stops"]])
    ax.plot(path[:, 0], path[:, 1], c=INK, lw=2 * scale, zorder=4, solid_capstyle="round")
    for (x0, y0), (x1, y1), km in zip(path[:-1], path[1:], r["legs_km"]):
        mx, my = (x0 + x1) / 2, (y0 + y1) / 2
        ax.annotate("", xy=(mx + (x1 - x0) * 0.02, my + (y1 - y0) * 0.02), xytext=(mx, my), zorder=5,
                    arrowprops=dict(arrowstyle="-|>", color=INK, lw=2 * scale, mutation_scale=16 * scale))
        if detail:
            ax.annotate(f"{km:.0f} km", (mx, my), xytext=(0, -12), textcoords="offset points", fontsize=8,
                        color=INK_2, ha="center", zorder=5,
                        bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.85))
    for order, s in enumerate(r["stops"][1:-1], start=1):
        k = sites.index(s)
        dx, dy = outward(path[order - 1], path[order], path[order + 1], path[:-1].mean(axis=0))
        out_dir = (dx * scale, dy * scale)
        text = (f"{order}. {s}\n{inst.pop[reach[:, k]].sum() / 1e3:,.0f} k residents\n"
                f"{inst.insecure[reach[:, k]].sum() / 1e3:,.1f} k food-insecure") if detail else f"{order}. {s}"
        ax.scatter(*lonlat[s], s=170 * scale, marker="^", color=colours[s], edgecolor="white", linewidth=2 * scale,
                   zorder=6)
        ax.annotate(text, lonlat[s], xytext=out_dir, textcoords="offset points", fontsize=8 if detail else 7,
                    color=INK, zorder=7, ha="left" if out_dir[0] >= 0 else "right",
                    va="bottom" if out_dir[1] >= 0 else "top",
                    arrowprops=dict(arrowstyle="-", color=colours[s], lw=1),
                    bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=colours[s], lw=1.2, alpha=0.92))
    ax.scatter(depot.lon, depot.lat, s=380 * scale, marker="*", c="gold", edgecolor=INK, zorder=8)
    if detail:
        ax.annotate("CEASA-RJ", (depot.lon, depot.lat), xytext=(10, 8), textcoords="offset points",
                    fontsize=9, weight="bold", color=INK, zorder=8)

    if legend:
        handles = ([Line2D([], [], ls="", marker="*", ms=15, mfc="gold", mec=INK),
                    Line2D([], [], c=INK, lw=2), Line2D([], [], ls="", marker="o", ms=4, color="#1f4e8c")]
                   + [Patch(fc=colours[s]) for s in sites]
                   + [Patch(fc=OVERLAP)] * bool((n > 1).any())
                   + [Patch(fc=SERVED_NOW), Patch(fc=NOT_SERVED, ec="#cccccc")])
        labels = (["CEASA-RJ depot", f"delivery route, {r['km']:.0f} km (road estimate)",
                   "existing kitchen / popular restaurant"]
                  + [f"newly served only by {s}" for s in sites]
                  + ["newly served by 2+ open CRAS"] * bool((n > 1).any())
                  + [f"already within {T} min of an existing facility", f"not within {T} min"])
        ax.legend(handles, labels, loc="lower left", fontsize=8, frameon=False)
    return {"residents": residents, "insecure": insecure, "route": r, "T": T, "overlap": bool((n > 1).any())}


def draw(tier, variant, sites):
    inst = load(tier, variant)
    fig, ax = plt.subplots(figsize=(13, 7.6))
    st = draw_plan(ax, inst, sites)
    r, T = st["route"], st["T"]
    ax.set_title(f"+{st['insecure'] / 1e3:,.1f} k food-insecure residents ({st['residents'] / 1e3:,.0f} k residents) "
                 f"newly within {T} min of food\n", fontsize=14, color=INK, loc="left", weight="bold")
    ax.text(0, 1.0, f"{len(sites)} CRAS opened ({tier} tier, exact optimum of {variant}), "
            f"supplied from CEASA-RJ on one {r['km']:.0f} km loop",
            transform=ax.transAxes, fontsize=10, color=INK_2, va="bottom")
    out = FIGURES / "route"
    out.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(out / f"final_{tier}.png", dpi=170)
    plt.close(fig)

    table = by_area(inst, [inst.sites.index(s) for s in sites])
    table.insert(0, "tier", tier)
    table.insert(1, "sites", " ".join(sites))
    print(f"{tier}: {' -> '.join(r['stops'])} {r['km']:.1f} km; newly served {st['residents']:,.0f} residents, "
          f"{st['insecure']:,.0f} food-insecure -> {out / f'final_{tier}.png'}")
    return table


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tier", nargs="+", default=["small", "medium"])
    ap.add_argument("--variant", default=DEFAULT_VARIANT)
    ap.add_argument("--sites", nargs="+", help="facility ids to open (default: the tier's exact optimum)")
    args = ap.parse_args()
    tables = [draw(t, args.variant, args.sites or optimum_sites(t, args.variant)) for t in args.tier]
    out = RESULTS / "classical" / "final_plan_by_area.csv"
    pd.concat(tables).to_csv(out, index=False, float_format="%.0f")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
