"""Map data and styling shared by every map of the project (EDA, classical plans, quantum decomposition).

City holds the data a map needs (hexagons, facilities, depot, travel times, Planning Area outlines). It is
read from data/ once, on first use, so importing this module does not need data/:

    from src.core.maps import City, planning_areas, SITE_COLOURS
    city = City.load()
    from src.core.maps import fac, depot        # the same tables, as module attributes (loaded lazily)

Conventions: gold star = CEASA-RJ depot, triangles = CRAS, blue dots = existing kitchens and popular
restaurants, pale grey-blue = already within T minutes of an existing facility.
"""
import json
from dataclasses import dataclass
from functools import cache

import numpy as np
import pandas as pd

from src.core.paths import DATA

# categorical palette of the dataviz skill, fixed order, never cycled (8 slots: at most 8 distinct sites per figure)
SITE_COLOURS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
SERVED_NOW, NOT_SERVED, OVERLAP = "#d4dbe3", "#efefef", "#3a3a3a"
INK, INK_2 = "#1f1f1f", "#5c5c5c"
HEX = 9  # marker size that tiles the H3 res-9 hexagons on a 13 x 7.6 in map


@dataclass(frozen=True)
class City:
    """The tables every map uses, read once from data/."""
    hexes: pd.DataFrame          # hexagons.csv, one row per H3 hexagon
    fac: pd.DataFrame            # public_facilities.csv, indexed by facility_id
    depot: pd.Series             # depot.csv, the CEASA-RJ wholesale market
    tt: pd.DataFrame             # travel_times_bus_rail.csv: minutes from each hexagon (rows) to each facility
    areas: dict                  # planning_areas.geojson

    @classmethod
    @cache
    def load(cls):
        hexes = pd.read_csv(DATA / "hexagons.csv")
        tt = pd.read_csv(DATA / "travel_times_bus_rail.csv", index_col="hex_id")
        assert (tt.index == hexes.hex_id).all(), "travel-time rows must follow hexagons.csv"
        return cls(hexes=hexes, fac=pd.read_csv(DATA / "public_facilities.csv").set_index("facility_id"),
                   depot=pd.read_csv(DATA / "depot.csv").iloc[0], tt=tt,
                   areas=json.loads((DATA / "planning_areas.geojson").read_text()))

    @property
    def existing(self):
        """Ids of the existing food facilities: 53 community kitchens and 5 popular restaurants."""
        return self.fac.index[self.fac.existing_food_facility == 1]


def __getattr__(name):
    """Module attributes hexes, fac, depot, tt, areas, existing: the City tables, loaded on first use."""
    if name in {"hexes", "fac", "depot", "tt", "areas", "existing"}:
        return getattr(City.load(), name)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def planning_areas(ax):
    """Planning Area outlines and labels on lon/lat axes, with the latitude aspect correction."""
    for f in City.load().areas["features"]:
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
