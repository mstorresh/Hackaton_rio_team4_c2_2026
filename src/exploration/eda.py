"""EDA for Challenge 2 (food-security infrastructure, Rio de Janeiro).

Run from the repository root:  python -m src.exploration.eda
Writes figures to figures/eda/ and a text summary to figures/eda/summary.txt.
"""
import json

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LogNorm

from src.paths import DATA, FIGURES

D = DATA
OUT = FIGURES / "eda"
OUT.mkdir(parents=True, exist_ok=True)
HEX_KM2 = 0.105  # H3 res 9 average area
plt.rcParams.update({"figure.dpi": 130, "savefig.bbox": "tight", "font.size": 9})

hexes = pd.read_csv(D / "hexagons.csv")
tracts = pd.read_csv(D / "census_tracts.csv")
outlets = pd.read_csv(D / "food_outlets.csv")
fac = pd.read_csv(D / "public_facilities.csv")
fi = pd.read_csv(D / "food_insecurity_by_planning_area.csv")
depot = pd.read_csv(D / "depot.csv").iloc[0]
tt = pd.read_csv(D / "travel_times_bus_rail.csv", index_col="hex_id")
tiers = json.loads((D / "tiers.json").read_text())
areas = json.loads((D / "planning_areas.geojson").read_text())

assert (tt.index == hexes.hex_id).all(), "travel-time rows must follow hexagons.csv"
pop = hexes.population_2022.to_numpy()
existing = fac.loc[fac.existing_food_facility == 1, "facility_id"].tolist()
cras = fac.loc[fac.subtype == "CRAS", "facility_id"].tolist()
small, medium = tiers["small"]["candidate_sites"], tiers["medium"]["candidate_sites"]
lines = []


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    lines.append(s)


def base_map(ax, title):
    for f in areas["features"]:
        for poly in f["geometry"]["coordinates"]:
            ring = np.array(poly[0])
            ax.plot(ring[:, 0], ring[:, 1], color="k", lw=0.6)
        area = lambda r: abs(np.dot(r[:, 0], np.roll(r[:, 1], 1)) - np.dot(r[:, 1], np.roll(r[:, 0], 1)))  # shoelace
        c = max((np.array(p[0]) for p in f["geometry"]["coordinates"]), key=area).mean(axis=0)
        ax.text(*c, f"AP{f['properties']['codapnum']}", fontsize=9, weight="bold", ha="center")  # 'id' skips 5
    ax.set_aspect(1 / np.cos(np.radians(-22.9)))
    ax.set_title(title)
    ax.set_xticks([]), ax.set_yticks([])


def hexmap(ax, values, title, cmap="viridis", norm=None, label=""):
    sc = ax.scatter(hexes.lon, hexes.lat, c=values, s=2, marker="h", cmap=cmap, norm=norm, linewidths=0)
    base_map(ax, title)
    plt.colorbar(sc, ax=ax, shrink=0.6, label=label)


def save(fig, name):
    fig.savefig(OUT / name)
    plt.close(fig)


# ---------- 0. Data quality ----------
log("== Sizes")
for n, df in [("hexagons", hexes), ("tracts", tracts), ("outlets", outlets), ("facilities", fac), ("travel_times", tt)]:
    log(f"{n}: {df.shape}")
log("\n== Missing values (share)")
log(hexes.isna().mean()[lambda s: s > 0].round(3).to_string())
log(tracts.isna().mean()[lambda s: s > 0].round(3).to_string())
log(f"travel times: {tt.isna().mean().mean():.1%} of hex->facility pairs empty (= not reachable in 60 min)")
log(f"\nTotal population (hexagons): {pop.sum():,.0f}; tracts: {tracts.residents.sum():,.0f}")
log(f"Existing food facilities: {len(existing)}; CRAS candidates: {len(cras)}")

# ---------- 1. Population and income ----------
fig, axs = plt.subplots(1, 2, figsize=(13, 5))
hexmap(axs[0], pop / HEX_KM2, "Population density (2022)", "magma", LogNorm(10, pop.max() / HEX_KM2), "res / km²")
hexmap(axs[1], hexes.income_pc_2022, "Per-capita income proxy (R$/month, 2022)", "RdYlGn", LogNorm(200, 10000), "R$")
save(fig, "01_population_income_map.png")

fig, axs = plt.subplots(1, 3, figsize=(14, 3.6))
axs[0].hist(pop, bins=60, color="C0"); axs[0].set(title="Population per hexagon", xlabel="residents", yscale="log")
axs[1].hist(np.log10(hexes.income_pc_2022.dropna()), bins=60, color="C2")
axs[1].set(title="Income per capita (log10 R$)", xlabel="log10 R$")
basket = pd.read_csv(D / "prices.csv").value.iloc[0]
axs[1].axvline(np.log10(basket), color="r", ls="--", label=f"food basket R${basket}")
axs[1].legend()
hexes.boxplot("income_pc_2022", by="planning_area", ax=axs[2], showfliers=False)
axs[2].set(title="Income by Planning Area", xlabel="AP", ylabel="R$"); fig.suptitle("")
save(fig, "02_population_income_distributions.png")

by_ap = hexes.groupby("planning_area").agg(population=("population_2022", "sum"), hexes=("hex_id", "size"))
by_ap["income_pc_weighted"] = hexes.dropna().groupby("planning_area").apply(
    lambda g: np.average(g.income_pc_2022, weights=g.population_2022))
inc = hexes.income_pc_2022
by_ap["pop_income_below_basket"] = hexes[inc < basket].groupby("planning_area").population_2022.sum()
by_ap["share_below_basket"] = by_ap.pop_income_below_basket / by_ap.population
log("\n== Per Planning Area\n" + by_ap.round(2).to_string())

# ---------- 2. Food insecurity survey ----------
fig, ax = plt.subplots(figsize=(6, 3.5))
cols = ["food_secure", "mild", "moderate", "severe"]
fi.set_index("planning_area")[cols].plot.bar(stacked=True, ax=ax, color=["#4caf50", "#ffeb3b", "#ff9800", "#d32f2f"])
ax.set(title="Food insecurity by Planning Area (% households, EBIA)", xlabel="AP", ylabel="%")
ax.legend(bbox_to_anchor=(1, 1))
save(fig, "03_food_insecurity.png")
fi["mod_sev"] = fi.moderate + fi.severe
fi["people_mod_sev"] = fi.mod_sev / 100 * fi.population_estimate
log("\n== Food insecurity\n" + fi.to_string())

# ---------- 3. Food environment: fresh vs ultra-processed ----------
hx, hy = hexes.x_km.to_numpy()[:, None], hexes.y_km.to_numpy()[:, None]
for cat in ["fresh", "ultra_processed"]:
    o = outlets[outlets.category == cat]
    d = np.hypot(hx - o.x_km.to_numpy(), hy - o.y_km.to_numpy())
    hexes[f"n_{cat}_1km"] = (d <= 1).sum(1)
    hexes[f"dist_{cat}_km"] = d.min(axis=1)
hexes["food_swamp_ratio"] = hexes.n_ultra_processed_1km / (hexes.n_fresh_1km + 1)

fig, axs = plt.subplots(1, 3, figsize=(18, 5))
for ax, cat, col in [(axs[0], "fresh", "green"), (axs[1], "ultra_processed", "red")]:
    o = outlets[outlets.category == cat]
    ax.scatter(hexes.lon, hexes.lat, s=1, c="0.85", marker="h")
    ax.scatter(o.lon, o.lat, s=3, c=col)
    base_map(ax, f"{cat} outlets (n={len(o)})")
hexmap(axs[2], hexes.dist_fresh_km, "Distance to nearest fresh outlet (km)", "YlOrRd", label="km")
save(fig, "04_food_outlets_map.png")

fig, axs = plt.subplots(1, 2, figsize=(12, 4))
w = hexes.population_2022
axs[0].hist(hexes.dist_fresh_km, bins=60, weights=w, color="C2")
axs[0].set(title="Population by distance to nearest fresh outlet", xlabel="km", ylabel="residents")
for t_ in (0.5, 1, 2):
    log(f"pop > {t_} km from fresh outlet: {w[hexes.dist_fresh_km > t_].sum():,.0f} ({w[hexes.dist_fresh_km > t_].sum() / w.sum():.1%})")
m = hexes.income_pc_2022.notna() & (w > 50)
axs[1].scatter(hexes.income_pc_2022[m], hexes.dist_fresh_km[m], s=2, alpha=0.3)
axs[1].set(xscale="log", title="Income vs distance to fresh food", xlabel="income pc (R$)", ylabel="km")
save(fig, "05_fresh_access_vs_income.png")
log("\n== Outlets per AP (fresh / ultra)")
d = np.hypot(outlets.x_km.to_numpy()[:, None] - hexes.x_km.to_numpy(), outlets.y_km.to_numpy()[:, None] - hexes.y_km.to_numpy())
# shortcut: outlet belongs to the AP of its nearest populated hexagon; >0.5 km away = outside the city (Niteroi, Baixada)
outlets["planning_area"] = np.where(d.min(axis=1) <= 0.5, hexes.planning_area.to_numpy()[d.argmin(1)], np.nan)
log(f"outlets > 0.5 km from any populated hexagon (outside city / empty land): {outlets.planning_area.isna().sum()}")
oc = outlets.groupby(["planning_area", "category"]).size().unstack(fill_value=0)
oc["fresh_per_10k"] = oc.fresh / by_ap.population * 1e4
oc["ultra_per_fresh"] = oc.ultra_processed / oc.fresh
log(oc.round(2).to_string())

# ---------- 4. Facilities, candidates, depot ----------
fig, ax = plt.subplots(figsize=(10, 6))
ax.scatter(hexes.lon, hexes.lat, s=1, c="0.88", marker="h")
groups = [
    (fac.kind == "community_kitchen", "community kitchen (existing)", "tab:blue", "o", 25),
    (fac.kind == "popular_restaurant", "popular restaurant (existing)", "tab:purple", "s", 40),
    (fac.subtype == "CRAS", "CRAS (candidate)", "0.4", "^", 30),
    (fac.facility_id.isin(medium), "medium tier (20)", "orange", "^", 60),
    (fac.facility_id.isin(small), "small tier (10)", "red", "^", 60),
]
for mask, lab, c, mk, s in groups:
    g = fac[mask]
    ax.scatter(g.lon, g.lat, c=c, marker=mk, s=s, label=lab, edgecolors="k", linewidths=0.3)
ax.scatter(depot.lon, depot.lat, marker="*", s=300, c="gold", edgecolors="k", label="depot CEASA-RJ")
for _, r in fac[fac.facility_id.isin(medium)].iterrows():
    ax.annotate(r.facility_id, (r.lon, r.lat), fontsize=6, xytext=(3, 3), textcoords="offset points")
base_map(ax, "Existing food facilities, CRAS candidates and depot")
ax.legend(loc="lower left", fontsize=7)
save(fig, "06_facilities_map.png")

# ---------- 5. Travel-time access ----------
t_exist = tt[existing].min(axis=1)
t_all = tt[existing + cras].min(axis=1)
hexes["tt_existing"] = t_exist.to_numpy()
fig, axs = plt.subplots(1, 2, figsize=(13, 5))
hexmap(axs[0], t_exist.fillna(65), "Min travel time to existing food facility (65 = >60 min)", "YlOrRd", label="min")
hexmap(axs[1], t_all.fillna(65), "... if all 47 CRAS were also opened", "YlOrRd", label="min")
save(fig, "07_travel_time_maps.png")

thr = np.arange(0, 61, 1)
fig, ax = plt.subplots(figsize=(7, 4))
for series, lab in [(t_exist, "existing 58"), (tt[existing + small].min(axis=1), "+ all 10 small-tier CRAS"),
                    (tt[existing + medium].min(axis=1), "+ all 20 medium-tier CRAS"), (t_all, "+ all 47 CRAS")]:
    cov = [(pop * (series.to_numpy() <= x)).sum() / pop.sum() for x in thr]
    ax.plot(thr, cov, label=lab)
ax.set(xlabel="travel-time threshold (min)", ylabel="share of population covered",
       title="Population within T minutes of a food facility")
ax.grid(alpha=0.3); ax.legend()
save(fig, "08_coverage_curves.png")
for T in (15, 30, 45, 60):
    log(f"pop within {T} min: existing {(pop * (t_exist <= T)).sum() / pop.sum():.1%}, "
        f"+all CRAS {(pop * (t_all <= T)).sum() / pop.sum():.1%}")

# ---------- 6. Candidate-level view (what a QUBO would see) ----------
T = 30
vul = hexes.income_pc_2022.fillna(hexes.income_pc_2022.median()) < basket  # simple vulnerability flag
far = t_exist.fillna(np.inf).to_numpy() > T  # not served today within T
rows = []
for c in medium:
    reach = (tt[c] <= T).to_numpy()
    rows.append(dict(site=c, tier="small" if c in small else "medium",
                     ap=int(fac.set_index("facility_id").planning_area[c]),
                     pop_30min=pop[reach].sum(), new_pop_30min=pop[reach & far].sum(),
                     vulnerable_new_pop=pop[reach & far & vul].sum(),
                     depot_km=np.hypot(*(fac.set_index("facility_id").loc[c, ["x_km", "y_km"]] - depot[["x_km", "y_km"]]))))
cand = pd.DataFrame(rows).set_index("site")
log(f"\n== Medium-tier candidates (T={T} min; 'new' = not within {T} min of an existing facility)\n"
    + cand.round(1).to_string())
cand.to_csv(OUT / "candidates_summary.csv")

fig, ax = plt.subplots(figsize=(9, 4))
cand[["pop_30min", "new_pop_30min", "vulnerable_new_pop"]].plot.bar(ax=ax)
ax.set(title=f"Medium-tier candidates: population reached in {T} min", ylabel="residents")
save(fig, "09_candidates_reach.png")

# pairwise overlap of newly covered population: the quadratic (redundancy) term of a facility-location QUBO
R = np.stack([(tt[c] <= T).to_numpy() & far for c in medium])
ov = (R[:, None, :] & R[None, :, :]) @ pop
fig, ax = plt.subplots(figsize=(7, 6))
im = ax.imshow(ov / 1e3, cmap="Blues")
ax.set_xticks(range(len(medium))), ax.set_xticklabels(medium, rotation=90, fontsize=6)
ax.set_yticks(range(len(medium))), ax.set_yticklabels(medium, fontsize=6)
ax.set_title(f"Shared newly-covered population (thousands, {T} min)")
plt.colorbar(im, ax=ax, shrink=0.8)
save(fig, "10_candidate_overlap.png")

(OUT / "summary.txt").write_text("\n".join(lines), encoding="utf-8")
print(f"\nSaved figures to {OUT}/")
