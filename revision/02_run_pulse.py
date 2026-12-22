"""Pulse experiments (Fig. 3 type): 20 years (2025-2044) of 1 GtCO2/yr CDR
interventions, each paired with 1 GtCO2 of fossil emissions, across the lag
sensitivity grid. Saves per-member temperature and CO2-concentration anomalies
relative to the unperturbed 'low' background run."""
import sys, time
import numpy as np, xarray as xr
import lagfair as lf
from scenarios import GRID, batches

END, START, NYR = 2300, 2025, 20
nt = END - 1750
i0 = START - 1750                       # timepoint 2025.5
ones = np.zeros(nt); ones[i0: i0 + NYR] = 1.0   # annual interventions / fossil emissions


def deploy(profile):
    """Net CDR flux for 20 annual unit interventions with a per-tonne profile."""
    return np.convolve(ones, profile)[:nt]


adj = {"fossil_only": ones.copy(), "instant_cdr_only": -ones}
for k, s in GRID.items():
    if s["archetype"] == "embodied":
        cdr = np.zeros(nt)
        p = lf.embodied_project(s["E"], s["r"], NYR)
        cdr[i0:] = p[: nt - i0]
    else:
        cdr = deploy(s["profile"])
    assert abs(cdr.sum() + NYR) < 1e-6, (k, cdr.sum())
    adj[k + "__net"] = cdr + ones           # CDR used to neutralise fossil emissions
for k in ("delay_lin_20", "accel_50_lin_20", "embodied_2.6"):   # central cases: CDR alone
    adj[k + "__cdr"] = adj[k + "__net"] - ones
# Linearity check: central delay case at half and double scale
adj["delay_lin_20__net_x0.5"] = 0.5 * adj["delay_lin_20__net"]
adj["delay_lin_20__net_x2"] = 2.0 * adj["delay_lin_20__net"]
# Published embodied profile (doubled removal in year 8, nothing removed in year 0)
pub = np.array([3] + [-1.15] * 7 + [-2.30] + [-1.15] * 11)
a = np.zeros(nt); a[i0: i0 + 20] = pub
adj["embodied_published__cdr"] = a
a2 = np.zeros(nt); a2[i0: i0 + 20] = np.array([3] + [-0.15] * 7 + [-0.30] + [-0.15] * 11)
adj["embodied_published__net"] = a2

dT, dC = [], []
t0 = time.time()
for b in batches(adj, 5):
    f = lf.run_fair({"baseline": np.zeros(nt), **{k: adj[k] for k in b}},
                    lf.ORIG / "extensions_1750-2500.csv", lf.ORIG / "volcanic_solar.csv", "low", end=END)
    T = f.temperature.sel(layer=0); C = f.concentration.sel(specie="CO2")
    dT.append((T.sel(scenario=b) - T.sel(scenario="baseline")).sel(timebounds=slice(2000, END)).astype("float32"))
    dC.append((C.sel(scenario=b) - C.sel(scenario="baseline")).sel(timebounds=slice(2000, END)).astype("float32"))
    print(b, f"{time.time()-t0:.0f}s", flush=True)
    del f
enc = dict(zlib=True, complevel=4)
xr.Dataset({"dT": xr.concat(dT, "scenario"), "dCO2": xr.concat(dC, "scenario")}).to_netcdf(
    "outputs/pulse_members.nc", encoding={"dT": enc, "dCO2": enc})
import pandas as pd
pd.DataFrame({k: v[i0 - 5: i0 + 130] for k, v in adj.items()},
             index=np.arange(START - 5, START + 130)).to_csv("outputs/pulse_emission_perturbations.csv", index_label="year")
print("done")
