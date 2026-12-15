"""Continuous-deployment experiments (Fig. 4 / Table S2 type): the Fuhrman et
al. (2024) CDR deployment curve (11.1 GtCO2/yr in 2100, held constant after) is
realised with each lag profile in the grid while the same tonnes are credited
instantly against fossil emissions. Perturbation = lagged flux - instant flux.
Saves per-member absolute temperature for each scenario."""
import time
import numpy as np, xarray as xr, pandas as pd
import lagfair as lf
from scenarios import GRID, batches

END = 2300
C = lf.fuhrman_cdr(END)
nt = len(C)
adj = {}
for k, s in GRID.items():
    if s["archetype"] == "embodied":
        flux = lf.embodied_fleet(C, s["E"], s["r"])
    else:
        flux = np.convolve(C, s["profile"])[:nt]
    adj[k] = flux + C
adj["delay_published_fig4"] = np.convolve(C, lf.delay_linear_fig4(20))[:nt] + C

out = []
t0 = time.time()
for i, b in enumerate(batches(adj, 5)):
    f = lf.run_fair({"baseline": np.zeros(nt), **{k: adj[k] for k in b}},
                    lf.MOD / "emissions_low.csv", lf.MOD / "volcanic.csv", "baseline", end=END)
    T = f.temperature.sel(layer=0).sel(timebounds=slice(1850, END)).astype("float32")
    out.append(T if i == 0 else T.sel(scenario=b))
    print(b, f"{time.time()-t0:.0f}s", flush=True)
    del f
xr.Dataset({"T": xr.concat(out, "scenario")}).to_netcdf(
    "outputs/continuous_members.nc", encoding={"T": dict(zlib=True, complevel=4)})
yrs = lf.years(END)
df = pd.DataFrame(adj, index=yrs); df.insert(0, "cdr_deployment", C)
df.loc[2000:].to_csv("outputs/continuous_emission_perturbations.csv", index_label="year")
print("done")
