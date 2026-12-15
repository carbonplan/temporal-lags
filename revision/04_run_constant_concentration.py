"""Zero emissions vs constant concentration.

(1) Emissions-driven: background and background + 20 GtCO2 of fossil emissions
    (1 GtCO2/yr, 2025-2044). After 2044 the perturbation has zero emissions.
(2) Concentration-driven CO2, same members:
    bg_conc     - background CO2 concentrations fed back in
    closure     - fossil-run concentrations fed back in (must reproduce (1))
    held_conc   - background + the fossil-run CO2 anomaly frozen at its 2045
                  value (first timebound after the last emission) thereafter
The held case is the constant-concentration thought experiment; FaIR
back-calculates the continuing emissions required to sustain it."""
import numpy as np, xarray as xr, pandas as pd
import lagfair as lf

END, HOLD = 2300, 2045
nt = END - 1750
pulse = np.zeros(nt); pulse[275:295] = 1.0
src = (lf.ORIG / "extensions_1750-2500.csv", lf.ORIG / "volcanic_solar.csv", "low")
f1 = lf.run_fair({"baseline": np.zeros(nt), "fossil_only": pulse}, *src, end=END)
C = f1.concentration.sel(specie="CO2")
T1 = f1.temperature.sel(layer=0)
Cb, Cf = C.sel(scenario="baseline").values, C.sel(scenario="fossil_only").values
tb = C.timebounds.values
anom = Cf - Cb
ih = int(np.where(tb == HOLD)[0][0])
held = anom.copy(); held[ih:] = anom[ih]
zeros = np.zeros(nt)
f2 = lf.run_fair({"bg_conc": zeros, "closure": zeros, "held_conc": zeros}, *src, end=END,
                 co2_conc={"bg_conc": Cb, "closure": Cf, "held_conc": Cb + held})
T2 = f2.temperature.sel(layer=0)
dT_zero = T1.sel(scenario="fossil_only") - T1.sel(scenario="baseline")
dT_clos = T2.sel(scenario="closure") - T2.sel(scenario="bg_conc")
dT_held = T2.sel(scenario="held_conc") - T2.sel(scenario="bg_conc")
print("closure: max |dT(conc-driven) - dT(emissions-driven)| =", float(np.abs(dT_clos - dT_zero).max()), "C")
print("background closure: max |T(bg_conc) - T(baseline)| =", float(np.abs(T2.sel(scenario='bg_conc') - T1.sel(scenario='baseline')).max()), "C")
E2 = f2.emissions.sel(specie="CO2")
dE_held = E2.sel(scenario="held_conc") - E2.sel(scenario="bg_conc")
dE_clos = E2.sel(scenario="closure") - E2.sel(scenario="bg_conc")
F1 = f1.forcing.sel(specie="CO2"); F2 = f2.forcing.sel(specie="CO2")
ds = xr.Dataset({
    "dT_zero_emissions": dT_zero, "dT_constant_concentration": dT_held,
    "dCO2_zero_emissions": xr.DataArray(anom, dims=("timebounds", "config"), coords=dict(timebounds=tb, config=C.config)),
    "dCO2_constant_concentration": xr.DataArray(held, dims=("timebounds", "config"), coords=dict(timebounds=tb, config=C.config)),
    "dF_zero_emissions": F1.sel(scenario="fossil_only") - F1.sel(scenario="baseline"),
    "dF_constant_concentration": F2.sel(scenario="held_conc") - F2.sel(scenario="bg_conc"),
    "implied_emissions_constant_concentration": dE_held,
    "implied_emissions_closure": dE_clos,
}).drop_vars(["scenario", "layer", "specie"], errors="ignore")
ds = ds.sel(timebounds=slice(2000, END), timepoints=slice(2000, END)).astype("float32")
ds.to_netcdf("outputs/constant_concentration_members.nc", encoding={v: dict(zlib=True, complevel=4) for v in ds.data_vars})
print("closure emissions check (should be 1 GtCO2/yr 2025-2044, 0 after): median",
      dE_clos.median("config").sel(timepoints=[2030.5, 2044.5, 2045.5, 2100.5]).values.round(4))
print("implied emissions to hold concentration, median GtCO2/yr:",
      dict(zip([2046, 2050, 2075, 2100, 2200], dE_held.median("config").sel(timepoints=[2046.5, 2050.5, 2075.5, 2100.5, 2200.5]).values.round(3))))
print("done")
