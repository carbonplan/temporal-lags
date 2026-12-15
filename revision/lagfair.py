"""Shared FaIR helpers for the sensitivity runs.

Mirrors the model setup in nbs/1_Run_FaIR_for_figure_{3,4}.ipynb
(FaIR calibration 1.4.1, 841 members, ch4_method Thornhill2021), but lets many
CO2 perturbation scenarios run in one FaIR instance.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from fair import FAIR
from fair.interface import fill, initialise
from fair.io import read_properties

REPO = Path(__file__).resolve().parents[1]
for _d in ("outputs/tables", "figures"):
    Path(_d).mkdir(parents=True, exist_ok=True)
ORIG = REPO / "data" / "original"
MOD = REPO / "data" / "modified"
PARAMS = ORIG / "calibrated_constrained_parameters_calibration1.4.1.csv"
SPECIES = ORIG / "species_configs_properties_calibration1.4.1.csv"


def _new(scenarios, end, co2_mode="calculated"):
    f = FAIR(ch4_method="Thornhill2021")
    f.define_time(1750, end, 1)
    f.define_scenarios(list(scenarios))
    df_configs = pd.read_csv(PARAMS, index_col=0)
    f.define_configs(df_configs.index)
    species, properties = read_properties(filename=str(SPECIES))
    properties["CO2"]["input_mode"] = co2_mode
    f.define_species(species, properties)
    f.allocate()
    return f, df_configs


def run_fair(co2_adj, emissions_file, forcing_file, template_scenario, end=2300,
             co2_conc=None):
    """Run FaIR for a dict {name: annual CO2 FFI perturbation (GtCO2/yr)}.

    Each perturbation array is aligned to timepoints starting 1750.5 and is
    added to the template scenario's CO2 FFI emissions. Returns the FAIR object.
    """
    names = list(co2_adj)
    mode = "calculated" if co2_conc is None else "concentration"
    ft, _ = _new([template_scenario], end)
    ft.fill_from_csv(emissions_file=str(emissions_file), forcing_file=str(forcing_file))
    f, df_configs = _new(names, end, co2_mode=mode)
    f.emissions.values[:] = ft.emissions.values  # broadcast over scenario
    f.forcing.values[:] = ft.forcing.values
    nt = f.emissions.sizes["timepoints"]
    for name, adj in co2_adj.items():
        a = np.zeros(nt)
        adj = np.asarray(adj, dtype=float)[:nt]
        a[: len(adj)] = adj
        cur = f.emissions.loc[dict(scenario=name, specie="CO2 FFI")]
        f.emissions.loc[dict(scenario=name, specie="CO2 FFI")] = cur + a[:, None]
    fill(f.forcing, f.forcing.sel(specie="Volcanic")
         * df_configs["forcing_scale[Volcanic]"].values.squeeze(), specie="Volcanic")
    fill(f.forcing, f.forcing.sel(specie="Solar")
         * df_configs["forcing_scale[Solar]"].values.squeeze(), specie="Solar")
    f.fill_species_configs(str(SPECIES))
    f.override_defaults(str(PARAMS))
    initialise(f.concentration, f.species_configs["baseline_concentration"])
    initialise(f.forcing, 0)
    initialise(f.temperature, 0)
    initialise(f.cumulative_emissions, 0)
    initialise(f.airborne_emissions, 0)
    initialise(f.ocean_heat_content_change, 0)
    if co2_conc is not None:
        # CO2 prescribed by concentration: {name: array (timebounds, config), ppm}.
        # CO2 FFI / AFOLU stay as emissions species (land-use forcing needs AFOLU);
        # FaIR back-calculates the CO2 emissions implied by the concentrations.
        for name, c in co2_conc.items():
            f.concentration.loc[dict(scenario=name, specie="CO2")] = c
    f.run(progress=False)
    return f


def years(end=2500):
    return np.arange(1750.5, end, 1.0)


def fuhrman_cdr(end=2500):
    """Positive CDR deployment (GtCO2/yr) on FaIR timepoints, as in
    0_Modify_emissions_input_files.ipynb (2005-2100 from Fuhrman et al. 2024,
    held at the 2100 value afterwards)."""
    v = pd.read_csv(REPO / "data" / "CDR_1.5deg_Fuhrman.csv")["Val"].values
    c = np.zeros(len(years(2500)))
    c[255:351] = -v
    c[351:] = -v[-1]
    return c[: len(years(end))]


def peak_warming(temp, per_member_baseline=True):
    """temp: DataArray (timebounds, scenario, config) of layer-0 temperature.
    Peak of trailing 20-yr running mean over 1750-2200 relative to 1850-1900.
    per_member_baseline=False replicates Figure_4.ipynb, which subtracts one
    ensemble-mean scalar (1850-1901 of a single scenario) from every member."""
    t = temp.sel(timebounds=slice(1750, 2200))
    peak = t.rolling(timebounds=20).mean().max(dim="timebounds")
    base = temp.sel(timebounds=slice(1850, 1901))
    if per_member_baseline:
        return peak - base.mean(dim="timebounds")
    return peak - float(base.isel(scenario=-1).mean())


# ---------------------------------------------------------------------------
# Per-tonne lag profiles. Each returns an annual net CO2 flux series (GtCO2 per
# GtCO2 of credited CDR; negative = removal) indexed by years since the
# intervention, year 0 being the intervention year. All sum to -1.
# ---------------------------------------------------------------------------
HORIZON = 400


def delay_linear(L):
    """Uniform drawdown of 1/L per year over years 0..L-1 (Fig. 3 convention)."""
    p = np.zeros(HORIZON)
    p[:L] = -1.0 / L
    return p


def delay_linear_fig4(L=20):
    """Published Fig. 4 discretisation: nothing in year 0, then 1/(L-1) per year."""
    p = np.zeros(HORIZON)
    p[1:L] = -1.0 / (L - 1)
    return p


EXP_HORIZON = 250


def delay_exp(T90):
    """Exponential drawdown with 90% complete T90 years after the intervention.
    Annual bins of exp(-t/tau), tau = T90/ln(10), truncated at EXP_HORIZON years
    and renormalised so the profile sums to exactly -1 inside the run (the
    truncated tail is 0.3% for T90 = 100 yr and <1e-5 for T90 <= 50 yr)."""
    tau = T90 / np.log(10)
    k = np.arange(EXP_HORIZON + 1)
    w = np.exp(-k[:-1] / tau) - np.exp(-k[1:] / tau)
    p = np.zeros(HORIZON)
    p[:EXP_HORIZON] = -w / w.sum()
    return p


def mean_lag(profile):
    """Removal-weighted mean lag (yr) of a per-tonne profile, using mid-year
    timing for each annual bin; upfront emissions (positive entries) excluded."""
    rem = np.where(profile < 0, -profile, 0.0)
    return float(((np.arange(len(rem)) + 0.5) * rem).sum() / rem.sum())


def accelerated(a, delay_profile):
    """Biomass conversion that emits a fraction `a` of feedstock carbon at the
    intervention and stores the rest. Per tonne stored (credited): feedstock is
    1/(1-a); a/(1-a) is emitted in year 0; the counterfactual decay of the whole
    feedstock, 1/(1-a), is avoided following `delay_profile`. Net = -1."""
    p = delay_profile / (1.0 - a)
    p = p.copy()
    p[0] += a / (1.0 - a)
    return p


def embodied_params(payback, life=20):
    """Gross removal rate r and construction pulse E per unit of nominal net
    CDR for a plant with the given carbon payback time (yr) and lifetime.
    payback = E / r and life * r - E = life  ->  r = 1/(1 - payback/life)."""
    r = 1.0 / (1.0 - payback / life)
    return payback * r, r


def embodied_project(E, r, life=20):
    """Project-level flux for one plant of unit nominal capacity built in year 0:
    construction pulse E in the first operating year, gross removal r for
    `life` years. Sums to -life."""
    p = np.zeros(HORIZON)
    p[:life] = -r
    p[0] += E
    return p


def embodied_fleet(C, E, r, life=20):
    """Continuous-deployment flux for a fleet tracking nominal deployment C
    (GtCO2/yr): new capacity is built whenever C exceeds surviving capacity
    (plants retire after `life` years). Same logic as
    calculate_drawdown_with_embedded_emissions() in the published notebook."""
    n = len(C)
    new = np.zeros(n)
    older = np.zeros(n)
    for i in range(1, n):
        older[i] = new[max(0, i - life + 1): i].sum()
        new[i] = C[i] - older[i]
    return new * (E - r) + older * -r


def member_quantiles(da, qs=(0.05, 0.17, 0.5, 0.83, 0.95)):
    """Quantiles across ensemble members -> DataFrame indexed by time."""
    q = da.quantile(list(qs), dim="config")
    tdim = [d for d in q.dims if d != "quantile"][0]
    df = q.transpose(tdim, "quantile").to_pandas()
    df.columns = [f"p{int(round(100 * x)):02d}" for x in qs]
    return df
