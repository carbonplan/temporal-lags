"""Derive every reported number from the saved per-member outputs.
Writes small CSV tables to outputs/tables/ (sufficient to regenerate figures
and text without rerunning FaIR)."""
import numpy as np, xarray as xr, pandas as pd
from pathlib import Path
import lagfair as lf
from scenarios import GRID, CENTRAL

out = Path("outputs/tables"); out.mkdir(exist_ok=True)
Q = [0.05, 0.5, 0.95]


def meta(k):
    s = GRID.get(k, {})
    return dict(archetype=s.get("archetype"), shape=s.get("shape"), delay_yr=s.get("delay"),
                accelerated_fraction=s.get("fraction"), payback_yr=s.get("payback"),
                mean_lag_yr=lf.mean_lag(s["profile"]) if "profile" in s else np.nan)


# ---------------- continuous deployment (Fig. 4 / Table S2 type) -------------
T = xr.open_dataset("outputs/continuous_members.nc").T
pert = pd.read_csv("outputs/continuous_emission_perturbations.csv", index_col=0)
A = T - T.sel(timebounds=slice(1850, 1901)).mean("timebounds")      # each member's own 1850-1900 baseline


def peak(a, end=2200):
    r = a.sel(timebounds=slice(1850, end)).rolling(timebounds=20).mean()
    return r.max("timebounds"), r.idxmax("timebounds")


pb, yb = peak(A.sel(scenario="baseline")); pb3, _ = peak(A.sel(scenario="baseline"), 2300)
rows = []
for s in T.scenario.values:
    p, y = peak(A.sel(scenario=s)); p3, _ = peak(A.sel(scenario=s), 2300)
    d = p - pb; dq = d.quantile(Q).values
    dts = A.sel(scenario=s) - A.sel(scenario="baseline")
    cum = pert[s].cumsum() if s in pert else pert["cdr_deployment"] * 0
    rows.append(dict(scenario=s, **meta(s),
        peak_median_C=p.median().item(), peak_mean_C=p.mean().item(), peak_sd_C=p.std(ddof=1).item(),
        dTpeak_median_C=dq[1], dTpeak_p05_C=dq[0], dTpeak_p95_C=dq[2],
        dTpeak_mean_C=d.mean().item(), dTpeak_sd_C=d.std(ddof=1).item(),
        dTpeak_to2300_median_C=(p3 - pb3).median().item(),
        share_members_peak_at_2200=float((y >= 2199).mean()),
        peak_year_shift_median_yr=float((y - yb).median()),
        members_above_2C=int((p > 2).sum()), pct_above_2C=100 * float((p > 2).mean()),
        dT_2100_median_C=dts.sel(timebounds=2100).median().item(),
        dT_2150_median_C=dts.sel(timebounds=2150).median().item(),
        dT_2200_median_C=dts.sel(timebounds=2200).median().item(),
        cumulative_deficit_2070_GtCO2=cum.loc[2069.5], cumulative_deficit_2100_GtCO2=cum.loc[2099.5],
        cumulative_deficit_2200_GtCO2=cum.loc[2199.5]))
cont = pd.DataFrame(rows).set_index("scenario")
cont.to_csv(out / "continuous_sensitivity.csv", float_format="%.5g")
# exceedance curve for the headline case (threshold sensitivity)
thr = np.round(np.arange(1.5, 2.51, 0.1), 1)
pk = {s: peak(A.sel(scenario=s))[0] for s in ["baseline", "delay_published_fig4", "accel_50_lin_20", "embodied_2.6"]}
pd.DataFrame({s: [100 * float((v > t).mean()) for t in thr] for s, v in pk.items()}, index=pd.Index(thr, name="threshold_C")
             ).to_csv(out / "continuous_exceedance_by_threshold.csv", float_format="%.2f")
# time series quantiles for plotting
ts = []
for s in T.scenario.values[1:]:
    q = lf.member_quantiles((A.sel(scenario=s) - A.sel(scenario="baseline")).sel(timebounds=slice(2000, 2300)), Q)
    q.insert(0, "scenario", s); ts.append(q)
pd.concat(ts).to_csv(out / "continuous_dT_timeseries.csv", float_format="%.5f")

# ---------------- pulse experiments (Fig. 3 type) -----------------------------
ds = xr.open_dataset("outputs/pulse_members.nc"); dT, dC = ds.dT, ds.dCO2


def return_years(d, frac):
    """Per member: years from the start of deployment (2025) until |dT| is last
    above `frac` of that member's own maximum dT."""
    above = np.abs(d) > frac * d.max("timebounds")
    last = above.cumsum("timebounds").idxmax("timebounds")
    return last + 1 - 2025


rows, ts = [], []
for s in dT.scenario.values:
    d = dT.sel(scenario=s); m = d.median("config")
    q = lf.member_quantiles(d, Q); qc = lf.member_quantiles(dC.sel(scenario=s), Q)
    q.columns = ["dT_" + c for c in q.columns]; qc.columns = ["dCO2_" + c for c in qc.columns]
    j = q.join(qc); j.insert(0, "scenario", s); ts.append(j)
    if not s.endswith("__net"):
        continue
    k = s[:-5]
    mx = d.max("timebounds").quantile(Q).values
    r10 = return_years(d, 0.10).quantile(Q).values
    post = m.sel(timebounds=slice(2026, None)); neg = post.where(post <= 0, drop=True)
    rows.append(dict(scenario=k, **meta(k),
        max_dT_median_C=mx[1], max_dT_p05_C=mx[0], max_dT_p95_C=mx[2],
        year_of_max_ensemble_median=int(m.idxmax()),
        return_10pct_median_yr=r10[1], return_10pct_p05_yr=r10[0], return_10pct_p95_yr=r10[2],
        return_5pct_median_yr=return_years(d, 0.05).median().item(),
        return_25pct_median_yr=return_years(d, 0.25).median().item(),
        ensemble_median_crosses_zero_yr=(int(neg.timebounds[0]) - 2025) if neg.size else np.nan))
pd.DataFrame(rows).set_index("scenario").to_csv(out / "pulse_sensitivity.csv", float_format="%.5g")
pd.concat(ts).to_csv(out / "pulse_timeseries.csv", float_format="%.6f")

# ---------------- Post-cessation behaviour -------------------------
cc = xr.open_dataset("outputs/constant_concentration_members.nc")
rows = []
for name, t, c in (("zero emissions after 2044", cc.dT_zero_emissions, cc.dCO2_zero_emissions),
                   ("CO2 concentration held at 2045 level", cc.dT_constant_concentration, cc.dCO2_constant_concentration)):
    for y in (2045, 2049, 2070, 2095, 2145, 2245):
        tq = t.sel(timebounds=y).quantile(Q).values; cq = c.sel(timebounds=y).quantile(Q).values
        rows.append(dict(case=name, year=y, years_after_last_emission=y - 2045,
                         dT_median_C=tq[1], dT_p05_C=tq[0], dT_p95_C=tq[2],
                         dCO2_median_ppm=cq[1], dCO2_p05_ppm=cq[0], dCO2_p95_ppm=cq[2],
                         share_members_warmer_than_2045=float((t.sel(timebounds=y) > t.sel(timebounds=2045)).mean()),
                         dT_change_since_2045_median_pct=100 * float((t.sel(timebounds=y) / t.sel(timebounds=2045) - 1).median())))
pd.DataFrame(rows).to_csv(out / "post_cessation.csv", index=False, float_format="%.5g")
ts = []
for v in cc.data_vars:
    q = lf.member_quantiles(cc[v], Q); q.insert(0, "variable", v); q.index.name = "time"; ts.append(q)
pd.concat(ts).to_csv(out / "post_cessation_timeseries.csv", float_format="%.6f")
z = cc.dT_zero_emissions
print("zero-emissions case: ensemble-median peak year", int(z.median("config").idxmax()),
      "| per-member peak year p05/50/95", z.idxmax("timebounds").quantile(Q).values)
print("implied emissions to hold concentration (GtCO2/yr, median [p05,p95]):")
e = cc.implied_emissions_constant_concentration
for y in (2045.5, 2050.5, 2100.5, 2200.5):
    print("  ", y, np.round(e.sel(timepoints=y).quantile([.5, .05, .95]).values, 3))
print("cumulative implied emissions 2045-2300, median GtCO2:", round(float(e.sel(timepoints=slice(2045, 2300)).sum("timepoints").median()), 1))
pd.set_option("display.width", 220)
print(pd.read_csv(out / "post_cessation.csv").round(4).to_string())
