"""Supplementary figures for the sensitivity analysis, drawn from outputs/tables."""
import numpy as np, pandas as pd, matplotlib as mpl, matplotlib.pyplot as plt
mpl.use("Agg")
mpl.rcParams.update({"font.family": "DejaVu Sans", "font.size": 12, "axes.titlesize": 13,
                     "axes.labelsize": 12, "legend.fontsize": 10.5, "legend.frameon": False,
                     "axes.spines.top": False, "axes.spines.right": False, "lines.linewidth": 2.2,
                     "axes.titleweight": "bold", "axes.titlelocation": "left", "savefig.dpi": 250,
                     "savefig.bbox": "tight"})
tab = "outputs/tables/"
DCOL = {5: "#2c7fb8", 20: "#41ab5d", 50: "#f59e0b", 100: "#c0392b"}
ACOL = {0.0: "#555555", 0.3: "#9ecae1", 0.5: "#4292c6", 0.75: "#08306b"}


def save(fig, name):
    fig.savefig(f"figures/{name}.png"); fig.savefig(f"figures/{name}.pdf"); plt.close(fig)


# ---- Fig. S3: continuous deployment, dTpeak across the lag grid ---------------
c = pd.read_csv(tab + "continuous_sensitivity.csv", index_col=0)
fig, axes = plt.subplots(1, 2, figsize=(12.5, 5.2), gridspec_kw={"width_ratios": [3.1, 1], "wspace": 0.28})
ax = axes[0]
series = [("Delay only, linear", c[(c.archetype == "delay") & (c["shape"] == "linear")], ACOL[0.0], "-", "o"),
          ("Delay only, exponential", c[(c.archetype == "delay") & (c["shape"] == "exponential")], ACOL[0.0], "--", "s")]
for a in (0.3, 0.5, 0.75):
    series.append((f"+ {int(a*100)}% accelerated emissions, linear",
                   c[(c.archetype == "accelerated") & (c["shape"] == "linear") & (c.accelerated_fraction == a)], ACOL[a], "-", "o"))
pos = {5: 0, 20: 1, 50: 2, 100: 3}
for i, (lab, d, col, ls, mk) in enumerate(series):
    x = d.delay_yr.map(pos) + (i - 2) * 0.07
    ax.errorbar(x, d.dTpeak_median_C, yerr=[d.dTpeak_median_C - d.dTpeak_p05_C, d.dTpeak_p95_C - d.dTpeak_median_C],
                color=col, ls=ls, marker=mk, ms=6, capsize=3, elinewidth=1.3, label=lab)
ax.set_yscale("log"); ax.set_ylim(0.002, 1.6)
ax.set_yticks([0.003, 0.01, 0.03, 0.1, 0.3, 1.0]); ax.get_yaxis().set_major_formatter(mpl.ticker.FormatStrFormatter("%g"))
ax.set_xticks(range(4)); ax.set_xticklabels(["5", "20\n(main text)", "50", "100"])
ax.set_xlabel("Drawdown delay (years; full length for linear, time to 90% for exponential)")
ax.set_ylabel("Δ peak warming vs instant removal (°C)")
ax.set_title("a  Delayed drawdown and accelerated emissions")
ax.legend(loc="upper left", fontsize=10)
ax = axes[1]
e = c[c.archetype == "embodied"]
ax.errorbar(range(3), e.dTpeak_median_C, yerr=[e.dTpeak_median_C - e.dTpeak_p05_C, e.dTpeak_p95_C - e.dTpeak_median_C],
            color="#F27234", ls="none", marker="o", ms=7, capsize=3, elinewidth=1.3)
ax.set_yscale("log"); ax.set_ylim(0.00008, 0.02)
ax.get_yaxis().set_major_formatter(mpl.ticker.FormatStrFormatter("%g"))
ax.set_xticks(range(3)); ax.set_xticklabels(["0.16", "2.6\n(main text)", "3"]); ax.set_xlim(-0.5, 2.5)
ax.set_xlabel("Carbon payback time (years)"); ax.set_title("b  Upfront embodied emissions")
fig.text(0.125, -0.07, "Markers: ensemble median. Bars: 5th–95th percentile across the 841 FaIR members. Peak warming is the maximum 20-year mean through 2200.\n"
         "Note the logarithmic vertical axes and the different ranges in a and b.", fontsize=10, color="0.3", va="top")
save(fig, "FigS3_peak_warming_sensitivity")

# ---- Fig. S4: pulse experiments across the grid --------------------------------
p = pd.read_csv(tab + "pulse_timeseries.csv", index_col=0)
def line(ax, key, col, lab, ls="-", band=False):
    d = p[p.scenario == key].loc[2015:2200]
    if band: ax.fill_between(d.index, d.dT_p05 * 1e3, d.dT_p95 * 1e3, color=col, alpha=0.15, lw=0)
    ax.plot(d.index, d.dT_p50 * 1e3, color=col, ls=ls, label=lab)
fig, axes = plt.subplots(2, 2, figsize=(12.5, 9), sharex=True, gridspec_kw={"hspace": 0.3, "wspace": 0.2})
ax = axes[0, 0]
for L in (5, 20, 50, 100): line(ax, f"delay_lin_{L}__net", DCOL[L], f"{L} yr", band=(L == 20))
ax.set_title("a  Delayed drawdown, linear"); ax.legend(title="Delay length")
ax = axes[0, 1]
for L in (5, 20, 50, 100):
    line(ax, f"delay_lin_{L}__net", DCOL[L], f"{L} yr linear")
    line(ax, f"delay_exp_{L}__net", DCOL[L], f"{L} yr exponential", ls="--")
ax.set_title("b  Linear (solid) vs exponential (dashed) drawdown"); 
ax = axes[1, 0]
for a in (0.3, 0.5, 0.75): line(ax, f"accel_{int(a*100)}_lin_20__net", ACOL[a], f"{int(a*100)}%", band=(a == 0.5))
line(ax, "delay_lin_20__net", ACOL[0.0], "0% (delay only)")
ax.set_title("c  Accelerated emissions, 20-yr delay"); ax.legend(title="Feedstock carbon emitted\nat conversion")
ax = axes[1, 1]
for k, col, lab in (("embodied_0.16__net", "#fdbb84", "0.16 yr"), ("embodied_2.6__net", "#F27234", "2.6 yr (main text)"), ("embodied_3__net", "#b30000", "3 yr")):
    line(ax, k, col, lab, band=(k == "embodied_2.6__net"))
ax.set_title("d  Upfront embodied emissions"); ax.legend(title="Carbon payback time")
for ax in axes.flat:
    ax.axhline(0, color="0.5", lw=1, ls="--"); ax.axvspan(2025, 2045, color="0.92", zorder=0); ax.set_xlim(2015, 2200)
for ax in axes[:, 0]: ax.set_ylabel("Δ global mean temperature (m°C)")
for ax in axes[1]: ax.set_xlabel("Year")
fig.text(0.125, 0.03, "Lines: ensemble median for lagged CDR used to neutralise 1 GtCO$_2$ yr$^{-1}$ of fossil emissions over 2025–2044 (grey band); zero is instantaneous removal.\n"
         "Shading: 5th–95th percentile across FaIR members for the main-text case. Vertical scales differ between panels. 1 m°C = 0.001 °C.", fontsize=10, color="0.3", va="top")
save(fig, "FigS4_pulse_sensitivity")

# ---- Fig. S5: CO2 concentration alongside temperature (Fig. 3 cases) ----------
cases = [("A  Delayed drawdown", "delay_lin_20"), ("B  Accelerated emissions", "accel_50_lin_20"), ("C  Upfront embodied emissions", "embodied_2.6")]
lines = [("fossil_only", "#555555", "Fossil emissions to neutralize"), ("{}__cdr", "#58BBCC", "Net CDR activity"), ("{}__net", "#8D69B8", "CDR + neutralized fossil emissions")]
fig, axes = plt.subplots(2, 3, figsize=(14, 8), sharex=True, sharey="row", gridspec_kw={"hspace": 0.12, "wspace": 0.08})
for j, (title, key) in enumerate(cases):
    for r, (var, scale) in enumerate((("dCO2", 1.0), ("dT", 1e3))):
        ax = axes[r, j]
        for pat, col, lab in lines:
            d = p[p.scenario == pat.format(key)].loc[2015:2125]
            ax.fill_between(d.index, d[f"{var}_p05"] * scale, d[f"{var}_p95"] * scale, color=col, alpha=0.18, lw=0)
            ax.plot(d.index, d[f"{var}_p50"] * scale, color=col, label=lab)
        ax.axhline(0, color="0.5", lw=1, ls="--"); ax.axvspan(2025, 2045, color="0.93", zorder=0); ax.set_xlim(2015, 2125)
    axes[0, j].set_title(title); axes[1, j].set_xlabel("Year")
axes[0, 0].set_ylabel("Δ atmospheric CO$_2$ (ppm)"); axes[1, 0].set_ylabel("Δ global mean temperature (m°C)")
h, l = axes[0, 0].get_legend_handles_labels()
fig.legend(h, l, loc="upper center", ncol=3, bbox_to_anchor=(0.5, 0.975), fontsize=11.5)
fig.text(0.125, 0.035, "Lines: ensemble median; shading: 5th–95th percentile across FaIR members. Grey band: the 20-year deployment period (2025–2044). 1 m°C = 0.001 °C.", fontsize=10, color="0.3", va="top")
save(fig, "FigS5_co2_concentration_and_temperature")

# ---- Fig. S6: zero emissions vs constant concentration ------------------------
r = pd.read_csv(tab + "post_cessation_timeseries.csv", index_col=0)
Z, H = "#555555", "#C23B22"
fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.9), gridspec_kw={"wspace": 0.27})
def band(ax, var, col, lab, scale=1.0):
    d = r[r.variable == var].loc[2015:2250]
    ax.fill_between(d.index, d.p05 * scale, d.p95 * scale, color=col, alpha=0.18, lw=0)
    ax.plot(d.index, d.p50 * scale, color=col, label=lab)
ax = axes[0]
d = r[r.variable == "implied_emissions_closure"].loc[2015:2250]
ax.plot(d.index, d.p50, color=Z, label="Zero emissions after 2044", drawstyle="steps-mid")
band(ax, "implied_emissions_constant_concentration", H, "CO$_2$ concentration held at 2045 level")
ax.set_ylabel("Δ CO$_2$ emissions (GtCO$_2$ yr$^{-1}$)"); ax.set_title("a  Emissions")
ax = axes[1]
band(ax, "dCO2_zero_emissions", Z, None); band(ax, "dCO2_constant_concentration", H, None)
ax.set_ylabel("Δ atmospheric CO$_2$ (ppm)"); ax.set_title("b  CO$_2$ concentration")
ax = axes[2]
band(ax, "dT_zero_emissions", Z, None, 1e3); band(ax, "dT_constant_concentration", H, None, 1e3)
ax.set_ylabel("Δ global mean temperature (m°C)"); ax.set_title("c  Temperature")
for ax in axes:
    ax.axvspan(2025, 2045, color="0.93", zorder=0); ax.set_xlim(2015, 2250); ax.set_ylim(bottom=0); ax.set_xlabel("Year")
h, l = axes[0].get_legend_handles_labels()
fig.legend(h, l, loc="upper center", ncol=2, bbox_to_anchor=(0.5, 1.06), fontsize=11.5)
fig.text(0.125, -0.06, "Response to 20 GtCO$_2$ of fossil emissions (1 GtCO$_2$ yr$^{-1}$ over 2025–2044, grey band) relative to the background scenario. Lines: ensemble median; shading: 5th–95th percentile\n"
         "across FaIR members. In the red case FaIR is run with prescribed CO$_2$ concentrations and panel a shows the continued emissions needed to sustain them. 1 m°C = 0.001 °C.", fontsize=10, color="0.3", va="top")
save(fig, "FigS6_zero_emissions_vs_constant_concentration")
print("figures written")
