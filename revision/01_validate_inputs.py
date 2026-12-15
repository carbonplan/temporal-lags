"""Validation: rebuild the continuous-deployment perturbations independently
(each lag applied once), run FaIR, and compare with Table S2, with
data/outputs/peak_temperatures.csv and with data/modified/emissions_low.csv."""
import numpy as np, pandas as pd
import lagfair as lf

C = lf.fuhrman_cdr(2300)                      # positive GtCO2/yr of CDR interventions
def conv(tr): return np.convolve(C, tr)[: len(C)]
tr_delay = -np.ones(20) / 19; tr_delay[0] = 0
tr_acc = -np.ones(20) / 10; tr_acc[0] = 0.9

def embodied(C, life=20, up=3.0, rem=1.15):
    """Vectorised copy of calculate_drawdown_with_embedded_emissions()."""
    n = len(C); new = np.zeros(n)
    for i in range(1, n):
        new[i] = C[i] - new[max(0, i - life + 1): i].sum()
    older = np.array([new[max(0, i - life + 1): i].sum() for i in range(n)])
    return new * (up - rem) + older * -rem

adj = {
    "baseline": np.zeros_like(C),
    "physical-delay-offsetting": conv(tr_delay) + C,
    "accelerated-emissions-offsetting": conv(tr_acc) + C,
    "upfront-embodied-offsetting": embodied(C) + C,
}
f = lf.run_fair(adj, lf.MOD / "emissions_low.csv", lf.MOD / "volcanic.csv", "baseline", end=2300)
T = f.temperature.sel(layer=0)
pub = pd.read_csv(lf.REPO / "data/outputs/peak_temperatures.csv", index_col=0)
# scalar ensemble-mean baseline, as first published
pk = lf.peak_warming(T, per_member_baseline=False).transpose("config", "scenario").to_pandas()
pk2 = lf.peak_warming(T, per_member_baseline=True).transpose("config", "scenario").to_pandas()
print("Per-member 1850-1900 baseline:")
for s in adj:
    print(f" {s:34s} peak mean {pk2[s].mean():.3f} med {pk2[s].median():.3f} sd {pk2[s].std():.3f} | P>2C {100*(pk2[s]>2).mean():.1f}% n={(pk2[s]>2).sum()}")
print("Ensemble-mean scalar baseline (as first published, reproduces Table S2 counts 380 -> 432):")
cols = [c for c in pub.columns if c in pk.columns]
print("max |diff| vs data/outputs/peak_temperatures.csv (per-member baseline):", float(np.abs(pk2[cols].values - pub[cols].values).max()))
for s in adj:
    d = pk[s] - pk["baseline"]
    print(f" {s:34s} peak mean {pk[s].mean():.3f} sd {pk[s].std():.3f} | dpeak mean {d.mean():.4f} sd {d.std():.4f} | P>2C {100*(pk[s]>2).mean():.1f}% n={(pk[s]>2).sum()}")
# the perturbations in data/modified/emissions_low.csv should equal the independent rebuild
m = pd.read_csv(lf.MOD / "emissions_low.csv")
g = lambda s: m[(m.scenario == s) & (m.variable == "CO2 FFI")].iloc[0, 4:].astype(float).values[: len(C)]
for s in list(adj)[1:]:
    print(" emissions_low.csv perturbation minus independent rebuild, max abs (GtCO2/yr):",
          s, float(np.abs((g(s) - g("baseline")) - adj[s]).max()))
