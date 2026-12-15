"""Sensitivity grid for the lag sensitivity analysis.

Bounds follow Table 2 of the manuscript. Each entry: key -> dict with the
archetype, parameters and either a per-tonne `profile` or embodied (E, r).
"""
import lagfair as lf

DELAYS = (5, 20, 50, 100)          # yr
FRACTIONS = (0.30, 0.50, 0.75)     # share of feedstock C emitted at conversion
PAYBACKS = (0.16, 3.0)             # yr; the published case is E=3, r=1.15 (2.6 yr)

GRID = {}
for L in DELAYS:
    GRID[f"delay_lin_{L}"] = dict(archetype="delay", shape="linear", delay=L,
                                  profile=lf.delay_linear(L))
    GRID[f"delay_exp_{L}"] = dict(archetype="delay", shape="exponential", delay=L,
                                  profile=lf.delay_exp(L))
for a in FRACTIONS:
    for L in DELAYS:
        GRID[f"accel_{int(a*100)}_lin_{L}"] = dict(
            archetype="accelerated", shape="linear", delay=L, fraction=a,
            profile=lf.accelerated(a, lf.delay_linear(L)))
for L in DELAYS:  # shape check for the central fraction only
    GRID[f"accel_50_exp_{L}"] = dict(
        archetype="accelerated", shape="exponential", delay=L, fraction=0.5,
        profile=lf.accelerated(0.5, lf.delay_exp(L)))
E, r = lf.embodied_params(PAYBACKS[0]); GRID["embodied_0.16"] = dict(archetype="embodied", payback=PAYBACKS[0], E=E, r=r)
GRID["embodied_2.6"] = dict(archetype="embodied", payback=3 / 1.15, E=3.0, r=1.15)
E, r = lf.embodied_params(PAYBACKS[1]); GRID["embodied_3"] = dict(archetype="embodied", payback=PAYBACKS[1], E=E, r=r)

# Central (published) cases
CENTRAL = {"delay": "delay_lin_20", "accelerated": "accel_50_lin_20", "embodied": "embodied_2.6"}


def batches(keys, n):
    keys = list(keys)
    return [keys[i: i + n] for i in range(0, len(keys), n)]
