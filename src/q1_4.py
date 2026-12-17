"""Question 1.4: Validation against seven glucose-limited chemostat measurements and ATPM refit."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from config import *

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# --- 1. Load model and chemostat data --------------------------------------
model = load_model()
data = pd.read_csv(CHEMOSTAT_PATH, sep="\t")
print("Chemostat data:")
print(data.to_string(index=False))

glc = model.reactions.get_by_id("EX_glc__D_e")
biomass = model.reactions.get_by_id(BIOMASS)

# --- 2-4. Per-point FBA and errors -----------------------------------------
rows = []
for _, r in data.iterrows():
    measured = float(r["growth_rate_h-1"])
    uptake = float(r["glucose_uptake_mmol_gDW_h"])
    with model:
        glc.lower_bound = -uptake
        glc.upper_bound = 0.0
        solution = model.optimize()
        predicted = float(solution.fluxes[BIOMASS])
    abs_err = predicted - measured
    rel_err = 100.0 * (predicted - measured) / measured
    rows.append(
        {
            "glucose_uptake_mmol_gDW_h": uptake,
            "measured_growth_rate_h-1": measured,
            "predicted_growth_rate_h-1": predicted,
            "absolute_error_h-1": abs_err,
            "relative_error_pct": rel_err,
        }
    )
df = pd.DataFrame(rows)
path = os.path.join(RESULTS, "q1_4_chemostat.csv")
df.to_csv(path, index=False)
print(df.to_string(index=False))

# --- 6. Signs of the errors -------------------------------------------------
signs = [float(np.sign(v)) for v in df["absolute_error_h-1"]]
print("Signs of absolute error at the 7 points:", signs)
print("Same sign at every point:", len(set(signs)) == 1)

# --- 7. Summary relative errors ---------------------------------------------
rel = df["relative_error_pct"]
print(f"Mean relative error: {rel.mean():.6f} %")
print(f"Min relative error: {rel.min():.6f} %")
print(f"Max relative error: {rel.max():.6f} %")

# --- 8. Straight-line fits ---------------------------------------------------
x = df["glucose_uptake_mmol_gDW_h"].to_numpy()
fit_rows = []
for label, y in (
    ("predicted", df["predicted_growth_rate_h-1"].to_numpy()),
    ("measured", df["measured_growth_rate_h-1"].to_numpy()),
):
    slope, intercept = np.polyfit(x, y, 1)
    fit_rows.append({"fit": label, "slope_h-1_per_mmol_gDW_h": slope, "intercept_h-1": intercept})
fits = pd.DataFrame(fit_rows)
fits_path = os.path.join(RESULTS, "q1_4_fits.csv")
fits.to_csv(fits_path, index=False)
print(fits.to_string(index=False))

# --- 9. Zero-growth uptake from the measured line ---------------------------
meas_slope = float(fits.loc[fits["fit"] == "measured", "slope_h-1_per_mmol_gDW_h"].iloc[0])
meas_intercept = float(fits.loc[fits["fit"] == "measured", "intercept_h-1"].iloc[0])
zero_growth_uptake = -meas_intercept / meas_slope
print(f"Glucose uptake where measured line gives zero growth: {zero_growth_uptake:.6f} mmol gDW-1 h-1")

# --- 10. ATPM bounds --------------------------------------------------------
try:
    atpm = model.reactions.get_by_id("ATPM")
    print(f"ATPM reaction: {atpm.id} ({atpm.name})")
    print(f"ATPM lower bound: {atpm.lower_bound}")
    print(f"ATPM upper bound: {atpm.upper_bound}")
except KeyError:
    matches = [r for r in model.reactions if "maint" in r.id.lower() or "atpm" in r.id.lower()]
    print("ATPM reaction not found. Matching reactions:")
    for r in matches:
        print(f"{r.id} ({r.name}) lower={r.lower_bound} upper={r.upper_bound}")

# --- 11. Refit ATPM lower bound to the lowest-uptake point -----------------
low = data.sort_values("glucose_uptake_mmol_gDW_h").iloc[0]
low_uptake = float(low["glucose_uptake_mmol_gDW_h"])
low_measured = float(low["growth_rate_h-1"])

atpm = model.reactions.get_by_id("ATPM")
best_lb = None
best_diff = None
best_pred = None
with model:
    glc.lower_bound = -low_uptake
    glc.upper_bound = 0.0
    for i in range(0, 201):
        lb = round(0.0 + 0.1 * i, 1)
        atpm.lower_bound = lb
        sol = model.optimize()
        pred = float(sol.fluxes[BIOMASS])
        diff = abs(pred - low_measured)
        if best_diff is None or diff < best_diff:
            best_diff = diff
            best_lb = lb
            best_pred = pred
print(f"Refitted ATPM lower bound: {best_lb} mmol gDW-1 h-1")
print(f"Predicted growth at lowest uptake with refit: {best_pred:.6f} h-1 (measured {low_measured:.6f})")

atpm_orig_lb = atpm.lower_bound
refit_rows = []
atpm.lower_bound = best_lb
for _, r in data.iterrows():
    measured = float(r["growth_rate_h-1"])
    uptake = float(r["glucose_uptake_mmol_gDW_h"])
    with model:
        glc.lower_bound = -uptake
        glc.upper_bound = 0.0
        sol = model.optimize()
        predicted = float(sol.fluxes[BIOMASS])
    abs_err = predicted - measured
    rel_err = 100.0 * (predicted - measured) / measured
    refit_rows.append(
        {
            "glucose_uptake_mmol_gDW_h": uptake,
            "measured_growth_rate_h-1": measured,
            "predicted_growth_rate_h-1": predicted,
            "absolute_error_h-1": abs_err,
            "relative_error_pct": rel_err,
        }
    )
atpm.lower_bound = atpm_orig_lb
refit = pd.DataFrame(refit_rows)
refit_path = os.path.join(RESULTS, "q1_4_atpm_refit.csv")
refit.to_csv(refit_path, index=False)
print(refit.to_string(index=False))

# --- 12. Figure --------------------------------------------------------------
fig, ax = plt.subplots(figsize=(6.5, 4.5))
ax.plot(df["glucose_uptake_mmol_gDW_h"], df["measured_growth_rate_h-1"], "o-", label="Measured")
ax.plot(df["glucose_uptake_mmol_gDW_h"], df["predicted_growth_rate_h-1"], "s--", label="Predicted")
ax.set_xlabel("Glucose uptake (mmol gDW-1 h-1)")
ax.set_ylabel("Growth rate (h-1)")
ax.set_title("Chemostat validation")
ax.legend()
fig.tight_layout()
fig_path = os.path.join(FIGURES, "q1_4_chemostat.png")
fig.savefig(fig_path, dpi=150)
plt.close(fig)
print(f"Saved figure: {fig_path}")
