"""Question 1.6: Actinorhodin production ceilings and growth-production trade-off envelope."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from config import *

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# --- 1. Load model and wild-type growth ------------------------------------
model = load_model()
wt_solution = model.optimize()
mu_wt = wt_solution.objective_value
print(f"Wild-type growth rate: {mu_wt:.6f} h-1")

# --- 2-3. Case (a): growth free --------------------------------------------
ceiling_free_plain = max_flux(model, TARGET)
print(f"Ceiling, growth free, plain: {ceiling_free_plain:.12f} mmol gDW-1 h-1")

with model:
    model.objective = model.reactions.get_by_id(TARGET)
    sol_free = model.optimize()
    growth_at_free_ceiling = float(sol_free.fluxes[BIOMASS])
    act_at_free_ceiling = float(sol_free.fluxes[TARGET])
print(f"Growth rate at free ceiling: {growth_at_free_ceiling:.12f} h-1")
print(f"Actinorhodin flux at free ceiling solution: {act_at_free_ceiling:.12f} mmol gDW-1 h-1")

# --- 4. Case (b): biomass >= 10 % of wild-type growth ----------------------
min_growth_10 = 0.1 * mu_wt
ceiling_10_plain = max_flux(model, TARGET, min_growth=min_growth_10)
print(f"Minimum growth bound (10 % WT): {min_growth_10:.12f} h-1")
print(f"Ceiling at 10 % WT growth, plain: {ceiling_10_plain:.12f} mmol gDW-1 h-1")

# --- 5. Loopless ceilings ---------------------------------------------------
ceiling_free_loopless = max_flux(model, TARGET, loopless=True)
ceiling_10_loopless = max_flux(model, TARGET, min_growth=min_growth_10, loopless=True)
print(f"Ceiling, growth free, loopless: {ceiling_free_loopless:.12f} mmol gDW-1 h-1")
print(f"Ceiling at 10 % WT growth, loopless: {ceiling_10_loopless:.12f} mmol gDW-1 h-1")
diff_free = ceiling_free_loopless - ceiling_free_plain
diff_10 = ceiling_10_loopless - ceiling_10_plain
print(f"Loopless minus plain, growth free: {diff_free:.3e} mmol gDW-1 h-1")
print(f"Loopless minus plain, 10 % WT growth: {diff_10:.3e} mmol gDW-1 h-1")
print(f"Abs difference below TOL ({TOL}) growth free: {abs(diff_free) < TOL}")
print(f"Abs difference below TOL ({TOL}) 10 % WT: {abs(diff_10) < TOL}")

# --- 6. Save the 4 ceiling values -------------------------------------------
ceilings_df = pd.DataFrame(
    [
        {"case": "growth_free_plain", "min_growth": 0.0, "loopless": False,
         "actinorhodin_flux": ceiling_free_plain},
        {"case": "growth_free_loopless", "min_growth": 0.0, "loopless": True,
         "actinorhodin_flux": ceiling_free_loopless},
        {"case": "10pct_wt_plain", "min_growth": min_growth_10, "loopless": False,
         "actinorhodin_flux": ceiling_10_plain},
        {"case": "10pct_wt_loopless", "min_growth": min_growth_10, "loopless": True,
         "actinorhodin_flux": ceiling_10_loopless},
    ]
)
ceilings_path = os.path.join(RESULTS, "q1_6_ceilings.csv")
ceilings_df.to_csv(ceilings_path, index=False)
print(ceilings_df.to_string(index=False))

# --- 7. Production envelope --------------------------------------------------
envelope = cobra.flux_analysis.production_envelope(
    model, reactions=[TARGET], objective=BIOMASS, points=25
)
envelope_path = os.path.join(RESULTS, "q1_6_envelope.csv")
envelope.to_csv(envelope_path, index=False)
print(envelope.to_string(index=False))

# --- 8. Four corners of the envelope ----------------------------------------
# Growth rate when actinorhodin flux is 0 (explicit solve with target fixed at 0).
with model:
    model.reactions.get_by_id(TARGET).upper_bound = 0.0
    model.objective = model.reactions.get_by_id(BIOMASS)
    sol_act0 = model.optimize()
    growth_act0 = float(sol_act0.fluxes[BIOMASS])
print(f"Corner growth at actinorhodin flux 0: {growth_act0:.12f} h-1")

# Maximum actinorhodin flux when growth is 0 (biomass fixed at 0).
with model:
    model.reactions.get_by_id(BIOMASS).upper_bound = 0.0
    model.objective = model.reactions.get_by_id(TARGET)
    sol_growth0 = model.optimize()
    act_growth0 = float(sol_growth0.fluxes[TARGET])
    growth_check = float(sol_growth0.fluxes[BIOMASS])
print(f"Corner max actinorhodin flux at growth 0: {act_growth0:.12f} mmol gDW-1 h-1")
print(f"Biomass flux in that solution: {growth_check:.12e} h-1")

# Actinorhodin flux at the wild-type growth rate.
act_at_wt_growth = max_flux(model, TARGET, min_growth=mu_wt)
print(f"Corner actinorhodin flux at WT growth {mu_wt:.12f}: {act_at_wt_growth:.12e} mmol gDW-1 h-1")

# Growth rate at maximum actinorhodin flux (from the case (a) solution).
print(f"Corner growth at maximum actinorhodin flux: {growth_at_free_ceiling:.12e} h-1")

# Envelope-derived corners for cross-check.
row_act0 = envelope.loc[envelope[TARGET].abs().idxmin()]
row_growth_max = envelope.loc[envelope["flux_maximum"].idxmax()]
print(f"Envelope row at actinorhodin flux 0: growth_max={row_act0['flux_maximum']:.12f} h-1, act={row_act0[TARGET]:.12e}")
print(f"Envelope row at maximum growth: growth={row_growth_max['flux_maximum']:.12f} h-1, act={row_growth_max[TARGET]:.12e}")

corners_df = pd.DataFrame(
    [
        {"corner": "growth_at_act_flux_0", "growth_rate": growth_act0,
         "actinorhodin_flux": 0.0},
        {"corner": "max_act_flux_at_growth_0", "growth_rate": 0.0,
         "actinorhodin_flux": act_growth0},
        {"corner": "act_flux_at_wt_growth", "growth_rate": mu_wt,
         "actinorhodin_flux": act_at_wt_growth},
        {"corner": "growth_at_max_act_flux", "growth_rate": growth_at_free_ceiling,
         "actinorhodin_flux": act_at_free_ceiling},
    ]
)
corners_path = os.path.join(RESULTS, "q1_6_corners.csv")
corners_df.to_csv(corners_path, index=False)
print(corners_df.to_string(index=False))

# --- 9-10. Boundary linearity and shape -------------------------------------
x_growth = envelope["flux_maximum"].to_numpy(dtype=float)
y_act = envelope[TARGET].to_numpy(dtype=float)
slope, intercept = np.polyfit(x_growth, y_act, 1)
y_fit = slope * x_growth + intercept
ss_res = float(np.sum((y_act - y_fit) ** 2))
ss_tot = float(np.sum((y_act - np.mean(y_act)) ** 2))
r_squared = 1.0 - ss_res / ss_tot
residuals = y_act - y_fit
max_distance = float(np.max(np.abs(residuals)))
print(f"Boundary fit slope: {slope:.12f} mmol gDW-1 h-1 per h-1")
print(f"Boundary fit intercept: {intercept:.12f} mmol gDW-1 h-1")
print(f"Boundary fit R-squared: {r_squared:.12f}")
print(f"Largest absolute distance from fitted line: {max_distance:.12e} mmol gDW-1 h-1")

quad_a, quad_b, quad_c = np.polyfit(x_growth, y_act, 2)
if r_squared > 0.999:
    shape = "linear"
elif quad_a < 0:
    shape = "concave"
else:
    shape = "convex"
print(f"Quadratic coefficient: {quad_a:.12f}")
print(f"Shape: {shape}")

fit_df = pd.DataFrame(
    [
        {"slope": slope, "intercept": intercept, "r_squared": r_squared,
         "max_abs_distance": max_distance, "quadratic_coefficient": quad_a,
         "shape": shape}
    ]
)
fit_path = os.path.join(RESULTS, "q1_6_fit.csv")
fit_df.to_csv(fit_path, index=False)
print(fit_df.to_string(index=False))

# --- 11. Point at maximum growth with actinorhodin flux above 0 -------------
max_growth_env = float(envelope["flux_maximum"].max())
rows_at_max_growth = envelope.loc[np.isclose(envelope["flux_maximum"], max_growth_env, atol=0.0, rtol=0.0)]
act_at_max_growth = float(rows_at_max_growth[TARGET].max())
rows_positive = envelope.loc[envelope[TARGET] > TOL]
positive_at_max_growth = bool(np.any(np.isclose(rows_positive["flux_maximum"], max_growth_env, atol=0.0, rtol=0.0)))
print(f"Maximum growth in envelope: {max_growth_env:.12f} h-1")
print(f"Actinorhodin flux at maximum growth: {act_at_max_growth:.12e} mmol gDW-1 h-1")
print(f"Envelope point with act > {TOL} at maximum growth: {positive_at_max_growth}")
print(f"Max growth among rows with act > {TOL}: {float(rows_positive['flux_maximum'].max()):.12f} h-1")

# --- 12. Figure --------------------------------------------------------------
order = np.argsort(x_growth)
x_sorted = x_growth[order]
y_sorted = y_act[order]

fig, ax = plt.subplots(figsize=(7.0, 5.0))
ax.fill_between(x_sorted, 0.0, y_sorted, color="#4C78A8", alpha=0.25, label="Feasible region")
ax.plot(x_sorted, y_sorted, color="#1F4E79", linewidth=2.0, label="Envelope boundary")
ax.scatter([mu_wt], [0.0], color="#D62728", s=60, zorder=5, label="Wild type")
ax.annotate(
    f"Wild type\n({mu_wt:.4f}, 0)",
    xy=(mu_wt, 0.0), xytext=(-10, 25), textcoords="offset points",
    ha="right", fontsize=8,
)
ax.scatter(
    [min_growth_10], [ceiling_10_plain], color="#2CA02C", s=60, zorder=5,
    label="10 % WT growth point",
)
ax.annotate(
    f"10 % WT growth\n({min_growth_10:.4f}, {ceiling_10_plain:.4f})",
    xy=(min_growth_10, ceiling_10_plain), xytext=(10, -30), textcoords="offset points",
    ha="left", fontsize=8,
)
ax.set_xlabel("Growth rate (h$^{-1}$)")
ax.set_ylabel("Actinorhodin flux (mmol gDW$^{-1}$ h$^{-1}$)")
ax.set_xlim(0.0, mu_wt * 1.05)
ax.set_ylim(0.0, act_growth0 * 1.15)
ax.set_title("Actinorhodin production envelope")
ax.legend(loc="upper right", fontsize=8)
ax.grid(alpha=0.3)
fig.tight_layout()
figure_path = os.path.join(FIGURES, "q1_6_envelope.png")
fig.savefig(figure_path, dpi=150)
plt.close(fig)
print(f"Saved figure: {figure_path}")

print("TASK COMPLETE")
