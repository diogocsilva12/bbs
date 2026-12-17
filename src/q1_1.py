"""Question 1.1: Model size, default medium, and wild-type FBA vs. pFBA."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from config import *

import pandas as pd
from cobra.flux_analysis import pfba, loopless_solution

# --- 1-2. Load model and report size ---------------------------------------
model = load_model()

n_reactions = len(model.reactions)
n_metabolites = len(model.metabolites)
n_genes = len(model.genes)

print(f"Reactions: {n_reactions}")
print(f"Metabolites: {n_metabolites}")
print(f"Genes: {n_genes}")

# --- 3. Default medium: open exchange reactions ----------------------------
medium_rows = []
for exchange in model.exchanges:
    if exchange.lower_bound < 0:
        metabolite = list(exchange.metabolites.keys())[0]
        medium_rows.append(
            {
                "reaction_id": exchange.id,
                "metabolite_name": metabolite.name,
                "metabolite_id": metabolite.id,
                "uptake_bound": -exchange.lower_bound,
                "lower_bound": exchange.lower_bound,
                "upper_bound": exchange.upper_bound,
            }
        )
medium_df = pd.DataFrame(medium_rows).sort_values("reaction_id").reset_index(drop=True)
medium_path = os.path.join(RESULTS, "q1_1_medium.csv")
medium_df.to_csv(medium_path, index=False)
n_open_exchanges = len(medium_df)
print(f"Open exchange reactions: {n_open_exchanges}")
print(medium_df.to_string(index=False))

glucose_row = medium_df[medium_df["metabolite_id"].str.startswith("glc")]
if len(glucose_row):
    print(f"Glucose uptake bound: {glucose_row.iloc[0]['uptake_bound']}")
else:
    print("Glucose exchange row not found by metabolite_id prefix 'glc'")

# --- 4. FBA ----------------------------------------------------------------
fba_solution = model.optimize()
fba_growth = fba_solution.objective_value
print(f"FBA growth rate: {fba_growth:.6f} h-1")
print(f"FBA status: {fba_solution.status}")

# --- 5. pFBA ---------------------------------------------------------------
pfba_solution = pfba(model)
# pfba() returns the solution of the total-flux minimisation solve, so its
# objective_value is the total absolute flux, not growth. Growth is the flux
# through the biomass reaction.
pfba_growth = float(pfba_solution.fluxes[BIOMASS])
print(f"pFBA growth rate: {pfba_growth:.6f} h-1")
print(f"pFBA solution objective_value (total flux): {pfba_solution.objective_value:.6f}")

# --- 6-7. Sum of absolute fluxes -------------------------------------------
fba_fluxes = fba_solution.fluxes
pfba_fluxes = pfba_solution.fluxes
fba_sum = float(fba_fluxes.abs().sum())
pfba_sum = float(pfba_fluxes.abs().sum())
sum_difference = fba_sum - pfba_sum
print(f"FBA sum of absolute fluxes: {fba_sum:.3f}")
print(f"pFBA sum of absolute fluxes: {pfba_sum:.3f}")
print(f"Difference (FBA - pFBA): {sum_difference:.3f}")

# --- 8. Reactions holding the difference -----------------------------------
flux_diff = pd.DataFrame(
    {
        "reaction_id": model.reactions.list_attr("id"),
        "reaction_name": model.reactions.list_attr("name"),
        "fba_flux": fba_fluxes.values,
        "pfba_flux": pfba_fluxes.values,
    }
)
flux_diff["abs_difference"] = flux_diff["fba_flux"].abs() - flux_diff["pfba_flux"].abs()
flux_diff = flux_diff.sort_values("abs_difference", ascending=False).reset_index(drop=True)
top30 = flux_diff.head(30).copy()
diff_path = os.path.join(RESULTS, "q1_1_flux_difference.csv")
top30.to_csv(diff_path, index=False)
print("Top 30 reactions by abs(FBA) - abs(pFBA):")
print(top30.to_string(index=False))

# --- 9. Reactions with flux in FBA only ------------------------------------
fba_only_count = int(
    ((fba_fluxes.abs() > TOL) & (pfba_fluxes.abs() <= TOL)).sum()
)
print(f"Reactions with flux in FBA but no flux in pFBA (TOL={TOL}): {fba_only_count}")

# --- 10. Closed loops among top 30 -----------------------------------------
loopless = loopless_solution(model)
loopless_fluxes = loopless.fluxes

loops_df = top30.copy()
loops_df["loopless_flux"] = loops_df["reaction_id"].map(lambda rid: float(loopless_fluxes[rid]))
loops_df["is_closed_loop"] = (
    (loops_df["fba_flux"].abs() > TOL) & (loops_df["loopless_flux"].abs() <= TOL)
)
loops_path = os.path.join(RESULTS, "q1_1_loops.csv")
loops_df.to_csv(loops_path, index=False)
n_loop = int(loops_df["is_closed_loop"].sum())
print(f"Top-30 reactions that form a closed loop (zero in loopless solution): {n_loop}")
print(loops_df.to_string(index=False))
