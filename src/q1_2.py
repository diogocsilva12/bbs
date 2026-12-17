"""Question 1.2: Wild-type actinorhodin flux, BPCY, growth cost, and pathway genes."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from config import *

import numpy as np
import pandas as pd
from cobra.flux_analysis import pfba

# 1. Wild-type FBA
model = load_model()
solution = model.optimize()
wt_growth = solution.fluxes[BIOMASS]
wt_flux = solution.fluxes[TARGET]
wt_bpcy = bpcy(model, solution)
print(f"WT growth: {wt_growth:.6f} h-1")
print(f"WT {TARGET} flux: {wt_flux:.6f} mmol gDW-1 h-1")
print(f"WT BPCY: {wt_bpcy:.6f}")

# 2. pFBA
pfba_solution = pfba(model)
pfba_flux = pfba_solution.fluxes[TARGET]
print(f"pFBA {TARGET} flux: {pfba_flux:.6f} mmol gDW-1 h-1")

# 3. Substrate carbon uptake
substrate = substrate_cmmol(model, solution)
print(f"Substrate carbon uptake: {substrate:.6f} C-mmol gDW-1 h-1")

# 4. FVA on EX_act_e at 100 % optimum
fva = run_fva(model, [TARGET], fraction_of_optimum=1.0)
fva_min = fva.loc[TARGET, "minimum"]
fva_max = fva.loc[TARGET, "maximum"]
print(f"FVA {TARGET} at 100% optimum: min={fva_min:.6f}, max={fva_max:.6f} mmol gDW-1 h-1")

# 5. Growth cost of forced actinorhodin flux
forced = [0.0, 0.02, 0.04, 0.06, 0.08, 0.1135]
rows = []
for value in forced:
    with model:
        rxn = model.reactions.get_by_id(TARGET)
        rxn.lower_bound = value
        rxn.upper_bound = value
        sol = model.optimize()
        growth = sol.fluxes[BIOMASS]
        rows.append({"act_flux": value, "growth_rate": growth})
        print(f"Forced {TARGET}={value}: growth={growth:.6f} h-1")
table = pd.DataFrame(rows)
table.to_csv(f"{RESULTS}/q1_2_growth_cost.csv", index=False)

# 6. Slope of growth rate against actinorhodin flux
slope = float(np.polyfit(table["act_flux"], table["growth_rate"], 1)[0])
print(f"Slope: {slope:.6f} h-1 per mmol gDW-1 h-1")

# 7. Actinorhodin pathway reactions
act_reactions = model.metabolites.get_by_id("act_c").reactions
path_rows = []
for rxn in act_reactions:
    path_rows.append({
        "reaction_id": rxn.id,
        "reaction_string": rxn.reaction,
        "gene_rule": rxn.gene_reaction_rule,
    })
path_table = pd.DataFrame(path_rows)
path_table.to_csv(f"{RESULTS}/q1_2_act_pathway.csv", index=False)
for rxn in act_reactions:
    print(f"Reaction {rxn.id}: {rxn.reaction} | GPR: {rxn.gene_reaction_rule}")

# 8. Carbon atom count
n_carbon = carbon_atoms(model, "act_c")
print(f"Actinorhodin carbon atoms: {n_carbon}")

# 9. Maximum theoretical carbon yield
ceiling = max_flux(model, TARGET)
print(f"Max {TARGET} flux (growth free, max_flux): {ceiling:.6f} mmol gDW-1 h-1")
ceiling_c = ceiling * n_carbon
yield_c = ceiling_c / substrate
print(f"Carbon in actinorhodin at ceiling: {ceiling_c:.6f} C-mmol gDW-1 h-1")
print(f"Maximum theoretical carbon yield: {yield_c:.6f}")

print("TASK COMPLETE")
