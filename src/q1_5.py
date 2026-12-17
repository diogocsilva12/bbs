"""Question 1.5: Essentiality of default medium components and redundant Fe2+/Fe3+ pair."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from config import *

import itertools
import pandas as pd

# --- 1. Load model and wild-type growth ------------------------------------
model = load_model()
wt_solution = model.optimize()
mu_wt = wt_solution.objective_value
threshold = ESSENTIAL_FRACTION * mu_wt
print(f"Wild-type growth rate: {mu_wt:.6f} h-1")
print(f"Essential threshold (ESSENTIAL_FRACTION={ESSENTIAL_FRACTION} * mu_wt): {threshold:.6f} h-1")

# --- 2. Open exchange reactions of the default medium ----------------------
medium = model.medium
open_ids = sorted(medium.keys())
print(f"Open exchange reactions: {len(open_ids)}")


def metabolite_of(model, exchange_id):
    reaction = model.reactions.get_by_id(exchange_id)
    return list(reaction.metabolites.keys())[0]


def biomass_growth(model):
    solution = model.optimize()
    if solution.status != "optimal":
        return 0.0
    return float(solution.fluxes[BIOMASS])


# --- 3-4. Part A: single closures ------------------------------------------
single_rows = []
for exchange_id in open_ids:
    with model:
        model.reactions.get_by_id(exchange_id).lower_bound = 0
        growth = biomass_growth(model)
    met = metabolite_of(model, exchange_id)
    ratio = growth / mu_wt
    cls = "essential" if growth < threshold else "dispensable"
    single_rows.append(
        {
            "exchange_id": exchange_id,
            "metabolite_name": met.name,
            "metabolite_id": met.id,
            "growth_rate": growth,
            "ratio_to_wt": ratio,
            "class": cls,
        }
    )

single_df = pd.DataFrame(single_rows)
single_path = os.path.join(RESULTS, "q1_5_single.csv")
single_df.to_csv(single_path, index=False)
print(single_df.to_string(index=False))

n_essential = int((single_df["class"] == "essential").sum())
n_dispensable = int((single_df["class"] == "dispensable").sum())
print(f"Essential components: {n_essential}")
print(f"Dispensable components: {n_dispensable}")
print(f"Essential components: {', '.join(single_df.loc[single_df['class'] == 'essential', 'exchange_id'])}")

# --- 7-9. Part B: pair closures among dispensable components ---------------
dispensable = single_df.loc[single_df["class"] == "dispensable", "exchange_id"].tolist()
pairs = list(itertools.combinations(dispensable, 2))
print(f"Pairs tested: {len(pairs)}")

pair_rows = []
redundant_rows = []
for ex_a, ex_b in pairs:
    with model:
        model.reactions.get_by_id(ex_a).lower_bound = 0
        model.reactions.get_by_id(ex_b).lower_bound = 0
        growth = biomass_growth(model)
    met_a = metabolite_of(model, ex_a)
    met_b = metabolite_of(model, ex_b)
    row = {
        "exchange_id_1": ex_a,
        "exchange_id_2": ex_b,
        "metabolite_name_1": met_a.name,
        "metabolite_name_2": met_b.name,
        "metabolite_id_1": met_a.id,
        "metabolite_id_2": met_b.id,
        "growth_rate": growth,
    }
    pair_rows.append(row)
    if growth < threshold:
        shared = sorted(set(met_a.elements.keys()) & set(met_b.elements.keys()))
        row2 = dict(row)
        row2["shared_element"] = ",".join(shared)
        row2["elements_1"] = str(dict(met_a.elements))
        row2["elements_2"] = str(dict(met_b.elements))
        redundant_rows.append(row2)

pairs_df = pd.DataFrame(pair_rows)
redundant_df = pd.DataFrame(redundant_rows)
redundant_path = os.path.join(RESULTS, "q1_5_pairs.csv")
redundant_df.to_csv(redundant_path, index=False)
print(f"Redundant pairs: {len(redundant_df)}")
if len(redundant_df):
    print(redundant_df.to_string(index=False))

# --- 13-16. Part C: minimal medium -----------------------------------------
essential_ids = single_df.loc[single_df["class"] == "essential", "exchange_id"].tolist()
keep = set(essential_ids)

# Keep one member of each redundant pair.
for _, r in redundant_df.iterrows():
    a, b = r["exchange_id_1"], r["exchange_id_2"]
    if a not in keep and b not in keep:
        keep.add(a)

remove = set(dispensable) - keep
minimal_ids = sorted(keep)

minimal_rows = []
for exchange_id in minimal_ids:
    met = metabolite_of(model, exchange_id)
    minimal_rows.append(
        {
            "exchange_id": exchange_id,
            "metabolite_name": met.name,
            "metabolite_id": met.id,
            "uptake_bound": float(medium[exchange_id]),
        }
    )
minimal_df = pd.DataFrame(minimal_rows)
minimal_path = os.path.join(RESULTS, "q1_5_minimal_medium.csv")
minimal_df.to_csv(minimal_path, index=False)
print(f"Minimal medium components: {len(minimal_df)}")
print(f"Removed components: {', '.join(sorted(remove))}")
print(minimal_df.to_string(index=False))

with model:
    for exchange_id in open_ids:
        if exchange_id not in minimal_ids:
            model.reactions.get_by_id(exchange_id).lower_bound = 0
    minimal_growth = biomass_growth(model)
    print(f"Growth rate on minimal medium: {minimal_growth:.6f} h-1")
    print(f"Ratio to wild type: {minimal_growth / mu_wt:.6f}")

print("TASK COMPLETE")
