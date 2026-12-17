"""Question 1.3: FVA at 100% and 90% of optimal growth, blocked reactions, and loopless central-carbon bounds."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from config import *

import pandas as pd
from cobra.flux_analysis import find_blocked_reactions


def clean_value(value):
    value = float(value)
    return 0.0 if abs(value) < TOL else value


def clean_range(minimum, maximum):
    rng = abs(float(maximum) - float(minimum))
    return 0.0 if rng < TOL else rng


def main():
    # 1. Load model, run FBA, keep wild-type growth rate.
    model = load_model()
    solution = model.optimize()
    wt_growth = solution.objective_value
    print(f"Wild-type growth rate: {wt_growth:.6f} h-1")

    # 2. Build reaction list.
    reaction_list = [TARGET] + [r.id for r in model.exchanges] + list(CENTRAL_CARBON)
    reaction_list = list(dict.fromkeys(reaction_list))
    print(f"Reaction list size: {len(reaction_list)}")

    # 3. FVA at 100 %.
    fva100 = run_fva(model, reaction_list, fraction_of_optimum=1.0)
    fva100.to_csv(f"{RESULTS}/q1_3_fva_100.csv")
    print("FVA 100 saved.")
    print(fva100.loc[TARGET])

    # 4. FVA at 90 %.
    fva90 = run_fva(model, reaction_list, fraction_of_optimum=0.9)
    fva90.to_csv(f"{RESULTS}/q1_3_fva_90.csv")
    print("FVA 90 saved.")
    print(fva90.loc[TARGET])

    # 5. Range and 6. classification at 100 %.
    # Range is abs(maximum - minimum). Ranges below TOL are set to 0.0.
    # Minimum and maximum values with magnitude below TOL are set to 0.0.
    # Raw solver values are kept in the raw_* columns.
    rows = []
    neg100 = 0
    neg90 = 0
    most_neg100 = 0.0
    most_neg90 = 0.0
    class_changed_by_repair = 0
    for rid in reaction_list:
        raw_mn100 = float(fva100.loc[rid, "minimum"])
        raw_mx100 = float(fva100.loc[rid, "maximum"])
        raw_rng100 = raw_mx100 - raw_mn100
        if raw_rng100 < 0.0:
            neg100 += 1
            most_neg100 = min(most_neg100, raw_rng100)
        mn100 = clean_value(raw_mn100)
        mx100 = clean_value(raw_mx100)
        rng100 = clean_range(raw_mn100, raw_mx100)
        cls100 = "fixed" if rng100 < TOL else "free"
        old_cls100 = "fixed" if raw_rng100 < TOL else "free"
        if old_cls100 != cls100:
            class_changed_by_repair += 1

        raw_mn90 = float(fva90.loc[rid, "minimum"])
        raw_mx90 = float(fva90.loc[rid, "maximum"])
        raw_rng90 = raw_mx90 - raw_mn90
        if raw_rng90 < 0.0:
            neg90 += 1
            most_neg90 = min(most_neg90, raw_rng90)
        mn90 = clean_value(raw_mn90)
        mx90 = clean_value(raw_mx90)
        rng90 = clean_range(raw_mn90, raw_mx90)
        cls90 = "fixed" if rng90 < TOL else "free"
        old_cls90 = "fixed" if raw_rng90 < TOL else "free"
        if old_cls90 != cls90:
            class_changed_by_repair += 1

        rows.append({
            "reaction": rid,
            "min_100": mn100,
            "max_100": mx100,
            "range_100": rng100,
            "class_100": cls100,
            "min_90": mn90,
            "max_90": mx90,
            "range_90": rng90,
            "class_90": cls90,
            "raw_min_100": raw_mn100,
            "raw_max_100": raw_mx100,
            "raw_min_90": raw_mn90,
            "raw_max_90": raw_mx90,
        })

    cls_df = pd.DataFrame(rows)
    cls_df.to_csv(f"{RESULTS}/q1_3_classification.csv", index=False)

    print(f"Rows with negative range at 100% before repair: {neg100}")
    print(f"Most negative range at 100% before repair: {most_neg100}")
    print(f"Rows with negative range at 90% before repair: {neg90}")
    print(f"Most negative range at 90% before repair: {most_neg90}")
    print(f"Rows whose class differs between old and repaired range rule on the same raw values: {class_changed_by_repair}")

    for label, col in (("100%", "class_100"), ("90%", "class_90")):
        fixed = int((cls_df[col] == "fixed").sum())
        free = int((cls_df[col] == "free").sum())
        print(f"{label}: fixed={fixed}, free={free}")

    print("EX_act_e 100% min/max:", fva100.loc[TARGET, "minimum"], fva100.loc[TARGET, "maximum"])
    print("EX_act_e 90% min/max:", fva90.loc[TARGET, "minimum"], fva90.loc[TARGET, "maximum"])

    # 7. Reactions that change class.
    changed = cls_df[cls_df["class_100"] != cls_df["class_90"]]["reaction"].tolist()
    print("Class change 100% -> 90%:", changed)

    # 8. Blocked reactions of whole model, no growth constraint.
    blocked = find_blocked_reactions(model, processes=PROCESSES)
    blocked_df = pd.DataFrame({"reaction": list(blocked)})
    blocked_df.to_csv(f"{RESULTS}/q1_3_blocked.csv", index=False)
    n_blocked = len(blocked)
    pct = 100.0 * n_blocked / 2599.0
    print(f"Blocked reactions: {n_blocked} ({pct:.2f}% of 2599)")

    # 9. 10 exchange reactions with widest range at 90 %.
    exch_ids = [r.id for r in model.exchanges]
    exch90 = cls_df[cls_df["reaction"].isin(exch_ids)].sort_values("range_90", ascending=False)
    top10 = exch90.head(10)
    print("Top 10 exchange reactions by range at 90%:")
    for _, row in top10.iterrows():
        print(f"  {row['reaction']}: min={row['min_90']}, max={row['max_90']}, range={row['range_90']}")

    # 10. Loopless FVA on the central carbon reactions at 100 % and 90 %.
    loopless100 = run_fva(model, CENTRAL_CARBON, 1.0, loopless=True)
    loopless90 = run_fva(model, CENTRAL_CARBON, 0.9, loopless=True)

    central_rows = []
    for rid in CENTRAL_CARBON:
        central_rows.append({
            "reaction": rid,
            "plain_min_100": clean_value(fva100.loc[rid, "minimum"]),
            "plain_max_100": clean_value(fva100.loc[rid, "maximum"]),
            "loopless_min_100": clean_value(loopless100.loc[rid, "minimum"]),
            "loopless_max_100": clean_value(loopless100.loc[rid, "maximum"]),
            "plain_min_90": clean_value(fva90.loc[rid, "minimum"]),
            "plain_max_90": clean_value(fva90.loc[rid, "maximum"]),
            "loopless_min_90": clean_value(loopless90.loc[rid, "minimum"]),
            "loopless_max_90": clean_value(loopless90.loc[rid, "maximum"]),
        })
    central_df = pd.DataFrame(central_rows)
    central_df.to_csv(f"{RESULTS}/q1_3_central_loopless.csv", index=False)
    print("Central carbon loopless table saved.")
    print(central_df.to_string(index=False))

    # 11. Group the 7 free reactions at 100 %.
    free100 = cls_df[cls_df["class_100"] == "free"]["reaction"].tolist()
    print("Free reactions at 100%:", free100)

    # The free reaction outside CENTRAL_CARBON (if any) needs a loopless max
    # to apply the grouping rule. Compute it with run_fva.
    extra_free = [rid for rid in free100 if rid not in CENTRAL_CARBON]
    extra_loopless100 = {}
    if extra_free:
        extra_df = run_fva(model, extra_free, 1.0, loopless=True)
        for rid in extra_free:
            extra_loopless100[rid] = float(extra_df.loc[rid, "maximum"])

    # Near the default bound 1000 means at least 999 (0.1 % below 1000).
    # Far below means less than half of the plain maximum.
    near_bound = 999.0
    group_rows = []
    for rid in free100:
        row = cls_df[cls_df["reaction"] == rid].iloc[0]
        plain_max = float(row["max_100"])
        if rid in CENTRAL_CARBON:
            loop_max = clean_value(loopless100.loc[rid, "maximum"])
        else:
            loop_max = clean_value(extra_loopless100[rid])
        if plain_max < near_bound:
            group = "bounded_free"
        elif loop_max < 0.5 * plain_max:
            group = "loop_driven"
        else:
            group = "unbounded"
        group_rows.append({
            "reaction": rid,
            "plain_max_100": plain_max,
            "loopless_max_100": loop_max,
            "plain_equals_loopless": abs(plain_max - loop_max) <= TOL,
            "group": group,
        })
        print(f"FREE GROUP {rid}: plain_max={plain_max}, loopless_max={loop_max}, group={group}")

    group_df = pd.DataFrame(group_rows)
    group_df.to_csv(f"{RESULTS}/q1_3_free_groups.csv", index=False)

    print("TASK COMPLETE")


if __name__ == "__main__":
    main()
