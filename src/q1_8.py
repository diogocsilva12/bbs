"""Question 1.8: Wild-type, BPCY, and production ceiling comparisons across seven media/nutrient conditions."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from config import *

import pandas as pd
from cobra.flux_analysis import pfba, find_blocked_reactions

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

CONDITIONS = [
    "reference", "o2_50", "o2_20",
    "glutamate_only", "glc_glu_M145", "pi_50", "pi_20",
]


def apply_condition(model, name, wt_o2_uptake, wt_pi_uptake, glu_only_rate):
    if name == "reference":
        return
    if name == "o2_50":
        model.reactions.get_by_id("EX_o2_e").lower_bound = -0.5 * wt_o2_uptake
    elif name == "o2_20":
        model.reactions.get_by_id("EX_o2_e").lower_bound = -0.2 * wt_o2_uptake
    elif name == "glutamate_only":
        model.reactions.get_by_id("EX_glc__D_e").lower_bound = 0.0
        model.reactions.get_by_id("EX_nh4_e").lower_bound = 0.0
        model.reactions.get_by_id("EX_glu__L_e").lower_bound = -glu_only_rate
    elif name == "glc_glu_M145":
        model.reactions.get_by_id("EX_glc__D_e").lower_bound = -0.78
        model.reactions.get_by_id("EX_glu__L_e").lower_bound = -1.97
    elif name == "pi_50":
        model.reactions.get_by_id("EX_pi_e").lower_bound = -0.5 * wt_pi_uptake
    elif name == "pi_20":
        model.reactions.get_by_id("EX_pi_e").lower_bound = -0.2 * wt_pi_uptake
    else:
        raise ValueError(name)


def main():
    model = load_model()

    # --- Reference wild-type solution ---------------------------------------
    with model:
        ref_solution = model.optimize()
        wt_status = ref_solution.status
        wt_mu = ref_solution.objective_value if wt_status == "optimal" else 0.0
        wt_o2_ex = float(ref_solution.fluxes["EX_o2_e"])
        wt_pi_ex = float(ref_solution.fluxes["EX_pi_e"])

    print(f"Wild-type FBA status: {wt_status}")
    print(f"Wild-type growth rate: {wt_mu:.12f} h-1")
    print(f"Wild-type EX_o2_e flux: {wt_o2_ex:.12f} mmol gDW-1 h-1")
    print(f"Wild-type EX_pi_e flux: {wt_pi_ex:.12f} mmol gDW-1 h-1")

    wt_o2_uptake = abs(wt_o2_ex)
    wt_pi_uptake = abs(wt_pi_ex)
    print(f"Wild-type oxygen uptake used: {wt_o2_uptake:.12f} mmol gDW-1 h-1")
    print(f"Wild-type phosphate uptake used: {wt_pi_uptake:.12f} mmol gDW-1 h-1")

    # --- Carbon atom counts for the media -----------------------------------
    glc_c = carbon_atoms(model, "glc__D_e")
    glu_c = carbon_atoms(model, "glu__L_e")
    print(f"Carbon atoms in glucose (glc__D_e): {glc_c}")
    print(f"Carbon atoms in L-glutamate (glu__L_e): {glu_c}")
    ref_c_input = 0.8 * glc_c
    glu_only_rate = ref_c_input / glu_c
    print(f"Reference carbon input: {ref_c_input:.12f} C-mmol gDW-1 h-1")
    print(f"L-glutamate uptake for same carbon input: {glu_only_rate:.12f} mmol gDW-1 h-1")

    for rid in ["EX_o2_e", "EX_pi_e", "EX_glu__L_e", "EX_glc__D_e", "EX_nh4_e"]:
        model.reactions.get_by_id(rid)

    rows = []
    statuses = {}

    for name in CONDITIONS:
        with model:
            apply_condition(model, name, wt_o2_uptake, wt_pi_uptake, glu_only_rate)
            print(f"\n=== Condition: {name} ===")
            for rid in ["EX_o2_e", "EX_pi_e", "EX_glu__L_e", "EX_glc__D_e", "EX_nh4_e"]:
                r = model.reactions.get_by_id(rid)
                print(f"  {rid}: lb={r.lower_bound:.12f} ub={r.upper_bound:.12f}")

            # 1. Condition applied above.
            # 2. FBA.
            fba_sol = model.optimize()
            fba_status = fba_sol.status
            statuses[name] = fba_status
            if fba_status == "optimal":
                mu = float(fba_sol.objective_value)
            else:
                mu = 0.0
            print(f"  FBA status: {fba_status}; growth rate: {mu:.12f} h-1")

            # 4. Sum of absolute fluxes of FBA solution.
            if fba_status == "optimal":
                abs_flux_fba = float(fba_sol.fluxes.abs().sum())
            else:
                abs_flux_fba = float("nan")

            # 3. pFBA.
            pfba_sol = pfba(model)
            pfba_status = pfba_sol.status
            if pfba_status == "optimal":
                mu_pfba = float(pfba_sol.fluxes[BIOMASS])
                abs_flux_pfba = float(pfba_sol.fluxes.abs().sum())
            else:
                mu_pfba = 0.0
                abs_flux_pfba = float("nan")
            print(f"  pFBA status: {pfba_status}; growth rate: {mu_pfba:.12f} h-1; sum abs fluxes: {abs_flux_pfba:.12f}")

            # 5. Carbon input.
            carbon_input = float(substrate_cmmol(model, fba_sol)) if fba_status == "optimal" else float("nan")
            print(f"  Carbon input: {carbon_input:.12f} C-mmol gDW-1 h-1")

            # 6. EX_act_e flux and BPCY from the FBA solution.
            if fba_status == "optimal":
                act_flux_wt = float(fba_sol.fluxes[TARGET])
                bpcy_wt = float(bpcy(model, fba_sol))
            else:
                act_flux_wt = 0.0
                bpcy_wt = float("nan")
            print(f"  EX_act_e flux (FBA): {act_flux_wt:.12e} mmol gDW-1 h-1")
            print(f"  BPCY (FBA): {bpcy_wt:.12e}")

            # 7. Production ceiling, growth free.
            ceiling_free = float(max_flux(model, TARGET))
            print(f"  Ceiling, growth free: {ceiling_free:.12f} mmol gDW-1 h-1")

            # 8. Production ceiling at 10 % of this condition's own growth rate.
            ceiling_10pct = float(max_flux(model, TARGET, min_growth=0.1 * mu))
            print(f"  Ceiling at 10% own growth ({0.1 * mu:.12f} h-1): {ceiling_10pct:.12f} mmol gDW-1 h-1")

            # 9. FVA on TARGET at 100 % and 90 %.
            fva100 = run_fva(model, [TARGET], fraction_of_optimum=1.0)
            fva90 = run_fva(model, [TARGET], fraction_of_optimum=0.9)
            fva_min_100 = float(fva100.loc[TARGET, "minimum"])
            fva_max_100 = float(fva100.loc[TARGET, "maximum"])
            fva_min_90 = float(fva90.loc[TARGET, "minimum"])
            fva_max_90 = float(fva90.loc[TARGET, "maximum"])
            print(f"  FVA TARGET 1.0: min={fva_min_100:.12e}, max={fva_max_100:.12e}")
            print(f"  FVA TARGET 0.9: min={fva_min_90:.12e}, max={fva_max_90:.12e}")

            # 10. FVA on CENTRAL_CARBON at 100 %, save one CSV per condition.
            central = run_fva(model, CENTRAL_CARBON, fraction_of_optimum=1.0)
            central_path = os.path.join(RESULTS, f"q1_8_central_{name}.csv")
            central.to_csv(central_path)
            print(f"  Central carbon FVA saved: {central_path}")

            # 11. Blocked reactions under this condition.
            blocked = find_blocked_reactions(model, processes=PROCESSES)
            n_blocked = len(blocked)
            print(f"  Blocked reactions: {n_blocked}")

            rows.append({
                "condition": name,
                "mu": mu,
                "abs_flux_fba": abs_flux_fba,
                "abs_flux_pfba": abs_flux_pfba,
                "carbon_input_cmmol": carbon_input,
                "act_flux_wt": act_flux_wt,
                "bpcy_wt": bpcy_wt,
                "ceiling_free": ceiling_free,
                "ceiling_10pct": ceiling_10pct,
                "fva_min_100": fva_min_100,
                "fva_max_100": fva_max_100,
                "fva_min_90": fva_min_90,
                "fva_max_90": fva_max_90,
                "n_blocked": n_blocked,
            })

    summary = pd.DataFrame(rows)
    summary_path = os.path.join(RESULTS, "q1_8_summary.csv")
    summary.to_csv(summary_path, index=False)
    print("\n=== Summary ===")
    print(summary.to_string(index=False))

    # --- Comparison ----------------------------------------------------------
    ref_ceiling = float(summary.loc[summary["condition"] == "reference", "ceiling_free"].iloc[0])
    print("\n=== Ceiling ratios vs reference ===")
    ratios = {}
    for _, row in summary.iterrows():
        name = row["condition"]
        ratio = float(row["ceiling_free"]) / ref_ceiling if ref_ceiling != 0 else float("nan")
        ratios[name] = ratio
        print(f"{name}: ratio={ratio:.12f}")

    max_dev_name = max(ratios, key=lambda n: abs(ratios[n] - 1.0))
    print(f"Condition whose ceiling ratio differs most from 1.0: {max_dev_name}; "
          f"ceiling={float(summary.loc[summary['condition'] == max_dev_name, 'ceiling_free'].iloc[0]):.12f} "
          f"mmol gDW-1 h-1; ratio={ratios[max_dev_name]:.12f}")

    raising = [r["condition"] for _, r in summary.iterrows()
               if float(r["ceiling_free"]) > ref_ceiling]
    print(f"Conditions raising the ceiling above reference ({ref_ceiling:.12f}): {raising}")

    above_tol = [r["condition"] for _, r in summary.iterrows()
                 if float(r["act_flux_wt"]) > TOL]
    print(f"Conditions with act_flux_wt above TOL ({TOL}): {above_tol}")

    print("Solver statuses:", statuses)

    # --- Figure --------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(7.0, 5.0))
    ax.bar(summary["condition"], summary["ceiling_free"], color="#4C78A8")
    ax.axhline(ref_ceiling, color="#D62728", linestyle="--", linewidth=1.2,
               label=f"Reference ceiling ({ref_ceiling:.4f})")
    ax.set_xlabel("Condition")
    ax.set_ylabel("Actinorhodin flux ceiling (mmol gDW$^{-1}$ h$^{-1}$)")
    ax.set_title("Actinorhodin production ceiling by condition")
    ax.tick_params(axis="x", rotation=30)
    ax.legend(fontsize=8)
    ax.grid(axis="y", alpha=0.3)
    fig.tight_layout()
    figure_path = os.path.join(FIGURES, "q1_8_ceilings.png")
    fig.savefig(figure_path, dpi=150)
    plt.close(fig)
    print(f"Saved figure: {figure_path}")

    print("TASK COMPLETE")


    run_full_fva()




CONDITIONS_FVA = [
    "reference", "o2_50", "o2_20",
    "glutamate_only", "glc_glu_M145", "pi_50", "pi_20",
]
DEFAULT_BOUND = 1000.0
NEAR_BOUND = 999.0


def _apply_condition_fva(model, name, wt_o2_uptake, wt_pi_uptake, glu_only_rate):
    if name == "reference":
        return
    if name == "o2_50":
        model.reactions.get_by_id("EX_o2_e").lower_bound = -0.5 * wt_o2_uptake
    elif name == "o2_20":
        model.reactions.get_by_id("EX_o2_e").lower_bound = -0.2 * wt_o2_uptake
    elif name == "glutamate_only":
        model.reactions.get_by_id("EX_glc__D_e").lower_bound = 0.0
        model.reactions.get_by_id("EX_nh4_e").lower_bound = 0.0
        model.reactions.get_by_id("EX_glu__L_e").lower_bound = -glu_only_rate
    elif name == "glc_glu_M145":
        model.reactions.get_by_id("EX_glc__D_e").lower_bound = -0.78
        model.reactions.get_by_id("EX_glu__L_e").lower_bound = -1.97
    elif name == "pi_50":
        model.reactions.get_by_id("EX_pi_e").lower_bound = -0.5 * wt_pi_uptake
    elif name == "pi_20":
        model.reactions.get_by_id("EX_pi_e").lower_bound = -0.2 * wt_pi_uptake
    else:
        raise ValueError(name)


def clean_value(value):
    value = float(value)
    return 0.0 if abs(value) < TOL else value


def clean_range(minimum, maximum):
    rng = abs(float(maximum) - float(minimum))
    return 0.0 if rng < TOL else rng


def run_full_fva():
    model = load_model()

    # --- Reference wild-type solution (as in q1_8.py) -----------------------
    with model:
        ref_solution = model.optimize()
        wt_status = ref_solution.status
        wt_mu = ref_solution.objective_value if wt_status == "optimal" else 0.0
        wt_o2_ex = float(ref_solution.fluxes["EX_o2_e"])
        wt_pi_ex = float(ref_solution.fluxes["EX_pi_e"])

    print(f"Wild-type FBA status: {wt_status}")
    print(f"Wild-type growth rate: {wt_mu:.12f} h-1")
    print(f"Wild-type EX_o2_e flux: {wt_o2_ex:.12f} mmol gDW-1 h-1")
    print(f"Wild-type EX_pi_e flux: {wt_pi_ex:.12f} mmol gDW-1 h-1")

    wt_o2_uptake = abs(wt_o2_ex)
    wt_pi_uptake = abs(wt_pi_ex)
    print(f"Wild-type oxygen uptake used: {wt_o2_uptake:.12f} mmol gDW-1 h-1")
    print(f"Wild-type phosphate uptake used: {wt_pi_uptake:.12f} mmol gDW-1 h-1")

    glc_c = carbon_atoms(model, "glc__D_e")
    glu_c = carbon_atoms(model, "glu__L_e")
    ref_c_input = 0.8 * glc_c
    glu_only_rate = ref_c_input / glu_c
    print(f"L-glutamate uptake for reference carbon input: {glu_only_rate:.12f} mmol gDW-1 h-1")

    # --- Reaction list (same as q1_3fix.py) ---------------------------------
    reaction_list = [TARGET] + [r.id for r in model.exchanges] + list(CENTRAL_CARBON)
    reaction_list = list(dict.fromkeys(reaction_list))
    exchange_ids = [r.id for r in model.exchanges]
    exchange_set = set(exchange_ids)
    central_set = set(CENTRAL_CARBON)
    print(f"Reaction list size: {len(reaction_list)}")

    summary_rows = []
    class_by_condition = {}
    free100_by_condition = {}
    bound_rows = []
    widest_rows = []
    statuses = {}

    for name in CONDITIONS_FVA:
        with model:
            _apply_condition_fva(model, name, wt_o2_uptake, wt_pi_uptake, glu_only_rate)
            print(f"\n=== Condition: {name} ===")

            fba_sol = model.optimize()
            fba_status = fba_sol.status
            statuses[name] = fba_status
            mu = float(fba_sol.objective_value) if fba_status == "optimal" else 0.0
            print(f"  FBA status: {fba_status}; growth rate: {mu:.12f} h-1")

            fva100 = run_fva(model, reaction_list, fraction_of_optimum=1.0)
            fva90 = run_fva(model, reaction_list, fraction_of_optimum=0.9)

            rows = []
            for rid in reaction_list:
                mn100 = clean_value(fva100.loc[rid, "minimum"])
                mx100 = clean_value(fva100.loc[rid, "maximum"])
                rng100 = clean_range(fva100.loc[rid, "minimum"], fva100.loc[rid, "maximum"])
                cls100 = "fixed" if rng100 < TOL else "free"

                mn90 = clean_value(fva90.loc[rid, "minimum"])
                mx90 = clean_value(fva90.loc[rid, "maximum"])
                rng90 = clean_range(fva90.loc[rid, "minimum"], fva90.loc[rid, "maximum"])
                cls90 = "fixed" if rng90 < TOL else "free"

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
                })

            df = pd.DataFrame(rows)
            out_path = os.path.join(RESULTS, f"q1_8_fva_{name}.csv")
            df.to_csv(out_path, index=False)
            print(f"  Saved: {out_path}")

            class_by_condition[name] = df.set_index("reaction")

            n_fixed_100 = int((df["class_100"] == "fixed").sum())
            n_free_100 = int((df["class_100"] == "free").sum())
            n_fixed_90 = int((df["class_90"] == "fixed").sum())
            n_free_90 = int((df["class_90"] == "free").sum())

            free100 = df[df["class_100"] == "free"]["reaction"].tolist()
            free100_by_condition[name] = free100
            n_exchange_free_100 = int(sum(1 for r in free100 if r in exchange_set))
            n_central_free_100 = int(sum(1 for r in free100 if r in central_set))

            summary_rows.append({
                "condition": name,
                "mu": mu,
                "n_fixed_100": n_fixed_100,
                "n_free_100": n_free_100,
                "n_fixed_90": n_fixed_90,
                "n_free_90": n_free_90,
                "n_exchange_free_100": n_exchange_free_100,
                "n_central_free_100": n_central_free_100,
            })

            # Reactions reaching the default bound of 1000 or -1000 at 100 % FVA.
            at_bound = df[
                (df["min_100"] <= -DEFAULT_BOUND + TOL)
                | (df["max_100"] >= DEFAULT_BOUND - TOL)
            ]["reaction"].tolist()
            near_bound_rows = df[
                (df["min_100"] <= -NEAR_BOUND)
                | (df["max_100"] >= NEAR_BOUND)
            ]
            n_at_bound = len(at_bound)
            n_near_bound = len(near_bound_rows)
            print(f"  Reactions at default bound (|flux| >= 1000) at 100%: {n_at_bound}")
            print(f"  At default-bound reactions: {at_bound}")
            print(f"  Reactions near default bound (|flux| >= 999) at 100%: {n_near_bound}")
            bound_rows.append({
                "condition": name,
                "n_at_default_bound_100": n_at_bound,
                "n_near_default_bound_100": n_near_bound,
                "at_bound_reactions": ";".join(at_bound),
                "near_bound_reactions": ";".join(near_bound_rows["reaction"].tolist()),
            })

            # 10 exchange reactions with widest range at 90 %.
            exch90 = df[df["reaction"].isin(exchange_set)].sort_values(
                "range_90", ascending=False
            ).head(10)
            for rank, (_, r) in enumerate(exch90.iterrows(), start=1):
                widest_rows.append({
                    "condition": name,
                    "rank": rank,
                    "reaction": r["reaction"],
                    "min_90": r["min_90"],
                    "max_90": r["max_90"],
                    "range_90": r["range_90"],
                })

    summary = pd.DataFrame(summary_rows)
    summary_path = os.path.join(RESULTS, "q1_8_classification_summary.csv")
    summary.to_csv(summary_path, index=False)
    print("\n=== Classification summary ===")
    print(summary.to_string(index=False))

    # Reference row check against task 1.3.
    ref = summary[summary["condition"] == "reference"].iloc[0]
    ref_ok = (
        int(ref["n_fixed_100"]) == 248 and int(ref["n_free_100"]) == 7
        and int(ref["n_fixed_90"]) == 148 and int(ref["n_free_90"]) == 107
    )
    print(
        f"\nReference check: n_fixed_100={int(ref['n_fixed_100'])}, "
        f"n_free_100={int(ref['n_free_100'])}, "
        f"n_fixed_90={int(ref['n_fixed_90'])}, "
        f"n_free_90={int(ref['n_free_90'])}; matches task 1.3: {ref_ok}"
    )
    if not ref_ok:
        print("REFERENCE MISMATCH: stopping.")
        return

    # Free reactions at 100 % per condition.
    print("\n=== Free reactions at 100% ===")
    free_rows = []
    for name in CONDITIONS_FVA:
        fr = free100_by_condition[name]
        print(f"{name}: {fr}")
        for rid in fr:
            free_rows.append({
                "condition": name,
                "reaction": rid,
                "max_100": float(class_by_condition[name].loc[rid, "max_100"]),
                "min_100": float(class_by_condition[name].loc[rid, "min_100"]),
            })
    pd.DataFrame(free_rows).to_csv(
        os.path.join(RESULTS, "q1_8_free_100.csv"), index=False
    )

    # Class changes relative to reference at 100 % and 90 %.
    ref_df = class_by_condition["reference"]
    change_rows = []
    for rid in reaction_list:
        ref_c100 = ref_df.loc[rid, "class_100"]
        ref_c90 = ref_df.loc[rid, "class_90"]
        any_change = False
        row = {"reaction": rid, "class_100_reference": ref_c100, "class_90_reference": ref_c90}
        for name in CONDITIONS_FVA:
            if name == "reference":
                continue
            c100 = class_by_condition[name].loc[rid, "class_100"]
            c90 = class_by_condition[name].loc[rid, "class_90"]
            row[f"class_100_{name}"] = c100
            row[f"class_90_{name}"] = c90
            if c100 != ref_c100 or c90 != ref_c90:
                any_change = True
        if any_change:
            change_rows.append(row)
    change_df = pd.DataFrame(change_rows, columns=[
        "reaction", "class_100_reference", "class_90_reference",
        *[f"class_100_{n}" for n in CONDITIONS if n != "reference"],
        *[f"class_90_{n}" for n in CONDITIONS if n != "reference"],
    ])
    change_path = os.path.join(RESULTS, "q1_8fix_class_changes.csv")
    change_df.to_csv(change_path, index=False)
    print(f"\n=== Class changes vs reference ({len(change_df)} reactions) ===")
    print(change_df.to_string(index=False))

    # Per-condition changes at 100 %.
    print("\n=== Class changes vs reference at 100% by condition ===")
    for name in CONDITIONS_FVA:
        if name == "reference":
            continue
        gains = [
            rid for rid in reaction_list
            if ref_df.loc[rid, "class_100"] == "fixed"
            and class_by_condition[name].loc[rid, "class_100"] == "free"
        ]
        losses = [
            rid for rid in reaction_list
            if ref_df.loc[rid, "class_100"] == "free"
            and class_by_condition[name].loc[rid, "class_100"] == "fixed"
        ]
        print(f"{name}: fixed->free={gains}; free->fixed={losses}")

    print("\n=== Class changes vs reference at 90% by condition ===")
    for name in CONDITIONS_FVA:
        if name == "reference":
            continue
        gains = [
            rid for rid in reaction_list
            if ref_df.loc[rid, "class_90"] == "fixed"
            and class_by_condition[name].loc[rid, "class_90"] == "free"
        ]
        losses = [
            rid for rid in reaction_list
            if ref_df.loc[rid, "class_90"] == "free"
            and class_by_condition[name].loc[rid, "class_90"] == "fixed"
        ]
        print(f"{name}: fixed->free={gains}; free->fixed={losses}")

    # Widest exchanges at 90 %.
    widest_df = pd.DataFrame(widest_rows)
    widest_path = os.path.join(RESULTS, "q1_8fix_widest_exchanges.csv")
    widest_df.to_csv(widest_path, index=False)
    print(f"\n=== Top 10 exchange reactions by range at 90% ({widest_path}) ===")
    for name in CONDITIONS_FVA:
        sub = widest_df[widest_df["condition"] == name]
        print(f"-- {name}")
        for _, r in sub.iterrows():
            print(f"  {r['rank']}. {r['reaction']}: min={r['min_90']}, "
                  f"max={r['max_90']}, range={r['range_90']}")

    # Default-bound counts.
    bound_df = pd.DataFrame(bound_rows)
    bound_path = os.path.join(RESULTS, "q1_8fix_bounds.csv")
    bound_df.to_csv(bound_path, index=False)
    print(f"\n=== Default-bound counts at 100% ({bound_path}) ===")
    print(bound_df[["condition", "n_at_default_bound_100",
                     "n_near_default_bound_100"]].to_string(index=False))

    # Most / fewest free at 100 %.
    s = summary.sort_values("n_free_100", ascending=False)
    most = s.iloc[0]
    fewest = s.iloc[-1]
    print(f"\nMost free reactions at 100%: {most['condition']} ({int(most['n_free_100'])})")
    print(f"Fewest free reactions at 100%: {fewest['condition']} ({int(fewest['n_free_100'])})")
    print("Solver statuses:", statuses)

    print("TASK COMPLETE")




if __name__ == "__main__":
    main()
