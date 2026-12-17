"""Question 1.7: Single-gene deletion screen and may-produce vs. must-produce classification."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from config import *

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main():
    import numpy as np
    import pandas as pd
    from cobra.flux_analysis import single_gene_deletion

    # --- 1. Load model and wild-type growth -------------------------------------
    model = load_model()
    wt_solution = model.optimize()
    mu_wt = wt_solution.objective_value
    wt_act = float(wt_solution.fluxes[TARGET])
    print(f"Wild-type growth rate: {mu_wt:.6f} h-1")
    print(f"Wild-type actinorhodin flux: {wt_act:.12e} mmol gDW-1 h-1")

    # --- 2. Single gene deletion screen -----------------------------------------
    raw = single_gene_deletion(model, processes=PROCESSES)
    raw_df = pd.DataFrame(
        {
            "gene_id": raw["ids"].apply(lambda s: sorted(s)[0]),
            "growth": raw["growth"].astype(float),
            "status": raw["status"].astype(str),
        }
    )
    raw_path = os.path.join(RESULTS, "q1_7_all_genes.csv")
    raw_df.to_csv(raw_path, index=False)
    print(f"Genes screened: {len(raw_df)}")
    print(f"Deletion statuses: {raw_df['status'].value_counts().to_dict()}")
    print(f"Saved raw deletion result: {raw_path}")

    # --- 3-4. Survivors and lethal mutants --------------------------------------
    threshold = ESSENTIAL_FRACTION * mu_wt
    raw_df["survives"] = raw_df["growth"] >= threshold
    survivors = raw_df.loc[raw_df["survives"]].copy().reset_index(drop=True)
    lethal = raw_df.loc[~raw_df["survives"]].copy().reset_index(drop=True)
    n_screened = len(raw_df)
    n_survive = len(survivors)
    n_lethal = len(lethal)
    print(f"Growth threshold (1% of WT): {threshold:.12f} h-1")
    print(f"Surviving mutants: {n_survive}")
    print(f"Lethal mutants: {n_lethal}")

    # --- 5. Group survivors by growth rate rounded to 9 decimals ----------------
    survivors["growth_group"] = survivors["growth"].round(9)
    survivors["gene_name"] = [model.genes.get_by_id(gid).name for gid in survivors["gene_id"]]
    groups = {key: grp for key, grp in survivors.groupby("growth_group", sort=False)}
    print(f"Distinct growth rates among survivors (rounded 9 dp): {len(groups)}")

    # --- 6. FVA of TARGET at each mutant's own optimum --------------------------
    def mutant_fva(gid):
        with model:
            model.genes.get_by_id(gid).knock_out()
            res = run_fva(model, [TARGET], fraction_of_optimum=1.0)
            return float(res.loc[TARGET, "minimum"]), float(res.loc[TARGET, "maximum"])


    # Test the group claim on the 3 largest non-singleton growth-rate groups.
    candidate_keys = [k for k, grp in sorted(groups.items(), key=lambda kv: -len(kv[1]))
                      if len(grp) >= 2][:3]
    test_rows = []
    all_agree = True
    for key in candidate_keys:
        members = groups[key]["gene_id"].tolist()
        per_member = []
        for gid in members:
            vmin, vmax = mutant_fva(gid)
            per_member.append((gid, vmin, vmax))
            test_rows.append(
                {
                    "growth_group": key,
                    "group_size": len(members),
                    "gene_id": gid,
                    "growth": float(groups[key].loc[groups[key]["gene_id"] == gid, "growth"].iloc[0]),
                    "fva_min_act": vmin,
                    "fva_max_act": vmax,
                }
            )
        mins = [r[1] for r in per_member]
        maxs = [r[2] for r in per_member]
        spread_min = max(mins) - min(mins)
        spread_max = max(maxs) - min(maxs)
        agree = (spread_min <= TOL) and (spread_max <= TOL)
        all_agree = all_agree and agree
        print(
            f"Group {key} (size {len(members)}): min spread {spread_min:.3e}, "
            f"max spread {spread_max:.3e}, agree within TOL: {agree}"
        )

    test_df = pd.DataFrame(test_rows)
    test_path = os.path.join(RESULTS, "q1_7_group_test.csv")
    test_df.to_csv(test_path, index=False)
    print(f"Saved group test: {test_path}")

    if all_agree:
        fva_mode = "per_growth_rate_group"
        print("Group claim held on the 3 tested groups: running FVA once per growth-rate group.")
        group_fva = {}
        for key, grp in groups.items():
            gid = grp["gene_id"].iloc[0]
            vmin, vmax = mutant_fva(gid)
            group_fva[key] = (vmin, vmax)
        survivors["fva_min_act"] = survivors["growth_group"].map(lambda k: group_fva[k][0])
        survivors["fva_max_act"] = survivors["growth_group"].map(lambda k: group_fva[k][1])
    else:
        fva_mode = "per_mutant"
        print("Group claim failed on the 3 tested groups: running FVA for every surviving mutant.")
        min_vals, max_vals = [], []
        for gid in survivors["gene_id"]:
            vmin, vmax = mutant_fva(gid)
            min_vals.append(vmin)
            max_vals.append(vmax)
        survivors["fva_min_act"] = min_vals
        survivors["fva_max_act"] = max_vals
    print(f"FVA mode used: {fva_mode}")

    # --- 7. Full mutant table ----------------------------------------------------
    mutants = survivors[
        [
            "gene_id",
            "gene_name",
            "growth",
            "fva_min_act",
            "fva_max_act",
        ]
    ].copy()
    mutants = mutants.rename(columns={"growth": "growth_rate"})
    mutants["ratio_to_wt"] = mutants["growth_rate"] / mu_wt
    mutants = mutants[
        [
            "gene_id",
            "gene_name",
            "growth_rate",
            "ratio_to_wt",
            "fva_min_act",
            "fva_max_act",
        ]
    ]
    mutants_path = os.path.join(RESULTS, "q1_7_mutants.csv")
    mutants.to_csv(mutants_path, index=False)
    print(f"Saved mutant table: {mutants_path}")

    # --- 8-9. Ranking and top 20 ------------------------------------------------
    ranked = mutants.sort_values(
        by=["fva_min_act", "fva_max_act", "growth_rate"],
        ascending=[False, False, False],
    ).reset_index(drop=True)
    ranked.insert(0, "rank", np.arange(1, len(ranked) + 1))
    ranked_path = os.path.join(RESULTS, "q1_7_ranked.csv")
    ranked.to_csv(ranked_path, index=False)
    print(f"Saved ranked table: {ranked_path}")
    print("Top 20 mutants by FVA minimum:")
    print(ranked.head(20).to_string(index=False))

    # --- 10-11. Mutants that must produce ---------------------------------------
    must = mutants.loc[mutants["fva_min_act"] > TOL]
    n_must = len(must)
    print(f"Mutants with FVA minimum above TOL ({TOL}): {n_must}")
    if n_must == 0:
        print("No single gene deletion makes actinorhodin a necessary product.")
        idx_max_min = mutants["fva_min_act"].idxmax()
        row_max_min = mutants.loc[idx_max_min]
        print(
            f"Largest FVA minimum: {row_max_min['fva_min_act']:.12e} mmol gDW-1 h-1, "
            f"gene {row_max_min['gene_id']} ({row_max_min['gene_name']})"
        )
    else:
        top_must = mutants.sort_values("fva_min_act", ascending=False).iloc[0]
        print(
            f"Largest FVA minimum: {top_must['fva_min_act']:.12e} mmol gDW-1 h-1, "
            f"gene {top_must['gene_id']} ({top_must['gene_name']})"
        )

    # --- 12. Mutants that may produce -------------------------------------------
    may = mutants.loc[(mutants["fva_max_act"] > TOL) & (mutants["fva_min_act"].abs() <= TOL)]
    n_may = len(may)
    print(f"Mutants with FVA maximum above TOL and minimum 0: {n_may}")

    # --- 13-14. Top 10 by FVA maximum and BPCY ceilings -------------------------
    top10 = mutants.sort_values(
        by=["fva_max_act", "growth_rate", "fva_min_act"],
        ascending=[False, False, False],
    ).head(10).copy()
    top10.insert(0, "rank_max", np.arange(1, len(top10) + 1))
    SUBSTRATE_CMMOL = 4.8
    top10["bpcy_ceiling"] = (top10["growth_rate"] * top10["fva_max_act"]) / SUBSTRATE_CMMOL
    top10 = top10[
        [
            "rank_max",
            "gene_id",
            "gene_name",
            "growth_rate",
            "fva_min_act",
            "fva_max_act",
            "bpcy_ceiling",
        ]
    ]
    top10_path = os.path.join(RESULTS, "q1_7_top10_bpcy.csv")
    top10.to_csv(top10_path, index=False)
    print(f"Substrate for BPCY ceiling: {SUBSTRATE_CMMOL} C-mmol gDW-1 h-1")
    print("Top 10 mutants by FVA maximum with BPCY ceiling:")
    print(top10.to_string(index=False))
    print(f"Saved top 10 table: {top10_path}")

    print("TASK COMPLETE")


    run_ranking()





def mutant_measures(model, gid, mu_mutant):
    """Ceiling, ceiling at 10 % growth, and 90 % FVA min/max with gene knocked out."""
    with model:
        model.genes.get_by_id(gid).knock_out()
        ceiling = max_flux(model, TARGET)
        ceiling_10 = max_flux(model, TARGET, min_growth=0.1 * mu_mutant)
        fva90 = run_fva(model, [TARGET], fraction_of_optimum=0.9)
        fva90_min = float(fva90.loc[TARGET, "minimum"])
        fva90_max = float(fva90.loc[TARGET, "maximum"])
    return ceiling, ceiling_10, fva90_min, fva90_max


def run_ranking():
    # --- 1. Load model and wild-type measures ---------------------------------
    model = load_model()
    wt_solution = model.optimize()
    mu_wt = wt_solution.objective_value
    print(f"Wild-type growth rate: {mu_wt:.6f} h-1")

    wt_ceiling = max_flux(model, TARGET)
    wt_ceiling_10 = max_flux(model, TARGET, min_growth=0.1 * mu_wt)
    wt_fva90 = run_fva(model, [TARGET], fraction_of_optimum=0.9)
    wt_fva90_min = float(wt_fva90.loc[TARGET, "minimum"])
    wt_fva90_max = float(wt_fva90.loc[TARGET, "maximum"])
    print(f"Wild-type ceiling: {wt_ceiling:.12f} mmol gDW-1 h-1")
    print(f"Wild-type ceiling at 10% growth: {wt_ceiling_10:.12f} mmol gDW-1 h-1")
    print(f"Wild-type 90% FVA minimum: {wt_fva90_min:.12e} mmol gDW-1 h-1")
    print(f"Wild-type 90% FVA maximum: {wt_fva90_max:.12f} mmol gDW-1 h-1")

    known = {
        "ceiling": 0.113509,
        "ceiling_10": 0.102248,
        "fva90_max": 0.011379,
    }
    print(f"Known ceiling check: {wt_ceiling:.6f} vs {known['ceiling']}")
    print(f"Known ceiling at 10% check: {wt_ceiling_10:.6f} vs {known['ceiling_10']}")
    print(f"Known 90% FVA maximum check: {wt_fva90_max:.6f} vs {known['fva90_max']}")

    # --- 2. Load the surviving mutants table -----------------------------------
    mutants_path = os.path.join(RESULTS, "q1_7_mutants.csv")
    mutants = pd.read_csv(mutants_path, float_precision="round_trip")
    print(f"Loaded mutants: {len(mutants)} from {mutants_path}")
    mutants["growth_group"] = mutants["growth_rate"].round(9)
    groups = {key: grp for key, grp in mutants.groupby("growth_group", sort=False)}
    print(f"Distinct growth rates among survivors (rounded 9 dp): {len(groups)}")

    # --- 3. Re-test the growth-rate group claim on the same 3 groups -----------
    group_test_path = os.path.join(RESULTS, "q1_7_group_test.csv")
    if os.path.exists(group_test_path):
        tested_groups = pd.read_csv(group_test_path, float_precision="round_trip")["growth_group"].unique().tolist()
        candidate_keys = sorted(tested_groups)
        print(f"Using the 3 groups tested by task 1.7: {candidate_keys}")
    else:
        candidate_keys = [k for k, grp in sorted(groups.items(), key=lambda kv: -len(kv[1]))
                          if len(grp) >= 2][:3]
        candidate_keys = sorted(candidate_keys)
        print(f"Using the 3 largest non-singleton groups: {candidate_keys}")

    test_rows = []
    for key in candidate_keys:
        grp = groups[key]
        members = grp["gene_id"].tolist()
        per_member = []
        for _, mrow in grp.iterrows():
            gid = mrow["gene_id"]
            vals = mutant_measures(model, gid, float(mrow["growth_rate"]))
            per_member.append(vals)
            test_rows.append(
                {
                    "growth_group": key,
                    "group_size": len(members),
                    "gene_id": gid,
                    "growth_rate": float(mrow["growth_rate"]),
                    "ceiling": vals[0],
                    "ceiling_10pct": vals[1],
                    "fva90_min_act": vals[2],
                    "fva90_max_act": vals[3],
                }
            )
        arr = np.array(per_member, dtype=float)
        spread_ceiling = float(arr[:, 0].max() - arr[:, 0].min())
        spread_ceiling_10 = float(arr[:, 1].max() - arr[:, 1].min())
        spread_fva90_min = float(arr[:, 2].max() - arr[:, 2].min())
        spread_fva90_max = float(arr[:, 3].max() - arr[:, 3].min())
        print(
            f"Group {key} (size {len(members)}): ceiling spread {spread_ceiling:.3e}, "
            f"ceiling_10 spread {spread_ceiling_10:.3e}, "
            f"fva90_min spread {spread_fva90_min:.3e}, "
            f"fva90_max spread {spread_fva90_max:.3e}"
        )

    test_df = pd.DataFrame(test_rows)
    # Attach spreads as summary rows in a separate summary table.
    summary_rows = []
    for key in candidate_keys:
        sub = test_df.loc[test_df["growth_group"] == key]
        summary_rows.append(
            {
                "growth_group": key,
                "group_size": int(sub["group_size"].iloc[0]),
                "spread_ceiling": float(sub["ceiling"].max() - sub["ceiling"].min()),
                "spread_ceiling_10pct": float(sub["ceiling_10pct"].max() - sub["ceiling_10pct"].min()),
                "spread_fva90_min_act": float(sub["fva90_min_act"].max() - sub["fva90_min_act"].min()),
                "spread_fva90_max_act": float(sub["fva90_max_act"].max() - sub["fva90_max_act"].min()),
            }
        )
    summary_df = pd.DataFrame(summary_rows)
    test_path = os.path.join(RESULTS, "q1_7fix_group_test.csv")
    test_df.to_csv(test_path, index=False)
    summary_path = os.path.join(RESULTS, "q1_7fix_group_spread.csv")
    summary_df.to_csv(summary_path, index=False)
    print(f"Saved group test: {test_path}")
    print(f"Saved group spread summary: {summary_path}")

    max_spread = max(
        summary_df["spread_ceiling"].max(),
        summary_df["spread_ceiling_10pct"].max(),
        summary_df["spread_fva90_min_act"].max(),
        summary_df["spread_fva90_max_act"].max(),
    )
    all_agree = bool(max_spread <= TOL)
    print(f"Largest spread across the 3 tested groups and 3 measures: {max_spread:.3e}")
    print(f"All spreads at or below TOL ({TOL}): {all_agree}")

    # --- 4. Compute measures per group or per mutant ----------------------------
    if all_agree:
        mode = "per_growth_rate_group"
        print("Group claim held on the 3 tested groups: computing measures once per growth-rate group.")
        group_vals = {}
        for key, grp in groups.items():
            row = grp.iloc[0]
            gid = row["gene_id"]
            mu_m = float(row["growth_rate"])
            group_vals[key] = mutant_measures(model, gid, mu_m)
        mutants["ceiling"] = mutants["growth_group"].map(lambda k: group_vals[k][0])
        mutants["ceiling_10pct"] = mutants["growth_group"].map(lambda k: group_vals[k][1])
        mutants["fva90_min_act"] = mutants["growth_group"].map(lambda k: group_vals[k][2])
        mutants["fva90_max_act"] = mutants["growth_group"].map(lambda k: group_vals[k][3])
    else:
        mode = "per_mutant"
        print("Group claim failed on the 3 tested groups: computing measures for every surviving mutant.")
        vals = [mutant_measures(model, row["gene_id"], float(row["growth_rate"]))
                for _, row in mutants.iterrows()]
        mutants["ceiling"] = [v[0] for v in vals]
        mutants["ceiling_10pct"] = [v[1] for v in vals]
        mutants["fva90_min_act"] = [v[2] for v in vals]
        mutants["fva90_max_act"] = [v[3] for v in vals]
    print(f"Measures mode used: {mode}")

    # --- 5. Full table ----------------------------------------------------------
    table = mutants[
        [
            "gene_id",
            "gene_name",
            "growth_rate",
            "ratio_to_wt",
            "ceiling",
            "ceiling_10pct",
            "fva90_min_act",
            "fva90_max_act",
        ]
    ].copy()
    measures_path = os.path.join(RESULTS, "q1_7_measures.csv")
    table.to_csv(measures_path, index=False)
    print(f"Saved measures table: {measures_path}")

    # --- 6. Ranking by ceiling --------------------------------------------------
    ranked_ceiling = table.sort_values(
        by=["ceiling", "growth_rate", "gene_id"],
        ascending=[False, False, True],
    ).reset_index(drop=True)
    ranked_ceiling.insert(0, "rank", np.arange(1, len(ranked_ceiling) + 1))
    ceiling_path = os.path.join(RESULTS, "q1_7_ranked_ceiling.csv")
    ranked_ceiling.to_csv(ceiling_path, index=False)
    print(f"Saved ceiling ranking: {ceiling_path}")
    print("Top 20 by ceiling:")
    print(ranked_ceiling.head(20).to_string(index=False))

    # --- 7. Ranking by 90 % FVA maximum ----------------------------------------
    ranked_fva90 = table.sort_values(
        by=["fva90_max_act", "growth_rate", "gene_id"],
        ascending=[False, False, True],
    ).reset_index(drop=True)
    ranked_fva90.insert(0, "rank", np.arange(1, len(ranked_fva90) + 1))
    fva90_path = os.path.join(RESULTS, "q1_7_ranked_fva90.csv")
    ranked_fva90.to_csv(fva90_path, index=False)
    print(f"Saved 90% FVA ranking: {fva90_path}")
    print("Top 20 by 90% FVA maximum:")
    print(ranked_fva90.head(20).to_string(index=False))

    # --- 8. Distinct values -----------------------------------------------------
    def count_tol_clusters(values):
        s = sorted(float(v) for v in values)
        n = 1
        ref = s[0]
        for v in s[1:]:
            if v - ref > TOL:
                n += 1
                ref = v
        return n

    n_distinct_ceiling = int(table["ceiling"].nunique())
    n_distinct_fva90_max = int(table["fva90_max_act"].nunique())
    n_clusters_ceiling = count_tol_clusters(table["ceiling"])
    n_clusters_fva90_max = count_tol_clusters(table["fva90_max_act"])
    print(f"Distinct ceiling values (exact): {n_distinct_ceiling}")
    print(f"Distinct 90% FVA maximum values (exact): {n_distinct_fva90_max}")
    print(f"Distinct ceiling values (TOL-separated): {n_clusters_ceiling}")
    print(f"Distinct 90% FVA maximum values (TOL-separated): {n_clusters_fva90_max}")

    # --- 9. Mutants beating the wild-type ceiling --------------------------------
    beat_ceiling = table.loc[table["ceiling"] > wt_ceiling + TOL].sort_values(
        by=["ceiling", "growth_rate"], ascending=[False, False]
    )
    print(f"Mutants with ceiling above wild-type ceiling ({wt_ceiling:.6f}) by more than TOL: {len(beat_ceiling)}")
    print(beat_ceiling.to_string(index=False))

    # --- 10. Mutants beating the wild-type 90 % FVA maximum ----------------------
    beat_fva90 = table.loc[table["fva90_max_act"] > wt_fva90_max + TOL].sort_values(
        by=["fva90_max_act", "growth_rate"], ascending=[False, False]
    )
    print(f"Mutants with 90% FVA maximum above wild-type ({wt_fva90_max:.6f}) by more than TOL: {len(beat_fva90)}")
    print("Top 10 by 90% FVA maximum:")
    print(beat_fva90.head(10).to_string(index=False))

    # --- 11. Mutants whose 90 % FVA minimum is above TOL -------------------------
    must90 = table.loc[table["fva90_min_act"] > TOL].sort_values(
        by=["fva90_min_act", "growth_rate"], ascending=[False, False]
    )
    print(f"Mutants with 90% FVA minimum above TOL ({TOL}): {len(must90)}")
    print(must90.to_string(index=False))

    # --- 12. Mutants below the wild-type ceiling ---------------------------------
    below_ceiling = table.loc[table["ceiling"] < wt_ceiling - TOL].sort_values(
        by=["ceiling", "growth_rate", "gene_id"], ascending=[True, True, True]
    )
    print(f"Mutants with ceiling below wild-type ceiling ({wt_ceiling:.6f}) by more than TOL: {len(below_ceiling)}")
    print("10 lowest ceiling:")
    print(below_ceiling.head(10).to_string(index=False))

    # --- 13. Figure --------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(7.0, 5.0))
    ax.scatter(
        table["ratio_to_wt"],
        table["ceiling"],
        s=8,
        alpha=0.6,
        label="Mutants (n=%d)" % len(table),
    )
    ax.scatter(
        [1.0],
        [wt_ceiling],
        s=60,
        marker="*",
        color="red",
        label="Wild type",
        zorder=5,
    )
    ax.set_xlabel("Growth-rate ratio to wild type")
    ax.set_ylabel("Actinorhodin ceiling (mmol gDW-1 h-1)")
    ax.set_title("Actinorhodin ceiling vs growth-rate ratio")
    ax.legend()
    fig.tight_layout()
    figure_path = os.path.join(FIGURES, "q1_7fix_ceiling_vs_growth.png")
    fig.savefig(figure_path, dpi=150)
    plt.close(fig)
    print(f"Saved figure: {figure_path}")

    print("TASK COMPLETE")




if __name__ == "__main__":
    main()
