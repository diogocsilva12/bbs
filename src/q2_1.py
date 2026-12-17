"""Question 2.1: Essential genes and reactions on the reference medium with threshold sensitivity."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from config import *

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from cobra.flux_analysis import single_gene_deletion, single_reaction_deletion


def effective_growth(values):
    """Replace non-finite growth by 0 and values within TOL of 0 by 0."""
    eff = np.where(np.isfinite(values), values, 0.0)
    return np.where(np.abs(eff) <= TOL, 0.0, eff)


def reaction_subsystem(reaction):
    """Subsystem from the SBML annotation, with the COBRApy field as fallback."""
    subsystem = reaction.annotation.get("subsystem", "")
    if not subsystem:
        subsystem = reaction.subsystem
    return subsystem


def main():
    # --- 1. Load model and wild-type growth --------------------------------
    model = load_model()
    wt_solution = model.optimize()
    mu_wt = float(wt_solution.objective_value)
    threshold_abs = ESSENTIAL_FRACTION * mu_wt
    print(f"Number of genes: {len(model.genes)}")
    print(f"Number of reactions: {len(model.reactions)}")
    print(f"Wild-type growth rate: {mu_wt:.12f} h-1")
    print(f"Essential fraction threshold: {ESSENTIAL_FRACTION}")
    print(f"Absolute growth threshold: {threshold_abs:.12e} h-1")

    # --- 2-3. Single gene deletions ----------------------------------------
    gene_del = single_gene_deletion(model, processes=PROCESSES)
    gene_del = gene_del.copy()
    gene_del["ids"] = gene_del["ids"].apply(lambda s: next(iter(s)))
    gene_del = gene_del.rename(columns={"ids": "gene_id"})
    gene_del = gene_del.sort_values("gene_id").reset_index(drop=True)
    gene_del_path = os.path.join(RESULTS, "q2_1_gene_deletions.csv")
    gene_del.to_csv(gene_del_path, index=False)
    print(f"Gene deletion statuses: {gene_del['status'].value_counts().to_dict()}")
    print(f"NaN gene growth values: {int(gene_del['growth'].isna().sum())}")
    print(f"Saved: {gene_del_path}")

    # --- 4-5. Classify genes -----------------------------------------------
    gene_mu = gene_del["growth"].to_numpy(dtype=float)
    # Non-optimal mutants are treated as zero growth; |growth| <= TOL is zero.
    gene_mu_eff = effective_growth(gene_mu)
    gene_essential_mask = gene_mu_eff < threshold_abs
    n_genes_essential = int(np.sum(gene_essential_mask))
    n_genes_nonessential = int(len(gene_del) - n_genes_essential)
    print(f"Essential genes: {n_genes_essential} out of {len(gene_del)}")
    print(f"Non-essential genes: {n_genes_nonessential} out of {len(gene_del)}")

    essential_gene_ids = gene_del.loc[gene_essential_mask, "gene_id"].tolist()
    essential_genes = pd.DataFrame(
        {
            "gene_id": essential_gene_ids,
            "gene_name": [model.genes.get_by_id(g).name for g in essential_gene_ids],
            "mutant_growth_rate": gene_mu_eff[gene_essential_mask],
        }
    )
    ess_genes_path = os.path.join(RESULTS, "q2_1_essential_genes.csv")
    essential_genes.to_csv(ess_genes_path, index=False)
    print(f"Saved: {ess_genes_path}")

    # --- 6-7. Single reaction deletions ------------------------------------
    reaction_del = single_reaction_deletion(model, processes=PROCESSES)
    reaction_del = reaction_del.copy()
    reaction_del["ids"] = reaction_del["ids"].apply(lambda s: next(iter(s)))
    reaction_del = reaction_del.rename(columns={"ids": "reaction_id"})
    reaction_del = reaction_del.sort_values("reaction_id").reset_index(drop=True)
    reaction_del_path = os.path.join(RESULTS, "q2_1_reaction_deletions.csv")
    reaction_del.to_csv(reaction_del_path, index=False)
    print(f"Reaction deletion statuses: {reaction_del['status'].value_counts().to_dict()}")
    print(f"NaN reaction growth values: {int(reaction_del['growth'].isna().sum())}")
    print(f"Saved: {reaction_del_path}")

    # --- 8-9. Classify reactions -------------------------------------------
    reaction_mu = reaction_del["growth"].to_numpy(dtype=float)
    reaction_mu_eff = effective_growth(reaction_mu)
    reaction_essential_mask = reaction_mu_eff < threshold_abs
    n_reactions_essential = int(np.sum(reaction_essential_mask))
    n_reactions_nonessential = int(len(reaction_del) - n_reactions_essential)
    print(f"Essential reactions: {n_reactions_essential} out of {len(reaction_del)}")
    print(f"Non-essential reactions: {n_reactions_nonessential} out of {len(reaction_del)}")

    essential_reaction_ids = reaction_del.loc[reaction_essential_mask, "reaction_id"].tolist()
    essential_reactions = pd.DataFrame(
        {
            "reaction_id": essential_reaction_ids,
            "reaction_name": [model.reactions.get_by_id(r).name for r in essential_reaction_ids],
            "subsystem": [
            reaction_subsystem(model.reactions.get_by_id(r)) for r in essential_reaction_ids
        ],
            "gene_rule": [
                model.reactions.get_by_id(r).gene_reaction_rule for r in essential_reaction_ids
            ],
            "mutant_growth_rate": reaction_mu_eff[reaction_essential_mask],
        }
    )
    ess_reactions_path = os.path.join(RESULTS, "q2_1_essential_reactions.csv")
    essential_reactions.to_csv(ess_reactions_path, index=False)
    print(f"Saved: {ess_reactions_path}")

    # --- 10-11. Threshold sweep --------------------------------------------
    sweep_rows = []
    for threshold in (0.0, 0.001, 0.01, 0.05, 0.1, 0.5):
        cutoff = threshold * mu_wt
        sweep_rows.append(
            {
                "threshold_fraction": threshold,
                "threshold_growth_rate": cutoff,
                "essential_genes": int(np.sum(gene_mu_eff < cutoff)),
                "essential_reactions": int(np.sum(reaction_mu_eff < cutoff)),
            }
        )
    sweep = pd.DataFrame(sweep_rows)
    sweep_path = os.path.join(RESULTS, "q2_1_threshold_sweep.csv")
    sweep.to_csv(sweep_path, index=False)
    print(sweep.to_string(index=False))
    print(f"Saved: {sweep_path}")

    # --- 12-14. Growth-rate distribution checks ----------------------------
    between_mask = (gene_mu_eff > TOL) & (gene_mu_eff < mu_wt - TOL)
    zero_mask = np.abs(gene_mu_eff) <= TOL
    wt_mask = np.abs(gene_mu_eff - mu_wt) <= TOL
    n_between = int(np.sum(between_mask))
    n_zero = int(np.sum(zero_mask))
    n_wt_like = int(np.sum(wt_mask))
    print(f"Genes with 0 < mutant growth < mu_wt: {n_between}")
    print(f"Genes with mutant growth 0 within TOL: {n_zero}")
    print(f"Genes with mutant growth equal to mu_wt within TOL: {n_wt_like}")
    print(f"Raw genes with growth < 0: {int(np.sum(gene_mu < 0.0))}")
    print(f"Raw most negative gene growth: {float(np.min(gene_mu)):.12e} h-1")
    print(f"Raw genes with 0 < growth < mu_wt: {int(np.sum((gene_mu > 0.0) & (gene_mu < mu_wt)))}")

    # --- 15. Histogram ------------------------------------------------------
    fractions = gene_mu_eff / mu_wt
    fig, ax = plt.subplots(figsize=(7.0, 5.0))
    ax.hist(fractions, bins=50, color="#4C78A8", edgecolor="black", linewidth=0.5)
    ax.axvline(0.01, color="#D62728", linestyle="--", linewidth=1.5, label="0.01")
    ax.set_xlabel("Mutant growth rate / wild-type growth rate")
    ax.set_ylabel("Number of genes")
    ax.set_title("Single-gene deletion growth fractions")
    ax.legend(loc="upper right", fontsize=8)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    figure_path = os.path.join(FIGURES, "q2_1_gene_histogram.png")
    fig.savefig(figure_path, dpi=150)
    plt.close(fig)
    print(f"Saved figure: {figure_path}")

    # --- 16-19. Cross-checks ------------------------------------------------
    n_empty_rule = sum(
        1
        for rid in essential_reaction_ids
        if model.reactions.get_by_id(rid).gene_reaction_rule.strip() == ""
    )
    print(f"Essential reactions with empty gene rule: {n_empty_rule}")

    essential_gene_set = set(essential_gene_ids)
    print("Essential genes in M1152 clusters:")
    for cluster, (first, last) in M1152_CLUSTERS.items():
        cluster_genes = genes_in_range(model, first, last)
        cluster_essential = sorted(g for g in cluster_genes if g in essential_gene_set)
        print(
            f"  {cluster} ({first}-{last}): {len(cluster_essential)} essential "
            f"of {len(cluster_genes)} genes; {cluster_essential}"
        )

    acts19_essential = "ACTS19" in set(essential_reaction_ids)
    print(f"ACTS19 essential: {acts19_essential}")
    if "ACTS19" in set(model.reactions.list_attr("id")):
        acts19_mu = reaction_del.loc[reaction_del["reaction_id"] == "ACTS19", "growth"].iloc[0]
        print(f"ACTS19 mutant growth rate: {acts19_mu:.12f} h-1")

    subsystem_counts = essential_reactions["subsystem"].fillna("").value_counts()
    top_subsystems = subsystem_counts.head(10)
    print("Top 10 subsystems by essential reaction count:")
    for subsystem, count in top_subsystems.items():
        print(f"  {subsystem}: {count}")
    top_df = pd.DataFrame(
        {
            "subsystem": top_subsystems.index,
            "essential_reactions": top_subsystems.to_numpy(),
        }
    )
    top_path = os.path.join(RESULTS, "q2_1_top_subsystems.csv")
    top_df.to_csv(top_path, index=False)
    print(f"Saved: {top_path}")

    print("TASK COMPLETE")


if __name__ == "__main__":
    main()
