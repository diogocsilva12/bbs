"""Question 2.2: Simulation of the M1152 four-cluster deletion across all seven target compounds."""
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
mu_wt = float(wt_solution.objective_value)
print(f"Wild-type growth rate mu_wt: {mu_wt:.6f} h-1")

# Wild-type reaction bounds before any knockout.
wt_bounds = {
    r.id: (float(r.lower_bound), float(r.upper_bound)) for r in model.reactions
}

# --- 2-3. Wild-type targets -------------------------------------------------
before_rows = []
for group, (compound, reaction_id) in ALL_TARGETS.items():
    wt_flux = float(wt_solution.fluxes[reaction_id])
    ceiling_free = max_flux(model, reaction_id)
    ceiling_10 = max_flux(model, reaction_id, min_growth=0.1 * mu_wt)
    before_rows.append(
        {
            "group": group,
            "compound": compound,
            "reaction": reaction_id,
            "mu_before": mu_wt,
            "wildtype_flux": wt_flux,
            "ceiling_growth_free": ceiling_free,
            "ceiling_10pct_mu": ceiling_10,
        }
    )
    print(
        f"WT {reaction_id:22s} flux={wt_flux:.12f}  "
        f"ceiling_free={ceiling_free:.12f}  ceiling_10pct={ceiling_10:.12f}"
    )

before_df = pd.DataFrame(before_rows)
before_path = os.path.join(RESULTS, "q2_2_before.csv")
before_df.to_csv(before_path, index=False)
print(f"Saved: {before_path}")

# --- 4. Gene counts per cluster --------------------------------------------
cluster_counts = []
knockout_genes = []
for cluster, (first, last) in M1152_CLUSTERS.items():
    present = genes_in_range(model, first, last)
    lo = int(first[3:])
    hi = int(last[3:])
    n_range = hi - lo + 1
    n_present = len(present)
    n_missing = n_range - n_present
    cluster_counts.append(
        {
            "cluster": cluster,
            "first": first,
            "last": last,
            "range_size": n_range,
            "genes_present": n_present,
            "genes_missing": n_missing,
        }
    )
    knockout_genes.extend(present)
    print(
        f"Cluster {cluster:4s} {first}-{last}: range={n_range}  "
        f"present={n_present}  missing={n_missing}"
    )

knockout_genes = sorted(set(knockout_genes))
print(f"Total genes to knock out: {len(knockout_genes)}")

# --- 5-9. Build M1152 and compute after -------------------------------------
with model:
    for gid in knockout_genes:
        model.genes.get_by_id(gid).knock_out()

    after_bounds = {
        r.id: (float(r.lower_bound), float(r.upper_bound)) for r in model.reactions
    }

    disabled_rows = []
    for r in model.reactions:
        lo_b, hi_b = wt_bounds[r.id]
        lo_a, hi_a = after_bounds[r.id]
        had_capacity = (lo_b < -TOL) or (hi_b > TOL)
        has_capacity_after = (lo_a < -TOL) or (hi_a > TOL)
        if had_capacity and not has_capacity_after:
            disabled_rows.append(
                {
                    "reaction_id": r.id,
                    "reaction_name": r.name,
                    "gene_rule": r.gene_reaction_rule,
                    "lb_before": lo_b,
                    "ub_before": hi_b,
                    "lb_after": lo_a,
                    "ub_after": hi_a,
                }
            )
    disabled_df = pd.DataFrame(disabled_rows)
    disabled_path = os.path.join(RESULTS, "q2_2_disabled_reactions.csv")
    disabled_df.to_csv(disabled_path, index=False)
    print(f"Total genes knocked out: {len(knockout_genes)}")
    print(f"Reactions disabled by knockouts: {len(disabled_df)}")
    print(f"Saved: {disabled_path}")

    m1152_solution = model.optimize()
    mu_m1152 = float(m1152_solution.objective_value)
    print(f"M1152 growth rate mu_after: {mu_m1152:.6f} h-1")

    after_rows = []
    for group, (compound, reaction_id) in ALL_TARGETS.items():
        m1152_flux = float(m1152_solution.fluxes[reaction_id])
        ceiling_free = max_flux(model, reaction_id)
        ceiling_10 = max_flux(model, reaction_id, min_growth=0.1 * mu_m1152)
        after_rows.append(
            {
                "group": group,
                "compound": compound,
                "reaction": reaction_id,
                "mu_after": mu_m1152,
                "m1152_flux": m1152_flux,
                "ceiling_growth_free": ceiling_free,
                "ceiling_10pct_mu": ceiling_10,
            }
        )
        print(
            f"M1152 {reaction_id:22s} flux={m1152_flux:.12f}  "
            f"ceiling_free={ceiling_free:.12f}  ceiling_10pct={ceiling_10:.12f}"
        )


after_df = pd.DataFrame(after_rows)
after_path = os.path.join(RESULTS, "q2_2_after.csv")
after_df.to_csv(after_path, index=False)
print(f"Saved: {after_path}")

cluster_df = pd.DataFrame(cluster_counts)
cluster_path = os.path.join(RESULTS, "q2_2_clusters.csv")
cluster_df.to_csv(cluster_path, index=False)
print(cluster_df.to_string(index=False))

# --- 10-11. Comparison table ------------------------------------------------
comparison_rows = []
for group, (compound, reaction_id) in ALL_TARGETS.items():
    b = before_df.loc[before_df["reaction"] == reaction_id].iloc[0]
    a = after_df.loc[after_df["reaction"] == reaction_id].iloc[0]
    cb = float(b["ceiling_growth_free"])
    ca = float(a["ceiling_growth_free"])
    ratio = ca / cb if abs(cb) > TOL else float("nan")
    comparison_rows.append(
        {
            "group": group,
            "compound": compound,
            "reaction": reaction_id,
            "mu_before": mu_wt,
            "mu_after": mu_m1152,
            "ceiling_before": cb,
            "ceiling_after": ca,
            "ceiling_ratio": ratio,
            "ceiling_change": ca - cb,
        }
    )
comparison_df = pd.DataFrame(comparison_rows)
comparison_path = os.path.join(RESULTS, "q2_2_comparison.csv")
comparison_df.to_csv(comparison_path, index=False)
print(comparison_df.to_string(index=False))
print(f"Saved: {comparison_path}")

# --- 12. Growth change ------------------------------------------------------
mu_ratio = mu_m1152 / mu_wt
print(f"Growth mu_before={mu_wt:.12f} h-1  mu_after={mu_m1152:.12f} h-1  "
      f"ratio={mu_ratio:.12f}")

# --- 13-15. Direction of ceiling changes -----------------------------------
down = comparison_df[comparison_df["ceiling_change"] < -TOL]
up = comparison_df[comparison_df["ceiling_change"] > TOL]
unchanged = comparison_df[comparison_df["ceiling_change"].abs() <= TOL]
print(f"Ceilings DOWN ({len(down)}): {list(down['reaction'])}")
print(f"Ceilings UP ({len(up)}): {list(up['reaction'])}")
print(f"Ceilings UNCHANGED within TOL ({len(unchanged)}): {list(unchanged['reaction'])}")

# --- 16-18. Specific compounds ---------------------------------------------
for rid in ("EX_act_e", "DM_RED_c", "EX_CDA_e"):
    row = comparison_df.loc[comparison_df["reaction"] == rid].iloc[0]
    print(f"{rid}: before={row['ceiling_before']:.12f}  "
          f"after={row['ceiling_after']:.12f}  is_zero_after={abs(row['ceiling_after']) <= TOL}")

print("Non-deleted-cluster compounds:")
for rid in ("DM_germicidinA_c", "DM_geosmin_c", "DM_msh_c", "DM_albflon_c"):
    row = comparison_df.loc[comparison_df["reaction"] == rid].iloc[0]
    print(f"{rid}: before={row['ceiling_before']:.12f}  "
          f"after={row['ceiling_after']:.12f}  difference={row['ceiling_change']:.12f}")

# --- 19. Carbon in the 4 deleted-cluster products --------------------------
# Products of the 4 deleted clusters: act, red, cda, cpk (EX_ycpk_e).
deleted_products = [
    ("act", "EX_act_e"),
    ("red", "DM_RED_c"),
    ("cda", "EX_CDA_e"),
    ("cpk", "EX_ycpk_e"),
]
carbon_rows = []
total_carbon_ceiling = 0.0
for cluster, rid in deleted_products:
    ceiling = max_flux(model, rid)  # model is wild type outside `with`
    met = list(model.reactions.get_by_id(rid).metabolites.keys())[0]
    n_c = carbon_atoms(model, met.id)
    c_flux = ceiling * n_c
    total_carbon_ceiling += c_flux
    carbon_rows.append(
        {
            "cluster": cluster,
            "reaction": rid,
            "metabolite": met.id,
            "carbon_atoms": n_c,
            "ceiling_wt": ceiling,
            "carbon_ceiling": c_flux,
        }
    )
    print(f"Carbon WT {cluster} {rid}: ceiling={ceiling:.12f}  C={n_c}  "
          f"carbon_ceiling={c_flux:.12f} C-mmol gDW-1 h-1")
carbon_df = pd.DataFrame(carbon_rows)
carbon_path = os.path.join(RESULTS, "q2_2_carbon.csv")
carbon_df.to_csv(carbon_path, index=False)
print(f"Total WT carbon ceiling into 4 deleted products: "
      f"{total_carbon_ceiling:.12f} C-mmol gDW-1 h-1")
print(f"Saved: {carbon_path}")

# --- 20. Figure -------------------------------------------------------------
plot_df = comparison_df.copy()
vals = np.concatenate([plot_df["ceiling_before"].to_numpy(), plot_df["ceiling_after"].to_numpy()])
positive = vals[vals > TOL]
use_log = False
if positive.size > 0:
    span = positive.max() / positive.min()
    use_log = span > 1e2
    print(f"Ceiling value span (max/min of positive): {span:.6e}; log scale: {use_log}")

x = np.arange(len(plot_df))
width = 0.38
fig, ax = plt.subplots(figsize=(10.0, 5.5))
ax.bar(x - width / 2, plot_df["ceiling_before"], width, label="Wild type",
       color="#4C78A8")
ax.bar(x + width / 2, plot_df["ceiling_after"], width, label="M1152",
       color="#F58518")
if use_log:
    floor = max(positive.min() / 10.0, 1e-12)
    ax.set_yscale("log")
    ax.set_ylim(floor, positive.max() * 10.0)
ax.set_xticks(x)
ax.set_xticklabels(
    [f"{c}\n({r})" for c, r in zip(plot_df["compound"], plot_df["reaction"])],
    fontsize=7, rotation=30, ha="right",
)
ax.set_ylabel("Production ceiling (mmol gDW$^{-1}$ h$^{-1}$)")
ax.set_title("Production ceiling before and after M1152 deletions")
ax.legend(fontsize=8)
ax.grid(axis="y", alpha=0.3)
fig.tight_layout()
figure_path = os.path.join(FIGURES, "q2_2_ceilings.png")
fig.savefig(figure_path, dpi=150)
plt.close(fig)
print(f"Saved figure: {figure_path}")

print("TASK COMPLETE")
