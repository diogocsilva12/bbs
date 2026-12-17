"""Question 2.4: Gene-level strain design with MEWpy (GKOProblem/GOUProblem, BPCY vs. WYIELD)."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from config import *

import csv
import logging
import time
import traceback

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from cobra.flux_analysis import pfba

import mewpy.simulation as ms
from mewpy.problems import GKOProblem, GOUProblem
from mewpy.optimization import EA
from mewpy.optimization.evaluation import BPCY, WYIELD

logging.getLogger("mewpy").setLevel(logging.ERROR)
logging.getLogger("jmetal").setLevel(logging.ERROR)

RESULTS_DIR = RESULTS
FIGURES_DIR = FIGURES

RUN_SPECS = [
    ("gko_bpcy", GKOProblem, "BPCY"),
    ("gko_wyield", GKOProblem, "WYIELD"),
    ("gou_bpcy", GOUProblem, "BPCY"),
    ("gou_wyield", GOUProblem, "WYIELD"),
]


def shutdown_ray():
    try:
        import ray
        if ray.is_initialized():
            ray.shutdown()
    except Exception:
        pass


def set_mewpy_solver(solver_name):
    """Make MEWpy construct its cobrapy simulator with this solver."""
    ms.default_solver = solver_name


def evaluator_for(name):
    if name == "BPCY":
        return BPCY(BIOMASS, TARGET, uptake="EX_glc__D_e")
    if name == "WYIELD":
        return WYIELD(BIOMASS, TARGET)
    raise ValueError(name)


def mods_to_str(mods):
    return ";".join(f"{gid}:{float(factor):g}" for gid, factor in sorted(mods.items()))


def record_from_solution(run_name, solution):
    mods = {str(k): float(v) for k, v in solution.values.items()}
    return {
        "run": run_name,
        "mods_dict": mods,
        "modifications": mods_to_str(mods),
        "n_modifications": len(mods),
        "objective": float(solution.get_fitness()[0]),
    }


def step0_benchmark():
    print("=== Step 0: solver benchmark ===")
    rows = []
    for solver_name in (SOLVER, SOLVER_SEQUENTIAL):
        set_mewpy_solver(solver_name)
        model = load_model()
        evaluator = BPCY(BIOMASS, TARGET, uptake="EX_glc__D_e")
        problem = GKOProblem(model, fevaluation=[evaluator], candidate_max_size=6)
        t0 = time.perf_counter()
        error_text = ""
        n_solutions = 0
        try:
            solutions = EA(
                problem, max_generations=3, population_size=10, seed=13, mp=True
            ).run()
            n_solutions = len(solutions)
        except Exception as exc:
            error_text = f"{type(exc).__name__}: {exc}"
            print(traceback.format_exc())
        finally:
            shutdown_ray()
        elapsed = time.perf_counter() - t0
        rows.append(
            {
                "solver": solver_name,
                "wall_clock_s": elapsed,
                "n_solutions": n_solutions,
                "error": error_text,
            }
        )
        print(f"Solver {solver_name}: wall-clock {elapsed:.6f} s, solutions {n_solutions}, error {error_text!r}")

    bench_df = pd.DataFrame(rows)
    bench_path = os.path.join(RESULTS_DIR, "q2_4_benchmark.csv")
    bench_df.to_csv(bench_path, index=False)
    print(f"Saved: {bench_path}")

    valid = bench_df[bench_df["error"] == ""]
    if len(valid) == 0:
        chosen = SOLVER
    else:
        chosen = str(valid.loc[valid["wall_clock_s"].idxmin(), "solver"])
    print(f"Chosen solver: {chosen}")
    return chosen, rows


def step1_wt_objectives():
    print("=== Step 1: wild-type objective values ===")
    rows = []
    for objective_name in ("BPCY", "WYIELD"):
        model = load_model()
        evaluator = evaluator_for(objective_name)
        problem = GOUProblem(model, fevaluation=[evaluator])
        value = float(problem.evaluate_solution(set())[0])
        rows.append({"objective": objective_name, "value": value})
        print(f"Wild-type {objective_name}: {value:.15e}")
    df = pd.DataFrame(rows)
    path = os.path.join(RESULTS_DIR, "q2_4_wt_objectives.csv")
    df.to_csv(path, index=False)
    print(f"Saved: {path}")
    return rows


def step2_runs():
    print("=== Step 2: four EA runs ===")
    all_records = []
    summaries = []
    errors = []

    for run_name, problem_class, objective_name in RUN_SPECS:
        print(f"--- Run {run_name} ---")
        model = load_model()
        evaluator = evaluator_for(objective_name)
        problem = problem_class(
            model, fevaluation=[evaluator], candidate_max_size=6
        )
        t0 = time.perf_counter()
        solutions = []
        error_text = ""
        try:
            solutions = EA(
                problem,
                max_generations=50,
                population_size=50,
                seed=13,
                mp=True,
            ).run()
        except Exception as exc:
            error_text = f"{type(exc).__name__}: {exc}"
            print(traceback.format_exc())
            errors.append({"run": run_name, "stage": "EA", "error": error_text})
        finally:
            shutdown_ray()
        elapsed = time.perf_counter() - t0

        records = [record_from_solution(run_name, solution) for solution in solutions]
        all_records.extend(records)

        if records:
            best_objective = max(r["objective"] for r in records)
            only_zero = all(abs(r["objective"]) <= TOL for r in records)
        else:
            best_objective = float("nan")
            only_zero = False
        summaries.append(
            {
                "run": run_name,
                "problem": problem_class.__name__,
                "objective_name": objective_name,
                "best_objective": best_objective,
                "n_solutions": len(records),
                "wall_clock_s": elapsed,
                "only_zero_solutions": only_zero,
                "error": error_text,
            }
        )
        print(
            f"Run {run_name}: best objective {best_objective:.15e}, "
            f"solutions {len(records)}, wall-clock {elapsed:.6f} s, "
            f"only_zero {only_zero}, error {error_text!r}"
        )

    run_order = {name: i for i, (name, _, _) in enumerate(RUN_SPECS)}
    all_records.sort(
        key=lambda r: (
            run_order.get(r["run"], 99),
            -r["objective"],
            r["n_modifications"],
            r["modifications"],
        )
    )

    solutions_path = os.path.join(RESULTS_DIR, "q2_4_solutions.csv")
    with open(solutions_path, "w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["run", "modifications", "n_modifications", "objective"])
        for r in all_records:
            writer.writerow(
                [r["run"], r["modifications"], r["n_modifications"], repr(r["objective"])]
            )
    print(f"Saved: {solutions_path}")

    runs_path = os.path.join(RESULTS_DIR, "q2_4_runs.csv")
    pd.DataFrame(summaries).to_csv(runs_path, index=False)
    print(f"Saved: {runs_path}")

    zero_runs = [s["run"] for s in summaries if s["only_zero_solutions"]]
    print(f"Runs with only zero-valued solutions: {zero_runs}")
    return all_records, summaries, errors


def apply_modifications(model, mods, is_gou):
    """Apply candidate modifications inside a model context.

    Knockouts (GKO, and GOU factor 0): gene.knock_out().
    GOU factor f > 0: scale relative to wild-type reference flux via GOUProblem.
    """
    from mewpy.problems import GOUProblem
    ou_mods = {gid: float(f) for gid, f in mods.items() if is_gou and float(f) != 0.0}
    constraints = GOUProblem(model, []).solution_to_constraints(ou_mods) if ou_mods else {}
    for gid in sorted(mods):
        factor = float(mods[gid])
        if (not is_gou) or factor == 0.0:
            model.genes.get_by_id(gid).knock_out()
    for rxn_id, bounds in constraints.items():
        model.reactions.get_by_id(rxn_id).bounds = bounds


def step3_audit(records):
    print("=== Step 3: manual audit ===")
    audit_rows = []
    for idx, rec in enumerate(records, start=1):
        run_name = rec["run"]
        is_gou = run_name.startswith("gou_")
        mods = rec["mods_dict"]
        row = {
            "run": run_name,
            "modifications": rec["modifications"],
            "n_modifications": rec["n_modifications"],
            "growth_rate": float("nan"),
            "pfba_product_flux": float("nan"),
            "fva_min": float("nan"),
            "fva_max": float("nan"),
            "bpcy": float("nan"),
        }
        model = load_model()
        try:
            with model:
                apply_modifications(model, mods, is_gou)
                fba_sol = model.optimize()
                if fba_sol.status == "optimal":
                    row["growth_rate"] = float(fba_sol.objective_value)
                    pfba_sol = pfba(model)
                    row["pfba_product_flux"] = float(pfba_sol.fluxes[TARGET])
                    # config.py: use loopless=True for the 2.4 audit.
                    fva = run_fva(
                        model, [TARGET], fraction_of_optimum=1.0, loopless=True
                    )
                    row["fva_min"] = float(fva.loc[TARGET, "minimum"])
                    row["fva_max"] = float(fva.loc[TARGET, "maximum"])
                    row["bpcy"] = float(bpcy(model, fba_sol))
                else:
                    print(
                        f"Audit {idx}/{len(records)} {run_name} {rec['modifications']!r}: "
                        f"FBA status {fba_sol.status}"
                    )
        except Exception as exc:
            print(
                f"Audit {idx}/{len(records)} {run_name} {rec['modifications']!r} failed: "
                f"{type(exc).__name__}: {exc}"
            )
            print(traceback.format_exc())
        row["mods_dict"] = mods
        row["objective"] = rec["objective"]
        audit_rows.append(row)
        if idx % 10 == 0 or idx == len(records):
            print(
                f"Audited {idx}/{len(records)}: {run_name} {rec['modifications']!r} "
                f"growth={row['growth_rate']:.8f} pfba_act={row['pfba_product_flux']:.8e} "
                f"fva_min={row['fva_min']:.8e} fva_max={row['fva_max']:.8e} "
                f"bpcy={row['bpcy']:.8e}"
            )

    audit_path = os.path.join(RESULTS_DIR, "q2_4_audit.csv")
    with open(audit_path, "w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(
            [
                "run",
                "modifications",
                "n_modifications",
                "growth_rate",
                "pfba_product_flux",
                "fva_min",
                "fva_max",
                "bpcy",
            ]
        )
        for r in audit_rows:
            writer.writerow(
                [
                    r["run"],
                    r["modifications"],
                    r["n_modifications"],
                    repr(r["growth_rate"]),
                    repr(r["pfba_product_flux"]),
                    repr(r["fva_min"]),
                    repr(r["fva_max"]),
                    repr(r["bpcy"]),
                ]
            )
    print(f"Saved: {audit_path}")
    return audit_rows


def step4_comparison(audit_rows):
    print("=== Step 4: comparison ===")
    n_audited = len(audit_rows)
    must = [
        r
        for r in audit_rows
        if np.isfinite(r["fva_min"]) and r["fva_min"] > TOL
    ]
    may = [
        r
        for r in audit_rows
        if np.isfinite(r["fva_max"])
        and r["fva_max"] > TOL
        and np.isfinite(r["fva_min"])
        and abs(r["fva_min"]) <= TOL
    ]
    print(f"Audited solutions: {n_audited}")
    print(f"Must produce (FVA min > TOL): {len(must)}")
    print(f"May produce (FVA max > TOL, min 0): {len(may)}")

    # per-run means
    mean_rows = []
    for run_name, _, _ in RUN_SPECS:
        subset = [r for r in audit_rows if r["run"] == run_name]
        if subset:
            mean_mods = float(np.mean([r["n_modifications"] for r in subset]))
            mean_fva_max = float(
                np.mean([r["fva_max"] for r in subset])
            )
        else:
            mean_mods = float("nan")
            mean_fva_max = float("nan")
        mean_rows.append(
            {
                "run": run_name,
                "n_audited": len(subset),
                "mean_n_modifications": mean_mods,
                "mean_fva_max": mean_fva_max,
            }
        )
        print(
            f"Run {run_name}: audited {len(subset)}, mean modifications {mean_mods:.6f}, "
            f"mean audited FVA maximum {mean_fva_max:.12e}"
        )
    means_path = os.path.join(RESULTS_DIR, "q2_4_run_means.csv")
    pd.DataFrame(mean_rows).to_csv(means_path, index=False)
    print(f"Saved: {means_path}")

    # best solution rule
    if must:
        candidates = sorted(
            must,
            key=lambda r: (r["n_modifications"], r["modifications"], r["run"]),
        )
        best = candidates[0]
        best_rule = "must_produce_fewest_modifications"
        tie_count = sum(
            1
            for r in must
            if r["n_modifications"] == best["n_modifications"]
        )
    else:
        candidates = sorted(
            audit_rows,
            key=lambda r: (
                -r["fva_max"],
                r["n_modifications"],
                r["modifications"],
                r["run"],
            ),
        )
        best = candidates[0]
        best_rule = "largest_fva_max_fewest_modifications"
        tie_count = sum(
            1
            for r in audit_rows
            if r["fva_max"] == best["fva_max"]
            and r["n_modifications"] == best["n_modifications"]
        )
    print(f"Best solution rule: {best_rule}")
    print(f"Best solution tie count: {tie_count}")
    print(
        "Best solution: run={run} modifications={modifications} n={n_modifications} "
        "growth={growth_rate:.12f} pfba_act={pfba_product_flux:.12e} "
        "fva_min={fva_min:.12e} fva_max={fva_max:.12e} bpcy={bpcy:.12e}".format(**best)
    )

    wt_model = load_model()
    wt_sol = wt_model.optimize()
    wt_growth = float(wt_sol.objective_value)
    wt_act_fba = float(wt_sol.fluxes[TARGET])
    wt_pfba = pfba(wt_model)
    wt_pfba_act = float(wt_pfba.fluxes[TARGET])
    wt_fva = run_fva(
        wt_model, [TARGET], fraction_of_optimum=1.0, loopless=True
    )
    wt_fva_min = float(wt_fva.loc[TARGET, "minimum"])
    wt_fva_max = float(wt_fva.loc[TARGET, "maximum"])
    wt_bpcy = float(bpcy(wt_model, wt_sol))
    print(f"Wild-type growth rate: {wt_growth:.12f} h-1")
    print(f"Wild-type FBA actinorhodin flux: {wt_act_fba:.12e}")
    print(f"Wild-type pFBA actinorhodin flux: {wt_pfba_act:.12e}")
    print(f"Wild-type FVA min/max at optimum (loopless): {wt_fva_min:.12e} / {wt_fva_max:.12e}")
    print(f"Wild-type BPCY (config.bpcy on FBA solution): {wt_bpcy:.12e}")

    ratio = None
    if np.isfinite(best["growth_rate"]) and wt_growth > TOL:
        ratio = best["growth_rate"] / wt_growth
        print(f"Best growth / wild-type growth: {ratio:.12f}")
        print(
            f"Best growth / 0.074617: {best['growth_rate'] / 0.074617:.12f}"
        )

    # top solution under BPCY and under WYIELD
    def pick_top(run_names):
        subset = [r for r in audit_rows if r["run"] in run_names]
        if not subset:
            return None
        return sorted(
            subset,
            key=lambda r: (
                -r["objective"],
                r["n_modifications"],
                r["modifications"],
                r["run"],
            ),
        )[0]

    top_bpcy = pick_top({"gko_bpcy", "gou_bpcy"})
    top_wyield = pick_top({"gko_wyield", "gou_wyield"})
    for label, top in (("BPCY", top_bpcy), ("WYIELD", top_wyield)):
        if top is None:
            print(f"Top {label}: none")
            continue
        print(
            "Top {label}: run={run} modifications={modifications} n={n_modifications} "
            "objective={objective:.12e} growth={growth_rate:.12f} "
            "pfba_act={pfba_product_flux:.12e} fva_min={fva_min:.12e} "
            "fva_max={fva_max:.12e} bpcy={bpcy:.12e}".format(label=label, **top)
        )
    if top_bpcy is not None and top_wyield is not None:
        differ = (
            top_bpcy["mods_dict"] != top_wyield["mods_dict"]
            or top_bpcy["run"] != top_wyield["run"]
        )
        print(f"Top BPCY solution differs from top WYIELD solution: {differ}")
    else:
        differ = None

    # figure
    colors = {
        "gko_bpcy": "#1f77b4",
        "gko_wyield": "#ff7f0e",
        "gou_bpcy": "#2ca02c",
        "gou_wyield": "#d62728",
    }
    fig, ax = plt.subplots(figsize=(7.5, 5.0))
    for run_name, _, _ in RUN_SPECS:
        pts = [
            r
            for r in audit_rows
            if r["run"] == run_name
            and np.isfinite(r["growth_rate"])
            and np.isfinite(r["fva_max"])
        ]
        if pts:
            ax.scatter(
                [r["growth_rate"] for r in pts],
                [r["fva_max"] for r in pts],
                s=45,
                alpha=0.8,
                color=colors[run_name],
                label=f"{run_name} (n={len(pts)})",
                edgecolors="black",
                linewidths=0.3,
            )
    ax.scatter(
        [wt_growth],
        [wt_fva_max],
        marker="*",
        s=220,
        color="black",
        label="wild type",
        zorder=5,
    )
    ax.set_xlabel("Growth rate (h-1)")
    ax.set_ylabel("Audited FVA maximum of EX_act_e (mmol gDW-1 h-1)")
    ax.set_title("q2.4 audited solutions: FVA maximum vs growth rate")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig_path = os.path.join(FIGURES_DIR, "q2_4_solutions.png")
    fig.savefig(fig_path, dpi=150)
    plt.close(fig)
    print(f"Saved figure: {fig_path} at 150 dpi")

    return {
        "n_audited": n_audited,
        "n_must": len(must),
        "n_may": len(may),
        "mean_rows": mean_rows,
        "best": best,
        "best_rule": best_rule,
        "best_tie_count": tie_count,
        "wt_growth": wt_growth,
        "wt_act_fba": wt_act_fba,
        "wt_pfba_act": wt_pfba_act,
        "wt_fva_min": wt_fva_min,
        "wt_fva_max": wt_fva_max,
        "wt_bpcy": wt_bpcy,
        "ratio": ratio,
        "top_bpcy": top_bpcy,
        "top_wyield": top_wyield,
        "differ": differ,
    }


def main():
    chosen_solver, bench_rows = step0_benchmark()
    set_mewpy_solver(chosen_solver)
    print(f"Using solver for Steps 1-3: {chosen_solver}")

    wt_objectives = step1_wt_objectives()
    records, summaries, errors = step2_runs()
    audit_rows = step3_audit(records)
    comparison = step4_comparison(audit_rows)

    print("=== Summary ===")
    print(f"Chosen solver: {chosen_solver}")
    print(f"Benchmark: {bench_rows}")
    print(f"Wild-type objectives: {wt_objectives}")
    for s in summaries:
        print(s)
    print(f"Run errors: {errors}")
    print(f"Comparison keys: {list(comparison.keys())}")
    print("TASK COMPLETE")


    run_extended_audit()







AUDIT_SOLUTIONS = [
    ("gko_bpcy", {}),
    ("gko_wyield", {"SCO6412": 0.0}),
    ("gou_bpcy", {}),
    ("gou_wyield", {"SCO3059": 0.125}),
]

MEASURES = [
    "growth_rate",
    "pfba_product_flux",
    "fva100_min",
    "fva100_max",
    "fva90_min",
    "fva90_max",
    "ceiling",
    "ceiling_10pct",
    "bpcy",
]


def _mods_to_str_audit(mods):
    return ";".join(f"{gid}:{float(factor):g}" for gid, factor in sorted(mods.items()))


def _apply_modifications_audit(model, mods):
    """Apply modifications inside a model context using GOU reference scaling."""
    from mewpy.problems import GOUProblem
    ou_mods = {gid: float(f) for gid, f in mods.items() if float(f) != 0.0}
    constraints = GOUProblem(model, []).solution_to_constraints(ou_mods) if ou_mods else {}
    for gid in sorted(mods):
        if float(mods[gid]) == 0.0:
            model.genes.get_by_id(gid).knock_out()
    for rxn_id, bounds in constraints.items():
        model.reactions.get_by_id(rxn_id).bounds = bounds


def audit_strain(strain, mods):
    row = {
        "strain": strain,
        "modifications": _mods_to_str_audit(mods),
        "n_modifications": len(mods),
    }
    for m in MEASURES:
        row[m] = float("nan")
    model = load_model()
    try:
        with model:
            _apply_modifications_audit(model, mods)
            fba_sol = model.optimize()
            if fba_sol.status != "optimal":
                print(f"Strain {strain}: FBA status {fba_sol.status}")
                return row
            mu = float(fba_sol.objective_value)
            row["growth_rate"] = mu
            pfba_sol = pfba(model)
            row["pfba_product_flux"] = float(pfba_sol.fluxes[TARGET])
            fva100 = run_fva(
                model, [TARGET], fraction_of_optimum=1.0, loopless=True
            )
            row["fva100_min"] = float(fva100.loc[TARGET, "minimum"])
            row["fva100_max"] = float(fva100.loc[TARGET, "maximum"])
            fva90 = run_fva(model, [TARGET], fraction_of_optimum=0.9)
            row["fva90_min"] = float(fva90.loc[TARGET, "minimum"])
            row["fva90_max"] = float(fva90.loc[TARGET, "maximum"])
            row["ceiling"] = float(max_flux(model, TARGET))
            row["ceiling_10pct"] = float(
                max_flux(model, TARGET, min_growth=0.1 * mu)
            )
            row["bpcy"] = float(bpcy(model, fba_sol))
    except Exception as exc:
        print(f"Strain {strain} failed: {type(exc).__name__}: {exc}")
        print(traceback.format_exc())
    return row


def run_extended_audit():
    print("=== Step 1: audit wild type and 4 solutions ===")
    rows = [audit_strain("wild_type", {})]
    for run_name, mods in AUDIT_SOLUTIONS:
        rows.append(audit_strain(run_name, mods))

    for r in rows:
        print(
            f"{r['strain']}: mods={r['modifications']!r} growth={r['growth_rate']:.12f} "
            f"pfba={r['pfba_product_flux']:.12e} "
            f"fva100=[{r['fva100_min']:.12e}, {r['fva100_max']:.12e}] "
            f"fva90=[{r['fva90_min']:.12e}, {r['fva90_max']:.12e}] "
            f"ceil={r['ceiling']:.12e} ceil10={r['ceiling_10pct']:.12e} "
            f"bpcy={r['bpcy']:.12e}"
        )

    audit_cols = ["strain", "modifications", "n_modifications"] + MEASURES
    audit_df = pd.DataFrame(rows)[audit_cols]
    audit_path = os.path.join(RESULTS, "q2_4_audit.csv")
    audit_df.to_csv(audit_path, index=False)
    print(f"Saved: {audit_path}")

    # --- Known-value checks ------------------------------------------------
    print("=== Step 2: known-value checks ===")
    by_strain = {r["strain"]: r for r in rows}
    checks = [
        ("wild_type", "growth_rate", 0.074617),
        ("wild_type", "fva90_max", 0.011379),
        ("wild_type", "ceiling_10pct", 0.102248),
        ("gko_wyield", "growth_rate", 0.072040),
        ("gko_wyield", "fva90_max", 0.011536),
        ("gko_wyield", "ceiling_10pct", 0.102637),
        ("gou_wyield", "growth_rate", 0.074617),
        ("gou_wyield", "fva90_max", 0.011379),
        ("gou_wyield", "ceiling_10pct", 0.102248),
    ]
    for strain, measure, expected in checks:
        got = by_strain[strain][measure]
        print(
            f"Known check {strain} {measure}: got {got:.12f}, "
            f"expected {expected:.6f}, diff {got - expected:.3e}"
        )

    # --- Comparison against wild type -------------------------------------
    print("=== Step 3: comparison against wild type ===")
    wt = by_strain["wild_type"]
    comp_rows = []
    for run_name, _ in AUDIT_SOLUTIONS:
        r = by_strain[run_name]
        comp = {
            "strain": run_name,
            "modifications": r["modifications"],
        }
        changed = []
        unchanged = []
        for m in MEASURES:
            diff = r[m] - wt[m]
            comp[f"diff_{m}"] = diff
            comp[f"changed_{m}"] = bool(abs(diff) > TOL)
            if abs(diff) > TOL:
                changed.append(m)
            else:
                unchanged.append(m)
        comp["changed_measures"] = ";".join(changed)
        comp["unchanged_measures"] = ";".join(unchanged)
        comp["identical_to_wt_within_TOL"] = bool(len(changed) == 0)
        comp_rows.append(comp)
        print(
            f"{run_name}: changed ({len(changed)}): {changed}; "
            f"unchanged ({len(unchanged)}): {unchanged}"
        )
        for m in MEASURES:
            print(f"  {run_name} diff {m}: {r[m] - wt[m]:.12e}")

    comp_df = pd.DataFrame(comp_rows)
    comp_path = os.path.join(RESULTS, "q2_4fix_comparison.csv")
    comp_df.to_csv(comp_path, index=False)
    print(f"Saved: {comp_path}")

    # --- Solutions whose 90 % FVA maximum beats wild type ----------------
    print("=== Step 4: beat wild-type 90 % FVA maximum ===")
    wt_fva90_max = wt["fva90_max"]
    beaters = [
        run_name
        for run_name, _ in AUDIT_SOLUTIONS
        if by_strain[run_name]["fva90_max"] > wt_fva90_max + TOL
    ]
    print(f"Wild-type 90% FVA maximum: {wt_fva90_max:.12f}")
    print(f"Solutions with 90% FVA maximum above wild type by more than TOL: {beaters}")

    nulls = [c["strain"] for c in comp_rows if c["identical_to_wt_within_TOL"]]
    print(f"Solutions identical to wild type on every measure within TOL: {nulls}")

    # --- MEWpy objective vs audit -----------------------------------------
    print("=== Step 5: MEWpy objective vs audited measures ===")
    sol_path = os.path.join(RESULTS, "q2_4_solutions.csv")
    sol_df = pd.read_csv(sol_path)
    obj_rows = []
    for run_name, _ in AUDIT_SOLUTIONS:
        matches = sol_df.loc[sol_df["run"] == run_name]
        objective = float(matches["objective"].iloc[0]) if len(matches) else float("nan")
        r = by_strain[run_name]
        obj_row = {
            "run": run_name,
            "modifications": r["modifications"],
            "mewpy_objective": objective,
        }
        for m in MEASURES:
            obj_row[m] = r[m]
        obj_rows.append(obj_row)
        print(
            f"{run_name}: mods={r['modifications']!r} MEWpy objective={objective:.12e} "
            f"audited fva90_max={r['fva90_max']:.12e} "
            f"audited ceiling_10pct={r['ceiling_10pct']:.12e} "
            f"audited growth={r['growth_rate']:.12f}"
        )
    obj_cols = (
        ["run", "modifications", "mewpy_objective"]
        + MEASURES
    )
    obj_df = pd.DataFrame(obj_rows)[obj_cols]
    obj_path = os.path.join(RESULTS, "q2_4_objective_vs_audit.csv")
    obj_df.to_csv(obj_path, index=False)
    print(f"Saved: {obj_path}")

    # --- Cross-check against task 1.7fix ----------------------------------
    print("=== Step 6: cross-check against task 1.7fix ===")
    measures_path = os.path.join(RESULTS, "q1_7_measures.csv")
    measures_df = pd.read_csv(measures_path, float_precision="round_trip")
    sco6412_rows = measures_df.loc[measures_df["gene_id"] == "SCO6412"]
    print(f"q1_7fix measures rows for SCO6412: {len(sco6412_rows)}")
    q_row = sco6412_rows.iloc[0]
    q_fva90_max = float(q_row["fva90_max_act"])
    q_ceiling_10 = float(q_row["ceiling_10pct"])
    our = by_strain["gko_wyield"]
    diff_fva90 = our["fva90_max"] - q_fva90_max
    diff_ceiling_10 = our["ceiling_10pct"] - q_ceiling_10
    print(f"q1_7fix SCO6412 90% FVA maximum: {q_fva90_max:.15g} mmol gDW-1 h-1")
    print(f"q2_4fix SCO6412:0 90% FVA maximum: {our['fva90_max']:.15g} mmol gDW-1 h-1")
    print(f"Difference: {diff_fva90:.3e}; within TOL: {abs(diff_fva90) <= TOL}")
    print(f"q1_7fix SCO6412 ceiling at 10% growth: {q_ceiling_10:.15g} mmol gDW-1 h-1")
    print(f"q2_4fix SCO6412:0 ceiling at 10% growth: {our['ceiling_10pct']:.15g} mmol gDW-1 h-1")
    print(f"Difference: {diff_ceiling_10:.3e}; within TOL: {abs(diff_ceiling_10) <= TOL}")

    ranked_path = os.path.join(RESULTS, "q1_7_ranked_fva90.csv")
    ranked_df = pd.read_csv(ranked_path, float_precision="round_trip")
    rank_row = ranked_df.loc[ranked_df["gene_id"] == "SCO6412"]
    rank_sco6412 = int(rank_row["rank"].iloc[0])
    print(f"SCO6412 rank in q1_7_ranked_fva90.csv: {rank_sco6412} of {len(ranked_df)}")

    # Best solution found by the EA under the 90 % FVA maximum measure
    best_run = max(AUDIT_SOLUTIONS, key=lambda item: by_strain[item[0]]["fva90_max"])[0]
    best_fva90 = by_strain[best_run]["fva90_max"]
    n_ge = int((measures_df["fva90_max_act"] >= best_fva90 - TOL).sum())
    n_gt = int((measures_df["fva90_max_act"] > best_fva90 + TOL).sum())
    print(f"Best EA solution by 90% FVA maximum: {best_run} value {best_fva90:.12e}")
    print(f"Single-gene mutants with 90% FVA maximum >= best solution (within TOL): {n_ge}")
    print(f"Single-gene mutants with 90% FVA maximum > best solution by more than TOL: {n_gt}")

    # --- Figure ------------------------------------------------------------
    print("=== Step 7: figure ===")
    order = ["wild_type"] + [run_name for run_name, _ in AUDIT_SOLUTIONS]
    labels = ["wild type"] + [run_name for run_name, _ in AUDIT_SOLUTIONS]
    values = [by_strain[s]["fva90_max"] for s in order]
    fig, ax = plt.subplots(figsize=(7.5, 5.0))
    ax.bar(range(len(order)), values)
    ax.axhline(0.011379, color="red", linestyle="--", label="wild type 0.011379")
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels(labels)
    ax.set_ylabel("90 % FVA maximum of EX_act_e (mmol gDW-1 h-1)")
    ax.set_title("q2.4fix audit: 90 % FVA maximum of EX_act_e")
    ax.legend()
    ax.grid(axis="y", alpha=0.3)
    fig.tight_layout()
    fig_path = os.path.join(FIGURES, "q2_4fix_audit.png")
    fig.savefig(fig_path, dpi=150)
    plt.close(fig)
    print(f"Saved figure: {fig_path} at 150 dpi")

    print("TASK COMPLETE")




if __name__ == "__main__":
    main()
