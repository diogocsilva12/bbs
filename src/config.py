"""Shared conventions for the Sco-GEM exercise. Group 1, actinorhodin.

Every analysis script imports this module. No script defines its own solver,
threshold, BPCY formula or FVA convention. If a convention looks wrong, report
it. Do not change it locally.
"""
import os
import warnings

import cobra
from cobra.flux_analysis import flux_variability_analysis

warnings.filterwarnings("ignore")

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC = f"{BASE}/src"
RESULTS = f"{BASE}/results"
FIGURES = f"{BASE}/figures"
MODEL_PATH = f"{BASE}/Sco-GEM.xml"
CHEMOSTAT_PATH = f"{BASE}/chemostat_glucose_limited.tsv"

for _d in (RESULTS, FIGURES):
    os.makedirs(_d, exist_ok=True)

# --- identity of this group's work -----------------------------------------
BIOMASS = "BIOMASS_SCO_tRNA"
TARGET = "EX_act_e"          # Group 1: actinorhodin
TARGET_NAME = "actinorhodin"

# All seven targets. Used ONLY in 2.2, which asks for all of them.
ALL_TARGETS = {
    1: ("actinorhodin", "EX_act_e"),
    2: ("undecylprodigiosin", "DM_RED_c"),
    3: ("CDA", "EX_CDA_e"),
    4: ("germicidin A", "DM_germicidinA_c"),
    5: ("geosmin", "DM_geosmin_c"),
    6: ("mycothiol", "DM_msh_c"),
    7: ("albaflavenone", "DM_albflon_c"),
}

# M1152 deleted clusters (2.2). Ranges are inclusive, as given in the assignment.
M1152_CLUSTERS = {
    "act": ("SCO5071", "SCO5092"),
    "red": ("SCO5877", "SCO5898"),
    "cpk": ("SCO6273", "SCO6288"),
    "cda": ("SCO3210", "SCO3249"),
}

# --- numerical conventions --------------------------------------------------
# Benchmarked on this model, 2026-12-16. GLPK wins on the batch workloads that
# dominate this exercise: FVA over 300 reactions took 8.4 s against 13.2 s for
# hybrid, and 200 gene deletions took 7.5 s against 8.4 s. The "hybrid"
# interface (HiGHS for LP/MILP, OSQP for QP) is 4x faster on isolated single
# solves: 0.05 s against 0.21 s for one FBA. Both give the same growth rate to
# seven digits.
#
# Use GLPK everywhere except where a task runs many sequential single solves.
# MEWpy's evolutionary search is that shape. The 2.4 script benchmarks both and
# reports which it used.
SOLVER = "glpk"
SOLVER_SEQUENTIAL = "hybrid"
PROCESSES = 8
TOL = 1e-9                   # flux below this magnitude counts as zero
ESSENTIAL_FRACTION = 0.01    # essential if mutant mu < 1% of wild-type mu
GROWTH_FRACTIONS = (1.0, 0.9)

# Central carbon metabolism reactions for 1.3 and 1.8. Verified present in the
# model by src/check_central.py before use.
CENTRAL_CARBON = [
    "PGI", "PFK", "FBA", "GAPD", "PYK", "PPC",
    "CS", "ICDHyr", "AKGDH", "MDH", "G6PDH2r", "TKT1",
]


def load_model():
    """Load Sco-GEM with the HiGHS solver.

    The SBML objective is left exactly as it comes. It reads as
    `1.0*BIOMASS_SCO_tRNA - 1.0*BIOMASS_SCO_tRNA_reverse_d3620`, which is how
    COBRApy writes the net flux of a reversible reaction. It is not an
    artefact. Do not override it.
    """
    model = cobra.io.read_sbml_model(MODEL_PATH)
    model.solver = SOLVER
    return model


def carbon_atoms(model, metabolite_id):
    """Carbon atoms per molecule of this metabolite."""
    return model.metabolites.get_by_id(metabolite_id).elements.get("C", 0)


def substrate_cmmol(model, solution):
    """Carbon taken up, in carbon-mmol/gDW/h.

    Sums every exchange reaction with a net uptake (negative flux), weighted by
    the carbon atoms of its metabolite. CO2 is excluded. This follows the assignment's
    definition: it keeps media with different carbon sources comparable, which
    matters in 1.8 where glutamate replaces or joins glucose.
    """
    total = 0.0
    for exchange in model.exchanges:
        flux = solution.fluxes[exchange.id]
        if flux < -TOL:
            metabolite = list(exchange.metabolites.keys())[0]
            if metabolite.id.startswith("co2"):
                continue
            total += -flux * carbon_atoms(model, metabolite.id)
    return total


def bpcy(model, solution, reaction_id=TARGET):
    """BPCY = (v_product * mu) / substrate, substrate in carbon-mmol."""
    substrate = substrate_cmmol(model, solution)
    if substrate <= TOL:
        return float("nan")
    return (solution.fluxes[reaction_id] * solution.fluxes[BIOMASS]) / substrate


def run_fva(model, reaction_list, fraction_of_optimum=1.0, loopless=False):
    """FVA with the shared conventions.

    Plain FVA is the default. Use loopless=True only for the 1.6 production
    ceiling and the 2.4 audit, where a thermodynamically infeasible loop would
    otherwise report actinorhodin that the cell cannot make.
    """
    return flux_variability_analysis(
        model,
        reaction_list=reaction_list,
        fraction_of_optimum=fraction_of_optimum,
        loopless=loopless,
        processes=PROCESSES,
    )


def max_flux(model, reaction_id, min_growth=None, loopless=False):
    """Maximise one reaction, optionally holding biomass at or above a value."""
    with model:
        if min_growth is not None:
            model.reactions.get_by_id(BIOMASS).lower_bound = min_growth
        model.objective = model.reactions.get_by_id(reaction_id)
        if loopless:
            from cobra.flux_analysis import loopless_solution
            solution = model.optimize()
            if solution.status != "optimal":
                return float("nan")
            return loopless_solution(model).fluxes[reaction_id]
        solution = model.optimize()
        return solution.objective_value if solution.status == "optimal" else float("nan")


def load_result(name):
    """Load a result table by file name from results/MANIFEST.csv."""
    import pandas as pd

    if not name.endswith(".csv"):
        name = name + ".csv"
    manifest = pd.read_csv(f"{RESULTS}/MANIFEST.csv")
    row = manifest[manifest.file == name]
    if row.empty:
        raise KeyError(
            f"{name} is not in results/MANIFEST.csv. Add it there with a "
            f"description and a status before you use it."
        )
    record = row.iloc[0]
    if record.status == "superseded":
        raise ValueError(
            f"{name} was superseded by {record.superseded_by}. "
            f"Load that instead. The old file is in results/superseded/."
        )
    return pd.read_csv(f"{RESULTS}/{name}")


def result_index(task=None):
    """The manifest, as a table. Give a task id such as '1.8' to filter it."""
    import pandas as pd

    manifest = pd.read_csv(f"{RESULTS}/MANIFEST.csv", dtype={"task": str})
    if task is not None:
        manifest = manifest[manifest.task == str(task)]
    return manifest


def genes_in_range(model, first, last):
    """Model genes with locus tag SCOxxxx inside an inclusive range."""
    lo = int(first[3:])
    hi = int(last[3:])
    found = []
    for gene in model.genes:
        gid = gene.id
        if gid.startswith("SCO") and gid[3:].isdigit() and lo <= int(gid[3:]) <= hi:
            found.append(gid)
    return sorted(found)
