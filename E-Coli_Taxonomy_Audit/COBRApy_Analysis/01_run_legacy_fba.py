"""Test whether the 3 'legacy' iML1515 reactions ThDPAT, ALDD4, H2SO are needed: compare the original model with a model from which they are
removed, under identical conditions (aerobic / anaerobic x default medium / alternative sulfur sources / alternative nitrogen sources).

Per condition and model: FBA growth, pFBA (unique minimal-flux solution) and FVA at the optimum (fraction_of_optimum = 1.0).
Equality criterion everywhere: absolute difference <= TOL (1e-6).
Extra FVA (original model only, fraction_of_optimum = 0): can the 3 reactions carry ANY flux in this medium (dead-end test)?

Outputs (COBRApy_Analysis/output/): conditions_summary.csv, target_reactions_flux.csv, fva_differences.csv
Run:  python 01_run_legacy_fba.py        (needs cobra; ~ minutes, FVA of the whole model is run in parallel)
"""
import sys
from pathlib import Path

import cobra
import numpy as np
import pandas as pd
from cobra.flux_analysis import flux_variability_analysis, pfba

HERE = Path(__file__).resolve().parent
OUT = HERE / "output"
MODEL_XML = HERE.parent / "iML1515.xml"
LEGACY = ["ThDPAT", "ALDD4", "H2SO"]
TOL = 1e-6
GROWTH_MIN = 1e-6          # below this a condition counts as "no growth" (pFBA / FVA are skipped)
PROCESSES = 8
GLC, UPTAKE = -10.0, -10.0
O2 = {"aerobic": -20.0, "anaerobic": 0.0}
S_SOURCES = {"sulfate (default)": "EX_so4_e", "sulfite": "EX_so3_e", "thiosulfate": "EX_tsul_e", "sulfide": "EX_h2s_e",
             "L-cysteine": "EX_cys__L_e", "L-methionine": "EX_met__L_e", "taurine": "EX_taur_e",
             "ethanesulfonate": "EX_ethso3_e", "isethionate": "EX_isetac_e"}
N_SOURCES = {"ammonium (default)": "EX_nh4_e", "nitrate": "EX_no3_e", "nitrite": "EX_no2_e", "urea": "EX_urea_e",
             "L-glutamine": "EX_gln__L_e", "L-glutamate": "EX_glu__L_e", "L-alanine": "EX_ala__L_e", "L-aspartate": "EX_asp__L_e",
             "L-proline": "EX_pro__L_e", "L-arginine": "EX_arg__L_e"}


def conditions():
    """(group, source label, oxygen label, {exchange id: lower bound}); the default source is open, the alternative replaces it."""
    for ox in O2:
        yield "default", "default medium", ox, {}
        for label, ex in S_SOURCES.items():
            if ex != "EX_so4_e":
                yield "sulfur", label, ox, {"EX_so4_e": 0.0, ex: UPTAKE}
        for label, ex in N_SOURCES.items():
            if ex != "EX_nh4_e":
                yield "nitrogen", label, ox, {"EX_nh4_e": 0.0, ex: UPTAKE}


def apply(model, ox, bounds):
    model.reactions.EX_glc__D_e.lower_bound = GLC
    model.reactions.EX_o2_e.lower_bound = O2[ox]
    for ex, lb in bounds.items():
        model.reactions.get_by_id(ex).lower_bound = lb


def evaluate(model, ox, bounds):
    """-> dict(growth, pfba Series | None, fva DataFrame | None) for one model in one condition (model is restored afterwards)."""
    with model:
        apply(model, ox, bounds)
        growth = model.slim_optimize(error_value=0.0)
        if growth < GROWTH_MIN:
            return dict(growth=growth, pfba=None, fva=None)
        fl = pfba(model).fluxes
        fva = flux_variability_analysis(model, fraction_of_optimum=1.0, processes=PROCESSES)
    return dict(growth=growth, pfba=fl, fva=fva)


def main():
    OUT.mkdir(exist_ok=True)
    orig = cobra.io.read_sbml_model(str(MODEL_XML))
    pruned = orig.copy()
    pruned.remove_reactions(LEGACY, remove_orphans=True)
    shared = [r.id for r in pruned.reactions]
    exch = [r.id for r in pruned.exchanges]
    print(f"original: {len(orig.reactions)} reactions | pruned: {len(shared)} reactions", flush=True)

    summ, tgt, diffs = [], [], []
    for group, label, ox, bounds in conditions():
        name = f"{ox} | {group}: {label}"
        o, p = evaluate(orig, ox, bounds), evaluate(pruned, ox, bounds)
        row = dict(condition=name, oxygen=ox, group=group, source=label, growth_original=o["growth"], growth_pruned=p["growth"],
                   growth_diff=abs(o["growth"] - p["growth"]))
        if o["pfba"] is not None and p["pfba"] is not None:
            d = (o["pfba"][shared] - p["pfba"][shared]).abs()
            de = (o["pfba"][exch] - p["pfba"][exch]).abs()
            fmin = (o["fva"].loc[shared, "minimum"] - p["fva"].loc[shared, "minimum"]).abs()
            fmax = (o["fva"].loc[shared, "maximum"] - p["fva"].loc[shared, "maximum"]).abs()
            row.update(pfba_max_diff=d.max(), pfba_n_diff=int((d > TOL).sum()), exchange_max_diff=de.max(),
                       fva_min_max_diff=fmin.max(), fva_max_max_diff=fmax.max(), fva_n_diff=int(((fmin > TOL) | (fmax > TOL)).sum()))
            bad = ((fmin > TOL) | (fmax > TOL))
            for rid in bad[bad].index:
                diffs.append(dict(condition=name, reaction=rid, orig_min=o["fva"].loc[rid, "minimum"], orig_max=o["fva"].loc[rid, "maximum"],
                                  pruned_min=p["fva"].loc[rid, "minimum"], pruned_max=p["fva"].loc[rid, "maximum"]))
        else:
            row["note"] = "no growth in at least one model (pFBA / FVA skipped)"
        row["identical"] = bool(row["growth_diff"] <= TOL and row.get("pfba_n_diff", 0) == 0 and row.get("fva_n_diff", 0) == 0
                                and row.get("exchange_max_diff", 0) <= TOL)
        summ.append(row)

        # can the legacy reactions carry any flux here? (fraction_of_optimum = 0: ignores growth, only network structure + medium)
        with orig:
            apply(orig, ox, bounds)
            free = flux_variability_analysis(orig, reaction_list=LEGACY, fraction_of_optimum=0.0, processes=1)
        for rid in LEGACY:
            tgt.append(dict(condition=name, oxygen=ox, group=group, source=label, reaction=rid,
                            pfba_flux=(o["pfba"][rid] if o["pfba"] is not None else np.nan),
                            fva_opt_min=(o["fva"].loc[rid, "minimum"] if o["fva"] is not None else np.nan),
                            fva_opt_max=(o["fva"].loc[rid, "maximum"] if o["fva"] is not None else np.nan),
                            fva_free_min=free.loc[rid, "minimum"], fva_free_max=free.loc[rid, "maximum"],
                            can_carry_flux=bool(max(abs(free.loc[rid, "minimum"]), abs(free.loc[rid, "maximum"])) > TOL)))
        print(f"{name:55s} growth {o['growth']:.4f} vs {p['growth']:.4f} | identical: {row['identical']}", flush=True)
        pd.DataFrame(summ).to_csv(OUT / "conditions_summary.csv", index=False)      # written after every condition (safe to interrupt)

    pd.DataFrame(summ).to_csv(OUT / "conditions_summary.csv", index=False)
    pd.DataFrame(tgt).to_csv(OUT / "target_reactions_flux.csv", index=False)
    pd.DataFrame(diffs, columns=["condition", "reaction", "orig_min", "orig_max", "pruned_min", "pruned_max"]).to_csv(OUT / "fva_differences.csv", index=False)
    s = pd.DataFrame(summ)
    print(f"\n{len(s)} conditions | growing (original): {int((s.growth_original >= GROWTH_MIN).sum())} | identical in all checks: {int(s.identical.sum())}")


if __name__ == "__main__":
    sys.exit(main())
