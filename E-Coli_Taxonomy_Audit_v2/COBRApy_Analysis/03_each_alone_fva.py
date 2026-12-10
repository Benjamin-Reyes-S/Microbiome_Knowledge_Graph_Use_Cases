"""Each legacy reaction removed ALONE vs the original model (extends 01 = all three together, 02 = growth only):
growth, pFBA flux vector and FVA (fraction_of_optimum = 1) per condition. Conditions imported from 01_run_legacy_fba.py.
A reaction is 'required' if, in >= 1 growth-supporting condition, removing it alone (a) lowers growth to < GROWTH_MIN or by > TOL, or
(b) changes the FVA range (min/max) of a shared reaction or the pFBA fluxes by > TOL, i.e. the required flux distribution is lost; otherwise 'removable'.
Outputs (output/): each_alone_summary.csv, each_alone_verdict.csv"""
import importlib.util, sys
from pathlib import Path
import cobra, pandas as pd
HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("run01", HERE / "01_run_legacy_fba.py"); r1 = importlib.util.module_from_spec(spec); spec.loader.exec_module(r1)
r1.PROCESSES = 8   # same as 01 (FVA results at ~1e-4 on a few unstable reactions were seen with 6 processes, see 05_diag_fva_magnitude.py)

def main():
    orig = cobra.io.read_sbml_model(str(r1.MODEL_XML))
    singles = {}
    for rid in r1.LEGACY:
        m = orig.copy(); m.remove_reactions([rid], remove_orphans=True); singles[rid] = m
    rows = []
    for group, label, ox, bounds in r1.conditions():
        name = f"{ox} | {group}: {label}"
        o = r1.evaluate(orig, ox, bounds)
        for rid, m in singles.items():
            p = r1.evaluate(m, ox, bounds)
            row = dict(condition=name, oxygen=ox, group=group, source=label, reaction=rid, growth_original=o["growth"], growth_removed=p["growth"],
                       growing=o["growth"] >= r1.GROWTH_MIN)
            sh = [x.id for x in m.reactions]
            if o["pfba"] is not None and p["pfba"] is not None:
                d = (o["pfba"][sh] - p["pfba"][sh]).abs()
                fmin = (o["fva"].loc[sh, "minimum"] - p["fva"].loc[sh, "minimum"]).abs(); fmax = (o["fva"].loc[sh, "maximum"] - p["fva"].loc[sh, "maximum"]).abs()
                row.update(pfba_n_diff=int((d > r1.TOL).sum()), fva_n_diff=int(((fmin > r1.TOL) | (fmax > r1.TOL)).sum()), fva_max_diff=float(max(fmin.max(), fmax.max())), pfba_max_diff=float(d.max()),
                           pfba_flux_of_reaction=o["pfba"][rid], fva_min_of_reaction=o["fva"].loc[rid, "minimum"], fva_max_of_reaction=o["fva"].loc[rid, "maximum"])
            rows.append(row)
        print(name, flush=True)
        pd.DataFrame(rows).to_csv(r1.OUT / "each_alone_summary.csv", index=False)
    s = pd.DataFrame(rows)
    out = []
    for rid in r1.LEGACY:
        g = s[(s.reaction == rid) & s.growing]
        lost = g[(g.growth_removed < r1.GROWTH_MIN)]
        slower = g[(g.growth_original - g.growth_removed).abs() > r1.TOL]
        fl = g[(g.pfba_n_diff.fillna(0) > 0) | (g.fva_n_diff.fillna(0) > 0)]
        out.append(dict(reaction=rid, n_growing_conditions=len(g), n_growth_lost=len(lost), growth_lost_conditions="; ".join(lost.condition),
                        n_growth_changed=len(slower), n_flux_distribution_changed=len(fl), flux_changed_conditions="; ".join(fl.condition),
                        n_conditions_reaction_carries_flux=int((g.pfba_flux_of_reaction.abs() > r1.TOL).sum()),
                        verdict="required" if (len(slower) or len(fl)) else "removable"))
    v = pd.DataFrame(out); v.to_csv(r1.OUT / "each_alone_verdict.csv", index=False); print(v.drop(columns=["growth_lost_conditions", "flux_changed_conditions"]).to_string())

if __name__ == "__main__":
    sys.exit(main())
