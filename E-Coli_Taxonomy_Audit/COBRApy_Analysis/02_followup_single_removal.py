"""Follow-ups to 01_run_legacy_fba.py (same conditions, imported from it):
 (a) remove each legacy reaction ALONE -> which one is responsible when growth is lost  -> output/single_removal.csv
 (b) pFBA degeneracy check: total absolute flux (the pFBA objective) of original vs pruned. Equal totals with different flux vectors =
     alternate optima, not a functional change                                         -> output/pfba_degeneracy.csv
"""
import importlib.util, sys
from pathlib import Path
import cobra, numpy as np, pandas as pd
from cobra.flux_analysis import pfba

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("run01", HERE / "01_run_legacy_fba.py"); r1 = importlib.util.module_from_spec(spec); spec.loader.exec_module(r1)


def main():
    orig = cobra.io.read_sbml_model(str(r1.MODEL_XML))
    singles = {rid: orig.copy() for rid in r1.LEGACY}
    for rid, m in singles.items():
        m.remove_reactions([rid], remove_orphans=True)
    allp = orig.copy(); allp.remove_reactions(r1.LEGACY, remove_orphans=True)
    rows, deg = [], []
    for group, label, ox, bounds in r1.conditions():
        name = f"{ox} | {group}: {label}"
        row = dict(condition=name, oxygen=ox, group=group, source=label)
        with orig:
            r1.apply(orig, ox, bounds); row["growth_original"] = max(orig.slim_optimize(error_value=0.0), 0.0)
        for rid, m in singles.items():
            with m:
                r1.apply(m, ox, bounds); row[f"growth_without_{rid}"] = max(m.slim_optimize(error_value=0.0), 0.0)
        rows.append(row)
        if row["growth_original"] >= r1.GROWTH_MIN:
            tot = {}
            for tag, m in (("original", orig), ("pruned", allp)):
                with m:
                    r1.apply(m, ox, bounds); f = pfba(m).fluxes; tot[tag] = f.abs().sum()
                    if tag == "original": f0 = f
                    else: sh = f0[[x.id for x in m.reactions]] - f; n = int((sh.abs() > r1.TOL).sum()); mx = sh.abs().max()
            deg.append(dict(condition=name, total_flux_original=tot["original"], total_flux_pruned=tot["pruned"],
                            total_flux_diff=abs(tot["original"] - tot["pruned"]), n_reactions_flux_differs=n, max_flux_diff=mx,
                            same_total_flux=bool(abs(tot["original"] - tot["pruned"]) <= 1e-4)))
    pd.DataFrame(rows).to_csv(r1.OUT / "single_removal.csv", index=False)
    d = pd.DataFrame(deg); d.to_csv(r1.OUT / "pfba_degeneracy.csv", index=False)
    s = pd.DataFrame(rows)
    for rid in r1.LEGACY:
        lost = s[(s.growth_original >= r1.GROWTH_MIN) & (s[f"growth_without_{rid}"] < r1.GROWTH_MIN)]
        print(f"{rid}: growth lost in {len(lost)} conditions {lost.condition.tolist()}")
    print("pFBA: same total flux in", int(d.same_total_flux.sum()), "of", len(d), "growing conditions")


if __name__ == "__main__":
    sys.exit(main())
