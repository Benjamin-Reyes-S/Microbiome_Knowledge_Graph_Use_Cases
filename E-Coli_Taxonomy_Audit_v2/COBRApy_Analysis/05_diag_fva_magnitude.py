"""Diagnostic: size and identity of the FVA range differences when ThDPAT / ALDD4 is removed alone (a few conditions), to separate real range changes from solver noise."""
import importlib.util
from pathlib import Path
import cobra, pandas as pd
from cobra.flux_analysis import flux_variability_analysis
HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("run01", HERE / "01_run_legacy_fba.py"); r1 = importlib.util.module_from_spec(spec); spec.loader.exec_module(r1)
def main():
    r1.PROCESSES = 6
    orig = cobra.io.read_sbml_model(str(r1.MODEL_XML))
    conds = [c for c in r1.conditions() if c[1] in ("default medium", "L-proline", "nitrate") and c[2] == "aerobic"]
    rows = []
    for rid in ("ThDPAT", "ALDD4"):
        m = orig.copy(); m.remove_reactions([rid], remove_orphans=True); sh = [x.id for x in m.reactions]
        for g, l, ox, b in conds:
            o = r1.evaluate(orig, ox, b); p = r1.evaluate(m, ox, b)
            dmin = (o["fva"].loc[sh, "minimum"] - p["fva"].loc[sh, "minimum"]).abs(); dmax = (o["fva"].loc[sh, "maximum"] - p["fva"].loc[sh, "maximum"]).abs()
            d = pd.concat([dmin, dmax], axis=1).max(axis=1); top = d.sort_values(ascending=False).head(3)
            rows.append(dict(removed=rid, condition=f"{ox}|{l}", n_gt_1e6=int((d > 1e-6).sum()), n_gt_1e4=int((d > 1e-4).sum()), max_diff=d.max(), top=";".join(f"{k}:{v:.2e}" for k, v in top.items())))
            print(rows[-1], flush=True)
    pd.DataFrame(rows).to_csv(r1.OUT / "diag_fva_magnitude.csv", index=False)

if __name__ == '__main__':
    main()
