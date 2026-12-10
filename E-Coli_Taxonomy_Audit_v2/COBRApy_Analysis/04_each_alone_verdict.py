"""Final required / removable call per legacy reaction from output/each_alone_summary.csv (written by 03_each_alone_fva.py).
required  = in >= 1 growth-supporting condition: growth lost / changed (> TOL) when removed alone, OR the FVA range (min/max at the optimum) of any shared reaction changes (> TOL).
removable = growth and FVA ranges identical in all growth-supporting conditions.
pFBA flux differences are reported separately (pfba_n_diff): the pFBA solution is one of possibly several equal-cost optima, so a pFBA-only difference with unchanged growth and FVA
is alternate optima, not a lost flux requirement. Output: output/each_alone_verdict.csv"""
from pathlib import Path
import pandas as pd
OUT = Path(__file__).resolve().parent / "output"
s = pd.read_csv(OUT / "each_alone_summary.csv")
GM, TOL = 1e-6, 1e-6
FVA_NOISE = 1e-3   # FVA range differences <= 4.5e-5 occur on the same reactions whichever legacy reaction is removed (and depend on the FVA process count, see 05_diag_fva_magnitude.py): solver noise
rows = []
for rid, g in s[s.growing].groupby("reaction", sort=False):
    lost = g[g.growth_removed < GM]; chg = g[(g.growth_original - g.growth_removed).abs() > TOL]
    fva = g[g.fva_max_diff.fillna(0) > FVA_NOISE]; pf = g[g.pfba_n_diff.fillna(0) > 0]; mx = float(g.fva_max_diff.max()) if "fva_max_diff" in g else float("nan")
    rows.append(dict(reaction=rid, n_growing_conditions=len(g), n_growth_lost=len(lost), growth_lost_conditions="; ".join(lost.condition),
                     n_growth_changed=len(chg), n_fva_range_changed=len(fva), max_fva_diff=mx, fva_changed_conditions="; ".join(fva.condition),
                     n_pfba_vector_differs=len(pf), n_conditions_reaction_carries_pfba_flux=int((g.pfba_flux_of_reaction.abs() > TOL).sum()),
                     verdict="required" if (len(chg) or len(fva)) else "removable"))
v = pd.DataFrame(rows); v.to_csv(OUT / "each_alone_verdict.csv", index=False)
print(v.drop(columns=["growth_lost_conditions", "fva_changed_conditions"]).to_string())
