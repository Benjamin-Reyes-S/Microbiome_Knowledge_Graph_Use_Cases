"""Plots for the legacy-reaction test (reads output/*.csv, writes output/*.png)."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np, pandas as pd
from pathlib import Path

OUT = Path(__file__).resolve().parent / "output"
BLUE, ORANGE, GRAY, INK, RULE = "#2a78d6", "#eb6834", "#9a9a95", "#0b0b0b", "#d9d8d3"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": RULE, "figure.facecolor": "white"})
TOL = 1e-6
s = pd.read_csv(OUT / "conditions_summary.csv")
d = pd.read_csv(OUT / "pfba_degeneracy.csv")
t = pd.read_csv(OUT / "target_reactions_flux.csv")
sr = pd.read_csv(OUT / "single_removal.csv")
s["short"] = s.condition.str.replace(" | ", ": ", regex=False)
order = s.index[::-1]

# 1. growth, original vs the model without the 3 reactions ------------------------------------------------------------------------
fig, ax = plt.subplots(figsize=(8, 9.5))
y = np.arange(len(s))
ax.barh(y + 0.2, s.growth_original.clip(lower=0), 0.38, color=BLUE, label="original iML1515")
ax.barh(y - 0.2, s.growth_pruned.clip(lower=0), 0.38, color=ORANGE, label="without ThDPAT, ALDD4, H2SO")
for i, r in s.iterrows():
    if r.growth_original >= 1e-6 and r.growth_pruned < 1e-6:
        ax.text(r.growth_original + 0.01, i, "growth lost", va="center", fontsize=8.5, color=ORANGE, fontweight="bold")
ax.set_yticks(y); ax.set_yticklabels(s.short); ax.invert_yaxis()
ax.set_xlabel("biomass flux (1/h)"); ax.spines[["top", "right"]].set_visible(False)
ax.legend(frameon=False, loc="lower right")
ax.set_title("FBA growth: original vs. pruned model (glucose, 36 conditions)", loc="left", fontsize=11)
fig.tight_layout(); fig.savefig(OUT / "fig_growth_original_vs_pruned.png", dpi=150); plt.close(fig)

# 2. do the flux solutions agree where both models grow? -------------------------------------------------------------------------
g = s[s.pfba_max_diff.notna()].merge(d[["condition", "same_total_flux"]], on="condition")
fig, ax = plt.subplots(figsize=(8, 6.5))
y = np.arange(len(g))
ax.scatter(g.pfba_max_diff.clip(lower=1e-9), y, color=BLUE, label="pFBA: max flux difference", zorder=3)
ax.scatter(np.maximum(g.fva_min_max_diff, g.fva_max_max_diff).clip(lower=1e-9), y, color=ORANGE, marker="D", label="FVA: max bound difference", zorder=3)
ax.axvline(TOL, color=INK, lw=1, ls="--"); ax.text(TOL, -0.9, " tolerance 1e-6", fontsize=8)
ax.set_xscale("log"); ax.set_xlim(1e-9, 1e2)
ax.set_yticks(y); ax.set_yticklabels(g.short); ax.invert_yaxis()
ax.set_xlabel("largest absolute difference over shared reactions (1e-9 = 0)")
ax.xaxis.grid(True, color=RULE, lw=0.5); ax.set_axisbelow(True); ax.spines[["top", "right"]].set_visible(False)
ax.legend(frameon=False, loc="lower left", fontsize=8.5)
ax.set_title("Growing conditions: pFBA flux differences are alternate optima (same total flux), FVA ranges agree", loc="left", fontsize=10)
fig.tight_layout(); fig.savefig(OUT / "fig_flux_agreement.png", dpi=150); plt.close(fig)

# 3. can the legacy reactions carry flux at all, and who is responsible for the lost growth -----------------------------------
LEG = ["ThDPAT", "ALDD4", "H2SO"]
piv = t.assign(m=t[["fva_free_min", "fva_free_max"]].abs().max(axis=1)).pivot(index="reaction", columns="condition", values="m").reindex(LEG)[s.condition]
fig, (a, b) = plt.subplots(2, 1, figsize=(12, 6.2), gridspec_kw={"height_ratios": [1, 1]}, sharex=True)
im = a.imshow(np.where(piv.values > TOL, piv.values, np.nan), aspect="auto", cmap="Blues", vmin=0)
a.set_yticks(range(3)); a.set_yticklabels(LEG)
a.set_title("A  max possible |flux| through each reaction (FVA without growth requirement; white = blocked)", loc="left", fontsize=10)
for j in range(len(s)):
    for i in range(3):
        if piv.values[i, j] > TOL: a.text(j, i, f"{piv.values[i, j]:.1f}", ha="center", va="center", fontsize=6.5, color=INK)
lost = np.array([[(sr.set_index("condition").loc[c, f"growth_without_{r}"] < 1e-6) and (sr.set_index("condition").loc[c, "growth_original"] >= 1e-6) for c in s.condition] for r in LEG])
b.imshow(np.where(lost, 1.0, np.nan), aspect="auto", cmap="Reds", vmin=0, vmax=1.4)
b.set_yticks(range(3)); b.set_yticklabels(LEG)
b.set_title("B  growth lost when ONLY this reaction is removed (red)", loc="left", fontsize=10)
b.set_xticks(range(len(s))); b.set_xticklabels(s.short, rotation=75, ha="right", fontsize=7)
fig.tight_layout(); fig.savefig(OUT / "fig_legacy_reactions_flux.png", dpi=150); plt.close(fig)
print("written:", *sorted(p.name for p in OUT.glob("*.png")))
