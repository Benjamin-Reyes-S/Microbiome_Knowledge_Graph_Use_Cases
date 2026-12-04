"""Sankey of the iML1515 reaction audit: from all reactions down to the 3 legacy reactions tested with COBRApy.

Flow (every number is read from the KG_port8044 results and the COBRApy outputs, nothing is typed in):
  all reactions -> metabolic / non-metabolic (artificial, exchange_demand, transport)
  metabolic -> matched to E. coli K-12 MG1655 in the KG / not matched
  not matched -> rescued indirectly via taxonomy (rescue_summary: proxy + other taxa + GPR gene) / no KG evidence
  no KG evidence -> spontaneous (pseudo-gene s0001) / no GPR gene, not tested / no GPR gene, tested in 01_run_legacy_fba.py
  tested -> COBRApy verdict from output/single_removal.csv (growth lost in >= 1 condition when removed alone, or not)

Outputs (COBRApy_Analysis/output/): sankey_reaction_audit.png/.svg, sankey_links.csv, sankey_reaction_paths.csv
Run:  python 04_sankey_reaction_audit.py     (needs pandas + matplotlib)
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.patches import PathPatch, Rectangle
from matplotlib.path import Path as MPath

HERE = Path(__file__).resolve().parent
OUT = HERE / "output"
RES = HERE.parent / "KG_port8044" / "results"
LEGACY = ["ThDPAT", "ALDD4", "H2SO"]      # same list as 01_run_legacy_fba.py
GROWTH_MIN = 1e-6

# ---------------------------------------------------------------- data
m = pd.read_csv(RES / "match_reactions.csv", dtype=str, keep_default_na=False)
u = pd.read_csv(RES / "unmatched_reactions.csv", dtype=str, keep_default_na=False)
sr = pd.read_csv(OUT / "single_removal.csv")

df = m[["id", "name", "reaction_class", "status"]].merge(u[["id", "final_category", "genes"]], on="id", how="left")
assert len(df) == m.id.nunique() == len(m), "duplicate reaction ids"
df["metabolic"] = df.reaction_class.eq("metabolic")
df["matched"] = df.status.eq("matched_taxon")
assert df.loc[df.matched, "final_category"].isna().all() and df.loc[~df.matched, "final_category"].notna().all()

# COBRApy verdict per tested reaction: does removing it alone ever stop growth that the original model has?
verdict = {}
for rid in LEGACY:
    lost = sr[(sr.growth_original > GROWTH_MIN) & (sr[f"growth_without_{rid}"] < GROWTH_MIN)]
    verdict[rid] = "needed" if len(lost) else "removable"


def path(r):
    """Node name per column for one reaction (None = flow ends earlier)."""
    if not r.metabolic:
        return ["All reactions", "Non-metabolic", f"{r.reaction_class}"]
    if r.matched:
        return ["All reactions", "Metabolic", "Matched to E. coli K-12 in KG"]
    p = ["All reactions", "Metabolic", "Not matched to E. coli K-12 in KG"]
    if r.final_category != "no_evidence":
        return p + ["Rescued indirectly via taxonomy"]
    p += ["No KG evidence for E. coli"]
    if r.genes:                                            # only pseudo-gene s0001 (spontaneous reactions)
        return p + ["Spontaneous (pseudo-gene s0001)"]
    if r.id not in LEGACY:
        return p + ["No GPR gene, not tested"]
    return p + ["No GPR gene, tested with COBRApy", "Needed: growth lost without it" if verdict[r.id] == "needed"
                else "Removable: no change in growth / flux"]


df["path"] = df.apply(path, axis=1)
paths = df.path.map(lambda p: " > ".join(p))
pd.DataFrame({"id": df.id, "name": df["name"], "reaction_class": df.reaction_class, "path": paths}).to_csv(OUT / "sankey_reaction_paths.csv", index=False)

# the 'genes' column of the 60 must only hold the spontaneous pseudo-gene, otherwise the label is wrong
ne = df[(df.metabolic) & (~df.matched) & (df.final_category == "no_evidence")]
assert set(ne.genes[ne.genes != ""]) == {"s0001"}, set(ne.genes)

links = {}
for p in df.path:
    for a, b in zip(p[:-1], p[1:]):
        links[(a, b)] = links.get((a, b), 0) + 1
L = pd.DataFrame([(a, b, v) for (a, b), v in links.items()], columns=["source", "target", "n_reactions"])
L.to_csv(OUT / "sankey_links.csv", index=False)

# cross-checks against the published summaries
assert len(df) == 2712 and int(df.metabolic.sum()) == 1740 and int(df.matched.sum()) == 944
resc = int(((df.metabolic) & (~df.matched) & (df.final_category != "no_evidence")).sum())
assert resc == 736 and len(ne) == 60, (resc, len(ne))

# ---------------------------------------------------------------- layout
COLS = [["All reactions"],
        ["Metabolic", "Non-metabolic"],
        ["Matched to E. coli K-12 in KG", "Not matched to E. coli K-12 in KG", "transport", "exchange_demand", "artificial"],
        ["Rescued indirectly via taxonomy", "No KG evidence for E. coli"],
        ["Spontaneous (pseudo-gene s0001)", "No GPR gene, not tested", "No GPR gene, tested with COBRApy"],
        ["Removable: no change in growth / flux", "Needed: growth lost without it"]]
LABEL = {"transport": "transport", "exchange_demand": "exchange / demand", "artificial": "artificial",
         "Matched to E. coli K-12 in KG": "Matched to E. coli K-12\nin KG",
         "Not matched to E. coli K-12 in KG": "Not matched to\nE. coli K-12 in KG",
         "Rescued indirectly via taxonomy": "Rescued indirectly\nvia taxonomy",
         "No KG evidence for E. coli": "No KG evidence\nfor E. coli",
         "Spontaneous (pseudo-gene s0001)": "Spontaneous\n(pseudo-gene s0001)",
         "No GPR gene, not tested": "No GPR gene,\nnot tested",
         "No GPR gene, tested with COBRApy": "No GPR gene,\ntested with COBRApy",
         "Removable: no change in growth / flux": "Removable: no change\nin growth / flux",
         "Needed: growth lost without it": "Needed: growth lost\nwithout it"}
BLUE, ORANGE, GREEN, GRAY, INK, INK2, SURFACE = "#2a78d6", "#eb6834", "#1db27d", "#9a9a95", "#0b0b0b", "#52514e", "#fcfcfb"
COLOR = {"All reactions": "#6b6a66", "Metabolic": "#6b6a66", "Non-metabolic": "#b9b8b2",
         "Matched to E. coli K-12 in KG": BLUE, "Not matched to E. coli K-12 in KG": ORANGE,
         "transport": "#b9b8b2", "exchange_demand": "#b9b8b2", "artificial": "#b9b8b2",
         "Rescued indirectly via taxonomy": GREEN, "No KG evidence for E. coli": GRAY,
         "Spontaneous (pseudo-gene s0001)": GRAY, "No GPR gene, not tested": GRAY, "No GPR gene, tested with COBRApy": "#7a4fd1",
         "Removable: no change in growth / flux": "#7a4fd1", "Needed: growth lost without it": "#7a4fd1"}
val = {}
for (a, b), v in links.items():
    val[b] = val.get(b, 0) + v
val["All reactions"] = len(df)

FLOOR = 0.012 * len(df)          # thin flows are widened to this so the 2- and 3-reaction flows stay visible
GAP = 0.05 * len(df)
thick = {k: max(v, FLOOR) for k, v in links.items()}
node_h = {}
for n in val:
    ins = sum(t for (a, b), t in thick.items() if b == n)
    outs = sum(t for (a, b), t in thick.items() if a == n)
    node_h[n] = max(ins, outs, FLOOR)
CGAP = [GAP] * 4 + [0.075 * len(df)] * 2      # last two columns hold tiny nodes with 2-line labels: more air
colh = [sum(node_h[n] for n in c) + CGAP[i] * (len(c) - 1) for i, c in enumerate(COLS)]
H = max(colh)
pos = {}                         # node -> (x, y_top)  (y downwards)
XS = [0, 1.15, 2.4, 3.9, 5.3, 6.8]
for ci, c in enumerate(COLS):
    y = (H - colh[ci]) / 2
    for n in c:
        pos[n] = (XS[ci], y)
        y += node_h[n] + CGAP[ci]

W = 0.045
fig, ax = plt.subplots(figsize=(17, 8.6), facecolor=SURFACE)
ax.set_facecolor(SURFACE)
out_off = {n: 0.0 for n in val}
in_off = {n: 0.0 for n in val}
order = {n: i for c in COLS for i, n in enumerate(c)}
for (a, b) in sorted(links, key=lambda k: (XS[[a in c for c in COLS].index(True)], order[k[0]], order[k[1]])):
    t = thick[(a, b)]
    x0, y0 = pos[a][0] + W, pos[a][1] + out_off[a]
    x1, y1 = pos[b][0], pos[b][1] + in_off[b]
    out_off[a] += t; in_off[b] += t
    xm = (x0 + x1) / 2
    top = [(x0, y0), (xm, y0), (xm, y1), (x1, y1)]
    bot = [(x1, y1 + t), (xm, y1 + t), (xm, y0 + t), (x0, y0 + t)]
    verts = top + bot + [(x0, y0)]
    codes = [MPath.MOVETO, MPath.CURVE4, MPath.CURVE4, MPath.CURVE4, MPath.LINETO, MPath.CURVE4, MPath.CURVE4, MPath.CURVE4, MPath.CLOSEPOLY]
    ax.add_patch(PathPatch(MPath(verts, codes), fc=COLOR[b], ec="none", alpha=0.42))
for n, (x, y) in pos.items():
    ax.add_patch(Rectangle((x, y), W, node_h[n], fc=COLOR[n], ec="none"))
    left = x == XS[-1]
    name = LABEL.get(n, n)
    if x >= XS[4]:
        a_, _, b_ = name.partition("\n")
        txt = f"{val[n]:,}  {a_}\n{b_}"
    else:
        txt = f"{name}\n{val[n]:,}"
    if x == 0:
        ax.text(x - 0.02, y + node_h[n] / 2, txt, ha="right", va="center", fontsize=10.5, color=INK, fontweight="bold")
    elif left:
        ax.text(x + W + 0.02, y + node_h[n] / 2, txt, ha="left", va="center", fontsize=10.5, color=INK, fontweight="bold")
    else:
        ax.text(x + W + 0.02, y + node_h[n] / 2, txt, ha="left", va="center", fontsize=10.5, color=INK, fontweight="bold")

# tested reactions listed next to the last column
for key, lab in (("Removable: no change in growth / flux", "removable"), ("Needed: growth lost without it", "needed")):
    ids = [r for r in LEGACY if verdict[r] == lab]
    x, y = pos[key]
    ax.text(x + W + 0.02, y + node_h[key] / 2 + 0.032 * len(df), ", ".join(ids), ha="left", va="top", fontsize=10, color="#7a4fd1", fontweight="bold")

ax.set_xlim(-0.6, 8.0)
ax.set_ylim(H + GAP, -GAP)
ax.axis("off")
ax.set_title("iML1515 reactions vs. the E. coli K-12 MG1655 knowledge graph (KG_port8044): from 2,712 reactions to the 3 legacy candidates",
             fontsize=13, color=INK, loc="left", x=0.0)
fig.text(0.01, 0.015, "Flows are proportional to the number of reactions; flows of 2-3 reactions are drawn at a minimum width (~1.2 % of the total) so they stay visible.\n"
         "Verdict from COBRApy single-reaction removal (output/single_removal.csv): 21 growing conditions (aerobic/anaerobic x sulfur/nitrogen sources), growth lost = < 1e-6.",
         fontsize=8.5, color=INK2, va="bottom")
fig.subplots_adjust(left=0.02, right=0.99, top=0.93, bottom=0.08)
for ext in ("png", "svg"):
    fig.savefig(OUT / f"sankey_reaction_audit.{ext}", dpi=170)
print(L.to_string(index=False))
print("verdict:", verdict)
