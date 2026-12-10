"""Sankey of the iML1515 audit (unmatched metabolic reactions), columns 1-5 now; column 6 (verdicts) is added
automatically once results/unmatched_verdicts.csv exists. Everything is read from the auditor's tables (no KG access).
Outputs: figures/sankey_unmatched.png/.svg, results/sankey_links.csv, results/sankey_reaction_paths.csv"""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.patches import PathPatch, Rectangle
from matplotlib.path import Path as MPath

HERE = Path(__file__).resolve().parent
KGD = next(HERE.glob("KG_*"))
RES, FIG = KGD / "results", KGD / "figures"
TAX = "E. coli K-12"
m = pd.read_csv(RES / "match_reactions.csv", dtype=str, keep_default_na=False)
u = pd.read_csv(RES / "unmatched_reactions.csv", dtype=str, keep_default_na=False)
cl = pd.read_csv(RES / "unmatched_classified.csv", dtype=str, keep_default_na=False)
rs = pd.read_csv(RES / "rescue_summary.csv").set_index("reaction_class")
vf = RES / "unmatched_verdicts.csv"
ver = pd.read_csv(vf, dtype=str, keep_default_na=False) if vf.exists() else None
if ver is not None:
    assert set(ver["class"]) == {"metabolic"}

df = m[["id", "name", "reaction_class", "status"]].merge(cl[["id", "group", "rescue_status"]], on="id", how="left")
assert len(df) == m.id.nunique()
df["metabolic"] = df.reaction_class.eq("metabolic")
df["matched"] = df.status.eq("matched_taxon")
VD = {} if ver is None else dict(zip(ver.id, ver.verdict))
GL = {"other_taxon": f"Matched to another taxon", "no_taxon_evidence": "In KG, no taxon route", "not_in_kg": "Not in KG"}
VL = {"present": "Present", "plausible": "Plausible", "absent_or_implausible": "Absent / implausible", "unclear": "Unclear"}

def path(r):
    if not r.metabolic:
        return ["All reactions", "Non-metabolic", r.reaction_class]
    if r.matched:
        return ["All reactions", "Metabolic", f"Matched to {TAX} in KG"]
    p = ["All reactions", "Metabolic", f"Not matched to {TAX} in KG"]
    if r.rescue_status != "none":
        return p + ["Rescued indirectly via taxonomy"]
    p += [f"No KG evidence for {TAX}", GL[r.group]]
    if VD:
        p += [VL[VD[r.id]]]
    return p
df["path"] = df.apply(path, axis=1)
pd.DataFrame({"id": df.id, "name": df["name"], "reaction_class": df.reaction_class, "path": df.path.map(" > ".join)}).to_csv(RES / "sankey_reaction_paths.csv", index=False)
links = {}
for p in df.path:
    for a, b in zip(p[:-1], p[1:]):
        links[(a, b)] = links.get((a, b), 0) + 1
L = pd.DataFrame([(a, b, v) for (a, b), v in links.items()], columns=["source", "target", "n_reactions"])
L.to_csv(RES / "sankey_links.csv", index=False)

# asserts
g = lambda n: int(L[L.target == n].n_reactions.sum())
NM, MT = f"Not matched to {TAX} in KG", f"Matched to {TAX} in KG"
nonmet = ["transport", "exchange_demand", "artificial"]
assert g(MT) + g(NM) + sum(g(c) for c in nonmet) == len(df)
assert g(MT) == int((df.matched & df.metabolic).sum()) == int(((m.status == "matched_taxon") & (m.reaction_class == "metabolic")).sum())
n_um = int((df.metabolic & ~df.matched).sum())
assert g("Rescued indirectly via taxonomy") + g(f"No KG evidence for {TAX}") == n_um == g(NM)
assert g("Rescued indirectly via taxonomy") == int(rs.loc["metabolic", "rescued_taxon_proxy"])
nke = g(f"No KG evidence for {TAX}")
assert sum(g(v) for v in GL.values()) == nke
for c in nonmet:
    assert not ((L.source == c).any())
assert not L.source.isin(["Non-metabolic"]).sum() or set(L[L.source == "Non-metabolic"].target) <= set(nonmet)
if VD: assert sum(g(v) for v in VL.values()) == nke
print(L.to_string(index=False))

# ---------------------------------------------------------------- layout
present = set(L.source) | set(L.target)
COLS = [["All reactions"], ["Metabolic", "Non-metabolic"], [MT, NM] + nonmet,
        ["Rescued indirectly via taxonomy", f"No KG evidence for {TAX}"], list(GL.values())]
if VD: COLS.append(list(VL.values()))
COLS = [[n for n in c if n in present] for c in COLS]
LABEL = {"transport": "transport", "exchange_demand": "exchange / demand", "artificial": "artificial",
         MT: f"Matched to {TAX}\nin KG", NM: f"Not matched to\n{TAX} in KG",
         "Rescued indirectly via taxonomy": "Rescued indirectly\nvia taxonomy", f"No KG evidence for {TAX}": f"No KG evidence\nfor {TAX}",
         "Matched to another taxon": "Matched to\nanother taxon", "In KG, no taxon route": "In KG, no\ntaxon route"}
BLUE, ORANGE, GREEN, GRAY, INK, INK2, SURFACE = "#2a78d6", "#eb6834", "#1db27d", "#9a9a95", "#0b0b0b", "#52514e", "#fcfcfb"
PURPLE = "#7a4fd1"
COLOR = {"All reactions": "#6b6a66", "Metabolic": "#6b6a66", "Non-metabolic": "#b9b8b2", MT: BLUE, NM: ORANGE,
         "transport": "#b9b8b2", "exchange_demand": "#b9b8b2", "artificial": "#b9b8b2",
         "Rescued indirectly via taxonomy": GREEN, f"No KG evidence for {TAX}": GRAY}
for n in list(GL.values()) + list(VL.values()): COLOR[n] = GRAY if n in GL.values() else PURPLE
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
CGAP = [GAP] * 4 + [0.075 * len(df)] * 2
CGAP = CGAP[:len(COLS)]      # last two columns hold tiny nodes with 2-line labels: more air
colh = [sum(node_h[n] for n in c) + CGAP[i] * (len(c) - 1) for i, c in enumerate(COLS)]
H = max(colh)
pos = {}                         # node -> (x, y_top)  (y downwards)
XS = [0, 1.15, 2.4, 3.9, 5.3, 6.8][:len(COLS)]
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
    left = False
    name = LABEL.get(n, n)
    if False:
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

if VD:
    for v, lab in VL.items():
        if lab in pos:
            ids = ", ".join(sorted(i for i in ver.id[ver.verdict == v]))
            x, y = pos[lab]
            ax.text(x + W + 0.02, y + node_h[lab] / 2 + 0.02 * len(df), ids, ha="left", va="top", fontsize=6, color=PURPLE, wrap=True)

ax.set_xlim(-0.6, XS[-1] + 2.2)
ax.set_ylim(H + GAP, -GAP)
ax.axis("off")
ax.set_title(f"iML1515 reactions vs. the {TAX} knowledge graph: from {len(df):,} reactions to the unmatched metabolic reactions",
             fontsize=13, color=INK, loc="left", x=0.0)
fig.text(0.01, 0.015, "Flows are proportional to the number of reactions; flows of few reactions are drawn at a minimum width (~1.2 % of the total) so they stay visible.\n"
         "Rescue = target-taxon proxy only (compartment copy / partial EC). Gene-supported-only and iML1515-circular reactions are not rescued: they count under 'In KG, no taxon route'; other-taxon / other-model evidence under 'Matched to another taxon'.",
         fontsize=8.5, color=INK2, va="bottom")
fig.subplots_adjust(left=0.02, right=0.99, top=0.93, bottom=0.08)
for ext in ("png", "svg"):
    fig.savefig(FIG / f"sankey_unmatched.{ext}", dpi=170)

