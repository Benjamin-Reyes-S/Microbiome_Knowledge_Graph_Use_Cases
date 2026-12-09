"""Sankey of the Human-GEM reaction audit, E. coli reference schema (04_sankey_reaction_audit.py).
all reactions -> metabolic / non-metabolic -> [matched / not matched | transport, exchange_demand, artificial]
-> (not matched only) rescued via taxonomy / No KG evidence -> (No KG evidence only) KG group -> verdict.
The non-metabolic branch ends at column 3. No FBA/FVA column (not requested). Every number is read from KG_port8044/results.
'No KG evidence' = target-taxon evidence missing (other-taxon matches are not a rescue); 'Rescued' = target-taxon rescue: compartment copy / partial EC / GPR gene (incl. the gene-supported-only reactions).
Outputs: figures/sankey_reaction_audit_unmatched.png/.svg, results/sankey_links.csv, results/sankey_reaction_paths.csv"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.patches import PathPatch, Rectangle
from matplotlib.path import Path as MPath

HERE = Path(__file__).resolve().parent
BASE = HERE / "KG_port8044"
RES, FIG = BASE / "results", BASE / "figures"
ORGANISM, TAXID = "Homo sapiens", "9606"          # given as input
TAXON = f"{ORGANISM.split()[0][0]}. {ORGANISM.split()[1]}"

m = pd.read_csv(RES / "match_reactions.csv", dtype=str, keep_default_na=False)
u = pd.read_csv(RES / "unmatched_reactions.csv", dtype=str, keep_default_na=False)
cl = pd.read_csv(RES / "unmatched_classified.csv", dtype=str, keep_default_na=False)
vd = pd.read_csv(RES / "unmatched_verdicts.csv", dtype=str, keep_default_na=False)
rs = pd.read_csv(RES / "rescue_summary.csv")

df = m[["id", "name", "reaction_class", "status"]].merge(cl[["reaction", "group", "rescue_status", "rescue_subsource"]].rename(columns={"reaction": "id"}), on="id", how="left")
assert len(df) == m.id.nunique() == len(m)
df["metabolic"] = df.reaction_class.eq("metabolic")
df["matched"] = df.status.eq("matched_human")
assert set(cl.reaction) == set(df.id[df.metabolic & ~df.matched]) and df.loc[df.matched, "group"].isna().all()
df["rescued"] = df.rescue_status.fillna("").eq("rescued_target_taxon")
verdict = dict(zip(vd.reaction, vd.verdict))

GROUP = {"other_taxon": "Matched to another taxon (wrong taxonomy)", "no_taxon_evidence": "In KG, no taxon route", "not_in_kg": "Not in KG"}
VER = {"present": "present", "plausible": "plausible", "absent_or_implausible": "absent / implausible", "unclear": "unclear"}
N_MATCH, N_NOT, N_RESC, N_NOEV = f"Matched to {TAXON} in KG", f"Not matched to {TAXON} in KG", "Rescued indirectly via taxonomy", f"No KG evidence for {TAXON}"


def path(r):
    if not r.metabolic:                       # non-metabolic branch ends at column 3 (class node)
        return ["All reactions", "Non-metabolic", r.reaction_class]
    if r.matched:
        return ["All reactions", "Metabolic", N_MATCH]
    p = ["All reactions", "Metabolic", N_NOT]
    if r.rescued:                             # ends at the rescue node, as in the reference
        return p + [N_RESC]
    return p + [N_NOEV, GROUP[r.group], VER[verdict[r.id]]]


df["path"] = df.apply(path, axis=1)
paths = df.path.map(" > ".join)
pd.DataFrame({"id": df.id, "name": df["name"], "reaction_class": df.reaction_class, "path": paths}).to_csv(RES / "sankey_reaction_paths.csv", index=False)
links = {}
for p in df.path:
    for a, b in zip(p[:-1], p[1:]):
        links[(a, b)] = links.get((a, b), 0) + 1
L = pd.DataFrame([(a, b, v) for (a, b), v in links.items()], columns=["source", "target", "n_reactions"])
L.to_csv(RES / "sankey_links.csv", index=False)

# ---- consistency asserts (everything derived from the tables)
n_all, n_un = len(df), int((df.metabolic & ~df.matched).sum())
resc = int(df.rescued.sum())
noev = n_un - resc
val_cnt = {k: sum(v for (a, b), v in links.items() if b == k) for k in set(b for _, b in links)}
NONMET = sorted(df.reaction_class[~df.metabolic].unique())
c3 = [N_MATCH, N_NOT] + NONMET
assert sum(val_cnt.get(k, 0) for k in c3) == n_all, "col 3 != total reactions"
assert val_cnt["Metabolic"] + val_cnt["Non-metabolic"] == n_all
assert val_cnt[N_RESC] + val_cnt[N_NOEV] == n_un == val_cnt[N_NOT], "col 4 != unmatched metabolic"
assert resc == val_cnt[N_RESC] == int(rs.loc[rs.reaction_class == "metabolic", ["rescued_human_proxy", "gene_supported_only"]].sum().sum()), "rescued != auditor target-taxon rescue (metabolic)"
g5 = sum(val_cnt.get(g, 0) for g in GROUP.values())
assert g5 == val_cnt[N_NOEV] == noev, "col 5 != No KG evidence"
VNODES = set(VER.values())
assert sum(v for (a, b), v in links.items() if b in VNODES) == noev
assert all(len(p) == 3 for p in df[~df.metabolic].path), "non-metabolic reaction has a path past column 3"
assert set(vd["class"]) == {"metabolic"} and set(cl.reaction) == set(df.id[df.metabolic & ~df.matched])
assert set(vd.reaction) == set(df.id[df.metabolic & ~df.matched & ~df.rescued]), "verdicts must cover exactly the non-rescued unmatched metabolic reactions"
assert val_cnt["Metabolic"] == int(df.metabolic.sum())
print(f"all {n_all}, metabolic {int(df.metabolic.sum())}, unmatched metabolic {n_un}, rescued(target taxon) {resc}, no KG evidence {noev}")

COLS = [["All reactions"],
        ["Metabolic", "Non-metabolic"],
        c3,
        [N_RESC, N_NOEV],
        list(GROUP.values()),
        [VER[k] for k in VER]]
COLS = [[n for n in c if n in val_cnt or n == "All reactions"] for c in COLS]
LABEL = {"transport": "transport", "exchange_demand": "exchange / demand", "artificial": "artificial", "isolated": "isolated",
         N_MATCH: f"Matched to {TAXON}\nin KG", N_NOT: f"Not matched to\n{TAXON} in KG",
         N_RESC: "Rescued indirectly\nvia taxonomy", N_NOEV: f"No KG evidence\nfor {TAXON}",
         GROUP["other_taxon"]: "Matched to another taxon\n(wrong taxonomy)", GROUP["no_taxon_evidence"]: "In KG,\nno taxon route", GROUP["not_in_kg"]: "Not in KG",
         "absent / implausible": "absent /\nimplausible"}
BLUE, ORANGE, GREEN, GRAY, INK, INK2, SURFACE = "#2a78d6", "#eb6834", "#1db27d", "#9a9a95", "#0b0b0b", "#52514e", "#fcfcfb"
PURPLE = "#7a4fd1"
COLOR = {"All reactions": "#6b6a66", "Metabolic": "#6b6a66", "Non-metabolic": "#b9b8b2", N_MATCH: BLUE, N_NOT: ORANGE,
         "transport": "#b9b8b2", "exchange_demand": "#b9b8b2", "artificial": "#b9b8b2", "isolated": "#b9b8b2", N_RESC: GREEN, N_NOEV: GRAY,
         GROUP["other_taxon"]: "#d9a400", GROUP["no_taxon_evidence"]: GRAY, GROUP["not_in_kg"]: GRAY}
for k in VER.values():
    COLOR[k] = PURPLE
val = dict(val_cnt)
val["All reactions"] = n_all
FLOOR = 0.012 * len(df)          # thin flows are widened to this so the 2- and 3-reaction flows stay visible
GAP = 0.05 * len(df)
thick = {k: max(v, FLOOR) for k, v in links.items()}
node_h = {}
for n in val:
    ins = sum(t for (a, b), t in thick.items() if b == n)
    outs = sum(t for (a, b), t in thick.items() if a == n)
    node_h[n] = max(ins, outs, FLOOR)
CGAP = [GAP] * 3 + [0.09 * len(df)] * 3
colh = [sum(node_h[n] for n in c) + CGAP[i] * (len(c) - 1) for i, c in enumerate(COLS)]
H = max(colh)
pos = {}                         # node -> (x, y_top)  (y downwards)
XS = [0, 1.1, 2.2, 4.0, 5.5, 7.2]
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

# reaction ids next to the small verdict nodes
for key in [VER[k] for k in VER if VER[k] in pos]:
    ids = [r for r, v in verdict.items() if VER[v] == key and r in set(df.id[df.path.map(lambda p: p[-1] == key)])]
    x, y = pos[key]
    if len(ids) > 20:
        txt = "ids: results/sankey_reaction_paths.csv"
        ax.text(x + W + 0.75, y + node_h[key] / 2, txt, ha="left", va="center", fontsize=8.5, color=PURPLE)
    else:
        txt = "\n".join(", ".join(ids[i:i + 3]) for i in range(0, len(ids), 3))
        ax.text(x + W + 0.75, y + node_h[key] / 2, txt, ha="left", va="center", fontsize=8.5, color=PURPLE, fontweight="bold")

ax.set_xlim(-0.7, 9.6)
ax.set_ylim(H + GAP, -GAP)
ax.axis("off")
ax.set_title(f"Human-GEM reactions vs. the {ORGANISM} (NCBITaxon:{TAXID}) knowledge graph (KG_port8044): from {n_all:,} reactions to the unmatched metabolic ones",
             fontsize=13, color=INK, loc="left", x=0.0)
fig.text(0.01, 0.015, "Flows are proportional to the number of reactions; thin flows are drawn at a minimum width (~1.2 % of the total). Class nodes (transport, exchange / demand, artificial, isolated) count all reactions of that class, as in the reference; the non-metabolic branch ends there.\n"
         f"'No KG evidence' = no target-taxon evidence (other-taxon matches are not a rescue); 'Rescued' = target-taxon rescue only (compartment copy / partial EC / GPR gene; the {int((cl.rescue_subsource == 'gene_supported').sum())} gene-supported-only reactions are counted here, user decision). Rescued reactions end at their node (not web-checked).\n"
         "Verdict = per-reaction database cross-reference check (Reactome, BiGG, UniProt, KEGG; results/unmatched_verdicts.csv). 'plausible' is mostly BiGG listing in a human model without an independent enzyme link; 'unclear' = no checkable cross-reference. FBA/FVA test not run (not requested).",
         fontsize=8.0, color=INK2, va="bottom")
fig.subplots_adjust(left=0.02, right=0.99, top=0.93, bottom=0.11)
for ext in ("png", "svg"):
    fig.savefig(FIG / f"sankey_reaction_audit_unmatched.{ext}", dpi=170)
print(L.to_string(index=False))
