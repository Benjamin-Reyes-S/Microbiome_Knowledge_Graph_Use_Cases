"""Node-and-arrow schematic of every KG query path used to give iML1515 reactions / genes a taxon (one row per route).
Edge types and directions mirror the MATCH patterns of kg_queries.py (see QUERY key per row); counts and 'dead' notes are read from
results/match_by_route.csv and match_by_route_genes.csv. No KG access. Writes figures/fig11_query_paths.png and .svg."""
import pandas as pd
from matplotlib.patches import FancyBboxPatch
import common as c
import plotstyle as ps
import kg_queries as q

plt = ps.plt
RR = pd.read_csv(c.RESULTS / "match_by_route.csv").set_index("route")
GG = pd.read_csv(c.RESULTS / "match_by_route_genes.csv")
GG["route"] = GG.route.str.extract(r"^(G\d)")[0]                  # G1_taxon_protein -> G1 ...
GG.loc[GG.kind == "circular_not_counted", "route"] = "G4_iML1515"
GG = GG.set_index("route")
COL = {"Reaction": "#eb6834", "Enzyme": "#1baf7a", "KeggOrthology": "#1baf7a", "EnzymeData": "#5cc99d", "Protein": "#2a78d6",
       "Gene": "#2a78d6", "ModelGene": "#2a78d6", "Transcript": "#2a78d6", "Taxon": "#7a5cc4", "Module": "#9a9a95", "Pathway": "#9a9a95",
       "MetabolicModel": "#b08a2e"}
# (route id, caption, nodes, edge labels, directions ('>' = edge points left->right, '<' = right->left), note, query key in kg_queries)
REACT = [
 ("R1", "enzyme route", ["Reaction", "Enzyme", "Protein", "Taxon"], ["CATALYZED_BY", "HAS_EC", "BELONGS_TO"], "><>", "", "R1_enzyme_protein"),
 ("R2", "ortholog route", ["Reaction", "KeggOrthology", "Protein", "Taxon"], ["CATALYZED_BY", "MEMBER_OF", "BELONGS_TO"], "><>", "", "R2_ko_protein"),
 ("E_taxon", "model EC has a taxon protein", ["Enzyme", "Protein", "Taxon"], ["HAS_EC", "BELONGS_TO"], "<>", "", "E_taxon"),
 ("R6", "ModelGene -> protein (other 5 models of 511145)", ["Reaction", "ModelGene", "Protein", "Taxon"], ["CATALYZES", "ENCODES", "BELONGS_TO"], "<>>", "ModelGene of the 5 other BiGG models (HAS_GENE)", "R6_modelgene_protein"),
 ("R3", "module - pathway", ["Reaction", "Module", "Pathway", "Taxon"], ["HAS_REACTION", "PART_OF", "HAS_PATHWAY"], "<><", "", "R3_module_pathway"),
 ("R3b", "direct pathway", ["Reaction", "Pathway", "Taxon"], ["PARTICIPATES_IN", "HAS_PATHWAY"], "><", "", "R3b_pathway_direct"),
 ("R3c", "KO - pathway", ["Reaction", "KeggOrthology", "Pathway", "Taxon"], ["CATALYZED_BY", "PARTICIPATES_IN", "HAS_PATHWAY"], ">><", "", "R3c_ko_pathway"),
 ("R5", "membership in the other 5 models of 511145", ["Reaction", "MetabolicModel", "Taxon"], ["HAS_REACTION", "BELONGS_TO"], "<>", "iML1515 excluded (circular)", "R5_model_membership"),
 ("R7", "BRENDA EnzymeData observed in taxon", ["Reaction", "Enzyme", "EnzymeData", "Taxon"], ["CATALYZED_BY", "HAS_DATA", "OBSERVED_IN"], ">>>", "", "R7_enzymedata"),
 ("E_data_taxon", "model EC has EnzymeData in taxon", ["Enzyme", "EnzymeData", "Taxon"], ["HAS_DATA", "OBSERVED_IN"], ">>", "", "E_data_taxon"),
 ("R5_iML1515", "same as R5, iML1515 itself", ["Reaction", "MetabolicModel", "Taxon"], ["HAS_REACTION", "BELONGS_TO"], "<>", "circular: audited model, not counted", "R5_iML1515"),
 ("R6_iML1515", "same as R6, iML1515 genes", ["Reaction", "ModelGene", "Protein", "Taxon"], ["CATALYZES", "ENCODES", "BELONGS_TO"], "<>>", "circular: audited model, not counted", "R6_iML1515"),
]
GENES = [
 ("G1", "UniProt id -> protein", ["Protein", "Taxon"], ["BELONGS_TO"], ">", "model UniProt accession = Protein.id", "G1_uniprot_protein"),
 ("G2", "Gene encodes protein", ["Gene", "Protein", "Taxon"], ["ENCODES", "BELONGS_TO"], ">>", "Gene = NCBIGene:<entrez>", "G2_encodes_protein"),
 ("G3", "transcript of the locus", ["Transcript", "Taxon"], ["BELONGS_TO"], ">", "Transcript.gene_id = locus tag", "G3_transcript_locus"),
 ("G4", "ModelGene -> protein (other 5 models)", ["MetabolicModel", "ModelGene", "Protein", "Taxon"], ["HAS_GENE", "ENCODES", "BELONGS_TO"], ">>>", "iML1515 excluded (circular)", "G4_modelgene_protein"),
 ("G5", "gene membership in other models", ["ModelGene", "MetabolicModel", "Taxon"], ["HAS_GENE", "BELONGS_TO"], "<>", "iML1515 excluded (circular)", "G5_model_membership"),
 ("G4_iML1515", "same as G4, iML1515 genes", ["ModelGene", "Protein", "Taxon"], ["ENCODES", "BELONGS_TO"], ">>", "circular: audited model, not counted", "G4_iML1515"),
]
for rows, reg in ((REACT, q.REACTIONS), (GENES, q.GENES)):      # every drawn route must exist in kg_queries.py and use the drawn edge types
    for rid, cap, nodes, edges, dirs, note, key in rows:
        assert key in reg, key
        assert len(nodes) == len(edges) + 1 == len(dirs) + 1
        for e in edges:
            assert f"[:{e}]" in reg[key] or (rid.startswith("G5") and e == "HAS_GENE"), (rid, e)

X0, DX, W, H, DY = 4.6, 2.9, 2.2, 0.6, 0.95
XN = X0 + 3 * DX + W + 0.4                                   # x of the annotation column
fig, ax = plt.subplots(figsize=(17, 14.5))
ax.set_xlim(0, 25); ax.set_ylim(0, 24); ax.axis("off")
y = 23.0
texts = []
T = lambda *a, **k: texts.append(ax.text(*a, **k)) or texts[-1]


def section(title):
    global y
    T(0.2, y, title, fontsize=13, fontweight="bold", color=ps.INK, va="center"); y -= 0.9


def route(rid, cap, nodes, edges, dirs, note, key, tab):
    global y
    r = tab.loc[rid]
    counted = bool(r.counted)
    n = int(r.iloc[2]); only = int(r.iloc[3])
    unit = "reactions" if tab is RR else "genes"
    T(0.2, y + 0.14, rid, fontsize=12, fontweight="bold", va="center", color=ps.INK if counted else "#8a8984")
    T(0.2, y - 0.25, cap, fontsize=7.5, va="center", color=ps.INK2)
    for i, nd in enumerate(nodes):
        x = X0 + i * DX
        ax.add_patch(FancyBboxPatch((x, y - H / 2), W, H, boxstyle="round,pad=0.02,rounding_size=0.12", fc=COL[nd] if counted else "#c9c8c2", ec="none"))
        T(x + W / 2, y, nd, ha="center", va="center", color="white", fontsize=9.5, fontweight="bold")
    for i, (lab, d) in enumerate(zip(edges, dirs)):
        a, b = X0 + i * DX + W + 0.04, X0 + (i + 1) * DX - 0.04
        s, e = (a, b) if d == ">" else (b, a)
        ax.annotate("", xy=(e, y), xytext=(s, y), arrowprops=dict(arrowstyle="-|>", color="#333", lw=1.6, shrinkA=0, shrinkB=0))
        T((a + b) / 2, y + 0.28, lab, ha="center", va="bottom", fontsize=7.8, color="#333")
    if not counted: kind = f"circular, NOT counted | {n:,} {unit} carry it"
    else: kind = f"{r.kind.upper()} | {n:,} {unit} (only this route: {only:,})"
    dead = counted and n == 0
    T(XN, y + 0.16, kind, fontsize=9, fontweight="bold", va="center", color="#c0392b" if dead else (ps.INK if counted else "#8a8984"))
    extra = ("dead in this KG: 0 taxon hits" + ("; " + note if note else "")) if dead else note
    if extra:
        T(XN, y - 0.22, extra, fontsize=8, style="italic", va="center", color="#c0392b" if dead else "#777")
    y -= DY


section("REACTIONS  (match 03 / rescue 04)")
for r in REACT: route(*r, RR)
y -= 0.4
section("GENES  (match 03)")
for r in GENES: route(*r, GG)
y -= 0.3
T(0.2, y, "direct = evidence is a protein of the taxon; indirect = pathway / model membership / literature record. Matched = ANY counted route hits. "
          "Grey rows are circular (iML1515 audits itself) and are not counted.", fontsize=8.5, color=ps.INK2, va="center")
fig.suptitle("KG paths used to give iML1515 reactions and genes a taxon (strict: 511145 + 83333; species 562 reported separately, not counted)", x=0.01, ha="left", fontsize=12)

fig.canvas.draw()
rend = fig.canvas.get_renderer()
W_, H_ = fig.canvas.get_width_height()
bbs = [(t.get_text(), t.get_window_extent(rend)) for t in texts if t.get_text()]
ab = ax.get_window_extent(rend)
for tx, bx in bbs:
    assert bx.x0 >= 0 and bx.x1 <= W_ and bx.y0 >= 0 and bx.y1 <= H_, f"text outside canvas: {tx}"
for i in range(len(bbs)):
    for j in range(i + 1, len(bbs)):
        assert not bbs[i][1].overlaps(bbs[j][1]), f"text overlap: {bbs[i][0]} / {bbs[j][0]}"
print("fig11 layout check passed (no overlapping or clipped text); figure not viewed")
for ext in ("png", "svg"):
    fig.savefig(ps.FIGURES / f"fig11_query_paths.{ext}", dpi=150, bbox_inches="tight")
print("figure:", ps.FIGURES / "fig11_query_paths.png")
