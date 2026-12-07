"""Diagram of every KG mapping query of kg_queries.py (reactions and genes only), one row per route: node boxes and typed edges.
Reads nothing from the KG; the route table below mirrors kg_queries.py. Writes figures/fig11_query_paths.png and .svg."""
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import plotstyle as ps

COL = {"Reaction": "#eb6834", "Enzyme": "#1baf7a", "KeggOrthology": "#1baf7a", "Protein": "#2a78d6", "Gene": "#2a78d6",
       "Taxon": "#7a5cc4", "Module": "#9a9a95", "Pathway": "#9a9a95"}
# (id, caption, [nodes], [edge labels], edge direction ('>' left->right, '<' right->left), note)
REACT = [
 ("R1", "enzyme route (strong)", ["Reaction", "Enzyme", "Protein", "Taxon"], ["CATALYZED_BY", "HAS_EC", "BELONGS_TO"], ">< >".replace(" ", ""), ""),
 ("R2", "ortholog route (strong)", ["Reaction", "KeggOrthology", "Protein", "Taxon"], ["CATALYZED_BY", "MEMBER_OF", "BELONGS_TO"], "><>", "sparse in this KG (20,639 Protein-KO edges)"),
 ("E_human", "model EC matched directly (strong)", ["Enzyme", "Protein", "Taxon"], ["HAS_EC", "BELONGS_TO"], "<>", ""),
 ("R3", "module-pathway (weak)", ["Reaction", "Module", "Pathway", "Taxon"], ["HAS_REACTION", "PART_OF", "HAS_PATHWAY"], "<><", "supporting only"),
 ("R3b", "direct pathway (weak)", ["Reaction", "Pathway", "Taxon"], ["PARTICIPATES_IN", "HAS_PATHWAY"], "><", "supporting only"),
 ("R4", "KO <- KEGG hsa gene (supporting)", ["Reaction", "KeggOrthology", "Gene"], ["CATALYZED_BY", "MEMBER_OF"], "><", "Gene.id starts with KEGG:hsa: (no taxon edge)"),
]
GENES = [
 ("G1", "UniProt id (strong)", ["Protein", "Taxon"], ["BELONGS_TO"], ">", ""),
 ("G2", "Gene encodes protein (strong)", ["Gene", "Protein", "Taxon"], ["ENCODES", "BELONGS_TO"], ">>", "Gene = NCBIGene:<entrez>"),
 ("G3", "Gene taxon edge (strong, direct)", ["Gene", "Taxon"], ["BELONGS_TO"], ">", "8,694 human NCBIGene nodes"),
]
X0, DX, W, H, DY = 4.2, 3.0, 2.2, 0.62, 1.0

fig, ax = plt.subplots(figsize=(13, 9.6))
ax.set_xlim(0, 17); ax.set_ylim(0, 13.2); ax.axis("off")
y = 12.4


def section(title):
    global y
    ax.text(0.2, y, title, fontsize=13, fontweight="bold", color=ps.INK, va="center"); y -= 0.85


def route(rid, cap, nodes, edges, dirs, note):
    global y
    ax.text(0.2, y + 0.12, rid, fontsize=12, fontweight="bold", va="center", color=ps.INK)
    ax.text(0.2, y - 0.25, cap, fontsize=8.5, va="center", color=ps.INK2)
    for i, n in enumerate(nodes):
        x = X0 + i * DX
        ax.add_patch(FancyBboxPatch((x, y - H / 2), W, H, boxstyle="round,pad=0.02,rounding_size=0.12", fc=COL[n], ec="none"))
        ax.text(x + W / 2, y, n, ha="center", va="center", color="white", fontsize=9.5, fontweight="bold")
    for i, (lab, d) in enumerate(zip(edges, dirs)):
        a, b = X0 + i * DX + W + 0.04, X0 + (i + 1) * DX - 0.04
        s, e = (a, b) if d == ">" else (b, a)
        ax.annotate("", xy=(e, y), xytext=(s, y), arrowprops=dict(arrowstyle="-|>", color="#333", lw=1.6, shrinkA=0, shrinkB=0))
        ax.text((a + b) / 2, y + 0.3, lab, ha="center", va="bottom", fontsize=7.8, color="#333")
    if note:
        ax.text(X0 + (len(nodes) - 1) * DX + W + 0.25, y, note, fontsize=8.5, style="italic", color="#777", va="center")
    y -= DY


section("REACTIONS  (script 01 -> match 03 / rescue 04)")
for r in REACT: route(*r)
y -= 0.5
section("GENES  (script 01 -> match 03)")
for r in GENES: route(*r)
fig.suptitle("KG paths used to give Human-GEM reactions and genes a human taxon (Taxon = NCBITaxon:9606, KG port 8044)", x=0.01, ha="left", fontsize=12)
fig.savefig(c_out := ps.FIGURES / "fig11_query_paths.png", dpi=150, bbox_inches="tight")
fig.savefig(ps.FIGURES / "fig11_query_paths.svg", bbox_inches="tight")
print("figure:", c_out)
