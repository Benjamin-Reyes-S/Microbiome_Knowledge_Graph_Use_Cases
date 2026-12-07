"""Match iML1515 genes and reactions to the components of the KG that belong to the target taxon (E. coli K-12 MG1655:
strain + K-12 node, see common.py), then show what does NOT match and which reaction types those are.

Match levels (same wording for both entity types):
  matched_taxon      the entity maps to a KG node that has ANY query route to the taxon (strict scope: strain + K-12)
  mapped_not_taxon   the entity maps to a KG node, but the KG has no taxon route (R1/R2/R3/R3b/EC/G1/G2/G3) for it
  unmappable         no identifier of the entity exists in the KG
Routes counted (all of them): reactions R1, R2, R3, R3b (via the KEGG/BiGG/MetaNetX node) or the EC of a taxon protein (E_taxon); genes G1 (UniProt Protein
in the taxon), G2 (Gene ENCODES such a Protein) or G3 (Transcript of the taxon with the model's locus tag). Column `species_only` marks entities not matched in the strict scope but matched when
the species node (E. coli, 562) is added (wider scope); they are NOT counted as matched.
Identifiers used for the match (all exact; an id counts when ANY KG node carrying it has ANY taxon route):
  reactions    KEGG R id, EC, BiGG reaction id, MetaNetX reaction id   (BiGG / MetaNetX are ARRAYS in the KG: one model id can hit several
               nodes, KEGG:R.. and/or BIGG.R:..; see KG_xref_reactions.csv; BIGG.R nodes have no taxon route of their own)
  `status_kegg_ec` keeps the old KEGG(+EC)-only status, to show what the new identifiers add.
Rescue attempts (weaker evidence) are in 04.
"""
import pandas as pd
import common as c
import kg_queries as q
import plotstyle as ps

R = c.RESULTS
mr, mg = (pd.read_csv(R / f"Model_{n}.csv").fillna("") for n in ("reactions", "genes"))
kr, kg = (pd.read_csv(R / f"KG_taxon_{n}.csv", low_memory=False).fillna("") for n in ("reactions", "genes"))
xr = pd.read_csv(R / "KG_xref_reactions.csv").fillna("")
xmap = lambda x, ns: x[x.namespace == ns].groupby("xref").id.apply(list).to_dict()      # xref -> all KG nodes carrying it (1:n)
hit = lambda ids, d: sorted({n for i in ids for n in d.get(i, [])})
kp = pd.read_csv(R / "KG_taxon_proteins.csv")
split = lambda s: [x for x in s.split(";") if x]
STATUS = ["matched_taxon", "mapped_not_taxon", "unmappable"]

# ---------------- genes ----------------
g2 = dict(zip(kg.id, kg.G2_encodes_protein.astype(bool)))                 # KG Gene node (NCBIGene:<entrez>) -> ENCODES a taxon protein
g2s = dict(zip(kg.id, kg.G2_encodes_protein_species.astype(bool)))
g1 = dict(zip(kp.id, kp.G1_uniprot_protein.astype(bool)))                 # model UniProt accession -> Protein in the taxon
g1s = dict(zip(kp.id, kp.G1_uniprot_protein_species.astype(bool)))
lt = pd.read_csv(R / "KG_taxon_locus_transcripts.csv").fillna("")
g3 = dict(zip(lt.id, lt.G3_transcript_locus.astype(bool)))              # model locus tag -> Transcript of the taxon
accs = sorted({u.split(":")[1] for s in mg.uniprot for u in split(s)})
prot_in_kg = set()
for i in range(0, len(accs), 500):
    prot_in_kg |= {"UniProtKB:" + row["uniprot"] for row in c.cypher(q.GENES["P_by_uniprot"], ids=accs[i:i + 500])}
anyin = lambda s, d: any(d.get(x, False) for x in split(s))
mg["in_kg_gene"] = mg.kg_gene.map(lambda s: any(x in g2 for x in split(s)))
mg["uniprot_in_kg"] = mg.uniprot.map(lambda s: any(x in prot_in_kg for x in split(s)))
mg["G2_taxon_gene"] = mg.kg_gene.map(lambda s: anyin(s, g2))
mg["G1_taxon_protein"] = mg.uniprot.map(lambda s: anyin(s, g1))
mg["G3_transcript"] = mg.locus.map(lambda s: any(g3.get(x, False) for x in split(s)))
mg["species_hit"] = mg.kg_gene.map(lambda s: anyin(s, g2s)) | mg.uniprot.map(lambda s: anyin(s, g1s))
mg["status"] = "unmappable"
mg.loc[mg.in_kg_gene | mg.uniprot_in_kg, "status"] = "mapped_not_taxon"
mg.loc[mg.G2_taxon_gene | mg.G1_taxon_protein | mg.G3_transcript, "status"] = "matched_taxon"
mg["species_only"] = (mg.status != "matched_taxon") & mg.species_hit
mg.to_csv(R / "match_genes.csv", index=False)
gene_ok = set(mg.id[mg.status == "matched_taxon"])

# ---------------- reactions ----------------
kr_idx = kr.set_index("id")
enz = pd.DataFrame(c.cypher(q.REACTIONS["E_NODES"]))
ec_in_kg = set(enz.id)
ec_rows = c.cypher(q.REACTIONS["E_taxon"], taxa=c.TAXA, taxa_sp=c.TAXA_SPECIES)
ec_taxon = {x["id"] for x in ec_rows if x["n_support"] > 0}
ec_species = {x["id"] for x in ec_rows}
mr["kegg_in_kg"] = mr.kegg_reaction.map(lambda s: any(x in kr_idx.index for x in split(s)))
mr["kegg_taxon"] = mr.kegg_reaction.map(lambda s: any(bool(kr_idx.any_taxon.get(x, False)) for x in split(s)))
mr["kegg_species"] = mr.kegg_reaction.map(lambda s: any(bool(kr_idx.any_taxon_species.get(x, False)) for x in split(s)))
mr["ec_in_kg"] = mr.ec.map(lambda s: any(x in ec_in_kg for x in split(s)))
mr["ec_taxon"] = mr.ec.map(lambda s: any(x in ec_taxon for x in split(s)))
mr["ec_species"] = mr.ec.map(lambda s: any(x in ec_species for x in split(s)))
mr["gene_taxon"] = mr.genes.map(lambda s: any(x in gene_ok for x in split(s)))      # supporting only, not an identity match
strong_r = dict(zip(kr.id, kr.any_taxon.astype(bool)))
strong_rs = dict(zip(kr.id, kr.any_taxon_species.astype(bool)))
for tag, col, ns in (("bigg", "bigg", "bigg.reaction"), ("mnx", "metanetx", "metanetx.reaction")):
    d = xmap(xr, ns)
    nodes = mr[col].map(lambda s: hit(split(s), d))
    mr[f"{tag}_nodes"] = nodes.map(";".join)                                   # every KG node the model ids point to (arrays -> 1:n)
    mr[f"{tag}_in_kg"] = nodes.map(bool)
    mr[f"{tag}_taxon"] = nodes.map(lambda l: any(strong_r.get(n, False) for n in l))
    mr[f"{tag}_species"] = nodes.map(lambda l: any(strong_rs.get(n, False) for n in l))
mr["status_kegg_ec"] = "unmappable"
mr.loc[mr.kegg_in_kg | mr.ec_in_kg, "status_kegg_ec"] = "mapped_not_taxon"
mr.loc[mr.kegg_taxon | mr.ec_taxon, "status_kegg_ec"] = "matched_taxon"
mr["status"] = "unmappable"
mr.loc[mr.kegg_in_kg | mr.ec_in_kg | mr.bigg_in_kg | mr.mnx_in_kg, "status"] = "mapped_not_taxon"
mr.loc[mr.kegg_taxon | mr.ec_taxon | mr.bigg_taxon | mr.mnx_taxon, "status"] = "matched_taxon"
mr["species_only"] = (mr.status != "matched_taxon") & (mr.kegg_species | mr.ec_species | mr.bigg_species | mr.mnx_species)
ROUTES = (("KEGG", "kegg_taxon"), ("EC", "ec_taxon"), ("BiGG", "bigg_taxon"), ("MetaNetX", "mnx_taxon"))
mr["route"] = mr.apply(lambda r: "+".join(n for n, f in ROUTES if r[f]), axis=1)
# which query routes support each reaction: union over every KG node reached by its ids (KEGG / BiGG / MetaNetX), plus the EC route
QR = ["R1_enzyme_protein", "R2_ko_protein", "R3_module_pathway", "R3b_pathway_direct"]
def query_routes(r):
    nodes = set(split(r.kegg_reaction)) | set(split(r.bigg_nodes)) | set(split(r.mnx_nodes))
    found = [x.split("_")[0] for x in QR if any(bool(kr_idx[x].get(n, False)) for n in nodes if n in kr_idx.index)]
    return ";".join(found + (["E_taxon"] if r.ec_taxon else []))
mr["query_routes"] = mr.apply(query_routes, axis=1)
mr.to_csv(R / "match_reactions.csv", index=False)

# ---------------- summary ----------------
summ = []
for ent, d in (("genes", mg), ("reactions", mr)):
    vc = d.status.value_counts()
    summ.append(dict(entity=ent, total=len(d), **{s: int(vc.get(s, 0)) for s in STATUS},
                     species_only=int(d.species_only.sum()),
                     pct_matched_taxon=round(100 * vc.get("matched_taxon", 0) / len(d), 1)))
summ = pd.DataFrame(summ)
summ.to_csv(R / "match_summary.csv", index=False)
print(summ.to_string(index=False))
gain = pd.DataFrame([
    dict(entity="reactions", ids="KEGG+EC only", matched_taxon=int((mr.status_kegg_ec == "matched_taxon").sum()), mapped=int((mr.status_kegg_ec != "unmappable").sum())),
    dict(entity="reactions", ids="+ BiGG + MetaNetX", matched_taxon=int((mr.status == "matched_taxon").sum()), mapped=int((mr.status != "unmappable").sum()))])
gain.to_csv(R / "match_id_gain.csv", index=False)
print("\nwhat the new identifiers add:\n", gain.to_string(index=False))
print("reactions: model ids hitting >1 KG node  BiGG", int(mr.bigg_nodes.str.contains(";").sum()), "| MetaNetX", int(mr.mnx_nodes.str.contains(";").sum()),
      "| mapped only to a BIGG.R node (no taxon route possible):", int((mr.bigg_in_kg & ~mr.kegg_in_kg & ~mr.ec_in_kg & ~mr.bigg_taxon & ~mr.mnx_taxon).sum()))
print("\ngenes: Gene node in KG", int(mg.in_kg_gene.sum()), "| taxon via Gene-ENCODES", int(mg.G2_taxon_gene.sum()),
      "| UniProt Protein in taxon", int(mg.G1_taxon_protein.sum()))
print("reactions by route:", mr[mr.status == "matched_taxon"].route.value_counts().to_dict(), "| gene-supported among unmatched:",
      int(mr[mr.status != "matched_taxon"].gene_taxon.sum()))

# ---------------- what does not match: reaction type ----------------
# (iML1515 has no subsystem labels, so there is no per-subsystem table / figure here)
cls = pd.crosstab(mr.reaction_class, mr.status).reindex(columns=STATUS, fill_value=0)
cls["total"] = cls.sum(axis=1)
cls.to_csv(R / "match_by_reaction_class.csv")
print("\n", cls.to_string())

# ---------------- plots ----------------
plt = ps.plt
LABEL = c.TAXON_LABEL
fig, ax = plt.subplots(figsize=(8, 3.2))
ps.stacked_h(ax, summ.entity.tolist(), summ[STATUS].values, STATUS, totals=summ.total.tolist())
fig.suptitle(f"iML1515 entities matched to {LABEL} (strict: MG1655 strain + K-12 node) in the KG ({c.VERSION_KG})", x=0.01, ha="left", fontsize=11)
ps.finish(fig, "fig1_match_overview.png")

# fig10: strict scope vs. species-level (E. coli, 562) evidence; species-only = no strain/K-12 evidence, but E. coli-level evidence
sp = summ.species_only.values
v10 = pd.DataFrame({"matched_taxon": summ.matched_taxon, "species_only": sp,
                    "mapped_not_taxon": summ.mapped_not_taxon - sp, "unmappable": summ.unmappable}).values
S10 = ["matched_taxon", "species_only", "mapped_not_taxon", "unmappable"]
COL10 = {**ps.COLOR, "species_only": "#7fb2ea"}
NICE10 = {"matched_taxon": "K-12 / MG1655 evidence (strict)", "species_only": "only general E. coli (562) evidence",
          "mapped_not_taxon": "in KG, no E. coli evidence", "unmappable": "no id in KG"}
fig, ax = plt.subplots(figsize=(8.6, 3.4))
ps.stacked_h(ax, summ.entity.tolist(), v10, S10, totals=summ.total.tolist(), colors=COL10, nice=NICE10)
for i, n in enumerate(sp):
    if n:
        ax.text(101, i, f"+{int(n)} species-only", va="center", fontsize=8.5, color=ps.INK2, clip_on=False)
ax.legend(frameon=False, fontsize=8.5, loc="upper left", ncol=2, bbox_to_anchor=(0, -0.18))
fig.suptitle(f"iML1515 entities in the KG: strict K-12 / MG1655 scope vs. general E. coli (NCBITaxon:562) ({c.VERSION_KG})", x=0.01, ha="left", fontsize=11)
ps.finish(fig, "fig10_match_ecoli_unspecific.png")

cl = cls.reindex(["metabolic", "transport", "exchange_demand", "artificial"]).dropna()
fig, ax = plt.subplots(figsize=(8, 3.4))
ps.stacked_h(ax, cl.index.tolist(), cl[STATUS].values, STATUS, totals=cl.total.tolist())
fig.suptitle(f"Reaction type vs. match to {LABEL} KG reactions / enzymes ({c.VERSION_KG})", x=0.01, ha="left", fontsize=12)
ps.finish(fig, "fig2_reaction_class_match.png")

# fig4: which query route mapped how many reactions (a reaction can be supported by several routes)
ROUTE_NICE = {"R1": "R1  enzyme (EC) <- protein", "R2": "R2  ortholog (KO) <- protein", "E_taxon": "E_taxon  model EC has taxon protein",
              "R3": "R3  module -> pathway", "R3b": "R3b  direct pathway"}
STRONG = {"R1", "R2", "E_taxon"}
mh = mr[mr.status == "matched_taxon"]
rs = mh.query_routes.map(split)
cnt = {k: int(rs.map(lambda l: k in l).sum()) for k in ROUTE_NICE}
only = {k: int(rs.map(lambda l: l == [k]).sum()) for k in ROUTE_NICE}
G_LAB = ["enzyme / ortholog routes (R1, R2, E_taxon)", "enzyme/ortholog + pathway routes", "pathway routes only (R3, R3b)"]
grp = rs.map(lambda l: G_LAB[0] if set(l) & STRONG and not set(l) - STRONG else (G_LAB[1] if set(l) & STRONG else G_LAB[2])).value_counts()
pd.DataFrame({"route": list(cnt), "reactions_supported": list(cnt.values()), "reactions_only_this_route": list(only.values())}).to_csv(R / "match_by_route.csv", index=False)
print("\nmatched reactions by route:", cnt, "| only this route:", only, "|", grp.to_dict())
fig, (a, b) = plt.subplots(1, 2, figsize=(12, 3.6), gridspec_kw={"width_ratios": [1.5, 1]})
ks = sorted(cnt, key=cnt.get)
a.barh(range(len(ks)), [cnt[k] for k in ks], color=["#2a78d6" if k in STRONG else "#7a5cc4" for k in ks], height=0.62)
a.barh(range(len(ks)), [only[k] for k in ks], color="#eb6834", height=0.25, label="only this route")
for i, k in enumerate(ks):
    a.text(cnt[k], i, f" {cnt[k]:,}", va="center", fontsize=9, color=ps.INK)
a.set_yticks(range(len(ks))); a.set_yticklabels([ROUTE_NICE[k] for k in ks])
a.set_xlabel("matched reactions supported by the route (a reaction can have several)")
a.set_title(f"A  reactions per route (n matched = {len(mh):,})", loc="left", fontsize=10.5)
a.legend(frameon=False, fontsize=8.5, loc="upper left", bbox_to_anchor=(0, -0.2))
g = grp.reindex(G_LAB).fillna(0)
b.barh(range(3), g.values, color=["#2a78d6", "#1baf7a", "#7a5cc4"], height=0.62)
for i, v in enumerate(g.values):
    b.text(v, i, f" {int(v):,}", va="center", fontsize=9, color=ps.INK)
b.set_yticks(range(3)); b.set_yticklabels(["enzyme / ortholog\nonly", "both kinds", "pathway\nonly"])
b.set_xlabel("matched reactions"); b.set_title("B  kind of evidence", loc="left", fontsize=10.5)
for ax in (a, b):
    ax.spines[["top", "right", "left"]].set_visible(False); ax.tick_params(axis="y", length=0)
fig.suptitle(f"iML1515 reactions matched to {LABEL}: which KG route mapped them", x=0.01, ha="left", fontsize=12)
ps.finish(fig, "fig4_match_by_route.png")
