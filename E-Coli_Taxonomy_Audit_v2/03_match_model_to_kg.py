"""Match iML1515 genes and reactions to the components of the KG that belong to the target taxon (E. coli K-12 MG1655:
strain + K-12 node, see common.py), then show what does NOT match and which reaction types those are.

Match levels (same wording for both entity types):
  matched_taxon      the entity maps to a KG node that has ANY query route to the taxon (strict scope: strain + K-12)
  mapped_not_taxon   the entity maps to a KG node, but the KG has no taxon route (R1/R2/R3/R3b/EC/G1/G2/G3) for it
  unmappable         no identifier of the entity exists in the KG
Routes counted (all of them; reaction route booleans are the union over every KG node the model ids point to):
  direct   (protein of the taxon)  R1 enzyme<-protein, R2 KO<-protein, E_taxon (model EC has a taxon protein), R6 ModelGene(other BiGG model)->Protein of the taxon
  indirect (non-protein link)      R3 module->pathway, R3b direct pathway, R3c KO->pathway, R5 membership in the other five BiGG models of 511145, R7/E_data_taxon BRENDA EnzymeData observed in the taxon
  NOT counted (circular, the audited model itself): R5_iML1515, R6_iML1515 -> own columns / R5_iML1515_only
  genes G1 (UniProt Protein in the taxon), G2 (Gene ENCODES such a Protein), G4 (ModelGene of another BiGG model encodes a taxon Protein) direct;
  G3 (Transcript of the taxon with the model's locus tag), G5 (gene in another BiGG model of 511145) indirect. Column `species_only` marks entities not matched in the strict scope but matched when
the species node (E. coli, 562) is added (wider scope); they are NOT counted as matched.
Identifiers used for the match (all exact; an id counts when ANY KG node carrying it has ANY taxon route):
  reactions    KEGG R id, EC, BiGG reaction id, MetaNetX reaction id   (BiGG / MetaNetX are ARRAYS in the KG: one model id can hit several
               nodes, KEGG:R.. and/or BIGG.R:..; see KG_xref_reactions.csv; BIGG.R nodes have no taxon route of their own)
  `status_kegg_ec` = old KEGG(+EC)-only status; `status_old` = first audit (all ids, routes R1,R2,R3,R3b,E_taxon); `status_noR5` = final routes without R5;
  `status_with_iML1515` = final + circular iML1515 membership/genes (the "with" count); `status` = final counted.
Rescue attempts (weaker evidence) are in 04.
"""
from pathlib import Path
import numpy as np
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
LT = lambda col: dict(zip(lt.id, lt[col].astype(bool)))
g3, g4, g4s, g4i, g5 = LT("G3_transcript_locus"), LT("G4_modelgene_protein"), LT("G4_modelgene_protein_species"), LT("G4_iML1515"), LT("G5_model_membership")
accs = sorted({u.split(":")[1] for s in mg.uniprot for u in split(s)})
prot_in_kg = set()
for i in range(0, len(accs), 500):
    prot_in_kg |= {"UniProtKB:" + row["uniprot"] for row in c.cypher(q.GENES["P_by_uniprot"], ids=accs[i:i + 500])}
anyin = lambda s, d: any(d.get(x, False) for x in split(s))
mg["in_kg_gene"] = mg.kg_gene.map(lambda s: any(x in g2 for x in split(s)))
mg["uniprot_in_kg"] = mg.uniprot.map(lambda s: any(x in prot_in_kg for x in split(s)))
mg["G1_taxon_protein"] = mg.uniprot.map(lambda s: anyin(s, g1))
mg["G2_taxon_gene"] = mg.kg_gene.map(lambda s: anyin(s, g2))
mg["G3_transcript"] = mg.locus.map(lambda s: anyin(s, g3))
mg["G4_modelgene_protein"] = mg.locus.map(lambda s: anyin(s, g4))
mg["G5_model_membership"] = mg.locus.map(lambda s: anyin(s, g5))
mg["G4_iML1515"] = mg.locus.map(lambda s: anyin(s, g4i))                   # circular, not counted
mg["species_hit"] = mg.kg_gene.map(lambda s: anyin(s, g2s)) | mg.uniprot.map(lambda s: anyin(s, g1s)) | mg.locus.map(lambda s: anyin(s, g4s))
mapped = mg.in_kg_gene | mg.uniprot_in_kg | mg.G4_iML1515
G_OLD, G_NEW = ["G1_taxon_protein", "G2_taxon_gene", "G3_transcript"], ["G4_modelgene_protein", "G5_model_membership"]
G_DIRECT = {"G1_taxon_protein", "G2_taxon_gene", "G4_modelgene_protein"}
def gstatus(cols, extra=None):
    s = pd.Series("unmappable", index=mg.index)
    s[mapped | mg[cols].any(axis=1)] = "mapped_not_taxon"
    s[mg[cols].any(axis=1) | (mg[extra] if extra else False)] = "matched_taxon"
    return s
mg["status_old"] = gstatus(G_OLD)
mg["status_with_iML1515"] = gstatus(G_OLD + G_NEW, "G4_iML1515")
mg["status"] = gstatus(G_OLD + G_NEW)
mg["query_routes"] = mg.apply(lambda r: ";".join(x.split("_")[0] for x in G_OLD + G_NEW if r[x]), axis=1)
mg["direct_indirect"] = mg.apply(lambda r: "none" if r.status != "matched_taxon" else ("direct" if any(r[x] for x in G_DIRECT) else "indirect_only"), axis=1)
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
ed_rows = c.cypher(q.REACTIONS["E_data_taxon"], taxa=c.TAXA, taxa_sp=c.TAXA_SPECIES)
ed_taxon = {x["id"] for x in ed_rows if x["n_support"] > 0}
ed_species = {x["id"] for x in ed_rows}
NODE = {"R1": "R1_enzyme_protein", "R2": "R2_ko_protein", "R3": "R3_module_pathway", "R3b": "R3b_pathway_direct", "R3c": "R3c_ko_pathway",
        "R5": "R5_model_membership", "R6": "R6_modelgene_protein", "R7": "R7_enzymedata", "R5_iML1515": "R5_iML1515", "R6_iML1515": "R6_iML1515"}
nd = {k: dict(zip(kr.id, kr[v].astype(bool))) for k, v in NODE.items()}
nds = {k: dict(zip(kr.id, kr[v + "_species"].astype(bool))) for k, v in NODE.items()}
mr["kegg_in_kg"] = mr.kegg_reaction.map(lambda s: any(x in kr_idx.index for x in split(s)))
mr["kegg_taxon"] = mr.kegg_reaction.map(lambda s: any(bool(kr_idx.any_taxon.get(x, False)) for x in split(s)))
mr["kegg_species"] = mr.kegg_reaction.map(lambda s: any(bool(kr_idx.any_taxon_species.get(x, False)) for x in split(s)))
mr["ec_in_kg"] = mr.ec.map(lambda s: any(x in ec_in_kg for x in split(s)))
mr["ec_taxon"] = mr.ec.map(lambda s: any(x in ec_taxon or x in ed_taxon for x in split(s)))
mr["ec_species"] = mr.ec.map(lambda s: any(x in ec_species or x in ed_species for x in split(s)))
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
# ---- route booleans: union over every KG node the model ids reach (KEGG id, BiGG nodes, MetaNetX nodes); EC routes from the model's EC ----
mr["_nodes"] = mr.apply(lambda r: sorted(set(split(r.kegg_reaction)) | set(split(r.bigg_nodes)) | set(split(r.mnx_nodes))), axis=1)
for k in NODE:
    mr[k] = mr._nodes.map(lambda l, k=k: any(nd[k].get(n, False) for n in l))
    mr[k + "_species"] = mr._nodes.map(lambda l, k=k: any(nds[k].get(n, False) for n in l))
mr["E_taxon"] = mr.ec.map(lambda s: any(x in ec_taxon for x in split(s)))
mr["E_data_taxon"] = mr.ec.map(lambda s: any(x in ed_taxon for x in split(s)))
ROUTE_LIST = ["R1", "R2", "E_taxon", "R6", "R3", "R3b", "R3c", "R5", "R7", "E_data_taxon"]      # counted routes (direct first)
DIRECT = ["R1", "R2", "E_taxon", "R6"]; INDIRECT = ["R3", "R3b", "R3c", "R5", "R7", "E_data_taxon"]
OLD = ["R1", "R2", "R3", "R3b", "E_taxon"]                                                    # the four query routes + EC of the first audit
SELF = ["R5_iML1515", "R6_iML1515"]
anyr = lambda cols: mr[cols].any(axis=1)
mapped_r = mr.kegg_in_kg | mr.ec_in_kg | mr.bigg_in_kg | mr.mnx_in_kg
def rstatus(matched):
    s = pd.Series("unmappable", index=mr.index)
    s[mapped_r | matched] = "mapped_not_taxon"
    s[matched] = "matched_taxon"
    return s
# old status columns (stricter, to show the gain of each route)
old_kegg_ec = pd.Series("unmappable", index=mr.index)
old_kegg_ec[mr.kegg_in_kg | mr.ec_in_kg] = "mapped_not_taxon"
kegg_old = mr.kegg_reaction.map(lambda s: any(bool(kr_idx.any_taxon_old.get(x, False)) for x in split(s)))
old_kegg_ec[kegg_old | mr.E_taxon] = "matched_taxon"
mr["status_kegg_ec"] = old_kegg_ec
mr["status_old"] = rstatus(anyr(OLD))
mr["status_noR5"] = rstatus(anyr([x for x in ROUTE_LIST if x != "R5"]))
mr["status_with_iML1515"] = rstatus(anyr(ROUTE_LIST + SELF))
mr["status"] = rstatus(anyr(ROUTE_LIST))
mr["R_counted"] = anyr(ROUTE_LIST)
mr["R5_iML1515_only"] = mr.R5_iML1515 & ~mr.R_counted                    # would be matched only by the circular iML1515 membership
mr["R6_iML1515_only"] = mr.R6_iML1515 & ~mr.R_counted
mr["self_only"] = (mr.R5_iML1515 | mr.R6_iML1515) & ~mr.R_counted
mr["species_only"] = (mr.status != "matched_taxon") & (mr.kegg_species | mr.ec_species | mr.bigg_species | mr.mnx_species)
ROUTES = (("KEGG", "kegg_taxon"), ("EC", "ec_taxon"), ("BiGG", "bigg_taxon"), ("MetaNetX", "mnx_taxon"))
mr["route"] = mr.apply(lambda r: "+".join(n for n, f in ROUTES if r[f]), axis=1)
mr["query_routes"] = mr.apply(lambda r: ";".join(x for x in ROUTE_LIST if r[x]), axis=1)
mr["direct_indirect"] = mr.apply(lambda r: "none" if r.status != "matched_taxon" else ("direct" if any(r[x] for x in DIRECT) else "indirect_only"), axis=1)
# the *_copyN reactions (isozyme duplicates of a BiGG reaction, id suffix _copy1 / _copy2): the BiGG id the KG knows is the base id
mr["copyN_base"] = mr.id.str.replace(r"_copy\d+$", "", regex=True).where(mr.id.str.contains(r"_copy\d+$"), "")
selfm = {x["id"] for x in c.cypher(q.REACTIONS["M_self_members"], self_model=c.SELF_MODEL)}
mr["self_member_nodes"] = mr._nodes.map(lambda l: any(n in selfm for n in l))
mr = mr.drop(columns=["_nodes"])
mr.to_csv(R / "match_reactions.csv", index=False)

# ---------------- summary + asserts ----------------
summ = []
for ent, d in (("genes", mg), ("reactions", mr)):
    vc = d.status.value_counts()
    summ.append(dict(entity=ent, total=len(d), **{s: int(vc.get(s, 0)) for s in STATUS},
                     species_only=int(d.species_only.sum()),
                     pct_matched_taxon=round(100 * vc.get("matched_taxon", 0) / len(d), 1)))
summ = pd.DataFrame(summ)
for _, r_ in summ.iterrows():
    assert r_.matched_taxon + r_.mapped_not_taxon + r_.unmappable == r_.total, r_.entity
assert len(mr) == 2712 and len(mg) == 1516
summ.to_csv(R / "match_summary.csv", index=False)
print(summ.to_string(index=False))
# validation against the first audit (reference results, same KG): status_old must reproduce them
ref = Path(__file__).resolve().parent.parent / "E-Coli_Taxonomy_Audit" / "KG_port8044" / "results" / "match_reactions.csv"
if ref.exists():
    rf = pd.read_csv(ref).set_index("id").status
    chk = (mr.set_index("id").status_old == rf.reindex(mr.id).values).all()
    print("status_old reproduces the first audit's status for every reaction:", bool(chk), "| matched", int((mr.status_old == "matched_taxon").sum()), "vs", int((rf == "matched_taxon").sum()))
    assert chk
# gain ladder: cumulative routes (reactions); each row = matched reactions when this route is added
ladder, cols = [], list(OLD)
base = mr.status_kegg_ec == "matched_taxon"
ladder.append(dict(step="KEGG+EC ids only (old routes)", matched_taxon=int(base.sum()), mapped=int((mr.status_kegg_ec != "unmappable").sum())))
ladder.append(dict(step="+ BiGG + MetaNetX ids (first audit; R1,R2,R3,R3b,E_taxon)", matched_taxon=int(anyr(OLD).sum()), mapped=int((mr.status_old != "unmappable").sum())))
for name in ["R3c", "E_data_taxon", "R7", "R6", "R5"]:
    cols.append(name)
    ladder.append(dict(step=f"+ {name}", matched_taxon=int(anyr(cols).sum()), mapped=int(rstatus(anyr(cols)).ne("unmappable").sum())))
assert ladder[-1]["matched_taxon"] == int((mr.status == "matched_taxon").sum())
ladder.append(dict(step="+ circular iML1515 (R5_iML1515, R6_iML1515): NOT counted", matched_taxon=int((mr.status_with_iML1515 == "matched_taxon").sum()),
                   mapped=int((mr.status_with_iML1515 != "unmappable").sum())))
gain = pd.DataFrame(ladder)
gain.insert(0, "entity", "reactions")
gain["gain_vs_previous"] = gain.matched_taxon.diff().fillna(0).astype(int)
gl = [dict(entity="genes", step="first audit (G1,G2,G3)", matched_taxon=int((mg.status_old == "matched_taxon").sum()), mapped=int((mg.status_old != "unmappable").sum())),
      dict(entity="genes", step="+ G4 + G5 (counted)", matched_taxon=int((mg.status == "matched_taxon").sum()), mapped=int((mg.status != "unmappable").sum())),
      dict(entity="genes", step="+ circular iML1515 G4_iML1515: NOT counted", matched_taxon=int((mg.status_with_iML1515 == "matched_taxon").sum()), mapped=int((mg.status_with_iML1515 != "unmappable").sum()))]
gain = pd.concat([gain, pd.DataFrame(gl)], ignore_index=True)
gain["gain_vs_previous"] = gain.groupby("entity").matched_taxon.diff().fillna(0).astype(int)
gain.to_csv(R / "match_id_gain.csv", index=False)
print("\nmatch gain ladder:\n", gain.to_string(index=False))
print("reactions by id-route:", mr[mr.status == "matched_taxon"].route.value_counts().to_dict(), "| gene-supported among unmatched:",
      int(mr[mr.status != "matched_taxon"].gene_taxon.sum()))
print("genes by kind:", mg.direct_indirect.value_counts().to_dict())
cp = mr[mr.copyN_base != ""]
print("\n_copyN reactions:", len(cp), "| matched", int((cp.status == "matched_taxon").sum()), "| unmatched", int((cp.status != "matched_taxon").sum()),
      "| KG iML1515 member:", int(cp.self_member_nodes.sum()))

# ---------------- what does not match: reaction type ----------------
# (iML1515 has no subsystem labels, so there is no per-subsystem table / figure here)
cls = pd.crosstab(mr.reaction_class, mr.status).reindex(columns=STATUS, fill_value=0)
cls["total"] = cls.sum(axis=1)
assert cls.total.sum() == len(mr) and (cls.total == mr.reaction_class.value_counts().reindex(cls.index)).all()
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

# fig4: which route mapped how many reactions (a reaction can be supported by several routes); direct vs indirect, only-this-route, circular iML1515 not counted
NICE_R = {"R1": "R1  enzyme (EC) <- protein", "R2": "R2  ortholog (KO) <- protein", "E_taxon": "E_taxon  model EC has taxon protein",
          "R6": "R6  ModelGene -> protein of taxon", "R3": "R3  module -> pathway", "R3b": "R3b  reaction -> pathway",
          "R3c": "R3c  KO -> pathway", "R5": "R5  member of other 511145 BiGG model", "R7": "R7  BRENDA EnzymeData in taxon",
          "E_data_taxon": "E_data_taxon  model EC has EnzymeData in taxon", "R5_iML1515": "R5_iML1515  member of iML1515 (circular, not counted)",
          "R6_iML1515": "R6_iML1515  iML1515 gene -> protein (circular, not counted)"}
mh = mr[mr.status == "matched_taxon"]
rows = []
for k in ROUTE_LIST + SELF:
    counted = k in ROUTE_LIST
    sup = int((mh[k] if counted else mr[k]).sum())
    others = [x for x in ROUTE_LIST if x != k]
    only = int((mh[k] & ~mh[others].any(axis=1)).sum()) if counted else int((mr[k] & ~mr[ROUTE_LIST + [x for x in SELF if x != k]].any(axis=1)).sum())
    rows.append(dict(route=k, kind=("direct" if k in DIRECT else "indirect") if counted else "circular_not_counted", counted=counted,
                     reactions_supported=sup, reactions_only_this_route=only))
byr = pd.DataFrame(rows)
byr["pct_of_matched"] = (100 * byr.reactions_supported / len(mh)).round(1).where(byr.counted)   # circular rows: NaN (they are counted over all reactions)
byr.to_csv(R / "match_by_route.csv", index=False)
kinds = mh.direct_indirect.value_counts()
print("\nmatched reactions by route:\n", byr.to_string(index=False), "\nkind:", kinds.to_dict())
assert kinds.sum() == len(mh)
# ---- genes per route (same logic: G1-G5 counted, G4_iML1515 circular, not counted) ----
GN = {"G1_taxon_protein": "G1  gene -> protein of taxon (UniProt)", "G2_taxon_gene": "G2  gene node in taxon", "G3_transcript": "G3  locus transcript of taxon",
      "G4_modelgene_protein": "G4  ModelGene -> protein of taxon", "G5_model_membership": "G5  member of other 511145 BiGG model",
      "G4_iML1515": "G4_iML1515  iML1515 ModelGene (circular, not counted)"}
gh = mg[mg.status == "matched_taxon"]
grows = []
for k in G_OLD + G_NEW + ["G4_iML1515"]:
    counted = k != "G4_iML1515"
    oth = [x for x in G_OLD + G_NEW if x != k]
    sup = int((gh[k] if counted else mg[k]).sum())
    only = int((gh[k] & ~gh[oth].any(axis=1)).sum()) if counted else int((mg[k] & ~mg[G_OLD + G_NEW].any(axis=1)).sum())
    grows.append(dict(route=k, kind=("direct" if k in G_DIRECT else "indirect") if counted else "circular_not_counted", counted=counted,
                      genes_supported=sup, genes_only_this_route=only))
byg = pd.DataFrame(grows)
byg["pct_of_matched"] = (100 * byg.genes_supported / len(gh)).round(1).where(byg.counted)
byg.to_csv(R / "match_by_route_genes.csv", index=False)
gkinds = gh.direct_indirect.value_counts()
print("\nmatched genes by route:\n", byg.to_string(index=False), "\nkind:", gkinds.to_dict())
assert gkinds.sum() == len(gh)

KC = {"direct": "#2a78d6", "indirect": "#7a5cc4", "circular_not_counted": "#c9c8c2"}
OR = "#eb6834"
from matplotlib.patches import Patch
fig = plt.figure(figsize=(15, 8))
gs = fig.add_gridspec(2, 2, width_ratios=[1.35, 1], height_ratios=[1.35, 1], hspace=0.55, wspace=1.05)
a = fig.add_subplot(gs[:, 0]); g_ax = fig.add_subplot(gs[0, 1]); b = fig.add_subplot(gs[1, 1])
texts = []
def route_panel(ax, df, col_sup, col_only, labels, title, n):
    d = df.sort_values(["counted", col_sup]).reset_index(drop=True)
    ax.barh(range(len(d)), d[col_sup], color=[KC[k] for k in d.kind], height=0.66)
    ax.barh(range(len(d)), d[col_only], color=OR, height=0.28)
    for i, r_ in d.iterrows():
        texts.append(ax.text(r_[col_sup], i, f" {int(r_[col_sup]):,} (only: {int(r_[col_only]):,})", va="center", fontsize=8.5, color=ps.INK))
    ax.set_yticks(range(len(d))); ax.set_yticklabels([labels[k] for k in d.route], fontsize=8.5)
    ax.set_xlim(0, d[col_sup].max() * 1.4)
    ax.set_xlabel("supported by the route (an entity can have several)", fontsize=8.5)
    ax.set_title(title, loc="left", fontsize=10)
    return d
da = route_panel(a, byr, "reactions_supported", "reactions_only_this_route", NICE_R, f"A  reactions per route (matched n = {len(mh):,})", len(mh))
dg = route_panel(g_ax, byg, "genes_supported", "genes_only_this_route", GN, f"B  genes per route (matched n = {len(gh):,})", len(gh))
# the plotted bars must equal the tables
for ax, d, cs, co in ((a, da, "reactions_supported", "reactions_only_this_route"), (g_ax, dg, "genes_supported", "genes_only_this_route")):
    w = [p.get_width() for p in ax.patches]
    assert w[:len(d)] == [float(x) for x in d[cs]] and w[len(d):] == [float(x) for x in d[co]]
assert set(da.route) == set(ROUTE_LIST + SELF) and set(dg.route) == set(G_OLD + G_NEW + ["G4_iML1515"])
a.legend(handles=[Patch(color=KC["direct"], label="direct (protein of the taxon)"), Patch(color=KC["indirect"], label="indirect (pathway / membership / other)"),
                  Patch(color=KC["circular_not_counted"], label="circular iML1515 variant, NOT counted (value = all reactions with that route)"),
                  Patch(color=OR, label="only this route (circular rows: would be newly matched)")],
         frameon=False, fontsize=8.5, loc="upper center", bbox_to_anchor=(0.35, -0.08), ncol=1)
lab = pd.DataFrame({"reactions": kinds.reindex(["direct", "indirect_only"]).fillna(0), "genes": gkinds.reindex(["direct", "indirect_only"]).fillna(0)})
y = np.arange(2)
for j, (ent, off) in enumerate((("reactions", -0.17), ("genes", 0.17))):
    b.barh(y + off, lab[ent].values, color=[KC["direct"], KC["indirect"]], height=0.3, alpha=1 if ent == "reactions" else 0.6)
    for i, v in enumerate(lab[ent].values):
        texts.append(b.text(v, i + off, f" {ent}: {int(v):,}", va="center", fontsize=9, color=ps.INK))
b.set_yticks(y); b.set_yticklabels(["direct\n(>=1 protein route)", "indirect only"])
b.set_xlim(0, lab.values.max() * 1.35)
b.set_xlabel("matched entities"); b.set_title("C  label per entity (reactions solid, genes light)", loc="left", fontsize=10)
assert int(lab.reactions.sum()) == len(mh) and int(lab.genes.sum()) == len(gh)
for ax in (a, g_ax, b):
    ax.spines[["top", "right", "left"]].set_visible(False); ax.tick_params(axis="y", length=0)
fig.suptitle(f"iML1515 reactions and genes matched to {LABEL}: which KG route supports them", x=0.01, ha="left", fontsize=12)
fig.tight_layout()
# layout check without viewing: no text outside the canvas, no text/text overlap
fig.canvas.draw()
rend = fig.canvas.get_renderer()
W, H = fig.canvas.get_width_height()
allt = texts + [t for ax in (a, g_ax, b) for t in ax.get_yticklabels() + [ax.title, ax.xaxis.label]]
bbs = [(t.get_text(), t.get_window_extent(rend)) for t in allt if t.get_text()]
for i in range(len(bbs)):
    for j in range(i + 1, len(bbs)):
        assert not bbs[i][1].overlaps(bbs[j][1]), f"text overlap: {bbs[i][0]} / {bbs[j][0]}"
print("fig4 layout check passed (no overlapping text extents; saved with bbox_inches=tight so nothing is clipped); figure not viewed")
ps.finish(fig, "fig4_match_by_route.png")
