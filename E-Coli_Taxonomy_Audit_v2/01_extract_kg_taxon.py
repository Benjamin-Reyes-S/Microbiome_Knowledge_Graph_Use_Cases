"""Run the queries of kg_queries.py and write the KG tables for the model's target taxon (E. coli K-12 MG1655, scope in common.py):
KG_taxon_{reactions,genes,proteins,locus_transcripts}.csv and KG_xref_reactions.csv.
Reactions: one row per KG node. Genes: KG Gene nodes for the model's Entrez ids only, plus KG Protein nodes for the
model's UniProt accessions (the expanded KG has ~8.4M Gene nodes), so this script needs Model_genes.csv from 02 (organizer.sh runs 02 first).
One boolean column per route (strict scope: strain + K-12) plus <route>_n (support count) and <route>_species (wider scope: + species).
Reaction identifiers (KEGG, BiGG, MetaNetX): every reaction row keeps source_db and the arrays bigg_ids / metanetx_ids (';'-joined).
Because the arrays can hold several ids and an id can sit on several nodes, the exploded one-row-per-(node, id) table
KG_xref_reactions.csv is written as well (03 matches model ids against it)."""
import pandas as pd
import common as c
import kg_queries as q

P = dict(taxa=c.TAXA, taxa_sp=c.TAXA_SPECIES, self_model=c.SELF_MODEL, taxon=c.TAXON)


def run(section, name, **p):
    rows = c.cypher(section[name], **P, **p)
    print(f"{name:28s} {len(rows):>8} rows", flush=True)
    return rows


def add_routes(df, section, routes, key="id", **extra):
    """routes: {column: query_name}; adds <col> (bool, strict scope), <col>_n (strict support count), <col>_species (bool, wider scope)."""
    for col, name in routes.items():
        hit = pd.DataFrame(run(section, name, **extra), columns=["id", "n_support", "n_support_species"])
        n, ns = dict(zip(hit.id, hit.n_support)), dict(zip(hit.id, hit.n_support_species))
        df[col] = df[key].map(n).fillna(0).astype(int) > 0
        df[col + "_n"] = df[key].map(n).fillna(0).astype(int)
        df[col + "_species"] = df[key].map(ns).fillna(0).astype(int) > 0
    return df


def join(x):
    return ";".join(x) if isinstance(x, list) else ""


def n_of(x):
    return len(x) if isinstance(x, list) else 0


def write_xref(section, names, fname):
    """Exploded cross-reference table (id, namespace, xref) + n_nodes_with_xref = how many KG nodes carry the same xref (1:n mapping)."""
    x = pd.concat([pd.DataFrame(run(section, n), columns=["id", "namespace", "xref"]) for n in names], ignore_index=True)
    x["n_nodes_with_xref"] = x.groupby(["namespace", "xref"]).id.transform("nunique")
    x.to_csv(c.RESULTS / fname, index=False)
    print(f"{fname}: {len(x)} rows;", x.groupby("namespace").agg(nodes=("id", "nunique"), xrefs=("xref", "nunique"),
          xrefs_on_several_nodes=("n_nodes_with_xref", lambda v: int((v > 1).sum()))).to_dict("index"), flush=True)


# ---- reactions -----------------------------------------------------------------------------------------------------
r = pd.DataFrame(run(q.REACTIONS, "R_NODES"))
r["n_ec"], r["n_ko"] = r.ecs.map(len), r.kos.map(len)
r["ecs"], r["kos"] = r.ecs.map(join), r.kos.map(join)
r["n_bigg"], r["n_metanetx"] = r.bigg_ids.map(n_of), r.metanetx_ids.map(n_of)
r["bigg_ids"], r["metanetx_ids"] = r.bigg_ids.map(join), r.metanetx_ids.map(join)
r = add_routes(r, q.REACTIONS, {"R1_enzyme_protein": "R1_enzyme_protein", "R2_ko_protein": "R2_ko_protein",
                                "R3_module_pathway": "R3_module_pathway", "R3b_pathway_direct": "R3b_pathway_direct", "R3c_ko_pathway": "R3c_ko_pathway", "R7_enzymedata": "R7_enzymedata",
                                "R5_model_membership": "R5_model_membership", "R5_iML1515": "R5_iML1515",
                                "R6_modelgene_protein": "R6_modelgene_protein", "R6_iML1515": "R6_iML1515"})
r["strong_taxon"] = r.R1_enzyme_protein | r.R2_ko_protein
r["strong_taxon_species"] = r.R1_enzyme_protein_species | r.R2_ko_protein_species
# any_taxon_old = the four routes of the first audit (R1, R2, R3, R3b); any_taxon = + the counted v2 routes R3c, R7, R5 (models other than iML1515) and R6.
# R5_iML1515 / R6_iML1515 (the audited model itself) are circular and NOT part of any_taxon.
r["any_taxon_old"] = r.R1_enzyme_protein | r.R2_ko_protein | r.R3_module_pathway | r.R3b_pathway_direct
r["any_taxon_old_species"] = r.R1_enzyme_protein_species | r.R2_ko_protein_species | r.R3_module_pathway_species | r.R3b_pathway_direct_species
r["any_taxon"] = r.any_taxon_old | r.R3c_ko_pathway | r.R7_enzymedata | r.R5_model_membership | r.R6_modelgene_protein
r["any_taxon_species"] = r.any_taxon_old_species | r.R3c_ko_pathway_species | r.R7_enzymedata_species | r.R5_model_membership_species | r.R6_modelgene_protein_species
r.to_csv(c.RESULTS / "KG_taxon_reactions.csv", index=False)
write_xref(q.REACTIONS, ["R_XREF_BIGG", "R_XREF_METANETX"], "KG_xref_reactions.csv")

# ---- genes ---------------------------------------------------------------------------------------------------------
mg = c.RESULTS / "Model_genes.csv"
if not mg.exists():
    raise SystemExit(f"{mg} missing: run 02_extract_model.py first (organizer.sh does)")
mg = pd.read_csv(mg).fillna("")
split = lambda s: [x for x in s.split(";") if x]
gene_ids = sorted({x for s in mg.kg_gene for x in split(s)})
uniprots = sorted({x for s in mg.uniprot for x in split(s)})
locus = sorted({x for s in mg.locus for x in split(s)})
print(f"model ids to look up: {len(gene_ids)} NCBIGene, {len(uniprots)} UniProt, {len(locus)} locus tags")

g = pd.DataFrame(run(q.GENES, "G_NODES", gene_ids=gene_ids), columns=["id", "symbols", "xrefs"])
g["symbols"], g["xrefs"] = g.symbols.map(join), g.xrefs.map(join)
g = add_routes(g, q.GENES, {"G2_encodes_protein": "G2_encodes_protein"}, gene_ids=gene_ids)
g.to_csv(c.RESULTS / "KG_taxon_genes.csv", index=False)
SELF = c.SELF_MODEL

# proteins (UniProt accessions of the model): G1 is the main gene route, G3 (transcript by locus tag) is supporting
p = pd.DataFrame({"id": uniprots})
p = add_routes(p, q.GENES, {"G1_uniprot_protein": "G1_uniprot_protein"}, uniprots=uniprots)
p.to_csv(c.RESULTS / "KG_taxon_proteins.csv", index=False)
lt = pd.DataFrame({"id": locus})
lt = add_routes(lt, q.GENES, {"G3_transcript_locus": "G3_transcript_locus", "G4_modelgene_protein": "G4_modelgene_protein", "G4_iML1515": "G4_iML1515"}, locus=locus)
# G5: gene membership in a BiGG model of the strain other than iML1515 (taxon = the strain node 511145, the node the models belong to)
lt = add_routes(lt, q.GENES, {"G5_model_membership": "G5_model_membership"}, locus=locus)
lt.to_csv(c.RESULTS / "KG_taxon_locus_transcripts.csv", index=False)

import json as _j
(c.RESULTS / "KG_models_of_taxon.json").write_text(_j.dumps(c.cypher("MATCH (m:MetabolicModel)-[:BELONGS_TO]->(t:Taxon) WHERE t.id IN $t RETURN t.id AS taxon, m.id AS model, m.reaction_count AS n_reactions, m.gene_count AS n_genes ORDER BY model", t=c.TAXA_SPECIES), indent=1))
for name, d in (("reactions", r), ("genes", g), ("proteins", p), ("locus transcripts", lt)):
    cols = [x for x in d.columns if d[x].dtype == bool]
    print(f"\nKG {name}: {len(d)} rows\n", d[cols].sum().to_string())
