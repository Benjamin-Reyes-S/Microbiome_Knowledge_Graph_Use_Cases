"""Run the queries of kg_queries.py and write one table per entity type: KG_human_{reactions,genes}.csv (metabolites are not extracted).
Reactions: one row per KG node. Genes: one row per KG Gene node for the model's gene ids only (the expanded KG has
~8.4M Gene nodes), so this script needs Human_GEM_genes.csv from 02 (organizer.sh runs 02 first).
One boolean column per route plus its n_support count.
New KG identifiers (BiGG, MetaNetX, ChEBI): every node row keeps source_db and the arrays bigg_ids / metanetx_ids (';'-joined).  Because the arrays can hold several ids and an id can sit on several nodes, the exploded one-row-per-
(node, id) table KG_xref_reactions.csv is written as well (03 should match model ids against these)."""
import pandas as pd
import common as c
import kg_queries as q

H = c.HUMAN


def run(section, name, **p):
    rows = c.cypher(section[name], **p)
    print(f"{name:28s} {len(rows):>8} rows", flush=True)
    return rows


def add_routes(df, section, routes, **extra):
    """routes: {column_prefix: query_name}; adds <prefix> (bool) and <prefix>_n (support count)."""
    for col, name in routes.items():
        hit = pd.DataFrame(run(section, name, h=H, **extra))
        if hit.empty:
            hit = pd.DataFrame({"id": [], "n_support": []})
        n = dict(zip(hit.id, hit.n_support)) if "n_support" in hit else {i: 1 for i in hit.id}
        df[col] = df.id.isin(n)
        df[col + "_n"] = df.id.map(n).fillna(0).astype(int)
    return df


def join(x):
    return ";".join(x) if isinstance(x, list) else ""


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
r["n_bigg"], r["n_metanetx"] = r.bigg_ids.map(lambda x: len(x) if isinstance(x, list) else 0), r.metanetx_ids.map(lambda x: len(x) if isinstance(x, list) else 0)
r["bigg_ids"], r["metanetx_ids"] = r.bigg_ids.map(join), r.metanetx_ids.map(join)
r = add_routes(r, q.REACTIONS, {"R1_enzyme_protein": "R1_enzyme_protein", "R2_ko_protein": "R2_ko_protein",
                                "R3_module_pathway": "R3_module_pathway", "R3b_pathway_direct": "R3b_pathway_direct",
                                "R4_ko_hsa_gene": "R4_ko_hsa_gene"})
r["strong_human"] = r.R1_enzyme_protein | r.R2_ko_protein                                                   # enzyme / ortholog routes only
r["human_any"] = r.R1_enzyme_protein | r.R2_ko_protein | r.R3_module_pathway | r.R3b_pathway_direct | r.R4_ko_hsa_gene   # ANY query route (used by 03)
r.to_csv(c.RESULTS / "KG_human_reactions.csv", index=False)
write_xref(q.REACTIONS, ["R_XREF_BIGG", "R_XREF_METANETX"], "KG_xref_reactions.csv")

# ---- genes ---------------------------------------------------------------------------------------------------------
mg = c.RESULTS / "Human_GEM_genes.csv"
if not mg.exists():
    raise SystemExit(f"{mg} missing: run 02_extract_human_gem.py first (organizer.sh does)")
mg = pd.read_csv(mg).fillna("")
split = lambda s: [x for x in s.split(";") if x]
gene_ids = sorted({x for s in mg.kg_gene for x in split(s)})
uniprots = sorted({x for s in mg.uniprot for x in split(s)})
print(f"model ids to look up in the KG: {len(gene_ids)} NCBIGene, {len(uniprots)} UniProt")
g = pd.DataFrame(run(q.GENES, "G_NODES", ids=gene_ids), columns=["id", "symbols", "xrefs"])
g["symbols"], g["xrefs"] = g.symbols.map(join), g.xrefs.map(join)
g = add_routes(g, q.GENES, {"G2_encodes_protein": "G2_encodes_protein", "G3_gene_taxon_edge": "G3_gene_taxon_edge"}, ids=gene_ids)
g["strong_human"] = g.G2_encodes_protein | g.G3_gene_taxon_edge
g.to_csv(c.RESULTS / "KG_human_genes.csv", index=False)

# proteins (UniProt accessions of the model): G1 is the main gene route
p = pd.DataFrame({"id": uniprots})
p = add_routes(p, q.GENES, {"G1_uniprot_protein": "G1_uniprot_protein"}, uniprots=uniprots)
p["strong_human"] = p.G1_uniprot_protein
p.to_csv(c.RESULTS / "KG_human_proteins.csv", index=False)

for name, d in (("reactions", r), ("genes", g), ("proteins", p)):
    cols = [x for x in d.columns if d[x].dtype == bool]
    print(f"\nKG {name}: {len(d)} nodes\n", d[cols].sum().to_string())
