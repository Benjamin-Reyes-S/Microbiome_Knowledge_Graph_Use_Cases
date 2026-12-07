"""Every Cypher query used against the knowledge graph (port 8044), in one place, in two sections: REACTIONS and GENES.
Metabolites are NOT part of this audit any more (no Compound query, no metabolite plot).
Scripts import these strings and run them unchanged (read-only, see common.cypher).

Parameter  $h = 'NCBITaxon:9606' (Homo sapiens).
Pattern of each section:  *_NODES  -> every KG node of the type (+ matching ids/xrefs), one row per node
                          route R*/G*  -> nodes connected to human by that route (id [, n_support])
Routes are never merged in the KG tables (one column per route). For the match in 03 EVERY route counts as human evidence: reactions R1, R2, R3, R3b, R4 or
the model EC with a human protein (E_human); genes G1, G2, G3 (G3 = direct Gene-BELONGS_TO->Taxon edge). 03 reports which route(s) gave each match.
Taxon edges: Protein -BELONGS_TO-> Taxon (main), Gene(NCBIGene/EMBLCDS/LocusTag) -BELONGS_TO-> Taxon (8,694 human NCBIGene nodes), Gene -ENCODES-> Protein.
Transcript has NO human nodes in this KG. MetabolicModel / ModelGene (BIGG.MODEL, BIGG.GENE) are NOT used.

Identifier namespaces of Reaction nodes in the KG (ids are prefixed; the ARRAY properties bigg_ids / metanetx_ids can hold several ids per
node, and one model id can therefore match several KG nodes; the R_XREF_* queries explode the arrays into one row per node x id):
  KEGG:R#####  (equation, bigg_ids[], metanetx_ids[], CATALYZED_BY enzyme/KO, PARTICIPATES_IN pathway)
  BIGG.R:<id>  (name, bigg_ids[], metanetx_ids[]; reactant/product edges only: no enzyme/KO, no pathway, no taxon route)
Genes: model Entrez id -> NCBIGene:<entrez> (xrefs hold GeneID:, KEGG:hsa:<entrez>, eggNOG:); KEGG:hsa:<entrez> nodes carry UniProt/RefSeq xrefs and KO but no edge to a Protein.
"""

# =====================================================================================================================
# SECTION 1: REACTIONS   (Reaction nodes have no taxon edge; human evidence comes via Enzyme / KO / Module-Pathway)
# =====================================================================================================================
REACTIONS = {}

# every Reaction node with its EC and KO annotations (collected lists)
REACTIONS["R_NODES"] = """
MATCH (r:Reaction)
OPTIONAL MATCH (r)-[:CATALYZED_BY]->(e:Enzyme)
WITH r, collect(DISTINCT e.id) AS ecs
OPTIONAL MATCH (r)-[:CATALYZED_BY]->(k:KeggOrthology)
RETURN r.id AS id, split(r.id, ':')[0] AS source_db, r.name AS name, r.equation AS equation,
       r.bigg_ids AS bigg_ids, r.metanetx_ids AS metanetx_ids, ecs, collect(DISTINCT k.id) AS kos
"""

# cross-reference map, one row per (Reaction node x id): the arrays exploded, so one model id can hit several KG nodes
REACTIONS["R_XREF_BIGG"] = """
MATCH (r:Reaction) WHERE r.bigg_ids IS NOT NULL
UNWIND r.bigg_ids AS x
RETURN r.id AS id, 'bigg.reaction' AS namespace, x AS xref
"""
REACTIONS["R_XREF_METANETX"] = """
MATCH (r:Reaction) WHERE r.metanetx_ids IS NOT NULL
UNWIND r.metanetx_ids AS x
RETURN r.id AS id, 'metanetx.reaction' AS namespace, x AS xref
"""

# R1: reaction -> enzyme (EC) <- human protein            [strong]  n = distinct human proteins
REACTIONS["R1_enzyme_protein"] = """
MATCH (r:Reaction)-[:CATALYZED_BY]->(:Enzyme)<-[:HAS_EC]-(p:Protein)-[:BELONGS_TO]->(:Taxon {id:$h})
RETURN r.id AS id, count(DISTINCT p) AS n_support
"""

# R2: reaction -> ortholog group (KO) <- human protein    [strong]
REACTIONS["R2_ko_protein"] = """
MATCH (r:Reaction)-[:CATALYZED_BY]->(:KeggOrthology)<-[:MEMBER_OF]-(p:Protein)-[:BELONGS_TO]->(:Taxon {id:$h})
RETURN r.id AS id, count(DISTINCT p) AS n_support
"""

# R3: reaction <- module -> pathway <- human taxon         [weak, supporting only]
REACTIONS["R3_module_pathway"] = """
MATCH (r:Reaction)<-[:HAS_REACTION]-(:Module)-[:PART_OF]->(pw:Pathway)<-[:HAS_PATHWAY]-(:Taxon {id:$h})
RETURN r.id AS id, count(DISTINCT pw) AS n_support
"""

# R3b: reaction -PARTICIPATES_IN-> pathway <- human taxon  (direct edge, new in this KG)   [weak, supporting only]
REACTIONS["R3b_pathway_direct"] = """
MATCH (r:Reaction)-[:PARTICIPATES_IN]->(pw:Pathway)<-[:HAS_PATHWAY]-(:Taxon {id:$h})
RETURN r.id AS id, count(DISTINCT pw) AS n_support
"""

# R4: reaction -> KO <- KEGG hsa gene (human by id prefix, no taxon edge)   [supporting]
REACTIONS["R4_ko_hsa_gene"] = """
MATCH (r:Reaction)-[:CATALYZED_BY]->(:KeggOrthology)<-[:MEMBER_OF]-(g:Gene)
WHERE g.id STARTS WITH 'KEGG:hsa:'
RETURN r.id AS id, count(DISTINCT g) AS n_support
"""

# --- matching of model reactions (script 03) -------------------------------------------------------------------------
# every Enzyme node with its parent in the EC hierarchy (EC:1.1.1.1 -> EC:1.1.1.-)
REACTIONS["E_NODES"] = """
MATCH (e:Enzyme)
OPTIONAL MATCH (e)-[:CHILD_OF]->(pa:Enzyme)
RETURN e.id AS id, pa.id AS parent
"""

# enzymes (EC) with at least one human protein          n = distinct human proteins
REACTIONS["E_human"] = """
MATCH (e:Enzyme)<-[:HAS_EC]-(p:Protein)-[:BELONGS_TO]->(:Taxon {id:$h})
RETURN e.id AS id, count(DISTINCT p) AS n_support
"""

# --- evidence for other taxa (script 04); batch with $ids ----------------------------------------------------
# EC ids -> taxon groups of the proteins annotated with them, EXCLUDING human (other-taxa evidence)
REACTIONS["E_other_taxa"] = """
UNWIND $ids AS i
MATCH (e:Enzyme {id:i})<-[:HAS_EC]-(p:Protein)-[:BELONGS_TO]->(t:Taxon)
WHERE t.id <> $h
RETURN i AS id, p.taxon_group AS taxon_group, count(DISTINCT p) AS n_proteins, count(DISTINCT t) AS n_taxa
"""

# KEGG reaction ids -> taxon groups of proteins via KO, EXCLUDING human
REACTIONS["R_ko_other_taxa"] = """
UNWIND $ids AS i
MATCH (r:Reaction {id:i})-[:CATALYZED_BY]->(:KeggOrthology)<-[:MEMBER_OF]-(p:Protein)-[:BELONGS_TO]->(t:Taxon)
WHERE t.id <> $h
RETURN i AS id, p.taxon_group AS taxon_group, count(DISTINCT p) AS n_proteins, count(DISTINCT t) AS n_taxa
"""

# =====================================================================================================================
# SECTION 2: GENES   (Human-GEM genes: Ensembl ENSG id, Entrez id, UniProt accession)
# KG Gene nodes are NCBIGene:<entrez>; a Gene has ENCODES -> Protein and (for 8,694 human genes) a direct BELONGS_TO -> Taxon.
# The expanded KG has ~8.4M Gene nodes, so every gene query is restricted to the model's ids ($ids / $uniprots).
# =====================================================================================================================
GENES = {}

# the Gene nodes for the model's Entrez ids ($ids = ['NCBIGene:1', ...]) with symbols and xrefs (incl. KEGG:hsa: / UniProtKB:)
GENES["G_NODES"] = """
MATCH (g:Gene) WHERE g.id IN $ids
RETURN g.id AS id, g.symbols AS symbols, g.xrefs AS xrefs
"""

# G1: model UniProt accession -> Protein node with a taxon edge to human ($uniprots = ['UniProtKB:P04217', ...])   [strong]
GENES["G1_uniprot_protein"] = """
UNWIND $uniprots AS u
MATCH (p:Protein {id:u})-[:BELONGS_TO]->(:Taxon {id:$h})
RETURN u AS id, count(DISTINCT p) AS n_support
"""

# G2: Gene -ENCODES-> Protein -BELONGS_TO-> human                                                                    [strong]
GENES["G2_encodes_protein"] = """
MATCH (g:Gene) WHERE g.id IN $ids
MATCH (g)-[:ENCODES]->(p:Protein)-[:BELONGS_TO]->(:Taxon {id:$h})
RETURN g.id AS id, count(DISTINCT p) AS n_support
"""

# G3: Gene -BELONGS_TO-> human (direct taxon edge on the Gene node)                                                  [strong, direct]
GENES["G3_gene_taxon_edge"] = """
MATCH (g:Gene) WHERE g.id IN $ids
MATCH (g)-[:BELONGS_TO]->(:Taxon {id:$h})
RETURN g.id AS id, count(*) AS n_support
"""

# Proteins by UniProt accession, human or not (used to map model uniprot ids); batch with $ids
GENES["P_by_uniprot"] = """
UNWIND $ids AS u
MATCH (p:Protein {id:'UniProtKB:'+u})
OPTIONAL MATCH (p)-[:BELONGS_TO]->(t:Taxon)
RETURN u AS uniprot, p.id AS id, collect(DISTINCT t.id) AS taxa
"""
