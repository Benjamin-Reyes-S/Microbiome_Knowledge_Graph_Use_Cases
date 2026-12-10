"""Every Cypher query used against the knowledge graph, in one place, in two sections: REACTIONS and GENES.
Scripts import these strings and run them unchanged (read-only, see common.cypher).

Taxon scope (defined in common.py): $taxa = strain + K-12 (STRICT: 511145, 83333), $taxa_sp = + species (562, WIDER).
Every route returns n_support (strict scope) and n_support_species (wider scope); the strict count drives the match.
Target model: E. coli K-12 MG1655 (iML1515).
Pattern of each section:  *_NODES  -> every KG node of the type (+ matching ids/xrefs), one row per node
                          route R*/G*  -> nodes connected to the target taxon by that route (id [, n_support])
Routes are never merged; strong = R1, R2, G1, G2.
Taxon edge: Protein -BELONGS_TO-> Taxon.  v2: MetabolicModel / ModelGene (BIGG.MODEL, BIGG.GENE) ARE used (routes R5, R6, G4, G5);
the model under audit (iML1515, $self_model) is always reported in its own *_iML1515 column and never counted (circular evidence).

Identifier namespaces of Reaction nodes in the KG (ids are prefixed; the ARRAY properties bigg_ids / metanetx_ids can hold several ids per
node, and one model id can therefore match several KG nodes; the R_XREF_* queries explode the arrays into one row per node x id):
  KEGG:R#####  (equation, bigg_ids[], metanetx_ids[], CATALYZED_BY enzyme/KO, PARTICIPATES_IN pathway)
  BIGG.R:<id>  (name, bigg_ids[], metanetx_ids[]; reactant/product edges only: no enzyme/KO, no pathway, no taxon route)
"""

# =====================================================================================================================
# SECTION 1: REACTIONS   (Reaction nodes have no taxon edge; taxon evidence comes via Enzyme / KO / Module-Pathway)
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

# R1: reaction -> enzyme (EC) <- protein of the taxon          [strong]  n = distinct proteins
REACTIONS["R1_enzyme_protein"] = """
MATCH (r:Reaction)-[:CATALYZED_BY]->(:Enzyme)<-[:HAS_EC]-(p:Protein)-[:BELONGS_TO]->(t:Taxon) WHERE t.id IN $taxa_sp
RETURN r.id AS id, count(DISTINCT CASE WHEN t.id IN $taxa THEN p END) AS n_support, count(DISTINCT p) AS n_support_species
"""

# R2: reaction -> ortholog group (KO) <- protein of the taxon    [strong]
REACTIONS["R2_ko_protein"] = """
MATCH (r:Reaction)-[:CATALYZED_BY]->(:KeggOrthology)<-[:MEMBER_OF]-(p:Protein)-[:BELONGS_TO]->(t:Taxon) WHERE t.id IN $taxa_sp
RETURN r.id AS id, count(DISTINCT CASE WHEN t.id IN $taxa THEN p END) AS n_support, count(DISTINCT p) AS n_support_species
"""

# R3: reaction <- module -> pathway <- taxon         [weak, supporting only]
REACTIONS["R3_module_pathway"] = """
MATCH (r:Reaction)<-[:HAS_REACTION]-(:Module)-[:PART_OF]->(pw:Pathway)<-[:HAS_PATHWAY]-(t:Taxon) WHERE t.id IN $taxa_sp
RETURN r.id AS id, count(DISTINCT CASE WHEN t.id IN $taxa THEN pw END) AS n_support, count(DISTINCT pw) AS n_support_species
"""
# R3b: reaction -PARTICIPATES_IN-> pathway <- taxon  (direct edge, new in this KG)   [weak, supporting only]
REACTIONS["R3b_pathway_direct"] = """
MATCH (r:Reaction)-[:PARTICIPATES_IN]->(pw:Pathway)<-[:HAS_PATHWAY]-(t:Taxon) WHERE t.id IN $taxa_sp
RETURN r.id AS id, count(DISTINCT CASE WHEN t.id IN $taxa THEN pw END) AS n_support, count(DISTINCT pw) AS n_support_species
"""
# R3c [indirect]: reaction -CATALYZED_BY-> KO -PARTICIPATES_IN-> pathway <- taxon   (KO-level pathway membership, new in v2)
REACTIONS["R3c_ko_pathway"] = """
MATCH (r:Reaction)-[:CATALYZED_BY]->(:KeggOrthology)-[:PARTICIPATES_IN]->(pw:Pathway)<-[:HAS_PATHWAY]-(t:Taxon) WHERE t.id IN $taxa_sp
RETURN r.id AS id, count(DISTINCT CASE WHEN t.id IN $taxa THEN pw END) AS n_support, count(DISTINCT pw) AS n_support_species
"""
# R7 [indirect]: reaction -CATALYZED_BY-> enzyme -HAS_DATA-> EnzymeData (BRENDA record) -OBSERVED_IN-> taxon   (non-protein, literature evidence)
REACTIONS["R7_enzymedata"] = """
MATCH (d:EnzymeData)-[:OBSERVED_IN]->(t:Taxon) WHERE t.id IN $taxa_sp
MATCH (d)<-[:HAS_DATA]-(:Enzyme)<-[:CATALYZED_BY]-(r:Reaction)
RETURN r.id AS id, count(DISTINCT CASE WHEN t.id IN $taxa THEN d END) AS n_support, count(DISTINCT d) AS n_support_species
"""

# ---- v2 routes (BiGG model layer of the KG) -----------------------------------------------------------------------
# R5 model membership [indirect]: reaction <-HAS_REACTION- MetabolicModel -BELONGS_TO-> taxon. $taxa_model = taxa; $self_model = the audited model.
# Counted: models other than iML1515 (R5). iML1515 itself is circular (the model audits itself): own column R5_iML1515.
REACTIONS["R5_model_membership"] = """
MATCH (r:Reaction)<-[:HAS_REACTION]-(m:MetabolicModel)-[:BELONGS_TO]->(t:Taxon) WHERE t.id IN $taxa_sp AND m.id <> $self_model
RETURN r.id AS id, count(DISTINCT CASE WHEN t.id IN $taxa THEN m END) AS n_support, count(DISTINCT m) AS n_support_species
"""
REACTIONS["R5_iML1515"] = """
MATCH (r:Reaction)<-[:HAS_REACTION]-(m:MetabolicModel {id:$self_model})-[:BELONGS_TO]->(t:Taxon) WHERE t.id IN $taxa_sp
RETURN r.id AS id, count(DISTINCT CASE WHEN t.id IN $taxa THEN m END) AS n_support, count(DISTINCT m) AS n_support_species
"""
# R6 model gene -> protein [direct]: reaction <-CATALYZES- ModelGene -ENCODES-> Protein -BELONGS_TO-> taxon.
# Counted: ModelGenes of the other five BiGG models of the strain (511145); iML1515's own genes in column R6_iML1515.
REACTIONS["R6_modelgene_protein"] = """
MATCH (g:ModelGene)-[:ENCODES]->(p:Protein)-[:BELONGS_TO]->(t:Taxon) WHERE t.id IN $taxa_sp
MATCH (m:MetabolicModel)-[:HAS_GENE]->(g) WHERE m.id <> $self_model AND (m)-[:BELONGS_TO]->(:Taxon {id:$taxon})
MATCH (g)-[:CATALYZES]->(r:Reaction)
RETURN r.id AS id, count(DISTINCT CASE WHEN t.id IN $taxa THEN p END) AS n_support, count(DISTINCT p) AS n_support_species
"""
REACTIONS["R6_iML1515"] = """
MATCH (g:ModelGene)-[:ENCODES]->(p:Protein)-[:BELONGS_TO]->(t:Taxon) WHERE t.id IN $taxa_sp AND g.model = 'iML1515'
MATCH (g)-[:CATALYZES]->(r:Reaction)
RETURN r.id AS id, count(DISTINCT CASE WHEN t.id IN $taxa THEN p END) AS n_support, count(DISTINCT p) AS n_support_species
"""
# the BiGG reaction ids carried by the model's _copyN reactions: iML1515 members in the KG (diagnostic for the *_copyN reactions)
REACTIONS["M_self_members"] = """
MATCH (m:MetabolicModel {id:$self_model})-[:HAS_REACTION]->(r:Reaction) RETURN r.id AS id
"""
REACTIONS["M_models_of_nodes"] = """
UNWIND $ids AS i
MATCH (r:Reaction {id:i})<-[:HAS_REACTION]-(m:MetabolicModel)
RETURN i AS id, collect(DISTINCT m.id) AS models
"""
# BiGG models with their organism and taxon node (rescue: evidence in models of other taxa)
REACTIONS["M_all_models"] = """
MATCH (m:MetabolicModel) OPTIONAL MATCH (m)-[:BELONGS_TO]->(t:Taxon)
RETURN m.id AS id, m.organism AS organism, t.id AS taxon
"""
# (the human route R4 'KO <- KEGG hsa gene' has no E. coli counterpart: no Gene node carries a KEGG:eco: id in this KG)

# --- matching of model reactions (script 03) -------------------------------------------------------------------------
# every Enzyme node with its parent in the EC hierarchy (EC:1.1.1.1 -> EC:1.1.1.-)
REACTIONS["E_NODES"] = """
MATCH (e:Enzyme)
OPTIONAL MATCH (e)-[:CHILD_OF]->(pa:Enzyme)
RETURN e.id AS id, pa.id AS parent
"""

# enzymes (EC) with at least one protein of the taxon          n = distinct proteins
REACTIONS["E_taxon"] = """
MATCH (e:Enzyme)<-[:HAS_EC]-(p:Protein)-[:BELONGS_TO]->(t:Taxon) WHERE t.id IN $taxa_sp
RETURN e.id AS id, count(DISTINCT CASE WHEN t.id IN $taxa THEN p END) AS n_support, count(DISTINCT p) AS n_support_species
"""

# model EC with an EnzymeData record observed in the taxon (the EC-level twin of R7)    [indirect]
REACTIONS["E_data_taxon"] = """
MATCH (d:EnzymeData)-[:OBSERVED_IN]->(t:Taxon) WHERE t.id IN $taxa_sp
MATCH (d)<-[:HAS_DATA]-(e:Enzyme)
RETURN e.id AS id, count(DISTINCT CASE WHEN t.id IN $taxa THEN d END) AS n_support, count(DISTINCT d) AS n_support_species
"""

# --- evidence for rescue / other taxa (script 04); batch with $ids ----------------------------------------------------
# EC ids -> taxon groups of the proteins annotated with them, EXCLUDING the target taxa (other-taxa evidence)
REACTIONS["E_other_taxa"] = """
UNWIND $ids AS i
MATCH (e:Enzyme {id:i})<-[:HAS_EC]-(p:Protein)-[:BELONGS_TO]->(t:Taxon)
WHERE NOT t.id IN $taxa_sp
RETURN i AS id, p.taxon_group AS taxon_group, count(DISTINCT p) AS n_proteins, count(DISTINCT t) AS n_taxa
"""

# KEGG reaction ids -> taxon groups of proteins via KO, EXCLUDING the target taxa
REACTIONS["R_ko_other_taxa"] = """
UNWIND $ids AS i
MATCH (r:Reaction {id:i})-[:CATALYZED_BY]->(:KeggOrthology)<-[:MEMBER_OF]-(p:Protein)-[:BELONGS_TO]->(t:Taxon)
WHERE NOT t.id IN $taxa_sp
RETURN i AS id, p.taxon_group AS taxon_group, count(DISTINCT p) AS n_proteins, count(DISTINCT t) AS n_taxa
"""

# =====================================================================================================================
# SECTION 2: GENES   (iML1515 genes: locus tag bNNNN, Entrez id, UniProt accession)
# KG Gene nodes are NCBIGene:<entrez> (with KEGG:eco:/EnsemblGenome: locus tags in xrefs) and have NO taxon edge;
# Gene -ENCODES-> Protein -BELONGS_TO-> Taxon, and Transcript -BELONGS_TO-> Taxon (Transcript.gene_id = locus tag).
# The expanded KG has ~8.4M Gene nodes, so all gene queries are restricted to the model's ids.
# =====================================================================================================================
GENES = {}

# the Gene nodes for the model's Entrez ids ($gene_ids = ['NCBIGene:945001', ...]) with symbols, xrefs, locus tags
GENES["G_NODES"] = """
MATCH (g:Gene) WHERE g.id IN $gene_ids
RETURN g.id AS id, g.symbols AS symbols, g.xrefs AS xrefs
"""

# G1: model UniProt accession -> Protein node with taxon edge ($uniprots = ['UniProtKB:P0A825', ...])        [strong]
GENES["G1_uniprot_protein"] = """
UNWIND $uniprots AS u
MATCH (p:Protein {id:u})-[:BELONGS_TO]->(t:Taxon) WHERE t.id IN $taxa_sp
RETURN u AS id, count(DISTINCT CASE WHEN t.id IN $taxa THEN t END) AS n_support, count(DISTINCT t) AS n_support_species
"""

# G2: Gene node -ENCODES-> Protein with taxon edge                                                           [strong]
GENES["G2_encodes_protein"] = """
MATCH (g:Gene) WHERE g.id IN $gene_ids
MATCH (g)-[:ENCODES]->(p:Protein)-[:BELONGS_TO]->(t:Taxon) WHERE t.id IN $taxa_sp
RETURN g.id AS id, count(DISTINCT CASE WHEN t.id IN $taxa THEN p END) AS n_support, count(DISTINCT p) AS n_support_species
"""

# G3: Transcript of the taxon whose gene_id is the model's locus tag ($locus = ['b0001', ...])               [supporting]
GENES["G3_transcript_locus"] = """
MATCH (tr:Transcript)-[:BELONGS_TO]->(t:Taxon) WHERE t.id IN $taxa_sp AND tr.gene_id IN $locus
RETURN tr.gene_id AS id, count(DISTINCT CASE WHEN t.id IN $taxa THEN tr END) AS n_support, count(DISTINCT tr) AS n_support_species
"""

# G4 [direct]: ModelGene of one of the other five BiGG models of the strain (locus tag = gene_id) -ENCODES-> Protein of the taxon. iML1515's own ModelGenes: G4_iML1515.
GENES["G4_modelgene_protein"] = """
MATCH (g:ModelGene)-[:ENCODES]->(p:Protein)-[:BELONGS_TO]->(t:Taxon) WHERE t.id IN $taxa_sp AND g.gene_id IN $locus
MATCH (m:MetabolicModel)-[:HAS_GENE]->(g) WHERE m.id <> $self_model AND (m)-[:BELONGS_TO]->(:Taxon {id:$taxon})
RETURN g.gene_id AS id, count(DISTINCT CASE WHEN t.id IN $taxa THEN p END) AS n_support, count(DISTINCT p) AS n_support_species
"""
GENES["G4_iML1515"] = """
MATCH (g:ModelGene)-[:ENCODES]->(p:Protein)-[:BELONGS_TO]->(t:Taxon) WHERE t.id IN $taxa_sp AND g.gene_id IN $locus AND g.model = 'iML1515'
RETURN g.gene_id AS id, count(DISTINCT CASE WHEN t.id IN $taxa THEN p END) AS n_support, count(DISTINCT p) AS n_support_species
"""
# G5 [indirect]: gene membership in a BiGG model of the taxon other than iML1515 (MetabolicModel -HAS_GENE-> ModelGene, locus tag = gene_id)
GENES["G5_model_membership"] = """
MATCH (m:MetabolicModel)-[:HAS_GENE]->(g:ModelGene)
WHERE g.gene_id IN $locus AND m.id <> $self_model AND (m)-[:BELONGS_TO]->(:Taxon {id:$taxon})
RETURN g.gene_id AS id, count(DISTINCT m) AS n_support, count(DISTINCT m) AS n_support_species
"""

# Proteins by UniProt accession, in the taxon or not (used to map model uniprot ids); batch with $ids
GENES["P_by_uniprot"] = """
UNWIND $ids AS u
MATCH (p:Protein {id:'UniProtKB:'+u})
OPTIONAL MATCH (p)-[:BELONGS_TO]->(t:Taxon)
RETURN u AS uniprot, p.id AS id, collect(DISTINCT t.id) AS taxa
"""
