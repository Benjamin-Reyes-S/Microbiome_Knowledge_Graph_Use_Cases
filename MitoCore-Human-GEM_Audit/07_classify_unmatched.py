"""Classify the unmatched METABOLIC reactions of the MitoCore audit using ONLY the auditor's CSV tables (no knowledge-graph access)
and write unmatched_classified.csv + unmatched_verdicts.csv. Scope: class = metabolic and no direct H. sapiens match (2 reactions).
Group mapping (all from KG_port8044/results):
  other_taxon        <- unmatched_reactions.other_taxa == True (other_taxa_proteins > 0) or id in other_taxa_by_ec / other_taxa_by_kegg_reaction
  no_taxon_evidence  <- not other_taxon, but any of match_reactions.kegg_in_kg / ec_in_kg / bigg_in_kg / mnx_in_kg == True
  not_in_kg          <- none of those flags True
Rescue (target taxon) <- unmatched_reactions.copy / ec_hier / gene columns.
Verdicts come from the one-by-one check of each model cross-reference's external database page (see V below).
Run: python 07_classify_unmatched.py"""
from pathlib import Path

import pandas as pd

R = Path(__file__).resolve().parent / "KG_port8044" / "results"
m = pd.read_csv(R / "match_reactions.csv", dtype=str, keep_default_na=False)
u = pd.read_csv(R / "unmatched_reactions.csv", dtype=str, keep_default_na=False)
ot_ec = pd.read_csv(R / "other_taxa_by_ec.csv", dtype=str, keep_default_na=False)
ot_kr = pd.read_csv(R / "other_taxa_by_kegg_reaction.csv", dtype=str, keep_default_na=False)
sp = lambda s: [x for x in s.split(";") if x]
d = u[u.reaction_class == "metabolic"].merge(m[["id", "rhea", "bigg", "metanetx", "bigg_nodes", "mnx_nodes", "kegg_in_kg", "ec_in_kg", "bigg_in_kg", "mnx_in_kg"]], on="id")
assert len(d) == 2 and set(d.id) == {"METAT2_MitoCore", "PHEMEtm"}
assert (m.reaction_class.eq("metabolic") & m.status.ne("matched_human")).sum() == 2

rows = []
for r in d.itertuples():
    in_kg = any(x == "True" for x in (r.kegg_in_kg, r.ec_in_kg, r.bigg_in_kg, r.mnx_in_kg))
    ec_ids = ["EC:" + e for e in sp(r.ec)]
    kr_ids = ["KEGG:" + k for k in sp(r.kegg_reaction)]
    other = r.other_taxa == "True" or int(r.other_taxa_proteins) > 0 or bool(set(ec_ids) & set(ot_ec.id)) or bool(set(kr_ids) & set(ot_kr.id))
    group = "other_taxon" if other else ("no_taxon_evidence" if in_kg else "not_in_kg")
    resc = ";".join(k for k in ("copy", "ec_hier", "gene") if getattr(r, k) == "True")
    rows.append(dict(reaction=r.id, group=group, reaction_class=r.reaction_class,
                     rescue_status=("rescued_target_taxon:" + resc) if resc else "none (No KG evidence for H. sapiens)",
                     taxon_groups=r.other_taxa_groups, other_taxa_proteins=r.other_taxa_proteins, subsystem=r.subsystem,
                     kegg_reaction=r.kegg_reaction, ec=r.ec, rhea=r.rhea, bigg=r.bigg, metanetx=r.metanetx,
                     kg_nodes_flagged=";".join(x for x in sp(r.bigg_nodes) + sp(r.mnx_nodes)), gpr_genes=r.genes, has_gpr_gene=bool(r.genes),
                     spontaneous="spontaneous" in r.name.lower(), auditor_final_category=r.final_category))
out = pd.DataFrame(rows)
out.to_csv(R / "unmatched_classified.csv", index=False)
print(out.T.to_string())

# ---- verdicts: each cross-reference page opened one by one (2026-12-08, re-verified)
V = [
 dict(reaction="METAT2_MitoCore", reaction_class="metabolic",
      xrefs="Model XML notes: EC 2.1.1.- (partial EC); 'Directionality rationale: KEGG, HumanCyc' (no ids); KEGG id N/A; Recon2 id N/A; no annotation block (no BiGG/MetaCyc/Rhea/MetaNetX)",
      verdict="plausible",
      sources="https://enzyme.expasy.org/EC/2.1.1.- (opened: class listing of methyltransferases, no organism) ; https://rest.kegg.jp/get/ec:2.1.1.- (HTTP 404, no ENZYME entry) ; https://rest.uniprot.org/uniprotkb/search?query=ec:2.1.1.*+AND+organism_id:9606+AND+reviewed:true (X-Total-Results 189)",
      note="2.1.1.- is the class-level methyltransferase node (SAM + acceptor = SAH + methylated acceptor); no organism and no KEGG entry, so the equation is a generic pseudo-reaction ('Multiple methyltransferases', no GPR). Function expected in human: 189 reviewed human UniProt entries carry EC 2.1.1.x. No specific id, so no single KG link can fix it."),
 dict(reaction="PHEMEtm", reaction_class="metabolic",
      xrefs="Model XML annotation: bigg.reaction/PHEMEtm, metanetx.reaction/MNXR102625, vmhreaction/PHEMEt, vmhreaction/PHEMEe; notes: Recon2 id PHEMEtm, Human-GEM MAR07735, EC N/A, KEGG N/A, GPR 'Unknown' in notes (SBML gene association ENSG00000076351)",
      verdict="present",
      sources="https://bigg.ucsd.edu/models/RECON1/reactions/PHEMEtm (pheme_m <=> pheme_c, Reactome links incl. R-HSA-917892) ; https://reactome.org/content/detail/R-HSA-9661408 (FLVCR1-2 transports heme from mitochondrial matrix to cytosol, Homo sapiens, RHEA:75443) ; https://reactome.org/content/detail/R-HSA-917892 (FLVCR1-1, plasma-membrane heme export, Homo sapiens, RHEA:75443) ; https://rest.uniprot.org/uniprotkb/search?query=rhea:75443+AND+organism_id:9606 (Q9Y5Y0 FLVCR1, Q6P1K1 SLC48A1, Q9UPI3 FLVCR2) ; MetaNetX MNXR102625 page and VMH PHEMEt page not retrievable; Rhea page returned 403",
      note="BiGG PHEMEtm links to human Reactome events; Reactome R-HSA-9661408 is a Homo sapiens mitochondrial heme export event (FLVCR1-2) with RHEA:75443, which UniProt assigns to human FLVCR1, SLC48A1 and FLVCR2. KG gap (from the CSVs: bigg_in_kg True, no human link via BIGG, rescued only through GPR gene ENSG00000076351): link BIGG.R:PHEMEtm / RHEA:75443 to human FLVCR1 (Q9Y5Y0). The model GPR gene ENSG00000076351 (SLC46A1) is not among the Rhea 75443 UniProt entries; check it.")]
vd = pd.DataFrame(V).rename(columns={"reaction_class": "class", "xrefs": "cross-references checked"})
assert set(vd.reaction) == set(out.reaction) and len(vd) == 2 and set(vd["class"]) == {"metabolic"}
vd.to_csv(R / "unmatched_verdicts.csv", index=False)
