"""(rescue = copy / ec_hier / gene) Classify the unmatched METABOLIC reactions of the model from the auditor's CSV tables (no KG access) and
profile their model cross-references (SBML annotation RDF of the model XML) to propose an order for the web checks.
Outputs (results/): unmatched_classified.csv, unmatched_xref_profile.csv"""
import re, sys
from pathlib import Path
import pandas as pd

HERE = Path(__file__).resolve().parent
RES = next(HERE.glob("KG_*")) / "results"
XML = HERE / "iML1515.xml"
m = pd.read_csv(RES / "match_reactions.csv", dtype=str, keep_default_na=False)
u = pd.read_csv(RES / "unmatched_reactions.csv", dtype=str, keep_default_na=False)
for c in ("copy", "ec_hier", "gene", "other_taxa"):
    u[c] = u[c].eq("True")
um = u[u.reaction_class == "metabolic"].copy()
assert set(um.status) == {"mapped_not_taxon"} and len(um) == ((m.reaction_class == "metabolic") & (m.status != "matched_taxon")).sum()

# group mapping (final_category -> group). Rescue (user decision) = any target-taxon route: compartment copy, partial EC (ec_hier) or GPR gene in the taxon.
GROUP = {"other_taxa_only": "other_taxon", "other_models_only": "other_taxon", "rescued_taxon_proxy": "other_taxon",
         "gene_supported_only": "no_taxon_evidence", "iML1515_circular_only": "no_taxon_evidence",
         "no_taxon_evidence": "not_in_kg", "no_evidence": "not_in_kg"}
# rescue = the auditor's priority-ordered final_category: rescued_taxon_proxy (copy / ec_hier) + gene_supported_only
def rescue(r):
    if r.final_category == "rescued_taxon_proxy":
        return "+".join(n for n, f in (("compartment_copy", r["copy"]), ("partial_EC", r.ec_hier)) if f)
    return "gpr_gene" if r.final_category == "gene_supported_only" else "none"
um["rescue_status"] = um.apply(rescue, axis=1)
assert (um.rescue_status != "").all()
um["rescued"] = um.rescue_status != "none"
# group of a rescued reaction = its non-rescue evidence group (other taxa / in KG only); finals without another route fall back to no_taxon_evidence
def grp(r):
    if r.final_category == "rescued_taxon_proxy":
        return "other_taxon" if (r.other_taxa or r.other_models == "True") else "no_taxon_evidence"
    return GROUP[r.final_category]
um["group"] = um.apply(grp, axis=1)
def taxa(r):
    t = [x for x in r.other_taxa_groups.split(";") if x]
    if r.other_models == "True": t.append(f"BiGG models of other taxa (n={r.n_other_models}; other E. coli strains in {r.other_models_ecoli})")
    return "; ".join(t)
um["taxon_groups"] = um.apply(taxa, axis=1)
um["gpr_genes"] = um.genes
um["spontaneous"] = um.genes.str.contains(r"\bs0001\b")
um["gene_in_taxon_in_kg"] = um.gene
um["empty_gpr"] = um.gpr.str.strip().eq("")

# cross-references from the model XML (annotation RDF)
txt = XML.read_text()
ann = {}
for mm in re.finditer(r'<reaction id="R_([^"]+)".*?</sbml:annotation>', txt, re.S):
    ann[mm.group(1)] = re.findall(r'identifiers\.org/([^/]+)/([^"]+)"', mm.group(0))
def xr(rid):
    d = {}
    for ns, v in ann.get(rid, []):
        d.setdefault(ns, []).append(v)
    return d
ns_all = sorted({ns for r in um.id for ns in xr(r)})
for ns in ns_all:
    um["xref_" + ns] = um.id.map(lambda r: ";".join(xr(r).get(ns, [])))
um["xref_summary"] = um.id.map(lambda r: "; ".join(f"{k}:{'|'.join(v)}" for k, v in xr(r).items() if k != "bigg.reaction") or "none")
cols = ["id", "name", "reaction_class", "compartments", "group", "final_category", "rescue_status", "taxon_groups",
        "rescued", "gpr", "gpr_genes", "spontaneous", "empty_gpr", "gene_in_taxon_in_kg", "other_taxa_proteins", "n_other_models",
        "kegg_reaction", "ec", "rhea", "bigg", "metanetx", "biocyc", "seed", "xref_summary"] + ["xref_" + n for n in ns_all]
um[cols].to_csv(RES / "unmatched_classified.csv", index=False)

det = um[~um.rescued]
prof = pd.DataFrame({"namespace": ns_all, "n_unmatched_metabolic_with_ref": [int((det["xref_" + n] != "").sum()) for n in ns_all]})
prof.to_csv(RES / "unmatched_xref_profile.csv", index=False)
print(um.group.value_counts().to_dict(), um.final_category.value_counts().to_dict())
print(prof.to_string(index=False))
# proposed order for web checks: reactions with a KEGG/EC/Rhea/BioCyc ref first, then MetaNetX/SEED only, then none
def tier(r):
    if r["xref_kegg.reaction"] or r["xref_ec-code"] or r.xref_rhea or r.xref_biocyc: return "1_kegg_ec_rhea_biocyc"
    if r["xref_metanetx.reaction"] or r["xref_seed.reaction"] or r["xref_sabiork"]: return "2_mnx_seed_sabiork_only"
    return "3_bigg_only_or_none"
print(det.apply(tier, axis=1).value_counts().sort_index())
print(det.groupby(det.apply(tier, axis=1)).id.apply(lambda s: ",".join(s)).to_string())

print("rescue (final_category based):", dict(n=len(um), copy=int(um["copy"].sum()), ec_hier=int(um.ec_hier.sum()),
      rescued_taxon_proxy=int((um.final_category == "rescued_taxon_proxy").sum()), gene_supported_only=int((um.final_category == "gene_supported_only").sum()),
      rescued=int(um.rescued.sum()), unrescued=int((~um.rescued).sum()), gene_flag_all=int(um.gene.sum()),
      spont_unrescued=int(det.spontaneous.sum()), empty_gpr_unrescued=int(det.empty_gpr.sum())))
print(det.final_category.value_counts().to_dict(), det.group.value_counts().to_dict())
print(det[["id","name","gpr","final_category","xref_summary"]].to_string())
