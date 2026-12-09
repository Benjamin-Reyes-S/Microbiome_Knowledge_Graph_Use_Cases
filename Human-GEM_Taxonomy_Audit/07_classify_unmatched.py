"""Classify the unmatched METABOLIC reactions of the Human-GEM audit from the auditor's CSV tables only (no knowledge-graph access)
and pull each reaction's cross-references from the model XML (Human-GEM.xml: SBML annotation RDF + notes).
Scope: reaction_class == metabolic and status != matched_human (match_reactions.csv). Writes results/unmatched_classified.csv.
Group mapping (all from KG_port8044/results):
  other_taxon        <- unmatched_reactions.other_taxa == True (other_taxa_proteins > 0 / id in other_taxa_by_ec|kegg_reaction)
  no_taxon_evidence  <- not other_taxon, but any of match_reactions.kegg_in_kg / ec_in_kg / bigg_in_kg / mnx_in_kg == True
  not_in_kg          <- none of those flags True
Rescue (target taxon) <- unmatched_reactions.final_category: rescued_human_proxy (copy / ec_hier / gene columns) and, by the
  user's decision, gene_supported_only (GPR gene; sub-source kept as 'gene_supported'). other_taxa_only / no_evidence = not rescued."""
from pathlib import Path
import re
import pandas as pd

HERE = Path(__file__).resolve().parent
R = HERE / "KG_port8044" / "results"
XML = HERE / "Human-GEM.xml"
m = pd.read_csv(R / "match_reactions.csv", dtype=str, keep_default_na=False)
u = pd.read_csv(R / "unmatched_reactions.csv", dtype=str, keep_default_na=False)
ot_ec = pd.read_csv(R / "other_taxa_by_ec.csv", dtype=str, keep_default_na=False)
ot_kr = pd.read_csv(R / "other_taxa_by_kegg_reaction.csv", dtype=str, keep_default_na=False)
rs = pd.read_csv(R / "rescue_summary.csv")
sp = lambda s: [x for x in s.split(";") if x]

un_met = set(m.id[(m.reaction_class == "metabolic") & (m.status != "matched_human")])
d = u[u.reaction_class == "metabolic"].merge(m[["id", "rhea", "bigg", "metanetx", "bigg_nodes", "mnx_nodes", "kegg_in_kg", "ec_in_kg", "bigg_in_kg", "mnx_in_kg"]], on="id")
assert set(d.id) == un_met and len(d) == len(un_met)

# ---- cross-references from the model XML (annotation RDF resources + notes paragraphs), streamed
need, X, cur = set(d.id), {}, None
rid = re.compile(r'<reaction [^>]*\bid="R_([^"]+)"')
res = re.compile(r'rdf:resource="https?://identifiers\.org/([^/]+)/([^"]+)"')
with open(XML, encoding="utf-8") as fh:
    for line in fh:
        mm = rid.search(line)
        if mm:
            cur = mm.group(1) if mm.group(1) in need else None
            if cur: X[cur] = {}
            continue
        if cur is None:
            continue
        if "</reaction>" in line:
            cur = None
            continue
        for ns, v in res.findall(line):
            X[cur].setdefault(ns, set()).add(v)
        n = re.search(r"<p>([^<]*)</p>", line)
        if n:
            X[cur].setdefault("note", set()).add(n.group(1))
assert set(X) == need


def xs(r, ns):
    return ";".join(sorted(X[r].get(ns, [])))

rows = []
for r in d.itertuples():
    in_kg = any(x == "True" for x in (r.kegg_in_kg, r.ec_in_kg, r.bigg_in_kg, r.mnx_in_kg))
    ec_ids = ["EC:" + e for e in sp(r.ec)]
    kr_ids = ["KEGG:" + k for k in sp(r.kegg_reaction)]
    other = r.other_taxa == "True" or int(r.other_taxa_proteins) > 0 or bool(set(ec_ids) & set(ot_ec.id)) or bool(set(kr_ids) & set(ot_kr.id))
    group = "other_taxon" if other else ("no_taxon_evidence" if in_kg else "not_in_kg")
    fc = r.final_category
    flags = ";".join(k for k in ("copy", "ec_hier", "gene") if getattr(r, k) == "True")
    if fc == "rescued_human_proxy":
        resc, sub = "rescued_target_taxon", flags
    elif fc == "gene_supported_only":
        resc, sub = "rescued_target_taxon", "gene_supported"
    else:
        resc, sub = "none", ""
    rows.append(dict(reaction=r.id, name=r.name, group=group, **{"class": r.reaction_class}, rescue_status=resc, rescue_subsource=sub,
                     auditor_final_category=fc, taxon_groups=r.other_taxa_groups, other_taxa_proteins=r.other_taxa_proteins, subsystem=r.subsystem,
                     kegg_reaction=r.kegg_reaction, ec=r.ec, rhea=r.rhea, bigg=r.bigg, metanetx=r.metanetx,
                     reactome_model=xs(r.id, "reactome"), seed=xs(r.id, "seed.reaction"), vmh=xs(r.id, "vmhreaction"), other_xref_namespaces=";".join(sorted(set(X[r.id]) - {"note", "reactome", "seed.reaction", "vmhreaction", "ec-code", "metanetx.reaction", "bigg.reaction", "rhea", "kegg.reaction"})),
                     kg_flags=f"kegg:{r.kegg_in_kg},ec:{r.ec_in_kg},bigg:{r.bigg_in_kg},mnx:{r.mnx_in_kg}", gpr_genes=r.genes, has_gpr_gene=bool(r.genes),
                     spontaneous="spontaneous" in r.name.lower()))
out = pd.DataFrame(rows)
# asserts against the auditor
assert (out.rescue_status == "rescued_target_taxon").sum() == int(rs.loc[rs.reaction_class == "metabolic", ["rescued_human_proxy", "gene_supported_only"]].sum().sum())
assert set(out.loc[out.auditor_final_category == "other_taxa_only", "group"]) == {"other_taxon"}
out.to_csv(R / "unmatched_classified.csv", index=False)
print(len(out)); print(out.groupby(["rescue_status", "group"]).size())
print(out.groupby(["rescue_status", "rescue_subsource"]).size())
