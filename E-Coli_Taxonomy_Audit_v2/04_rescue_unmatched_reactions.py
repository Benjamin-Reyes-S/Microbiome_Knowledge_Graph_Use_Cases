"""Take the iML1515 reactions that 03 could not match to E. coli K-12 KG evidence, try alternative matches, and check whether the KG
links them to OTHER taxa.

Rescue attempts (each is its own column, none is merged into the strict match of 03):
  copy          same compartment-free stoichiometry as a reaction that 03 matched (a compartment copy)      [proxy for the taxon]
  ec_hier       partial EC (e.g. EC:2.4.1.-) with an enzyme of the taxon below it in the EC hierarchy (Enzyme-CHILD_OF->Enzyme)
  gene          at least one GPR gene is in the taxon in the KG (G1/G2/G4/G5): supports the reaction but does not identify it
  iML1515_circular  the reaction node is a member of the iML1515 model (R5_iML1515) or has an iML1515 ModelGene with a taxon protein (R6_iML1515): circular, not counted in 03
  other_models  the reaction node is in BiGG models of OTHER taxa (own column other_models_ecoli for other E. coli strains): evidence in other taxa
Other taxa: proteins of taxa outside the target scope annotated with the reaction's EC (Enzyme) or KEGG reaction (via KO), grouped by Protein.taxon_group.
"""
import pandas as pd
import common as c
import kg_queries as q
import plotstyle as ps

R = c.RESULTS
mr = pd.read_csv(R / "match_reactions.csv").fillna("")
kr = pd.read_csv(R / "KG_taxon_reactions.csv", low_memory=False).fillna("")
split = lambda s: [x for x in s.split(";") if x] if isinstance(s, str) else []

un = mr[mr.status != "matched_taxon"].copy()
mdl = c.RESULTS / "KG_models_of_taxon.json"
print(f"unmatched reactions: {len(un)} of {len(mr)}")

# ---- copy: signature shared with a matched reaction ----
matched_sigs = set(mr.signature[mr.status == "matched_taxon"])
un["copy"] = un.signature.isin(matched_sigs)

# ---- ec_hier: partial EC with a descendant of the taxon ----
enz = pd.DataFrame(c.cypher(q.REACTIONS["E_NODES"]))
parent = dict(zip(enz.id, enz.parent))
human_ec = {x["id"] for x in c.cypher(q.REACTIONS["E_taxon"], taxa=c.TAXA, taxa_sp=c.TAXA_SPECIES) if x["n_support"] > 0}
anc = set()
for e in human_ec:
    while isinstance(parent.get(e), str) and parent[e] not in anc:
        e = parent[e]
        anc.add(e)
un["ec_hier"] = un.ec.map(lambda s: any(e.endswith("-") and e in anc for e in split(s)))

un["gene"] = un.gene_taxon.astype(bool)

# ---- iML1515 circular + models of other taxa (R5 over every BiGG model that is NOT a counted model of the strain) ----
un["iML1515_circular"] = un.self_only.astype(bool)
allm = pd.DataFrame(c.cypher(q.REACTIONS["M_all_models"]))
counted_models = set(allm.id[allm.taxon.isin(c.TAXA)])             # the six BiGG models of 511145 (iML1515 included, handled above)
nodes_un = sorted({n for _, r in un.iterrows() for n in (set(split(r.kegg_reaction)) | set(split(r.bigg_nodes)) | set(split(r.mnx_nodes)))})
mo = {}
for i in range(0, len(nodes_un), 500):
    for x in c.cypher(q.REACTIONS["M_models_of_nodes"], ids=nodes_un[i:i + 500]):
        mo[x["id"]] = set(x["models"])
org = dict(zip(allm.id, allm.organism.fillna("")))
def models_of(r):
    ms = set().union(*[mo.get(n, set()) for n in (set(split(r.kegg_reaction)) | set(split(r.bigg_nodes)) | set(split(r.mnx_nodes)))]) - counted_models
    return pd.Series(dict(n_other_models=len(ms), other_models_ecoli=int(sum("Escherichia coli" in org.get(m, "") for m in ms)),
                          other_models_organisms=len({org.get(m, "") for m in ms})))
un[["n_other_models", "other_models_ecoli", "other_models_organisms"]] = un.apply(models_of, axis=1)
un["other_models"] = un.n_other_models > 0

# ---- other taxa ----
ecs = sorted({e for s in un.ec for e in split(s)} & set(enz.id))
kegg_ids = sorted({k for s in un.kegg_reaction for k in split(s)})


def batched(name, ids, n=100):
    out = []
    for i in range(0, len(ids), n):
        out += c.cypher(q.REACTIONS[name], ids=ids[i:i + n], taxa_sp=c.TAXA_SPECIES)
        print(f"  {name}: {min(i + n, len(ids))}/{len(ids)}", flush=True)
    return pd.DataFrame(out, columns=["id", "taxon_group", "n_proteins", "n_taxa"])


e_tax = batched("E_other_taxa", ecs)
k_tax = batched("R_ko_other_taxa", kegg_ids)
e_tax.to_csv(R / "other_taxa_by_ec.csv", index=False)
k_tax.to_csv(R / "other_taxa_by_kegg_reaction.csv", index=False)
groups_ec = e_tax.groupby("id").taxon_group.agg(lambda x: set(x.dropna()))
groups_k = k_tax.groupby("id").taxon_group.agg(lambda x: set(x.dropna()))
prot_ec = e_tax.groupby("id").n_proteins.sum()
prot_k = k_tax.groupby("id").n_proteins.sum()


def other(r):
    g, n = set(), 0
    for e in split(r.ec):
        g |= groups_ec.get(e, set()); n += int(prot_ec.get(e, 0))
    for k in split(r.kegg_reaction):
        g |= groups_k.get(k, set()); n += int(prot_k.get(k, 0))
    return pd.Series(dict(other_taxa_groups=";".join(sorted(g)), other_taxa_proteins=n))


un[["other_taxa_groups", "other_taxa_proteins"]] = un.apply(other, axis=1)
un["other_taxa"] = un.other_taxa_groups != ""

# ---- final category (first applicable) ----
# final_category keeps the split (other_taxa_only = protein evidence, other_models_only = BiGG-model evidence); final_category_plot merges them.
# "no_evidence" was renamed to "no_taxon_evidence" (= no evidence linking the reaction to the target taxon; the reactions ARE in the KG).
CAT = ["rescued_taxon_proxy", "other_taxa_only", "other_models_only", "gene_supported_only", "iML1515_circular_only", "no_taxon_evidence"]
PLOT_CAT = ["rescued_taxon_proxy", "kg_other_taxa_only", "gene_supported_only", "iML1515_circular_only", "no_taxon_evidence"]
MERGE = {"other_taxa_only": "kg_other_taxa_only", "other_models_only": "kg_other_taxa_only"}
NICE = {"rescued_taxon_proxy": "RESCUED: taxon proxy (compartment copy / EC hierarchy)",
        "kg_other_taxa_only": "not rescued: KG knows it in other taxa only",
        "iML1515_circular_only": "not rescued: only in iML1515 itself (circular)",
        "gene_supported_only": "not rescued: only a GPR gene in the taxon supports it",
        "no_taxon_evidence": "not rescued: No taxon evidence for E. coli K-12"}
COL = {"rescued_taxon_proxy": "#2a78d6", "kg_other_taxa_only": "#eb6834", "iML1515_circular_only": "#7a5cc4", "gene_supported_only": "#1baf7a", "no_taxon_evidence": "#9a9a95"}


def final(r):
    if r["copy"] or r.ec_hier: return "rescued_taxon_proxy"
    if r.other_taxa: return "other_taxa_only"
    if r.other_models: return "other_models_only"
    if r.gene: return "gene_supported_only"
    if r.iML1515_circular: return "iML1515_circular_only"
    return "no_taxon_evidence"


un["final_category"] = un.apply(final, axis=1)
un["final_category_plot"] = un.final_category.replace(MERGE)
un["other_taxa_protein"] = un.other_taxa                      # sub-counts of the merged plot category
un["other_taxa_models"] = un.other_models
cols = ["id", "name", "reaction_class", "compartments", "status", "kegg_reaction", "ec", "genes", "copy", "ec_hier",
        "gene", "other_taxa", "other_taxa_groups", "other_taxa_proteins", "other_taxa_protein", "other_taxa_models", "final_category", "final_category_plot"]
# stoichiometry as a readable equation (from the SBML) + SBML annotations, so downstream readers need neither the model nor the KG
model = c.load_model()
eq = {r.id: r.build_reaction_string(use_metabolite_names=False) for r in model.reactions}
un["stoichiometry"] = un.id.map(eq)
extra = ["independent_evidence", "iML1515_circular", "other_models", "n_other_models", "other_models_ecoli", "other_models_organisms", "copyN_base", "gpr", "stoichiometry", "signature",
         "rhea", "bigg", "metanetx", "biocyc", "seed", "bigg_nodes", "mnx_nodes", "kegg_in_kg", "ec_in_kg", "bigg_in_kg", "mnx_in_kg", "species_only", "self_member_nodes"]
# remaining after rescue = unmatched reactions NOT recovered by a taxon proxy (copy / EC hierarchy); the other columns say what weaker evidence they still carry
un["independent_evidence"] = un.gene | un.other_taxa | un.other_models                  # evidence that is not the audited model itself
un[cols + extra].to_csv(R / "unmatched_reactions.csv", index=False)
rem = un[un.final_category != "rescued_taxon_proxy"]
rem[cols + extra].to_csv(R / "unmatched_after_rescue.csv", index=False)
print(f"remaining after rescue: {len(rem)} of {len(un)} unmatched")

# ---- summaries ----
ct = pd.crosstab(un.reaction_class, un.final_category).reindex(columns=CAT, fill_value=0)
ct["total"] = ct.sum(axis=1)
assert ct.total.sum() == len(un) and (ct.total == un.reaction_class.value_counts().reindex(ct.index)).all()
# plot-facing summary: merged category; the two components stay as sub-count columns
cp = pd.crosstab(un.reaction_class, un.final_category_plot).reindex(columns=PLOT_CAT, fill_value=0)
cp["kg_other_taxa_only__proteins"] = ct.other_taxa_only
cp["kg_other_taxa_only__bigg_models"] = ct.other_models_only
cp["total"] = cp[PLOT_CAT].sum(axis=1)
assert (cp.kg_other_taxa_only == cp.kg_other_taxa_only__proteins + cp.kg_other_taxa_only__bigg_models).all() and (cp.total == ct.total).all()
cp.rename(columns={"kg_other_taxa_only": "KG knows it in other taxa only", "no_taxon_evidence": "No taxon evidence for E. coli K-12"}).to_csv(R / "rescue_summary.csv")
ct.to_csv(R / "rescue_summary_detailed.csv")
ct = cp
print("\nrescue flags among unmatched:", {k: int(un[k].sum()) for k in ("copy", "ec_hier", "gene", "other_taxa", "iML1515_circular", "other_models")})
print("\n", ct.to_string())
ko = un[un.final_category_plot == "kg_other_taxa_only"]        # the merged plot category: KG knows it in other taxa only (not rescued)
tg = ko[ko.other_taxa].other_taxa_groups.map(split).explode().value_counts()
# plot-facing: protein evidence by taxon group + BiGG-model evidence as its own row, so that the plot shows all "KG knows it in other taxa only" reactions
tg = pd.concat([tg, pd.Series({"BiGG models of other taxa (reactions without protein evidence)": int((ko.final_category == "other_models_only").sum())})])
tgdf = tg.rename_axis("taxon_group").reset_index(name="n_reactions")
tgdf["evidence_type"] = ["bigg_models" if t.startswith("BiGG models") else "protein" for t in tgdf.taxon_group]
tgdf.to_csv(R / "other_taxa_groups_summary.csv", index=False)
print("\nreactions with other-taxa evidence by taxon group:\n", tg.to_string())
ms = un[un.reaction_class.isin(["metabolic", "isolated"]) & (un.final_category == "no_evidence")]
print("\nmetabolic/isolated reactions left with no taxon evidence:", len(ms),
      "| of which no KEGG id and no EC:", int(((ms.kegg_reaction == "") & (ms.ec == "")).sum()))

# ---- plots ----
plt = ps.plt
order = [x for x in ["metabolic", "transport", "exchange_demand", "artificial"] if x in ct.index]
c2 = ct.loc[order]
fig, ax = plt.subplots(figsize=(8.5, 3.8))
ps.stacked_h(ax, c2.index.tolist(), c2[PLOT_CAT].values, PLOT_CAT, totals=c2.total.tolist(), colors=COL, nice=NICE)
ax.legend(frameon=False, fontsize=8.5, loc="upper left", ncol=1, bbox_to_anchor=(0, -0.2))
fig.suptitle("iML1515 reactions without strict E. coli K-12 match: only the blue segment is rescued; the rest keep weaker evidence", x=0.01, ha="left", fontsize=12)
ps.finish(fig, "fig5_unmatched_rescue.png")

fig, ax = plt.subplots(figsize=(7.5, 3.8))
t = tg.sort_values()
ax.barh(range(len(t)), t.values, color="#2a78d6", height=0.62)
for i, v in enumerate(t.values):
    ax.text(v, i, f" {v:,}", va="center", fontsize=9, color=ps.INK)
ax.set_yticks(range(len(t)))
ax.set_yticklabels(t.index)
ax.spines[["top", "right", "left"]].set_visible(False)
ax.tick_params(axis="y", length=0)
ax.set_xlabel("unmatched reactions with KG evidence in this taxon group (a reaction can appear in several); none of this is a rescue")
fig.suptitle("Unmatched iML1515 reactions: where else does the KG place them?", x=0.01, ha="left", fontsize=12)
ps.finish(fig, "fig6_unmatched_other_taxa.png")
