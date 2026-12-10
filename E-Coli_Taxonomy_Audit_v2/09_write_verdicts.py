"""Per-reaction web verdicts for the unmatched, NOT rescued metabolic reactions (rescue = final_category rescued_taxon_proxy or gene_supported_only).
Reaction list and cross-references come from results/unmatched_classified.csv (model SBML annotation); GPR-gene protein names/EC from
results/unmatched_uniprot_genes.csv (public UniProt REST, script 10); the verdict text is the outcome of manual per-reaction web checks
(BiGG REST universal reaction page, KEGG REST, UniProt, literature). Output: results/unmatched_verdicts.csv"""
from pathlib import Path
import pandas as pd
HERE = Path(__file__).resolve().parent
RES = next(HERE.glob("KG_*")) / "results"
cl = pd.read_csv(RES / "unmatched_classified.csv", dtype=str, keep_default_na=False)
up = pd.read_csv(RES / "unmatched_uniprot_genes.csv", dtype=str, keep_default_na=False).set_index("gene")
todo = cl[cl.rescued == "False"].set_index("id")
B = lambda r: f"http://bigg.ucsd.edu/api/v2/universal/reactions/{r}"
U = "https://rest.uniprot.org/uniprotkb/"
K = "https://rest.kegg.jp/"
# id -> (verdict, extra sources, bigg summary, reasoning)
C = {
 "PPDOy": ("plausible", "", "BiGG: 6 models (iML1515, 3 H. sapiens, C. griseus, M. musculus); only E. coli model is iML1515; links MetaNetX MNXR103108, BioCyc RXN-15743, EC 1.1.1",
   "GPR b0325 = YahK (UniProt P75691, EC 1.1.1.2 NADP-dependent aldehyde reductase); the model reaction is lactaldehyde -> 1,2-propanediol with only a class-level EC (1.1.1); function is broad-specificity but not documented for this substrate"),
 "CELBpts": ("present", "", "BiGG: iML1515, C. difficile, L. lactis, B. subtilis; link MetaNetX MNXR96586",
   "GPR genes b2715 (AscF, UniProt P24241, named 'PTS system arbutin-, cellobiose-, and salicin-specific EIIBC'), b2416 PtsI, b2415 PtsH: a K-12 UniProt entry names the cellobiose PTS"),
 "YUMPS": ("present", "", "BiGG: 19 models, 13 organisms (archaea, protists, fungi, bacteria); only E. coli model iML1515; link MetaNetX MNXR103310",
   "GPR b2165 = PsuG (UniProt P33025, pseudouridine-5'-phosphate glycosidase EC 4.2.1.70), which catalyses uracil + ribose-5-phosphate <=> pseudouridine 5'-phosphate"),
 "NADHPO": ("absent_or_implausible", f"{K}link/eco/ec:1.11.1.1 (empty) ; {K}link/ec/rn:R00090 ; {K}get/ec:1.11.1.1 ; {U}P0AE08 ; {U}P35340",
   "BiGG: iML1515, P. putida KT2440, T. maritima MSB8, L. lactis MG1363; links KEGG R00090, EC 1.11.1.1, Rhea 18509-18512, BioCyc NADH-PEROXIDASE-RXN, MNXR101879, SEED rxn00066",
   "KEGG R00090 maps only to EC 1.11.1.1 and KEGG lists no E. coli K-12 (eco) gene for that EC. The GPR b0605 and b0606 are AhpC (EC 1.11.1.26) and AhpF (EC 1.8.1.-) of UniProt, i.e. a lumped NADH-dependent peroxide reduction assigned to the NADH peroxidase reaction; no K-12 enzyme carries EC 1.11.1.1 (gap-filled/legacy-style assignment, although AhpCF has NADH-dependent peroxide reductase function)"),
 "BGLA1": ("present", "", "BiGG: iML1515, C. difficile, T. maritima, L. lactis, B. subtilis; link MetaNetX MNXR96242",
   "GPR b1734 ChbF, b2716 AscB, b3721 BglB are UniProt K-12 entries named 6-phospho-beta-glucosidase EC 3.2.1.86 (P17411, P24240, P11988)"),
 "DGUNC": ("present", "", "BiGG: 56 models (46 E. coli strain models, 8 Shigella, Y. pestis CO92, G. metallireducens); link MetaNetX MNXR97353",
   "GPR genes b1341 DgcM, b1794 DgcP, b1535 DgcZ, b1025 DgcT, b1490 DosC are UniProt K-12 diguanylate cyclases EC 2.7.7.65"),
 "CDGUNPD": ("present", "", "BiGG: iML1515, Y. pestis CO92, G. metallireducens; link MetaNetX MNXR96524",
   "GPR genes b2503 PdeF, b1489 DosP, b3525 PdeH, b1285 PdeR, b0315 PdeL are UniProt K-12 c-di-GMP phosphodiesterases EC 3.1.4.52"),
 "LDGUNPD": ("plausible", "", "BiGG: iML1515 and G. metallireducens GS-15 only; link MetaNetX MNXR101036",
   "GPR b1285 = PdeR (UniProt P77334, EC 3.1.4.52, cyclic di-GMP phosphodiesterase); the pGpG -> 2 GMP step is not documented for PdeR in the entries checked (EC covers the cyclic substrate)"),
 "DHBSZ3FEabcpp": ("plausible", "", "BiGG: iML1515, Salmonella pan-reactome iYS1720, S. Typhimurium LT2; link MetaNetX MNXR97371",
   "GPR b0588 FepC, b0589 FepG, b0590 FepD, b0592 FepB are the K-12 ferric enterobactin ABC importer (UniProt P23878, P23877, P23876, P0AEL6); the linear Fe-DHBS substrate is a related catecholate siderophore fragment, so the transport is expected but substrate-specific evidence was not checked"),
 "2DGLCptspp": ("plausible", "", "BiGG: iML1515 and Salmonella pan-reactome iYS1720; no external database links",
   "GPR b1817-b1819 ManXYZ (UniProt P69797, P69801, P69805; ManX EC 2.7.1.191) with PtsH/PtsI; web search summaries state that ManXYZ transports 2-deoxyglucose (PMC6872149, not opened in full) "),
 "GNP": ("present", "", "BiGG: iML1515 and E. coli ATCC 8739 (iEC1349_Crooks); no external links",
   "GPR b3715 = YieH (UniProt P31467, named '6-phosphogluconate phosphatase'), b2690 YqaB: K-12 UniProt entry names the reaction"),
 "UGCIAMH": ("present", "", "BiGG: iML1515, E. coli C, E. coli DH5alpha; no external links",
   "GPR b0515 = AllE (UniProt P75713, '(S)-ureidoglycine aminohydrolase', EC 3.5.3.26)"),
 "SHGO": ("plausible", "", "BiGG: iML1515 and P. putida KT2440; no external links",
   "GPR b2660 = LhgD (UniProt P37339, L-2-hydroxyglutarate dehydrogenase EC 1.1.5.13, quinone-dependent); the model reaction uses O2 -> H2O2, a different electron acceptor, so the reaction is a modelling approximation of a real K-12 enzyme"),
 "2HESR": ("present", "https://pmc.ncbi.nlm.nih.gov/articles/PMC3040281", "BiGG: iML1515 and P. putida KT2440; no external links",
   "GPR b2989 YghU and b2302 YfcG (UniProt Q46845 and P77526, GSH-dependent disulfide-bond oxidoreductases EC 1.8.4.-); YghU has measured 2-hydroxyethyl disulfide reductase activity (Stourman 2011, via search summary)"),
 "SELabcpp": ("plausible", "", "BiGG: iML1515 and P. putida KT2440; no external links",
   "GPR b2422 CysA, b2423 CysW, b2424 CysU, b2425 CysP/b3917 Sbp are the K-12 sulfate/thiosulfate ABC importer (UniProt P16676, P0AEB0, P16701, P16700, P0AG78); selenate transport through this system was not verified in a source"),
 "PYK6": ("plausible", "", "BiGG: iML1515, 2 C. griseus models, Recon3D; no external links (name 'RE2954')",
   "GPR b1854 = PykA (UniProt P21599, pyruvate kinase II EC 2.7.1.40); dTDP as substrate is not documented in the entries checked and the reaction carries a generic reaction-number name"),
 "CURR": ("present", "https://pmc.ncbi.nlm.nih.gov/articles/PMC3080977 ; https://pubmed.ncbi.nlm.nih.gov/21467222/", "BiGG: iML1515 and P. putida KT2440; no external links",
   "GPR b1449 = CurA (UniProt P76113, NADPH-dependent curcumin reductase EC 1.3.1.n3); E. coli CurA reduces curcumin to dihydrocurcumin (Hassaninasab 2011 PNAS, via search summary)"),
 "METNA": ("present", "", "BiGG: iML1515 and P. putida KT2440; no external links",
   "GPR b1448 = MnaT (UniProt P76112, 'L-amino acid N-acyltransferase MnaT' EC 2.3.1.-): K-12 entry names the reaction class"),
 "PUACGAMS": ("present", "", "BiGG: iML1515 and S. aureus USA300_TCH1516; no external links",
   "GPR b1021 PgaD and b1022 PgaC (UniProt P69432, P75905; PgaC named 'Poly-beta-1,6-N-acetyl-D-glucosamine synthase'): K-12 entry names the reaction"),
 "DHCURR": ("present", "https://pmc.ncbi.nlm.nih.gov/articles/PMC3080977 ; https://pubmed.ncbi.nlm.nih.gov/21467222/", "BiGG: iML1515 and P. putida KT2440; no external links",
   "GPR b1449 = CurA; the same enzyme performs the second step dihydrocurcumin -> tetrahydrocurcumin (Hassaninasab 2011 PNAS, via search summary)"),
 "4HTHRK": ("plausible", "https://ecmdb.ca/proteins/P00547 ; https://pmc.ncbi.nlm.nih.gov/articles/PMC6532037", "BiGG: 57 models (47 other E. coli strains, 8 Shigella, 2 Salmonella); links MNXR95023, Rhea 28787-28790, BioCyc RXN0-6564, EC 2.7.1",
   "GPR b0003 = ThrB (UniProt P00547, homoserine kinase EC 2.7.1.39; KEGG eco links EC 2.7.1.39 to b0003). ECMDB notes ThrB also phosphorylates gamma-hydroxyl homoserine analogs, but a search found no source establishing 4-hydroxy-L-threonine phosphorylation by ThrB: the reaction fits the PLP pathway of K-12 and is widespread among E. coli strains, but the enzyme assignment is unconfirmed"),
 "FE3DCITexs": ("plausible", "https://pmc.ncbi.nlm.nih.gov/articles/PMC209944 ; https://gowiki.tamu.edu/wiki/index.php/ECOLI:FECA", "BiGG: 'Dicitrate Fe(III) binding (spontaneous)', iML1515 only; no external links",
   "No enzyme (pseudo-gene s0001): spontaneous Fe(III)-citrate complexation is taxon-unspecific chemistry, and K-12 has the FecA/fecABCDE ferric dicitrate import that consumes the complex"),
 "DHGLYH": ("plausible", "https://pmc.ncbi.nlm.nih.gov/articles/PMC2820752 ; https://gowiki.tamu.edu/wiki/index.php/ECOLI:THIH", "BiGG: 'Dehydroglycine Hydratase', iML1515 only; no external links",
   "No enzyme (pseudo-gene s0001): K-12 ThiH makes dehydroglycine for thiamine synthesis, and its hydrolysis to glyoxylate + NH3 is described as in situ/spontaneous; no database entry for the reaction itself"),
}
assert set(todo.index) == set(C), (set(todo.index) ^ set(C))
rows = []
for rid, r in todo.iterrows():
    v, extra, bigg, why = C[rid]
    genes = [g for g in r.gpr.replace("(", " ").replace(")", " ").split() if g.startswith("b") and g in up.index]
    ups = " ; ".join(f"{g}:{up.loc[g,'protein']} ({up.loc[g,'accession']}{', EC '+up.loc[g,'ec'] if up.loc[g,'ec'] else ''})" for g in genes)
    xr = r.xref_summary if r.xref_summary != "none" else "none beyond the BiGG id"
    src = [B(rid)] + ([f"{U}{up.loc[g,'accession']}" for g in genes[:3]]) + ([extra] if extra else [])
    rows.append({"id": rid, "class": r.reaction_class, "group": r.group, "final_category": r.final_category,
                 "cross_references_checked": f"bigg.reaction:{rid}; {xr}", "bigg_check": bigg, "uniprot_k12_gene_products": ups or "none (pseudo-gene s0001)",
                 "verdict": v, "sources": " ; ".join(src), "note": why})
v = pd.DataFrame(rows)
assert (v["class"] == "metabolic").all() and v.verdict.isin(["present", "plausible", "absent_or_implausible", "unclear"]).all() and len(v) == len(todo)
v.to_csv(RES / "unmatched_verdicts.csv", index=False)
print(v.verdict.value_counts().to_dict()); print(v[["id", "verdict"]].to_string())
