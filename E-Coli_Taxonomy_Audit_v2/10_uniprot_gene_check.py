"""Public UniProt REST lookup (E. coli K-12, taxon 83333) of the GPR genes of the unrescued metabolic reactions: protein name, EC, accession.
Network: rest.uniprot.org only (public external database). Output: results/unmatched_uniprot_genes.csv"""
import re, json, urllib.request, urllib.parse
from pathlib import Path
import pandas as pd
HERE = Path(__file__).resolve().parent
RES = next(HERE.glob("KG_*")) / "results"
cl = pd.read_csv(RES / "unmatched_classified.csv", dtype=str, keep_default_na=False)
cl = cl[cl.rescued == "False"]
genes = sorted({g for s in cl.gpr for g in re.findall(r"\bb\d{4}\b", s)})
rows = []
for g in genes:
    q = f"(gene_exact:{g}) AND (organism_id:83333)"
    url = "https://rest.uniprot.org/uniprotkb/search?" + urllib.parse.urlencode({"query": q, "format": "json", "size": 1, "fields": "accession,gene_names,protein_name,ec,reviewed"})
    d = json.load(urllib.request.urlopen(url, timeout=30))["results"]
    if d:
        x = d[0]; pn = x["proteinDescription"].get("recommendedName", x["proteinDescription"].get("submissionNames", [{}])[0] if "submissionNames" in x["proteinDescription"] else {})
        name = pn.get("fullName", {}).get("value", "")
        ec = ";".join(e["value"] for e in pn.get("ecNumbers", []))
        rows.append(dict(gene=g, accession=x["primaryAccession"], gene_names=";".join(n.get("geneName", {}).get("value", "") for n in x.get("genes", [])),
                         protein=name, ec=ec, reviewed=x["entryType"], url=f"https://rest.uniprot.org/uniprotkb/{x['primaryAccession']}"))
    else:
        rows.append(dict(gene=g, accession="", gene_names="", protein="", ec="", reviewed="", url=url))
pd.DataFrame(rows).to_csv(RES / "unmatched_uniprot_genes.csv", index=False)
print(pd.DataFrame(rows)[["gene", "accession", "gene_names", "protein", "ec"]].to_string())
