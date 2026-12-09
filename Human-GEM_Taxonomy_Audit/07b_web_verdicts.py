"""Per-reaction external-database check for the unmatched METABOLIC reactions WITHOUT target-taxon rescue (Human-GEM, Homo sapiens 9606).
Cross-references come from results/unmatched_classified.csv (extracted from Human-GEM.xml). Each reaction is checked one by one against public
databases only (Reactome ContentService, BiGG API, UniProt REST, KEGG REST). Rescued reactions are skipped (user decision).
Verdict rules: present = Reactome event of Homo sapiens, or a fully specified EC / Rhea id with reviewed human UniProt entries, or KEGG human gene link;
plausible = BiGG reaction in a Homo sapiens BiGG model (no independent enzyme link), or partial EC (x.x.x.-) with reviewed human enzymes;
absent_or_implausible = EC/Rhea/KEGG checked, no human enzyme and no human BiGG model/Reactome event; unclear = no checkable cross-reference
(only MetaNetX/SEED/VMH ids, or none) or lookups failed. Output: results/unmatched_verdicts.csv"""
import json, sys, time, re, urllib.request, urllib.parse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import pandas as pd

HERE = Path(__file__).resolve().parent
R = HERE / "KG_port8044" / "results"
CACHE = Path(sys.argv[1]) / "web_cache.json"
cache = json.loads(CACHE.read_text()) if CACHE.exists() else {}
HUMAN_BIGG = {"RECON1", "Recon3D", "iAB_RBC_283", "iAT_PLT_636", "iHuman"}


def get(url, hdr=False):
    if url in cache:
        return cache[url]
    for i in range(3):
        try:
            rq = urllib.request.Request(url, headers={"User-Agent": "reaction-plausibility-check/1.0"})
            with urllib.request.urlopen(rq, timeout=40) as r:
                v = {"status": r.status, "body": r.read().decode("utf-8", "replace")[:20000], "total": r.headers.get("x-total-results")}
            break
        except urllib.error.HTTPError as e:
            v = {"status": e.code, "body": "", "total": None}
            if e.code in (400, 404, 403):
                break
        except Exception as e:
            v = {"status": 0, "body": str(e), "total": None}
        time.sleep(1 + i)
    cache[url] = v
    return v


def uni(q):
    url = "https://rest.uniprot.org/uniprotkb/search?" + urllib.parse.urlencode({"query": q, "size": 1, "format": "list"})
    v = get(url)
    return url, (int(v["total"]) if v["total"] is not None and v["status"] == 200 else None)


def check(row):
    f, urls = [], []   # f: list of (kind, level, text)
    for rid in [x for x in row.reactome_model.split(";") if x]:
        url = f"https://reactome.org/ContentService/data/query/{rid}"
        v = get(url); urls.append(url)
        sp_ = None
        if v["status"] == 200:
            try: sp_ = json.loads(v["body"]).get("speciesName")
            except Exception:
                mm = re.search(r'"speciesName"\s*:\s*"([^"]+)"', v["body"]); sp_ = mm.group(1) if mm else None
            if sp_ is None:
                mm = re.search(r'"speciesName"\s*:\s*"([^"]+)"', v["body"]); sp_ = mm.group(1) if mm else None
        if sp_ == "Homo sapiens": f.append(("reactome", "present", f"Reactome {rid} is a Homo sapiens event"))
        elif sp_: f.append(("reactome", "other", f"Reactome {rid} species {sp_}"))
        else: f.append(("reactome", "fail", f"Reactome {rid} not retrievable (HTTP {v['status']})"))
    for b in [x for x in row.bigg.split(";") if x]:
        url = f"https://bigg.ucsd.edu/api/v2/universal/reactions/{urllib.parse.quote(b)}"
        v = get(url); urls.append(url)
        if v["status"] == 200:
            try:
                models = json.loads(v["body"]).get("models_containing_reaction", [])
            except Exception:
                models = [{"organism": o, "bigg_id": g} for o, g in re.findall(r'"organism": "([^"]+)", "bigg_id": "([^"]+)"', v["body"])]
            hm = sorted({x["bigg_id"] for x in models if x["organism"] == "Homo sapiens"})
            f.append(("bigg", "plausible" if hm else "other", f"BiGG {b}: human models {','.join(hm) or 'none'} (of {len(models)} models)"))
        elif v["status"] == 404: f.append(("bigg", "other", f"BiGG {b}: no universal entry (404)"))
        else: f.append(("bigg", "fail", f"BiGG {b} HTTP {v['status']}"))
    for e in [x.replace("EC:", "") for x in row.ec.split(";") if x]:
        partial = "-" in e
        q = f"ec:{e.replace('-', '*')}" if partial else f"ec:{e}"
        url, n = uni(f"{q} AND organism_id:9606 AND reviewed:true"); urls.append(url + f"  [UniProt EC {e}, human reviewed]")
        if n is None: f.append(("ec", "fail", f"UniProt EC {e} lookup failed"))
        elif n > 0: f.append(("ec", "plausible" if partial else "present", f"EC {e}: {n} reviewed human UniProt entries" + (" (partial EC, class-level)" if partial else "")))
        else:
            f.append(("ec", "other", f"EC {e}: no reviewed human UniProt entry"))
        if not partial:
            url = f"https://rest.kegg.jp/link/hsa/ec:{e}"; v = get(url); urls.append(url)
            if v["status"] == 200 and v["body"].strip(): f.append(("ec", "present", f"KEGG ec:{e} links to {len(v['body'].strip().splitlines())} hsa genes"))
    for rh in [x for x in row.rhea.split(";") if x]:
        url, n = uni(f"rhea:{rh} AND organism_id:9606 AND reviewed:true"); urls.append(url + f"  [UniProt Rhea {rh}, human reviewed]")
        if n is None: f.append(("rhea", "fail", f"UniProt Rhea {rh} lookup failed"))
        elif n > 0: f.append(("rhea", "present", f"Rhea {rh}: {n} reviewed human UniProt entries"))
        else: f.append(("rhea", "other", f"Rhea {rh}: no reviewed human UniProt entry"))
    for k in [x.replace("KEGG:", "") for x in row.kegg_reaction.split(";") if x]:
        url = f"https://rest.kegg.jp/get/{k}"; v = get(url); urls.append(url)
        if v["status"] != 200: f.append(("kegg", "fail", f"KEGG {k} HTTP {v['status']}")); continue
        ecs = re.findall(r"ENZYME\s+(.+)", v["body"]); ecs = ecs[0].split() if ecs else []
        hits = 0
        for e in ecs:
            u2 = f"https://rest.kegg.jp/link/hsa/ec:{e}"; v2 = get(u2); urls.append(u2)
            if v2["status"] == 200 and v2["body"].strip(): hits += 1
        orth = "ORTHOLOGY" in v["body"]
        if hits: f.append(("kegg", "present", f"KEGG {k}: enzyme(s) {' '.join(ecs)}, {hits} with hsa genes"))
        else: f.append(("kegg", "other", f"KEGG {k}: enzymes {' '.join(ecs) or 'none'}; no hsa gene link; orthology {'listed' if orth else 'absent'}"))
    return f, urls


c = pd.read_csv(R / "unmatched_classified.csv", dtype=str, keep_default_na=False)
rows_all = c.copy()
todo = c[c.rescue_status == "none"]
res = {}
with ThreadPoolExecutor(4) as ex:
    for r, out in zip(todo.itertuples(), ex.map(check, list(todo.itertuples()))):
        res[r.reaction] = out
CACHE.write_text(json.dumps(cache))

recs = []
cls = dict(zip(c.reaction, c["class"]))
for r in todo.itertuples():
    f, urls = res[r.reaction]
    lvl = [x[1] for x in f]
    xr = "; ".join(x for x in [f"KEGG:{r.kegg_reaction}" if r.kegg_reaction else "", f"EC:{r.ec}" if r.ec else "", f"Rhea:{r.rhea}" if r.rhea else "", f"BiGG:{r.bigg}" if r.bigg else "",
                              f"Reactome:{r.reactome_model}" if r.reactome_model else "", f"MetaNetX:{r.metanetx}" if r.metanetx else "", f"SEED:{r.seed}" if r.seed else "", f"VMH:{r.vmh}" if r.vmh else ""] if x) or "none"
    if "present" in lvl: v = "present"
    elif "plausible" in lvl: v = "plausible"
    elif "other" in lvl and "fail" not in lvl: v = "absent_or_implausible"
    else: v = "unclear"
    if not f and r.metanetx: note_extra = " MetaNetX/SEED/VMH ids exist but were not looked up (no organism-specific access)."
    else: note_extra = ""
    why = [x[2] for x in f] or ["no checkable cross-reference (KEGG/EC/Rhea/BiGG/Reactome)"]
    recs.append({"reaction": r.reaction, "class": cls[r.reaction], "group": r.group, "cross-references checked": xr, "verdict": v,
                 "sources": " | ".join(urls) if urls else "none", "note": " ; ".join(why) + note_extra})
vd = pd.DataFrame(recs)
assert set(vd["class"]) == {"metabolic"} and set(vd.reaction) == set(todo.reaction) and len(vd) == len(todo)
vd.to_csv(R / "unmatched_verdicts.csv", index=False)
print(vd.verdict.value_counts()); print(pd.crosstab(vd.group, vd.verdict))
