# MicrobiomeKG use cases

Read-only analyses that test the MicrobiomeKG (Neo4j) against external references, or against what you get without it, plus the pipeline
that extends the KG with peptides. Model audits can be repeated against **different KG versions** (one Neo4j instance per version, selected by port).

| Folder | Question |
|---|---|
| `MPA_Pathway_Tool_Comparisson/` | Do the MPA_Pathway_Tool results (Walke et al. 2021) agree with the KG? |
| `Human-GEM_Taxonomy_Audit/` | Which Human-GEM reactions, genes and metabolites does the KG connect to *Homo sapiens* (`NCBITaxon:9606`)? |
| `E-Coli_Taxonomy_Audit/` | Same audit for the *E. coli* model iML1515 against *E. coli* K-12 MG1655 |
| `MitoCore-Human-GEM_Audit/` | Same audit for the human mitochondrial model MitoCore |
| `Human-GEM_Taxonomy_Audit/cross_reference_parsing/` | How far do public web APIs (KEGG, UniProt, Rhea, BiGG, ...) get on the same question, without the KG? |
| `FASTA_Peptide_Digestion_Enterprise/` | Add tryptic `Peptide` nodes and `HAS_PEPTIDE` edges to the KG (needs Neo4j **Enterprise**) |

## Requirements
- **KG** (use cases 1-4): Neo4j HTTP endpoint `http://localhost:<port>/db/neo4j/tx/commit`, user `neo4j`, empty password. Queries are read-only.
  Check it answers: `curl -s -m 10 -u neo4j: -H 'Content-Type: application/json' -d '{"statements":[{"statement":"RETURN 1"}]}' localhost:<port>/db/neo4j/tx/commit`
- **Python:** the MPA pipeline needs pandas, numpy, matplotlib, scipy. The Human-GEM-based pipelines also need COBRApy and use the virtual
  environment `Human-GEM_Taxonomy_Audit/.env/`.
- **Internet** (cross-reference parsing only): KEGG, UniProt, Rhea, BiGG, NCBI, Ensembl, HGNC and Reactome APIs.
- Original inputs are never modified; every pipeline writes to its own `results/` and `figures/`.

## 1. MPA pathway tool vs. KG
Compares KEGG modules M00377 / M00567 / M00357 and the paper's protein mapping with the KG (module and reaction level). Run in order:
```bash
cd MPA_Pathway_Tool_Comparisson
for s in 0[1-5]_*.py; do python "$s"; done
```
Outputs: `results/*.csv`, `figures/*.png`. Method: `WALKTHROUGH.md`.

## 2. Model taxonomy audits (Human-GEM, E. coli iML1515, MitoCore)
Each model is matched strictly to the KG (reactions, genes, metabolites by taxon), unmatched entities are then rescued by weaker routes
and profiled by identifier type. Each folder has an `organizer.sh` that takes the Neo4j HTTP port as its only argument and runs all steps:
```bash
cd Human-GEM_Taxonomy_Audit      # or E-Coli_Taxonomy_Audit / MitoCore-Human-GEM_Audit
./organizer.sh 8034              # port of the KG version to audit; run again with another port to compare versions
```
Outputs go to `<folder>/KG_port<port>/{data,results,figures}`, so different KG versions never overwrite each other. Compare versions via
`KG_port<a>/results/match_summary.csv` vs `KG_port<b>/results/match_summary.csv`. Background: `SKILL.md` / `PLAN.md` in each folder.

## 3. Cross-reference parsing without the KG
Classifies the same Human-GEM entities to human by chaining public APIs (about 15,000 requests, roughly 2 h; cached in `data/api_cache.sqlite`, so re-runs are free).
```bash
cd Human-GEM_Taxonomy_Audit/cross_reference_parsing
for s in 0[1-5]_*.py; do ../.env/bin/python -W ignore -u "$s"; done
```
Requires the Human-GEM audit (use case 2) to have been run first. **Not updated for versioned outputs:** it still reads `../results/` (now `../legacy/results/`);
point `PARENT_RESULTS` in its `common.py` at `legacy/results` or a `KG_port*/results` folder before re-running.

## 4. Peptide digestion and import (`FASTA_Peptide_Digestion_Enterprise/`)
Digests every `Protein` sequence in the KG (trypsin, up to 2 missed cleavages, length 7-30) and adds `Peptide` nodes (about 5 billion) and `HAS_PEPTIDE`
edges (about 10 billion) to the KG.

**Requires Neo4j Enterprise** (licence accepted in `.env`, image `kg-neo4j:2026.08.1`). The upload step does not use Cypher `MATCH`/`LOAD CSV`; it uses the direct
bulk command `neo4j-admin database import incremental`, which is an Enterprise-only feature and needs the database **offline** during the import (the script stops and restarts the service).
New edges attach to the existing `Protein` nodes, which are matched by id and not duplicated.

Setup: `cp .env.example .env` and set `KG_DUMP_FILE` (KG dump), `KG_DATA_DIR` (new empty directory, about 1 TB, not the Community database) and `PIPELINE_WORK_DIR`
(on `/mnt/vdb`). `work/` is a symbolic link to the pre-processed digested TSV files; those files are not in git.

```bash
tmux new -s peptides
cd FASTA_Peptide_Digestion_Enterprise
./start_neo4j.sh                                                              # 1. load the dump into Neo4j Enterprise, wait until healthy
./02_digest/digest_proteins.sh 2>&1 | tee work/digest.log                     # 2. read Proteins over HTTP, digest, write TSVs (resumable)
./03_upload/upload_digested_proteins.sh 2>&1 | tee work/upload.log            # 3. bulk-import in batches, then verify counts
```
- Step 3 runs in `BATCHES` independent batches (default 8) so memory stays bounded; rerun the same command to resume after a crash (finished batches are skipped).
  Do not change `BATCHES` once started. `DRY_RUN=1` prints the import command without running it.
- Progress, from a second terminal: `./monitor_import.sh`.
- Details: `SUMMARY.md` (overview), `IMPORT_STAGES_AND_BATCHING.md`, `neo4j_import.md`.

## Reading the results
- Results are CSVs in each `results/`, figures in each `figures/`.
- "Not mapped" and "no KG evidence" are findings, not errors: transport, exchange and pseudo-reactions are expected to lack KEGG ids.
- Do not mix numbers across pipelines or KG versions unless the folder says they are comparable (`Human-GEM_Taxonomy_Audit/legacy/` was produced against a wrong KG).
