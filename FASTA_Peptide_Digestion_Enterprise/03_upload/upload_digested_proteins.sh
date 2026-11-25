#!/bin/bash
# STEP 3 (ENTERPRISE): bulk-load the digested peptides with `neo4j-admin database import incremental`
# instead of LOAD CSV. The DB must be OFFLINE during the import, so the service is stopped and restarted.
#   input : $PIPELINE_WORK_DIR/out (read only)   output: Peptide nodes + HAS_PEPTIDE edges in the Enterprise DB
# Env: PREP_PARALLEL (gzip jobs, default 12), IMPORT_MAX_MEMORY (default 24g), IMPORT_THREADS (default 2), BATCHES (default 8), DRY_RUN=1 (print the command only).
# Verified: existing :Protein nodes are matched by the edges (none created/duplicated); batching tested on work_sample (see IMPORT_STAGES_AND_BATCHING.md).
set -euo pipefail
source "$(dirname "$0")/../common.sh"
cd "$ROOT"
[ -f "$PIPELINE_WORK_DIR/plan.json" ] && [ -d "$PIPELINE_WORK_DIR/out/nodes" ] || { echo "ERROR: run step 2 first" >&2; exit 1; }
[ "$NEO4J_CONTAINER" = kg_neo4j_ent ] || { echo "ERROR: expected kg_neo4j_ent, got $NEO4J_CONTAINER" >&2; exit 1; }

pipeline prepare-import --parallel "${PREP_PARALLEL:-12}"

cd "$ROOT/01_neo4j"
COMPOSE=(docker compose --env-file ../.env)
STATE="$PIPELINE_WORK_DIR/state_import"; mkdir -p "$STATE"
BATCHES="${BATCHES:-8}"

# --- batch plan: bucket b holds ALL occurrences of its peptides (crc32(peptide) % N, see stages.py), so the node file
# bNNN.tsv.gz and its edge files bNNN_pMMM.tsv.gz are self-contained. A batch = a contiguous range of buckets. Edges point
# to EXISTING :Protein nodes (matched through the anchor in headers/protein_group), never to peptides of another batch.
mapfile -t BUCKETS < <(ls "$PIPELINE_WORK_DIR/import/nodes" | sed -n 's/^\(b[0-9]\{3\}\)\.tsv\.gz$/\1/p' | sort)
NB=${#BUCKETS[@]}; [ "$NB" -gt 0 ] || { echo "ERROR: no node files in import/nodes" >&2; exit 1; }
[ "$BATCHES" -ge 1 ] && [ "$BATCHES" -le "$NB" ] || { echo "ERROR: BATCHES must be 1..$NB" >&2; exit 1; }
# a batch plan must never change once a batch has been imported (re-importing a bucket would duplicate its edges)
if [ -f "$STATE/upload_batches.plan" ] && [ "$(cat "$STATE/upload_batches.plan")" != "$BATCHES" ]; then
  echo "ERROR: batches were started with BATCHES=$(cat "$STATE/upload_batches.plan"), got $BATCHES" >&2; exit 1; fi

batch_cmd() {  # $1 = batch index (0-based); fills IMPORT=(...) for that batch's bucket range
  local k=$1 lo hi ids
  lo=$(( k * NB / BATCHES )); hi=$(( (k + 1) * NB / BATCHES ))   # [lo, hi)
  ids=$(printf '%s|' "${BUCKETS[@]:lo:hi-lo}"); ids="(${ids%|})"
  IMPORT=("${COMPOSE[@]}" run --rm --no-deps neo4j
    neo4j-admin database import incremental neo4j
    --force --stage=all --skip-duplicate-nodes --delimiter='\t' --id-type=string
    --max-off-heap-memory="${IMPORT_MAX_MEMORY:-24g}"
    --threads="${IMPORT_THREADS:-2}"
    --nodes="Peptide=/import/headers/nodes.tsv,/import/nodes/${ids}\.tsv\.gz"
    --nodes='Protein=/import/headers/protein_group.tsv,/import/headers/protein_group\.tsv\.gz'
    --relationships="HAS_PEPTIDE=/import/headers/edges.tsv,/import/edges/${ids}_p[0-9]+\.tsv\.gz")
}
if [ "${DRY_RUN:-0}" = 1 ]; then
  echo "$NB buckets in $BATCHES batches"; batch_cmd 0; printf '%q ' "${IMPORT[@]}"; echo; exit 0; fi

# --schema is NOT supported on a record-format store ("Applying schema changes incrementally in record format is not
# supported"), so create the (still empty -> instant) Peptide constraint/index on the running server BEFORE the first import.
if [ ! -f "$STATE/upload_schema.done" ]; then
  "${COMPOSE[@]}" up -d neo4j
  until [ "$(docker inspect -f '{{.State.Health.Status}}' "$NEO4J_CONTAINER")" = healthy ]; do sleep 5; done
  docker exec -i "$NEO4J_CONTAINER" cypher-shell --non-interactive < schema.cypher
  touch "$STATE/upload_schema.done"
fi
"${COMPOSE[@]}" stop neo4j          # incremental import requires the database to be offline
echo "$BATCHES" > "$STATE/upload_batches.plan"

for ((k = 0; k < BATCHES; k++)); do
  tag=$(printf 'batch%03d' "$k")
  [ -f "$STATE/upload_$tag.done" ] && { echo "$tag: already imported, skipping"; continue; }
  if [ -f "$STATE/upload_$tag.started" ]; then
    # Crashed batch (OOM etc.). incremental builds the new data in its own directory databases/neo4j-incremental-*; the
    # original DB is only written by the final merge. So: if the original DB is untouched since the batch started, throw
    # the half-built directory away and run the batch again. Otherwise (crash during merge?) stop for a manual check.
    DBDIR="$KG_DATA_DIR/data/databases/neo4j"
    if [ -n "$(find "$DBDIR" -newer "$STATE/upload_$tag.started" -print -quit)" ]; then
      echo "ERROR: $tag crashed AND the original DB was modified after it started (merge?). Check/restore the DB, then" >&2
      echo "       delete $STATE/upload_$tag.started to retry (see IMPORT_STAGES_AND_BATCHING.md)" >&2; exit 1; fi
    echo "$tag: previous attempt crashed, original DB untouched -> removing its leftover build dir and retrying"
    docker run --rm --user 0 --entrypoint sh -v "$KG_DATA_DIR/data:/data" kg-neo4j:2026.08.1 \
      -c 'rm -rf /data/databases/neo4j-incremental-*'
  fi
  touch "$STATE/upload_$tag.started"
  batch_cmd "$k"
  echo "$tag: buckets ${BUCKETS[$(( k * NB / BATCHES ))]} .. ${BUCKETS[$(( (k + 1) * NB / BATCHES - 1 ))]}  $(date -Is)"
  "${IMPORT[@]}"
  touch "$STATE/upload_$tag.done"
done

"${COMPOSE[@]}" up -d neo4j
echo "waiting for health ..."
until [ "$(docker inspect -f '{{.State.Health.Status}}' "$NEO4J_CONTAINER")" = healthy ]; do sleep 5; done
cd "$ROOT"
pipeline verify
echo "STEP 3 done"
