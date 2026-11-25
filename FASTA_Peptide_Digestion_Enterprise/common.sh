# Shared settings, sourced by the step scripts. Values come from ./.env (override by exporting before calling).
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
set -a; [ -f "$ROOT/.env" ] && . "$ROOT/.env"; set +a
export PIPELINE_WORK_DIR="${PIPELINE_WORK_DIR:-$ROOT/work}"
export NEO4J_CONTAINER="${NEO4J_CONTAINER:-kg_neo4j_ent}"                  # Enterprise container (the Community one is kg_neo4j)
export NEO4J_HTTP_URL="${NEO4J_HTTP_URL:-http://localhost:${NEO4J_HTTP_PORT:-8064}}"   # host port of the neo4j service (HTTP)
export CYPHER_SHELL_CMD="${CYPHER_SHELL_CMD:-docker exec -i $NEO4J_CONTAINER cypher-shell}"
export PYTHONPATH="$ROOT${PYTHONPATH:+:$PYTHONPATH}"                      # the peptide_pipeline package (stdlib only)
case "$(readlink -f "$PIPELINE_WORK_DIR")" in
  /mnt/vdb/*) ;;
  *) echo "ERROR: PIPELINE_WORK_DIR=$PIPELINE_WORK_DIR is not on /mnt/vdb" >&2; exit 1 ;;
esac
case "$(readlink -f "${KG_DATA_DIR:-/nonexistent}")" in
  */FASTA_Peptide_Digestion/neo4j_data*) echo "ERROR: KG_DATA_DIR points at the live Community DB" >&2; exit 1 ;;
esac
mkdir -p "$PIPELINE_WORK_DIR"
pipeline() { python3 -m peptide_pipeline ${PIPELINE_ARGS:-} "$@"; }
