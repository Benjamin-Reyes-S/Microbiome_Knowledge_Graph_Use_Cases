#!/bin/bash
# STEP 1: start Neo4j ENTERPRISE from the dump (first start loads it) and wait until it is healthy.
set -euo pipefail
source "$(dirname "$0")/common.sh"
mkdir -p "$KG_DATA_DIR/data" "$KG_DATA_DIR/logs" "$KG_DATA_DIR/tmp"; chmod 1777 "$KG_DATA_DIR/tmp"
cd "$ROOT/01_neo4j"
docker compose --env-file ../.env up -d neo4j
echo "waiting for health ..."
until [ "$(docker inspect -f '{{.State.Health.Status}}' "$NEO4J_CONTAINER")" = healthy ]; do sleep 5; done
echo "$NEO4J_CONTAINER is healthy (HTTP :${NEO4J_HTTP_PORT:-8064}, Bolt :${NEO4J_BOLT_PORT:-8067})"
