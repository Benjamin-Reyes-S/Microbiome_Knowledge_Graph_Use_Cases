#!/bin/bash
# Progress monitor for step 3 (batched incremental import). Run it in a SECOND terminal; read-only, changes nothing.
#   ./monitor_import.sh          refresh every 30 s (Ctrl-C to stop)     INTERVAL=10 ./monitor_import.sh
#   ONCE=1 ./monitor_import.sh   print once and exit
source "$(dirname "$0")/common.sh"
STATE="$PIPELINE_WORK_DIR/state_import"
DBS="$KG_DATA_DIR/data/databases"
INTERVAL="${INTERVAL:-30}"
GiB() { awk -v b="${1:-0}" 'BEGIN{printf "%.1f GiB", b/2^30}'; }
dur() { local s=$1; printf '%dh %02dm %02ds' $((s/3600)) $((s%3600/60)) $((s%60)); }

show() {
  local plan total done started now
  now=$(date +%s)
  plan=$(cat "$STATE/upload_batches.plan" 2>/dev/null || echo "${BATCHES:-?}")
  done=$(ls "$STATE"/upload_batch*.done 2>/dev/null | wc -l)
  echo "=== import monitor $(date '+%F %T') ==="
  echo "batches: $done / $plan done"
  for ((k = 0; k < ${plan//[^0-9]/0}; k++)); do
    t=$(printf 'batch%03d' "$k"); f="$STATE/upload_$t"
    if   [ -f "$f.done" ];    then echo "  $t  DONE     took $(dur $(( $(stat -c %Y "$f.done") - $(stat -c %Y "$f.started" 2>/dev/null || stat -c %Y "$f.done") )))"
    elif [ -f "$f.started" ]; then echo "  $t  RUNNING  for $(dur $(( now - $(stat -c %Y "$f.started") )))  (or CRASHED: see below)"
    else                           echo "  $t  waiting"; fi
  done
  echo
  # the importer container = a 'neo4j-admin database import' process of our image
  local c
  # compose names the one-off container <project>-neo4j-run-<id> (the server is kg_neo4j_ent)
  c=$(docker ps --format '{{.ID}} {{.Names}}' | awk '/-neo4j-run-/{print $1; exit}')
  if [ -n "$c" ]; then
    echo "importer container $c  ($(docker ps --filter id=$c --format '{{.Status}}'))"
    docker stats --no-stream --format '  mem {{.MemUsage}} ({{.MemPerc}})   cpu {{.CPUPerc}}' "$c"
    echo "  stage / progress (last lines of its log):"
    docker logs --tail 400 "$c" 2>&1 | tr '\r' '\n' \
      | grep -E "Importing|Linking|Relationship|Node import|\(./4\)|Post|Estimated required|[0-9]+%|IMPORT DONE|rror" | tail -4 | cut -c1-150 | sed 's/^/    /'
  else
    echo "importer container: none running (done, between batches, or crashed)"
  fi
  echo
  echo "host RAM:  $(free -g | awk '/^Mem:/{print "used "$3" G, available "$7" G of "$2" G"}')"
  echo "host disk: $(df -h "$KG_DATA_DIR" | awk 'NR==2{print $4" free on "$1" ("$5" used)"}')"
  echo "original DB $(du -sh "$DBS/neo4j" 2>/dev/null | cut -f1)   scratch build dirs:"
  du -sh "$DBS"/neo4j-incremental-* 2>/dev/null | sed 's/^/    /' || true
  [ -z "$(ls -d "$DBS"/neo4j-incremental-* 2>/dev/null)" ] && echo "    (none)"
  echo
  local oom
  oom=$(journalctl -k --since "-2 days" 2>/dev/null | grep -E "Out of memory: Killed" | tail -1)
  [ -n "$oom" ] && echo "LAST KERNEL OOM KILL: $oom" || echo "no kernel OOM kill in the last 2 days"
  echo "container exit codes: $(docker ps -a --filter ancestor=kg-neo4j:2026.08.1 --format '{{.Names}}: {{.Status}}' | head -3 | tr '\n' ';')"
}

if [ "${ONCE:-0}" = 1 ]; then show; exit 0; fi
while true; do clear; show; sleep "$INTERVAL"; done
