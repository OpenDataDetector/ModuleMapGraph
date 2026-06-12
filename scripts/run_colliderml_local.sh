#!/usr/bin/env bash
# Run ModuleMapCreatorColliderML.exe on N ColliderML Parquet shards in parallel
# on the local machine, then merge all per-shard module maps.
#
# Usage:
#   ./run_colliderml_local.sh [N_SHARDS] [OUTPUT_DIR] [MM_NAME] [-- EXE_OPTS...]
#
#   N_SHARDS   number of shards to process, 1-1000  (default: 1000)
#   OUTPUT_DIR directory for per-shard ROOT files    (default: ./mm_colliderml)
#   MM_NAME    base name for the merged output        (default: colliderml_mm)
#   EXE_OPTS   any extra options forwarded verbatim to ModuleMapCreatorColliderML.exe
#              (everything after the optional -- separator, e.g. -- --max-eta 4.0)
#
# Environment overrides:
#   COLLIDERML_ROOT  path to CERN__ColliderML-Release-1/ (default: ~/eos/data/colliderml/CERN__ColliderML-Release-1)
#   HITS_DIR         override hits parquet directory directly
#   PARTS_DIR        override particles parquet directory directly
#   NJOBS            parallel jobs (default: 64)
#   PTCUT            --min-pt-cut in GeV (default: 1.0)
#   NHITS            --min-nhits (default: 3)

set -euo pipefail

N_SHARDS=${1:-1000}
OUTDIR=$(realpath "${2:-./mm_colliderml}")
MM_NAME=${3:-colliderml_mm}

# Collect extra exe options: everything after the optional -- separator
shift 3 2>/dev/null || shift $#
[[ "${1-}" == "--" ]] && shift
EXTRA_OPTS=("$@")

NJOBS=${NJOBS:-64}
PTCUT=${PTCUT:-1.0}
NHITS=${NHITS:-3}

REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
ENV_SCRIPT=$HOME/actsdev/main/run_in_env.sh
EXE=$REPO_DIR/build/CPU/ModuleMapCreatorColliderML.exe
MERGER=$REPO_DIR/build/CPU/ModuleMapFileMergerDouble.exe

COLLIDERML_ROOT=${COLLIDERML_ROOT:-$HOME/eos/data/colliderml/CERN__ColliderML-Release-1}
HITS_DIR=${HITS_DIR:-$COLLIDERML_ROOT/ttbar_pu200_tracker_hits/data/ttbar_pu200_tracker_hits}
PARTS_DIR=${PARTS_DIR:-$COLLIDERML_ROOT/ttbar_pu200_particles/data/ttbar_pu200_particles}

# --- sanity checks ---
[[ -x $EXE ]]       || { echo "Error: $EXE not found — did you build?"; exit 1; }
[[ -x $MERGER ]]    || { echo "Error: $MERGER not found."; exit 1; }
[[ -d $HITS_DIR ]]  || { echo "Error: hits dir not found: $HITS_DIR"; exit 1; }
[[ -d $PARTS_DIR ]] || { echo "Error: particles dir not found: $PARTS_DIR"; exit 1; }
command -v parallel >/dev/null || { echo "Error: gnu parallel not found."; exit 1; }

(( N_SHARDS >= 1 && N_SHARDS <= 1000 )) \
    || { echo "Error: N_SHARDS must be 1-1000 (got $N_SHARDS)."; exit 1; }

mkdir -p "$OUTDIR"

echo "=== ColliderML module map builder ==="
echo "  Shards     : $N_SHARDS (indices 0 – $((N_SHARDS-1)))"
echo "  Parallel   : $NJOBS jobs"
echo "  Output dir : $OUTDIR"
echo "  MM output  : $MM_NAME"
echo "  Options    : --min-pt-cut $PTCUT  --min-nhits $NHITS${EXTRA_OPTS:+ ${EXTRA_OPTS[*]}}"
echo

# --- export everything the worker function needs ---
# EXTRA_OPTS_STR serialises the array so it survives the parallel subshell
EXTRA_OPTS_STR=$(printf '%q ' "${EXTRA_OPTS[@]+"${EXTRA_OPTS[@]}"}")
export ENV_SCRIPT EXE HITS_DIR PARTS_DIR OUTDIR PTCUT NHITS EXTRA_OPTS_STR

run_shard() {
    local idx=$1
    # Re-expand the serialised extra options safely
    eval "local -a extra=(${EXTRA_OPTS_STR})"
    "$ENV_SCRIPT" "$EXE" \
        --input-hits-colliderml      "$HITS_DIR/train-${idx}-of-01000.parquet" \
        --input-particles-colliderml "$PARTS_DIR/train-${idx}-of-01000.parquet" \
        --output-module-map          "$OUTDIR/shard_${idx}" \
        --min-pt-cut "$PTCUT" \
        --min-nhits  "$NHITS" \
        "${extra[@]+"${extra[@]}"}" \
        > "$OUTDIR/log_${idx}.txt" 2>&1
}
export -f run_shard

# --- run ---
seq -f "%05g" 0 $((N_SHARDS - 1)) \
    | parallel \
        --jobs "$NJOBS" \
        --eta \
        --joblog "$OUTDIR/parallel.log" \
        run_shard {}

# --- report failures (joblog col 7 = exit value) ---
failed=$(awk 'NR>1 && $7!=0' "$OUTDIR/parallel.log" | wc -l)
succeeded=$(( N_SHARDS - failed ))
echo
echo "$succeeded / $N_SHARDS shards succeeded."
if (( failed > 0 )); then
    echo "WARNING: $failed shard(s) failed — logs in $OUTDIR/log_*.txt"
    echo "Failed indices:"
    awk 'NR>1 && $7!=0 {print "  " $NF}' "$OUTDIR/parallel.log"
fi

# --- merge ---
if (( succeeded == 0 )); then
    echo "No shards succeeded, skipping merge."; exit 1
fi

echo
echo "Merging $succeeded shard(s)..."
"$ENV_SCRIPT" "$MERGER" \
    --input-dir    "$OUTDIR" \
    --output-module-map "$MM_NAME"

echo
echo "Done."
echo "  ${MM_NAME}.triplets.root"
echo "  ${MM_NAME}.doublets.root"
