#!/usr/bin/env bash
# Build a ColliderML module map: process parquet shards in parallel, then merge.
# Configure via the variables below — no CLI arguments.
set -euo pipefail

# =============================================================================
# Configuration
# =============================================================================

# ColliderML input data
HITS_DIR=/eos/project/n/ngt2-4/data/ColliderML-Release-1/data/ttbar_pu200_tracker_hits
PARTS_DIR=/eos/project/n/ngt2-4/data/ColliderML-Release-1/data/ttbar_pu200_particles

# Dataset split filtering (leave DATASET_SPLIT_CSV empty to disable)
DATASET_SPLIT_CSV=/eos/project/n/ngt2-4/gnn_colliderml/true_hit_positions/data_reading/dataset_split.csv
DATASET=trainset

# Use true_{x,y,z} instead of reconstructed coordinates
USE_TRUE_MEASUREMENTS=true

# Number of parquet shards to process (1–1000)
N_SHARDS=1000

# Output
OUTDIR=./mm_colliderml_test
MM_NAME=colliderml_test_true_mm

# Parallelism
NJOBS=15

# Physics cuts
PTCUT=1.0
NHITS=3

# =============================================================================
# Derived paths (usually no need to change)
# =============================================================================

REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ENV_SCRIPT=$HOME/actsdev/main/run_in_env.sh
EXE=$REPO_DIR/build/CPU/ModuleMapCreatorColliderML.exe
MERGER=$REPO_DIR/build/CPU/ModuleMapFileMergerDouble.exe

# =============================================================================
# Build extra options from configuration
# =============================================================================

EXTRA_OPTS=()
if [[ "$USE_TRUE_MEASUREMENTS" == true ]]; then
    EXTRA_OPTS+=(--use-true-measurements)
fi
if [[ -n "$DATASET_SPLIT_CSV" ]]; then
    EXTRA_OPTS+=(--dataset-split-csv "$DATASET_SPLIT_CSV" --dataset "$DATASET")
fi

# =============================================================================
# Sanity checks
# =============================================================================

[[ -x $EXE ]]       || { echo "Error: $EXE not found — did you build?"; exit 1; }
[[ -x $MERGER ]]    || { echo "Error: $MERGER not found."; exit 1; }
[[ -d $HITS_DIR ]]  || { echo "Error: hits dir not found: $HITS_DIR"; exit 1; }
[[ -d $PARTS_DIR ]] || { echo "Error: particles dir not found: $PARTS_DIR"; exit 1; }
command -v parallel >/dev/null || { echo "Error: gnu parallel not found."; exit 1; }

(( N_SHARDS >= 1 && N_SHARDS <= 1000 )) \
    || { echo "Error: N_SHARDS must be 1-1000 (got $N_SHARDS)."; exit 1; }

OUTDIR=$(realpath "$OUTDIR")
mkdir -p "$OUTDIR"

# =============================================================================
# Run
# =============================================================================

echo "=== ColliderML module map builder ==="
echo "  Shards     : $N_SHARDS (indices 0 – $((N_SHARDS-1)))"
echo "  Parallel   : $NJOBS jobs"
echo "  Output dir : $OUTDIR"
echo "  MM output  : $MM_NAME"
echo "  Options    : --min-pt-cut $PTCUT  --min-nhits $NHITS${EXTRA_OPTS:+ ${EXTRA_OPTS[*]}}"
echo

EXTRA_OPTS_STR=$(printf '%q ' "${EXTRA_OPTS[@]+"${EXTRA_OPTS[@]}"}")
export ENV_SCRIPT EXE HITS_DIR PARTS_DIR OUTDIR PTCUT NHITS EXTRA_OPTS_STR

run_shard() {
    local idx=$1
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

echo "Run parallel..."
seq -f "%05g" 0 $((N_SHARDS - 1)) \
    | parallel \
        --jobs "$NJOBS" \
        --eta \
        --joblog "$OUTDIR/parallel.log" \
        run_shard {}

# --- report ---
failed=$(awk 'NR>1 && $7!=0' "$OUTDIR/parallel.log" | wc -l)
succeeded=$(( N_SHARDS - failed ))
echo
echo "$succeeded / $N_SHARDS shards succeeded."
if (( failed > 0 )); then
    echo "WARNING: $failed shard(s) failed — logs in $OUTDIR/log_*.txt"
    echo "Failed indices:"
    awk 'NR>1 && $7!=0 {print "  " $NF}' "$OUTDIR/parallel.log"
fi

total_events=$(grep -h 'matched events' "$OUTDIR"/log_*.txt 2>/dev/null \
    | grep -oP '\d+(?= matched)' \
    | awk '{s+=$1} END{print s+0}')
echo "  Total events: $total_events"

MM_NAME_FINAL="${MM_NAME}_${total_events}evts"

if (( succeeded == 0 )); then
    echo "No shards succeeded, skipping merge."; exit 1
fi

echo
echo "Merging $succeeded shard(s)..."
"$ENV_SCRIPT" "$MERGER" \
    --input-dir    "$OUTDIR" \
    --output-module-map "$MM_NAME_FINAL"

echo
echo "Done."
echo "  ${MM_NAME_FINAL}.triplets.root"
echo "  ${MM_NAME_FINAL}.doublets.root"
