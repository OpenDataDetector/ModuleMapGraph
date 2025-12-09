#!/bin/bash

SCRIPT_PATH="$(realpath "$0")"
SCRIPT_DIR="$(dirname "$SCRIPT_PATH")"
CURRENT_DIR=$(pwd)
RUN_DIR=run3

########################### args
#INFILE="${SCRIPT_DIR}/../run/trkreader_log/*.root" # Path du fichier AOD créer par la TrackReading stage dans Athena
INFILE="${SCRIPT_DIR}/../${RUN_DIR}/events/*.root" # Path du fichier AOD créer par la TrackReading stage dans Athena
IDPVM_FILENAME="ttbar_v9_eft_module_map_edge_layer_connector_relaxed_selection" # corp du nom du fichier IDPVM

MAX_EVENTS=100
SKIP_EVENTS=0

########################### main
OUT_DIR="${SCRIPT_DIR}/../${RUN_DIR}/idpvm_log"
NTUPLE_PHYSVAL="${OUT_DIR}/${IDPVM_FILENAME}.pool.root"

mkdir -p $OUT_DIR
cd $OUT_DIR

FILES=""
for file in $INFILE
  do
    FILES=$FILES,$file
  done

sbatch ${SCRIPT_DIR}/slurm.sh $FILES $NTUPLE_PHYSVAL $MAX_EVENTS $SKIP_EVENTS

cd $CURRENT_DIR
