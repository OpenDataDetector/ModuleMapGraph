#!/bin/bash

SCRIPT_PATH="$(realpath "$0")"
SCRIPT_DIR="$(dirname "$SCRIPT_PATH")"
CURRENT_DIR=$(pwd)
RUN_DIR=run4

########################### args

#cd /scratch_ssd/collard/OUTPUT_DIR_TRACKS_WARREN_3/valset_tracks/
#for f in *; do cp "/scratch_ssd/collard/OUTPUT_DIR_TRACKS_WARREN_3/valset_tracks/$f" "/sps/l2it/collard/OUTPUT_DIR_GEN_WARREN_3/track_350200_$f"; done

RDO_FILE="/sps/atlas.new/w/wguerin/phd/ressources/rdo/ATLAS-P2-RUN4-03-00-00/mc21_14TeV.601229.PhPy8EG_A14_ttbar_hdamp258p75_SingleLep.recon.RDO.e8514_s4345_r15583/*" # Dir où tu as les RDO du valset

TRACK_DIR="/sps/atlas.new/c/collard/ModuleMapGraph/OUTPUT_DIR_TRACKS_WARREN_10/valset_tracks" # Dir où tu as les fichiers csv des traces

AOD_FILENAME="ttbar_v9_eft_module_map_edge_layer_connector_relaxed_selection" # corp du nom du fichier AOD

MAX_EVTS="100"
SKIP_EVTS="0"

########################### main
mkdir ${SCRIPT_DIR}/../$RUN_DIR
mkdir ${SCRIPT_DIR}/../$RUN_DIR/events

for i in $(seq 0 99);
do
  OUT_DIR=${SCRIPT_DIR}/../$RUN_DIR/trkreader_${i}_log
  mkdir -p $OUT_DIR
  cd $OUT_DIR
  SKIP_EVTS=$((100*$i))
  AOD_FILE=${AOD_FILENAME}.pool.$i.root
#  echo -e $SKIP_EVTS

  sbatch ${SCRIPT_DIR}/slurm.sh "$RDO_FILE" "$TRACK_DIR" "$AOD_FILE" "$OUT_DIR" "$MAX_EVTS" "$SKIP_EVTS"
done

cd $CURRENT_DIR
