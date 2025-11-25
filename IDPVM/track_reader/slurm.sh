#!/bin/bash

# SLURM options:
#SBATCH --job-name=TrkReaderTf                          # Job name
#SBATCH --output=TrkReaderTf_%j.log                     # Standard output and error log
#SBATCH --partition=htc                                 # Partition choice (htc by default)
#SBATCH --ntasks=1                                      # Run a single task
#SBATCH --mem=12000                                     # Memory in MB per default
#SBATCH --time=48:00:00                                 # Max time limit = 7 days
#SBATCH --mail-user=christophe.collard@l2it.in2p3.fr    # Where to send mail
#SBATCH --mail-type=END,FAIL                            # Mail events (NONE, BEGIN, END, FAIL, ALL) 

RDO_FILE=$1
TRACK_DIR=$2
AOD_FILE=$3
OUT_DIR=$4
MAX_EVTS=$5
SKIP_EVTS=$6
echo $TMPDIR

#set --
# Pour setup ATLAS
export ATLAS_LOCAL_ROOT_BASE=/cvmfs/atlas.cern.ch/repo/ATLASLocalRootBase
source $ATLAS_LOCAL_ROOT_BASE/user/atlasLocalSetup.sh

# Pour stup Athena. Si tu veux la dernière version de Athena (compilé la veille) : asetup Athena,main,latest
asetup Athena,25.0.27

export ATHENA_CORE_NUMBER=1

# Reco_tf.py pour lire les fichiers CSV de traces dans Athena

Reco_tf.py --CA 'all:True' --autoConfiguration 'everything' \
    --athenaMPEventsBeforeFork '1' \
    --conditionsTag 'all:OFLCOND-MC21-SDR-RUN4-02' \
    --digiSteeringConf 'StandardInTimeOnlyTruth' \
    --geometryVersion 'all:ATLAS-P2-RUN4-03-00-00' \
    --multithreaded 'True' \
    --steering 'doRAWtoALL' \
    --preInclude 'all:Campaigns.PhaseIIPileUp200' \
            'InDetGNNTracking.InDetGNNTrackingFlags.gnnReaderValidation' \
            'InDetConfig.ConfigurationHelpers.OnlyTrackingPreInclude' \
    --preExec "flags.Tracking.GNN.useTrackReader = True; \
            flags.Tracking.GNN.TrackReader.inputTracksDir=\"${TRACK_DIR}\"; \
            flags.ITk.doEndcapEtaNeighbour = True; \
            flags.Tracking.ITkGNNPass.maxHoles = [4,4,2]; \
            flags.Tracking.ITkGNNPass.minClusters = [7,7,7];" \
    --postInclude 'all:PyJobTransforms.UseFrontier' \
    --inputRDOFile "$RDO_FILE" \
    --outputAODFile $TMPDIR/$AOD_FILE \
    --maxEvents "$MAX_EVTS" \
    --skipEvents "$SKIP_EVTS"

# For Nominal Selection : Add this in the --preExec
# flags.Tracking.ITkGNNPass.minClusters = [9,8,7]; \
# flags.Tracking.ITkGNNPass.maxHoles = [2,2,2]; \

mv $TMPDIR/$AOD_FILE $OUT_DIR/$AODFILE
ls $TMPDIR/$USER
