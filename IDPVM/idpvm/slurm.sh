#!/bin/bash

# SLURM options:
#SBATCH --job-name=IDPVMTf                              # Job name
#SBATCH --output=TrkReaderTf_%j.log                     # Standard output and error log
#SBATCH --partition=htc                                 # Partition choice (htc by default)
#SBATCH --ntasks=1                                      # Run a single task
#SBATCH --mem=12000                                     # Memory in MB per default
#SBATCH --time=04:00:00                                 # Max time limit = 7 days
#SBATCH --mail-user=christophe.collard@l2it.in2p3.fr    # Where to send mail
#SBATCH --mail-type=END,FAIL                            # Mail events (NONE, BEGIN, END, FAIL, ALL) 

# Pour setup ATLAS
INFILE=$1
NTUPLE_PHYSVAL=$2
MAX_EVTS=$3
SKIP_EVTS=$4

# Pour setup ATLAS
export ATLAS_LOCAL_ROOT_BASE=/cvmfs/atlas.cern.ch/repo/ATLASLocalRootBase
source $ATLAS_LOCAL_ROOT_BASE/user/atlasLocalSetup.sh

# Pour setup Athena. Si tu veux la dernière version de Athena (compilé la veille) : asetup Athena,main,latest
asetup Athena,25.0.27

export ATHENA_CORE_NUMBER=1

runIDPVM.py \
    --filesInput $INFILE \
    --outputFile $NTUPLE_PHYSVAL \
#    --maxEvents $MAX_EVTS \
    --skipEvents $((SKIP_EVTS)) \
    --HSFlag "HardScatter"

# --HSFlag "All" if want HS+PU. Default is HS only
