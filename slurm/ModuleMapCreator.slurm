#!/bin/bash
#***********************************************************************
#* Module Map Graph library
#* Track reconstruction for HEP
#* copyright © 2022,2023 COLLARD Christophe
#* Laboratoire des 2 Infinis - Toulouse - France (L2IT)
#*
#* This Source Code Form is subject to the terms of the Mozilla Public
#* License, v. 2.0. If a copy of the MPL was not distributed with this
#* file, You can obtain one at https://mozilla.org/MPL/2.0/.
#***********************************************************************/

#
#SBATCH --job-name=ModuleMapCreator
#SBATCH --output=log/ModuleMapCreator.log
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=4:00:00
#SBATCH --mem-per-cpu=8000
#SBATCH --partition=hpc
#SBATCH --account=atlas
#SBATCH --mail-type=END,FAIL          # Mail events (NONE, BEGIN, END, FAIL, ALL)

#Affiche infos
NCPU=$SLURM_NTASKS
echo ------------------------------------------------------
echo 'This job allocates ' ${NCPU} ' cpu(s)'
echo 'This job runs on the following node(s) : '
echo $SLURM_JOB_NODELIST
echo ------------------------------------------------------
echo 'SLURM : slurm runs on : ' $SLURM_CLUSTER_NAME
echo 'SLURM : job submitted on : '$SLURM_SUBMIT_HOST
echo 'SLURM : queue : ' $SLURM_JOB_PARTITION
echo 'SLURM : job id : ' $SLURM_JOB_ID
echo 'SLURM : job name : ' $SLURM_JOB_NAME
echo 'SLURM : working directory : ' $SLURM_SUBMIT_DIR
echo
echo ------------------------------------------------------
echo -n 'ModuleMapCreator executed on : '
hostname
echo -n 'started on : '
date
echo ------------------------------------------------------

echo 'Working directory: ' $1

#setup
source $1/setup_cvmfs_lcg.cpu.sh

#execute program
#sh "scripts/ModuleMapCreator.slurm.sh" // recursive call - do not use
sh "$1/build/bin/ModuleMapCreator.exe --input-dir=$2 --output-module-map=$3/ModuleMap.$4.root --min-pt-cut=1. --min-nhits=3 --drsel=$5 --closest-to-vertex=$6 --nan2zero=$7 --log=$3"
#call executable with correct arguments. No need to use script shell
cd $1

echo
echo ------------------------------------------------------
#result in file netpipe.o$PBS_JOBID
echo -n 'ended on : '
date
echo ------------------------------------------------------
