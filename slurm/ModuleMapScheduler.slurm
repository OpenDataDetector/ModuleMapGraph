#!/bin/bash
#***********************************************************************
#* Module Map Graph library
#* Trace reconstruction in LHC
#* copyright © 2023 COLLARD Christophe
#* Laboratoire des 2 Infinis de Toulouse - France (L2IT)
#*
#* This Source Code Form is subject to the terms of the Mozilla Public
#* License, v. 2.0. If a copy of the MPL was not distributed with this
#* file, You can obtain one at https://mozilla.org/MPL/2.0/.
#***********************************************************************/

#
#SBATCH --job-name=ModuleMapCreator
#SBATCH --output=log/ModuleMapCreator.log
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=5:00
#SBATCH --mem-per-cpu=1024
#SBATCH --partition=flash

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

echo 'Tracking directory: ' $1

#execute program
cd $PBS_O_WORKDIR
sh "MPI/scripts/ModuleMapScheduler.sh"
cd $1

echo
echo ------------------------------------------------------
#result in file netpipe.o$PBS_JOBID
echo -n 'ended on : '
date
echo ------------------------------------------------------
