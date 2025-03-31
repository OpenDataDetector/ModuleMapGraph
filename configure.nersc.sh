#!/bin/sh -i
#***********************************************************************
 # Module Map Graph library
 # Trace reconstruction in LHC
 # copyright © 2024,2025 COLLARD Christophe
 # Laboratoire des 2 Infinis de Toulouse - France (L2IT)
 #
 # This Source Code Form is subject to the terms of the Mozilla Public
 # License, v. 2.0. If a copy of the MPL was not distributed with this
 # file, You can obtain one at https://mozilla.org/MPL/2.0/.
 #**********************************************************************/

podman-hpc run -it --rm --gpu -v $PWD:$PWD -v $SCRATCH:/scratch -v /global/cfs/cdirs/m4439:/m4439 -v /cvmfs:/cvmfs -w $PWD docexoty/exatrkx:cuda12-pytorch2.3
source activate gnn4itk
export LD_LIBRARY_PATH=$LD_LIBRARY_PATH:/opt/conda/envs/gnn4itk/lib
export Tracking_path=$(pwd)
export PATH=$PATH:$Tracking_path/build/bin
echo -e 'installation path:' $Tracking_path
[[ ! -d $Tracking_path/build ]] && mkdir $Tracking_path/build
export HPC=NERSC