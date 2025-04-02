#!/bin/sh -i
#***********************************************************************
 # Module Map Graph library
 # Track reconstruction for HEP
 # copyright © 2024,2025 COLLARD Christophe
 # Laboratoire des 2 Infinis - Toulouse - France (L2IT)
 #
 # This Source Code Form is subject to the terms of the Mozilla Public
 # License, v. 2.0. If a copy of the MPL was not distributed with this
 # file, You can obtain one at https://mozilla.org/MPL/2.0/.
 #**********************************************************************/

source setup_cvmfs_lcg.cpu.sh
export Tracking_path=$(pwd)
export PATH=$PATH:$Tracking_path/build/bin
[[ ! -d $Tracking_path/build ]] && mkdir $Tracking_path/build
#export CUDA_HOME=/usr/local/cuda-12
echo -e 'installation path:' $Tracking_path
[[ ! -d $Tracking_path/build ]] && mkdir $Tracking_path/build
if [[  -d $Tracking_path/build/g++/CPU ]]; then
    export PATH=$PATH:$Tracking_path/build/g++/CPU
fi
if [[  -d $Tracking_path/build/mpi/CPU ]]; then
    export PATH=$PATH:$Tracking_path/build/mpi/CPU
fi
#export PATH=$PATH:/sps/l2it/collard/cmake-3.28.2/build/Bootstrap.cmk/
#export PATH=$PATH:/sps/l2it/collard/boost/boost_1_84_0/
#module load Compilers/intel/2020
#module load Libraries/libtorch/1.4
