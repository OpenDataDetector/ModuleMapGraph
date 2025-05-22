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
export MMG_path=$(pwd)
export PATH=$PATH:$MMG_path/build/bin
[[ ! -d $MMG_path/build ]] && mkdir $MMG_path/build
#export CUDA_HOME=/usr/local/cuda-12
echo -e 'installation path:' $MMG_path
[[ ! -d $MMG_path/build ]] && mkdir $MMG_path/build
if [[  -d $MMG_path/build/g++/CPU ]]; then
    export PATH=$PATH:$MMG_path/build/g++/CPU
fi
if [[  -d $MMG_path/build/mpi/CPU ]]; then
    export PATH=$PATH:$MMG_path/build/mpi/CPU
fi
#export PATH=$PATH:/sps/l2it/collard/cmake-3.28.2/build/Bootstrap.cmk/
#export PATH=$PATH:/sps/l2it/collard/boost/boost_1_84_0/
#module load Compilers/intel/2020
#module load Libraries/libtorch/1.4
