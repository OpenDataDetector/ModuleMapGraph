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

source /cvmfs/sft.cern.ch/lcg/views/LCG_103cuda/x86_64-centos9-gcc11-opt/setup.sh
export Tracking_path=$(pwd)
export PATH=$PATH:$Tracking_path/build/bin
#export CUDA_HOME=/usr/local/cuda-12
echo -e 'installation path:' $Tracking_path
[[ ! -d $Tracking_path/build ]] && mkdir $Tracking_path/build
export PATH=$PATH:$Tracking_path/build/bin
export LD_LIBRARY_PATH=$LD_LIBRARY_PATH:/pbs/software/centos-8-x86_64/boost/1.84.0/lib/
#export PATH=$PATH:/sps/l2it/collard/cmake-3.28.2/build/Bootstrap.cmk/
#export PATH=$PATH:/sps/l2it/collard/boost/boost_1_84_0/
#module load Production/cmake/3.25.0
#module load Programming_Languages/python/3.9.1
#module load Libraries/libtorch/1.4
#module load HPC_GPU_Cloud/nvidia_hpc_sdk/21.7
#module load Compilers/gcc/12.2.0
#export HPC=CC
