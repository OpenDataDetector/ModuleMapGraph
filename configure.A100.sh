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

source /cvmfs/sft.cern.ch/lcg/views/LCG_107_cuda/x86_64-el8-gcc11-opt/setup.sh
#source setup_cvmfs_lcg.gpu.sh
#export MMG_path=$(pwd)
#export anaconda_path=/sps/l2it/collard/anaconda3
#export PATH=$PATH:$MMG_path/build/bin
#export PATH=$PATH:/pbs/software/centos-8-x86_64/cmake/3.25.3/bin:/pbs/software/centos-8-x86_64/root/6.28.12/share/root/cmake:/pbs/software/centos-8-x86_64/root/6.28.12/include/root/vdt:$anaconda3_path/MMG_path/pkgs/pytorch-2.2.1-py3.11_cpu_0/lib/python3.11/site-packages/torch/share
#export CMAKE_PREFIX_PATH=$CMAKE_PREFIX_PATH:/pbs/software/centos-8-x86_64/root/6.28.12/include/root
#export CPATH=$CPATH:/pbs/software/centos-8-x86_64/root/6.28.12/include:/pbs/software/centos-8-x86_64/root/6.28.12/include/root/vdt:$anaconda_path/lib/python3.11/site-packages/torch/include/torch/csrc/api/include:$anaconda_path/lib/python3.11/site-packages/torch/include
#export LIBRARY_PATH=/pbs/software/centos-8-x86_64/root/6.28.12/lib
#echo -e 'installation path:' $MMG_path
#[[ ! -d $MMG_path/build ]] && mkdir $MMG_path/build
#export PATH=$PATH:$MMG_path/build/bin
#export LD_LIBRARY_PATH=$LD_LIBRARY_PATH:$anaconda_path/lib
#module load Programming_Languages/python/3.9.1
##module load Libraries/libtorch/1.4
#module load HPC_GPU_Cloud/nvidia_hpc_sdk/21.7
#module load Compilers/gcc/12.2.0
export HPC=CC

