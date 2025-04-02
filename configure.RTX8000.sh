#!/bin/sh -i
#***********************************************************************
 # Module Map Graph library
 # Track reconstruction for HEP
 # copyright © 2024 COLLARD Christophe
 # Laboratoire des 2 Infinis - Toulouse - France (L2IT)
 #
 # This Source Code Form is subject to the terms of the Mozilla Public
 # License, v. 2.0. If a copy of the MPL was not distributed with this
 # file, You can obtain one at https://mozilla.org/MPL/2.0/.
 #**********************************************************************/

#source setup_cvmfs_lcg.sh
export Tracking_path=$(pwd)
echo -e 'installation path:' $Tracking_path
export PATH=$PATH:$Tracking_path/build/bin
#export PATH=$PATH:/sps/l2it/collard/cmake-3.28.2/build/Bootstrap.cmk/
#export PATH=$PATH:/sps/l2it/collard/boost/boost_1_84_0
# The following directo
#export LD_LIBRARY_PATH=/sps/l2it/collard/boost/boost_1_84_0/stage/lib:$LD_LIBRARY_PATH
#module load Compilers/intel/2020
#module load Libraries/libtorch/1.4
ccenv boost 1.84.0
export PATH=$PATH:/pbs/software/centos-8-x86_64/boost/1.84.0/lib/cmake/Boost-1.84.0:/pbs/software/centos-8-x86_64/root/6.28.12:/pbs/software/centos-8-x86_64/root/6.28.12/share/root/cmake:/pbs/software/centos-8-x86_64/root/6.28.12/share/root/cmake/modules:/pbs/software/centos-8-x86_64/root/6.28.12/bin/
export LD_LIBRARY_PATH=$LD_LIBRARY_PATH:/pbs/software/centos-8-x86_64/root/6.28.12/lib/:/pbs/software/centos-8-x86_64/boost/1.84.0/lib
export VDT_INCLUDE_DIR=/pbs/software/centos-8-x86_64/root/6.28.12/include/root
module load Compilers/gcc/12.2.0
export HPC=CC
