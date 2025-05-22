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

target=${1:-'cpu'}

if [[ $target == 'cpu' ]];then
    source setup_cvmfs_lcg.cpu.sh
    ext="g++/CPU"
elif [[ $target == 'gpu' ]];then
    source setup_cvmfs_lcg.gpu.sh
    ext="nvcc/GPU"
else
    echo "Unsupported target $target, please use either 'cpu'or 'gpu'"
    exit
fi

export MMG_path=$(pwd)

[[ ! -d $MMG_path/build ]] && mkdir $MMG_path/build
export PATH=$PATH:$MMG_path/install/$ext/bin
export LD_LIBRARY_PATH=$LD_LIBRARY_PATH:$MMG_path/install/$ext/lib:$MMG_path/install/$ext/lib64
echo -e 'installation path:' $MMG_path
