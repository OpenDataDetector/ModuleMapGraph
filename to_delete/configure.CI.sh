#!/bin/sh -i
#***********************************************************************
 # Module Map Graph library
 # Track reconstruction for HEP
 # copyright © 2024, 2025, 2026 COLLARD Christophe
 # copyright © 2024, 2025, 2026 VALLIER Alexis
 # Laboratoire des 2 Infinis - Toulouse - France (L2IT)
 #
 # This Source Code Form is subject to the terms of the Mozilla Public
 # License, v. 2.0. If a copy of the MPL was not distributed with this
 # file, You can obtain one at https://mozilla.org/MPL/2.0/.
 #**********************************************************************/

target=${1:-'g++'}

if test -n "$BASH_SOURCE"; then
  this_script=$BASH_SOURCE
elif test -n "$ZSH_VERSION"; then
  setopt function_argzero
  this_script=$0
else
  echo "Unsupported shell. Please use bash or zsh." 1>&2 
  return
fi

if [[ $target == 'g++' ]];then
    source setup_cvmfs_lcg107.cpu.sh gcc13
    ext="g++/CPU"
elif [[ $target == 'clang++' ]];then
    source setup_cvmfs_lcg107.cpu.sh gcc11
    ext="clang++/CPU"
elif [[ $target == 'gpu' ]];then
    source setup_cvmfs_lcg107.gpu.sh
    ext="nvcc"
else
    echo "Unsupported target $target, please use either 'g++', 'clang++', or 'gpu'"
    exit
fi

export MMG_path=$(pwd)

#[[ ! -d $MMG_path/build ]] && mkdir $MMG_path/build
export PATH=$PATH:$MMG_path/install/$ext/bin
export LD_LIBRARY_PATH=$LD_LIBRARY_PATH:$MMG_path/install/$ext/lib:$MMG_path/install/$ext/lib64
echo -e 'installation path:' $MMG_path
